"""Build distributable packs of pySASfit with pixi-pack (one self-contained file per platform).

    pixi run pack-win            # Windows        -> dist/pysasfit-<version>-win-64.ps1
    pixi run pack-linux          # Linux          -> dist/pysasfit-<version>-linux-64.sh
    pixi run pack-mac            # macOS (Apple silicon and Intel)
    pixi run pack-all            # all four of them
    pixi run pack-gpu            # the gpu environment (CuPy) for Windows and Linux with CUDA 13

or directly: python tools/pack.py [--env NAME] [--tar] PLATFORM ... (platform names as in pixi.toml, or the
groups 'all', 'mac', 'gpu').

pySASfit itself is an editable source install in pixi.toml, which pixi-pack cannot bundle, so it is first built as
a wheel (pure Python: one py3-none-any wheel for every platform) and injected into each pack.

On the target computer, run the .ps1 (Windows PowerShell) or .sh file: it unpacks into ./env and writes an
activation script; then start pySASfit with  env\\python -m pysasfit.gui.launcher  (Windows) or
env/bin/python -m pysasfit.gui.launcher  (Linux, macOS). No internet and no pixi are needed there.
"""
import argparse
import glob
import os
import shutil
import subprocess
import sys

try:
    import tomllib
except ModuleNotFoundError:                           # Python < 3.11
    tomllib = None

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DIST = os.path.join(ROOT, "dist")
GROUPS = {
    "all": ("win-64", "linux-64", "osx-arm64", "osx-64"),
    "mac": ("osx-arm64", "osx-64"),
    "gpu": ("win-64-cuda", "linux-64-cuda"),
}


def version():
    with open(os.path.join(ROOT, "pyproject.toml"), "rb") as fh:
        if tomllib is not None:
            return tomllib.load(fh)["project"]["version"]
        for line in fh.read().decode().splitlines():   # minimal fallback
            if line.strip().startswith("version"):
                return line.split("=", 1)[1].strip().strip('"')
    raise RuntimeError("no version in pyproject.toml")


def pixi():
    exe = os.environ.get("PIXI_EXE") or shutil.which("pixi")
    if not exe:
        sys.exit("pixi not found: run this through 'pixi run pack-...' or put pixi on the PATH")
    return exe


def build_wheel(ver):
    os.makedirs(DIST, exist_ok=True)
    for old in glob.glob(os.path.join(DIST, f"pysasfit-{ver}-*.whl")):
        os.remove(old)
    print(f"building the pySASfit {ver} wheel ...", flush=True)
    subprocess.run([sys.executable, "-m", "pip", "wheel", ROOT, "--no-deps", "-w", DIST], check=True)
    wheels = glob.glob(os.path.join(DIST, f"pysasfit-{ver}-py3-none-any.whl"))
    if not wheels:
        sys.exit("the wheel was not built (expected a pure-Python py3-none-any wheel)")
    return wheels[0]


def pack(env, platform, wheel, ver, executable=True):
    ext = (".ps1" if platform.startswith("win") else ".sh") if executable else ".tar"
    suffix = "" if env == "default" else f"-{env}"
    out = os.path.join(DIST, f"pysasfit-{ver}{suffix}-{platform}{ext}")
    cmd = [pixi(), "exec", "pixi-pack", "--environment", env, "--platform", platform,
           "--ignore-pypi-non-wheel", "--inject", wheel, "--output-file", out]
    if executable:
        cmd.append("--create-executable")
    cmd.append(os.path.join(ROOT, "pixi.toml"))
    print(f"\npacking environment '{env}' for {platform} -> {os.path.relpath(out, ROOT)}", flush=True)
    subprocess.run(cmd, check=True, cwd=ROOT)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("platforms", nargs="+", help="pixi platform names, or the groups all / mac / gpu")
    ap.add_argument("--env", default=None, help="pixi environment (default: 'gpu' for the gpu group, else 'default')")
    ap.add_argument("--tar", action="store_true", help="plain environment.tar (unpack with pixi-unpack) instead of a "
                                                       "self-extracting script")
    a = ap.parse_args(argv)
    platforms = []
    for p in a.platforms:
        for q in GROUPS.get(p, (p,)):
            if q not in platforms:
                platforms.append(q)
    env = a.env or ("gpu" if set(platforms) <= set(GROUPS["gpu"]) else "default")
    ver = version()
    wheel = build_wheel(ver)
    done, failed = [], []
    for p in platforms:
        try:
            done.append(pack(env, p, wheel, ver, executable=not a.tar))
        except subprocess.CalledProcessError as exc:
            failed.append(f"{p} (exit code {exc.returncode})")
    print("\npacks:")
    for f in done:
        print(f"  {os.path.relpath(f, ROOT)}  ({os.path.getsize(f) / 2**20:.0f} MB)")
    if failed:
        print("failed: " + ", ".join(failed))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
