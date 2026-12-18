"""Read STL and STEP files into a :class:`~pysasfit.cad.polyhedron.Polyhedron`.

Coordinates are interpreted as nanometres and multiplied by ``scale``
(nm per coordinate unit), or use ``unit=`` ('A', 'nm', 'um', 'mm', 'm').

STEP files need OpenCASCADE, which hands out millimetres; curved faces are tessellated, so the result is a
polyhedral approximation controlled by ``deflection`` (relative to the bounding-box diagonal) and ``angular``.
There are four ways to reach OpenCASCADE ("STEP readers"); ``reader="auto"`` tries them in this order:

``ocp``        the module ``OCP`` in this Python: pip package ``cadquery-ocp``, conda-forge package ``ocp``
               (``conda install -c conda-forge cadquery ocp``); ``cadquery`` itself is not needed, it only uses OCP;
``converter``  the small program ``step2stl`` (``cpp/``), built against an installed OpenCASCADE, e.g. the MSYS2
               package (``sh cpp/build_step2stl.sh`` in the UCRT64 shell); the MinGW OpenCASCADE DLLs are put on
               the PATH of the converter (the folder of this Python if it is MSYS2's, else C:\\msys64\\ucrt64\\bin and
               the like, or ``PYCADSAS_STEP_DLL_PATH``), so it also runs from a shortcut or from a pixi/conda
               Python; a missing DLL is reported as an error instead of a blocking Windows dialog;
``freecad``    FreeCAD's console program ``FreeCADCmd`` (any FreeCAD installation: the Windows installer, the
               MSYS2 package, conda, ...) -- it runs in FreeCAD's own Python, so its version does not matter;
``python``     another Python that has ``OCP`` (a conda environment with ``ocp``/cadquery, a python.org Python with
               ``cadquery-ocp``), running ``step_to_stl.py``; conda environments under the home folder are searched
               and run with their DLL folders on the PATH (no activation needed).

Settings → Preferences → pyCADsas chooses the reader and the paths (``cad.step.*``); the environment variables
``PYCADSAS_STEP_CONVERTER``, ``PYCADSAS_FREECAD`` and ``PYCADSAS_STEP_PYTHON`` are used when a path there is
empty. :func:`step_readers` lists what is found (Settings → STEP readers… in the window).
"""
from __future__ import annotations

import glob
import itertools
import os
import shutil
import sys
import warnings

import numpy as np

from .polyhedron import Polyhedron

UNITS_NM = {'A': 0.1, 'Å': 0.1, 'nm': 1.0, 'um': 1e3, 'µm': 1e3, 'mm': 1e6, 'm': 1e9}

#: the STEP readers, in the order ``auto`` tries them
STEP_READERS = ("ocp", "converter", "freecad", "python")
READER_LABELS = {"auto": "automatic (first one that works)", "ocp": "OCP in this Python (pip cadquery-ocp / conda ocp)",
                 "converter": "step2stl converter (C++, OpenCASCADE)", "freecad": "FreeCAD (FreeCADCmd)",
                 "python": "another Python with OCP (e.g. conda)"}

STEP_HELP = ("Reading STEP files needs OpenCASCADE. Any one of these works (Settings -> Preferences -> pyCADsas "
             "chooses and names them; Settings -> STEP readers... shows what is found):\n"
             "  (1) the module OCP in this Python: pip install cadquery-ocp, or conda install -c conda-forge ocp;\n"
             "  (2) FreeCAD installed (its FreeCADCmd is found in the usual places, or set its path / "
             "PYCADSAS_FREECAD);\n"
             "  (3) the converter step2stl built against the installed OpenCASCADE: run cpp/build_step2stl.sh in "
             "pysasfit/cad (MSYS2 UCRT64 shell), or set PYCADSAS_STEP_CONVERTER;\n"
             "  (4) another Python with OCP (e.g. a conda environment with ocp / cadquery): found automatically, or set "
             "its path or "
             "PYCADSAS_STEP_PYTHON;\n"
             "  or convert the file to STL (FreeCAD, CAD Assistant).")

_HERE = os.path.dirname(os.path.abspath(__file__))


#: default STEP tessellation: tolerance relative to the model diagonal and largest angle between facets (rad);
#: chosen with tools/cad_benchmark.py: about 0.8 % change of I(q) against the 1e-3 / 0.1 mesh at 1/7 of the facets
DEFAULT_DEFLECTION, DEFAULT_ANGULAR = 3e-3, 0.2

def _scale_from(scale, unit):
    if unit is not None:
        if unit not in UNITS_NM:
            raise ValueError(f"unknown unit {unit!r}; choose from {sorted(UNITS_NM)}")
        return UNITS_NM[unit] * (1.0 if scale is None else scale)
    return 1.0 if scale is None else scale


def read_stl(path):
    import trimesh
    m = trimesh.load(path, file_type='stl', process=False, force='mesh')
    return np.asarray(m.vertices, float), np.asarray(m.faces, int)


def read_stl_bodies(path):
    """(vertices, triangles, body ids or None, names or None): the ``solid name ... endsolid`` blocks of an ASCII
    STL file are separate bodies; a binary STL or a single block is one mesh (bodies then from connectivity)."""
    import trimesh
    sc = trimesh.load(path, file_type='stl', process=False)
    geoms = list(getattr(sc, "geometry", {}).items())
    if len(geoms) > 1:
        return _join([(g.vertices, g.faces) for _n, g in geoms], [str(n) for n, _g in geoms])
    v, t = read_stl(path)
    return v, t, None, None


# ----------------------------------------------------------------------------------------------------------
# settings and where things are
# ----------------------------------------------------------------------------------------------------------
def _pref(key, default=""):
    try:
        from ..core import settings as prefs
        v = prefs.get(key)
        return default if v is None else v
    except Exception:  # noqa: BLE001 -- no preferences (library use): defaults
        return default


def _path_setting(key, env):
    """Path from the preferences, else from the environment variable (quotes removed), else ''."""
    v = str(_pref(key, "") or "").strip().strip('"')
    return v or os.environ.get(env, "").strip().strip('"')


def _home():
    return os.path.expanduser("~")


def _have_ocp():
    import importlib.util
    try:
        return importlib.util.find_spec("OCP") is not None
    except (ImportError, ValueError):
        return False


def _find_converter():
    """Path of the step2stl executable: preferences / PYCADSAS_STEP_CONVERTER, next to this file, or on the PATH."""
    p = _path_setting("cad.step.converter", "PYCADSAS_STEP_CONVERTER")
    if p:
        return p
    for name in ("step2stl.exe", "step2stl"):
        for d in (_HERE, os.path.join(_HERE, "cpp")):
            if os.path.isfile(os.path.join(d, name)):
                return os.path.join(d, name)
    return shutil.which("step2stl")


def _freecad_candidates():
    names = ("FreeCADCmd.exe", "freecadcmd.exe", "FreeCADCmd", "freecadcmd")
    out = []
    for n in names:
        w = shutil.which(n)
        if w:
            out.append(w)
    roots = []
    if sys.platform == "win32":
        for env in ("ProgramFiles", "ProgramW6432", "ProgramFiles(x86)", "LOCALAPPDATA"):
            base = os.environ.get(env)
            if base:
                roots += glob.glob(os.path.join(base, "FreeCAD*", "bin"))
                roots += glob.glob(os.path.join(base, "Programs", "FreeCAD*", "bin"))
    elif sys.platform == "darwin":
        roots += glob.glob("/Applications/FreeCAD*.app/Contents/Resources/bin")
    else:
        roots += ["/usr/bin", "/usr/local/bin", "/usr/lib/freecad/bin", "/usr/lib/freecad-daily/bin",
                  "/snap/bin"]
    roots.append(os.path.join(sys.base_prefix, "bin"))           # MSYS2: /ucrt64/bin/FreeCADCmd.exe
    for env in _conda_envs():                                    # conda install freecad
        roots += [os.path.join(env, "Library", "bin"), os.path.join(env, "bin")]
    for r in sorted(set(roots), reverse=True):                   # newest version first
        for n in names:
            p = os.path.join(r, n)
            if os.path.isfile(p):
                out.append(p)
    seen, uniq = set(), []
    for p in out:
        k = os.path.normcase(os.path.abspath(p))
        if k not in seen:
            seen.add(k)
            uniq.append(p)
    return uniq


def _find_freecad():
    p = _path_setting("cad.step.freecad", "PYCADSAS_FREECAD")
    if p:
        return p
    c = _freecad_candidates()
    return c[0] if c else None


def _conda_envs():
    """Folders of conda / mamba environments (and base installations) under the usual places."""
    h = _home()
    bases = [os.path.join(h, d) for d in ("anaconda3", "miniconda3", "miniforge3", "mambaforge", "micromamba",
                                         ".conda", ".mamba", "Anaconda3", "Miniconda3")]
    for env in ("LOCALAPPDATA", "ProgramData"):
        b = os.environ.get(env)
        if b:
            bases += [os.path.join(b, d) for d in ("anaconda3", "miniconda3", "miniforge3", "Anaconda3")]
    out = []
    for b in bases:
        if os.path.isdir(b):
            out.append(b)
            out += [d for d in glob.glob(os.path.join(b, "envs", "*")) if os.path.isdir(d)]
    return out


def _python_of(env):
    for p in (os.path.join(env, "python.exe"), os.path.join(env, "bin", "python")):
        if os.path.isfile(p):
            return p
    return None


def _env_has_ocp(env):
    pats = [os.path.join(env, "Lib", "site-packages", "OCP*"),
            os.path.join(env, "lib", "python3*", "site-packages", "OCP*"),
            os.path.join(env, "Lib", "site-packages", "cadquery_ocp*"),
            os.path.join(env, "lib", "python3*", "site-packages", "cadquery_ocp*")]
    return any(glob.glob(p) for p in pats)


def _find_python():
    """A Python with OCP: preferences / PYCADSAS_STEP_PYTHON, else the first conda environment that has it."""
    p = _path_setting("cad.step.python", "PYCADSAS_STEP_PYTHON")
    if p:
        return p
    for env in _conda_envs():
        if _env_has_ocp(env):
            py = _python_of(env)
            if py and os.path.normcase(os.path.abspath(py)) != os.path.normcase(os.path.abspath(sys.executable)):
                return py
    return None


def step_readers():
    """[(name, available, detail)] of the STEP readers, in the order ``auto`` tries them (nothing is run)."""
    out = [("ocp", _have_ocp(), "OCP in " + sys.executable if _have_ocp()
            else "OCP not in this Python (pip: cadquery-ocp, conda: ocp)")]
    c = _find_converter()
    out.append(("converter", bool(c and os.path.isfile(c)), c or "not built (cpp/build_step2stl.sh)"))
    f = _find_freecad()
    out.append(("freecad", bool(f and os.path.isfile(f)), f or "FreeCAD not found"))
    py = _find_python()
    out.append(("python", bool(py and os.path.isfile(py)), py or "no other Python with OCP found (conda environments searched)"))
    return out


def _timeout():
    try:
        return float(_pref("cad.step.timeout", 600) or 600)
    except (TypeError, ValueError):
        return 600.0


# ----------------------------------------------------------------------------------------------------------
# the readers
# ----------------------------------------------------------------------------------------------------------
#: a file that marks a folder with the MinGW build of OpenCASCADE that step2stl is linked against (the MSVC builds
#: of conda-forge are named TKernel.dll, without "lib", and do not fit a MinGW program)
_MINGW_OCCT_MARK = "libTKernel.dll"
_MSYS2_ROOTS = (r"C:\msys64", r"C:\msys2", os.path.join(os.path.expanduser("~"), "msys64"))
_MSYS2_SUBSYSTEMS = ("ucrt64", "mingw64", "clang64")


def _converter_dll_dirs(exe):
    """Folders for the PATH of the step2stl converter, in order: its own folder, PYCADSAS_STEP_DLL_PATH, then every
    folder that holds the MinGW OpenCASCADE DLLs: this Python's (MSYS2), MSYSTEM_PREFIX (an MSYS2 shell) and the
    usual MSYS2 installations. The folder of a non-MSYS2 Python (pixi, conda, python.org) is not added: its DLLs
    are MSVC builds, and mixing them in can load the wrong C++ runtime."""
    dirs = [os.path.dirname(os.path.abspath(exe))]
    dirs += [d.strip().strip('"') for d in os.environ.get("PYCADSAS_STEP_DLL_PATH", "").split(os.pathsep) if d.strip()]
    candidates = [os.path.join(sys.base_prefix, "bin"), sys.base_prefix]
    if os.environ.get("MSYSTEM_PREFIX"):
        candidates.append(os.path.join(os.environ["MSYSTEM_PREFIX"], "bin"))
    candidates += [os.path.join(root, sub, "bin") for root in _MSYS2_ROOTS for sub in _MSYS2_SUBSYSTEMS]
    for d in candidates:
        if os.path.isfile(os.path.join(d, _MINGW_OCCT_MARK)):
            dirs.append(d)
    out = []
    for d in dirs:
        if os.path.isdir(d) and os.path.normcase(os.path.abspath(d)) not in {os.path.normcase(os.path.abspath(x))
                                                                            for x in out}:
            out.append(d)
    return out


class _NoErrorDialogs:
    """On Windows, keep a child process that cannot load a DLL from opening the modal "The code execution cannot
    proceed" box: the child inherits the error mode, fails with 0xC0000135 and the next reader is tried."""
    _FLAGS = 0x0001 | 0x0002 | 0x8000   # SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX | SEM_NOOPENFILEERRORBOX

    def __enter__(self):
        self._old = None
        if sys.platform == "win32":
            try:
                import ctypes
                k32 = ctypes.windll.kernel32
                self._old = k32.SetErrorMode(self._FLAGS)
                k32.SetErrorMode(self._old | self._FLAGS)
            except Exception:
                self._old = None
        return self

    def __exit__(self, *exc):
        if self._old is not None:
            try:
                import ctypes
                ctypes.windll.kernel32.SetErrorMode(self._old)
            except Exception:
                pass
        return False


def _run_env(exe, own_dlls=False):
    """Environment of an external program. ``own_dlls`` (the step2stl converter): the folder of the program and the
    DLL folder of this Python (MSYS2: <prefix>/bin holds the OpenCASCADE DLLs it was linked against) in front of the
    PATH, so that it also runs when pySASfit was not started from the MSYS2 shell. Python variables of this
    interpreter are not passed on: FreeCAD and another Python bring their own."""
    env = {k: v for k, v in os.environ.items()
           if k.upper() not in ("PYTHONHOME", "PYTHONPATH", "PYTHONSTARTUP", "PYTHONEXECUTABLE", "VIRTUAL_ENV",
                                "__PYVENV_LAUNCHER__")}
    if own_dlls:
        env["PATH"] = os.pathsep.join(_converter_dll_dirs(exe) + [os.environ.get("PATH", "")])
    else:
        # a Python of a conda environment that is not activated: its DLLs (OpenCASCADE of the conda package 'ocp')
        # are in <env>/Library/bin, which only the activation puts on the PATH
        root = os.path.dirname(os.path.abspath(exe))
        if os.path.basename(root).lower() in ("bin", "scripts"):
            root = os.path.dirname(root)
        if os.path.isdir(os.path.join(root, "conda-meta")):
            dirs = [root, os.path.join(root, "Library", "mingw-w64", "bin"), os.path.join(root, "Library", "usr", "bin"),
                    os.path.join(root, "Library", "bin"), os.path.join(root, "Scripts"), os.path.join(root, "bin")]
            env["PATH"] = os.pathsep.join([d for d in dirs if os.path.isdir(d)] + [env.get("PATH", "")])
            env["CONDA_PREFIX"] = root
            env["CONDA_DLL_SEARCH_MODIFICATION_ENABLE"] = "1"
    return env


def _explain(code):
    c = code & 0xFFFFFFFF
    if c == 0xC0000135:
        return (" (a DLL was not found: the MinGW OpenCASCADE DLLs of MSYS2 are not on the PATH; set "
                "PYCADSAS_STEP_DLL_PATH to their folder, e.g. C:\\msys64\\ucrt64\\bin, or use the OCP reader: "
                "pixi run -e cad, pip install cadquery-ocp or conda install -c conda-forge ocp)")
    if c == 0xC0000139:
        return " (entry point not found: the program was built against other DLL versions)"
    if c == 0xC0000005:
        return " (access violation: the program crashed)"
    return ""


def _read_parts(out):
    """The STL files a converter wrote: model_000.stl, ... (one per solid, names in model.names.txt) or model.stl.
    Returns (vertices, triangles, body ids or None, names or None)."""
    stem = os.path.splitext(out)[0]
    parts = sorted(glob.glob(glob.escape(stem) + "_[0-9][0-9][0-9].stl"))
    if parts:
        names = None
        if os.path.isfile(stem + ".names.txt"):
            with open(stem + ".names.txt", encoding="utf-8", errors="replace") as fh:
                names = [ln.strip() for ln in fh.read().splitlines()]
        return _join([read_stl(p) for p in parts], names)
    v, t = read_stl(out)
    return v, t, None, None


def _join(meshes, names=None):
    """Concatenate (vertices, triangles) of several bodies: (V, T, body ids, names)."""
    meshes = [(np.asarray(v, float), np.asarray(t, int)) for v, t in meshes if len(t)]
    if not meshes:
        raise ValueError("no triangles")
    if len(meshes) == 1:
        return meshes[0][0], meshes[0][1], None, (names[:1] if names else None)
    Vs, Ts, ids, base = [], [], [], 0
    for i, (v, t) in enumerate(meshes):
        Vs.append(v)
        Ts.append(t + base)
        ids.append(np.full(len(t), i))
        base += len(v)
    names = list(names or [])
    names = [(names[i] if i < len(names) else "") for i in range(len(meshes))]
    return np.vstack(Vs), np.vstack(Ts), np.concatenate(ids), names


def _convert_external(argv, path, deflection, angular, what, script=None, own_dlls=False, solids=True, repair=False):
    """Run ``argv + [step, stl, deflection, angular, 'solids']`` (or a generated ``script``) and read the STL file(s)
    it writes: one per solid (``model_000.stl``, ...) if the program supports it, else one."""
    import subprocess
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "model.stl")
        if script is not None:
            sp = os.path.join(tmp, "convert.py")
            with open(sp, "w", encoding="utf-8") as fh:
                fh.write(script(os.path.abspath(str(path)), out, float(deflection), float(angular)))
            cmd = list(argv) + [sp]
        else:
            cmd = list(argv) + [str(path), out, repr(float(deflection)), repr(float(angular))]
            if solids:
                cmd.append("solids")
                if repair:
                    cmd.append("repair")
        try:
            with _NoErrorDialogs():
                r = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace",
                                   timeout=_timeout(), env=_run_env(argv[0], own_dlls), cwd=tmp)
        except FileNotFoundError as exc:
            raise RuntimeError(f"{what}: cannot be started ({exc})") from exc
        except subprocess.TimeoutExpired as exc:
            raise RuntimeError(f"{what}: no result after {_timeout():g} s") from exc
        have = (os.path.isfile(out) and os.path.getsize(out) > 0) or glob.glob(
            glob.escape(os.path.splitext(out)[0]) + "_[0-9][0-9][0-9].stl")
        if r.returncode != 0 or not have:
            msg = (r.stderr or r.stdout or "").strip()[-1500:]
            raise RuntimeError(f"{what} failed (exit code {r.returncode}{_explain(r.returncode)})"
                               + (f":\n{msg}" if msg else ""))
        return _read_parts(out)


def _read_step_ocp(path, deflection, angular, repair=False):
    from . import step_to_stl as s2s
    del s2s.REPAIR_NOTES[:]
    parts = s2s.solids_of(path, repair)
    if repair:
        warnings.warn(f"STEP repair: {len(s2s.REPAIR_NOTES)} solid(s) made of loose surfaces"
                      + (" (" + "; ".join(s2s.REPAIR_NOTES[:6]) + (" ..." if len(s2s.REPAIR_NOTES) > 6 else "") + ")"
                         if s2s.REPAIR_NOTES else "") + "; caps are approximations, check the model", RuntimeWarning)
    s2s.mesh_parts(parts, deflection, angular)
    meshes = [s2s.triangles(sh) for sh, _ in parts]
    if not any(len(t) for _, t in meshes):
        raise ValueError("tessellation produced no triangles")
    return _join(meshes, [n for _, n in parts])


def _freecad_script(src, dst, deflection, angular):
    """Script for FreeCADCmd: STEP -> one STL per solid plus their names (model.names.txt), in FreeCAD's own Python;
    it ends the program itself.

    The names come from the assembly structure (labels of the imported objects, placements of the sub-assemblies
    applied). Shells that belong to no solid (screws etc. modelled as surfaces) become a part "<name> (surfaces)",
    as with the OCP reader. If the named parts do not add up to the solids of the plain reader (e.g. instances
    imported as links), the solids of the plain reader are used without names."""
    stem = os.path.splitext(dst)[0]
    return f'''# pyCADsas: STEP -> STL with FreeCAD
import os, sys, traceback
SRC, STEM, DEFL, ANG = {src!r}, {stem!r}, {deflection!r}, {angular!r}


def loose_shells(shape):
    inside = [sh for so in shape.Solids for sh in so.Shells]
    return [sh for sh in shape.Shells if not any(sh.isSame(x) for x in inside)]


def split(shape, name):
    out = []
    sol = list(shape.Solids)
    for k, so in enumerate(sol):
        out.append((so, name if len(sol) == 1 or not name else "%s %d" % (name, k + 1)))
    loose = loose_shells(shape)
    if loose:
        import Part
        out.append((Part.makeCompound(loose), (name + " (surfaces)") if name else ""))
    return out


def named_parts():
    import FreeCAD, Import
    p = FreeCAD.ParamGet("User parameter:BaseApp/Preferences/Mod/Import")
    p.SetBool("UseLinkGroup", False)                  # plain objects, no links
    p.SetBool("ReadShapeCompoundMode", False)          # one object per part, not one compound
    p.SetInt("ImportMode", 0)                          # everything in one document
    doc = FreeCAD.newDocument("pycadsas")
    Import.insert(SRC, doc.Name)
    feats = [o for o in doc.Objects if o.isDerivedFrom("Part::Feature") and not o.Shape.isNull()]
    used = set(x.Name for o in feats for x in o.OutList)
    out = []
    for o in feats:
        if o.Name in used:                             # input of another feature (e.g. of a compound)
            continue
        s = o.Shape.copy()
        s.Placement = o.getGlobalPlacement()
        name = (o.Label or "").strip()
        if name.lower().startswith("open cascade step translator"):
            name = ""
        out += split(s, name)
    return out


try:
    import FreeCAD, Part
    whole = Part.read(SRC)
    parts = []
    try:
        parts = named_parts()
        v_named = sum(s.Volume for s, _ in parts if s.Solids)
        v_whole = sum(so.Volume for so in whole.Solids)
        if not parts or abs(v_named - v_whole) > 1e-3 * max(abs(v_whole), 1e-30):
            sys.stderr.write("pyCADsas: named parts (volume %g) differ from the solids (volume %g); "
                             "using the solids without names\\n" % (v_named, v_whole))
            parts = []
    except Exception:
        sys.stderr.write("pyCADsas: no names (" + traceback.format_exc().splitlines()[-1] + ")\\n")
        parts = []
    if not parts:
        parts = split(whole, "") or [(whole, "")]
    diag = max(whole.BoundBox.DiagonalLength, 1e-12)
    lin = max(DEFL * diag, 1e-9)
    for i, (part, _n) in enumerate(parts):
        out = STEM + "_%03d.stl" % i
        try:
            import MeshPart
            mesh = MeshPart.meshFromShape(Shape=part, LinearDeflection=lin, AngularDeflection=ANG, Relative=False)
            mesh.write(out)
        except ImportError:
            part.tessellate(lin)
            part.exportStl(out)
    with open(STEM + ".names.txt", "w", encoding="utf-8") as fh:
        fh.write("\\n".join(n.replace("\\n", " ") for _p, n in parts) + "\\n")
    sys.stdout.flush()
    os._exit(0)
except Exception:
    sys.stderr.write(traceback.format_exc())
    sys.stderr.flush()
    os._exit(1)
'''


def _read_step_converter(path, deflection, angular):
    conv = _find_converter()
    if not conv or not os.path.isfile(conv):
        raise FileNotFoundError("step2stl converter not found (cpp/build_step2stl.sh, or set its path)")
    return _convert_external([conv], path, deflection, angular, f"step2stl ({conv})", own_dlls=True)


def _read_step_freecad(path, deflection, angular):
    fc = _find_freecad()
    if not fc or not os.path.isfile(fc):
        raise FileNotFoundError("FreeCAD (FreeCADCmd) not found; install FreeCAD or set the path of FreeCADCmd")
    return _convert_external([fc], path, deflection, angular, f"FreeCAD ({fc})", script=_freecad_script)


def _read_step_python(path, deflection, angular, python=None, repair=False):
    py = python or _find_python()
    if not py:
        raise FileNotFoundError("no other Python with OCP found (set PYCADSAS_STEP_PYTHON or the preference)")
    script = os.path.join(_HERE, "step_to_stl.py")
    return _convert_external([py, script], path, deflection, angular, f"Python ({py})", repair=repair)


def _read_step_external(path, deflection, angular, python):
    """STEP -> STL with another Python interpreter that has OpenCASCADE, then read the STL (kept for scripts)."""
    return _read_step_python(path, deflection, angular, python)


#: the reader that read the last STEP file (shown in the window)
last_step_reader = ""

_READERS = {"ocp": _read_step_ocp, "converter": _read_step_converter, "freecad": _read_step_freecad,
            "python": _read_step_python}


def _set_last(name):
    global last_step_reader
    last_step_reader = name


def read_step(path, deflection=DEFAULT_DEFLECTION, angular=DEFAULT_ANGULAR, reader=None):
    """Tessellate a STEP file; returns (vertices, triangles) in the file's (mm) coordinates.

    ``reader``: 'auto' (default: the preference ``cad.step.reader``) or one of :data:`STEP_READERS`."""
    return read_step_bodies(path, deflection, angular, reader)[:2]


def read_step_bodies(path, deflection=DEFAULT_DEFLECTION, angular=DEFAULT_ANGULAR, reader=None, repair=False):
    """Tessellate a STEP file, keeping its solids apart: (vertices, triangles, body id per triangle or None,
    names of the bodies or None). The converter step2stl built before this version gives only one body."""
    if not os.path.isfile(str(path)):
        raise FileNotFoundError(str(path))
    reader = (reader or _pref("cad.step.reader", "auto") or "auto").lower()
    order = STEP_READERS
    if repair:                                   # only the Python readers (OCP in this or another Python) can repair
        order = tuple(n for n in STEP_READERS if n in ("ocp", "python"))
        if reader not in ("auto", "ocp", "python"):
            reader = "auto"

    def call(name):
        return _READERS[name](path, deflection, angular, repair=True) if repair else \
            _READERS[name](path, deflection, angular)

    if reader != "auto":
        if reader not in _READERS:
            raise ValueError(f"unknown STEP reader {reader!r}; choose from auto, {', '.join(STEP_READERS)}")
        try:
            out = call(reader)
            _set_last(reader)
            return out
        except (ImportError, FileNotFoundError) as exc:           # the chosen reader is not there
            raise ImportError(f"STEP reader '{reader}': {exc}\n\n{STEP_HELP}") from exc
    tried = []
    for name in order:
        if name == "ocp" and not _have_ocp():
            tried.append("ocp: module OCP is not installed in this Python")
            continue
        try:
            out = call(name)
            _set_last(name)
            return out
        except OSError as exc:
            if str(exc).startswith("cannot read STEP file"):     # the file, not the reader
                raise
            tried.append(f"{name}: {exc}")
        except Exception as exc:  # noqa: BLE001 -- not there or failed: report it and try the next reader
            tried.append(f"{name}: {exc}")
    raise ImportError("no STEP reader worked (PYCADSAS_STEP_PYTHON, PYCADSAS_FREECAD, PYCADSAS_STEP_CONVERTER "
                      "or Settings -> Preferences -> pyCADsas):\n  " + "\n  ".join(tried) + "\n\n" + STEP_HELP)


def load_model(path, scale=None, unit=None, deflection=DEFAULT_DEFLECTION, angular=DEFAULT_ANGULAR, merge_coplanar=True, reader=None,
               solvent=0.0, sld=None, repair=False):
    """Load an STL/STEP file as a :class:`~pysasfit.cad.bodies.Model`: several bodies with their own SLDs
    (STEP solids, ASCII-STL solid blocks; otherwise every separate closed solid). Lengths in nm.
    ``sld``: SLDs of the bodies (list or dict, see :meth:`Model.set_sld`), default 1 for every body.
    ``repair`` (STEP only, needs OCP): make solids of the parts that the file holds as loose surfaces (shells)
    and close their holes with caps; see :func:`pysasfit.cad.step_to_stl.repair_loose`."""
    from .bodies import Model
    ext = os.path.splitext(str(path))[1].lower()
    if ext == '.stl':
        v, t, ids, names = read_stl_bodies(path)
    elif ext in ('.step', '.stp'):
        v, t, ids, names = read_step_bodies(path, deflection, angular, reader, repair)
    else:
        raise ValueError(f"unsupported file type {ext!r} (use .stl, .step or .stp)")
    m = Model.from_mesh(v * _scale_from(scale, unit), t, body_ids=ids, names=names, merge_coplanar=merge_coplanar)
    m.solvent = float(solvent)
    if sld is not None:
        m.set_sld(sld)
    return m


# ----------------------------------------------------------------------------------------------------------
# overlaps of bodies (priorities)
# ----------------------------------------------------------------------------------------------------------
OVERLAP_ENGINES = ("brep", "manifold", "python", "sampling")


def overlap_engines(is_step):
    """[(name, available, detail)] for the overlap analysis, in the order ``auto`` tries them."""
    from . import overlaps as ov
    py = _find_python()
    return [("brep", is_step and ov.have_ocp(), "OpenCASCADE booleans on the STEP solids (exact), OCP in this Python"
             if is_step else "only for STEP files"),
            ("manifold", ov.have_manifold(), "manifold3d (pip install manifold3d) in this Python"),
            ("python", bool(py), f"another Python ({py}) with OCP / manifold3d" if py else "no other Python found"),
            ("sampling", True, "penetration depths only, no correction")]


def _match_solids(model, solids, scale):
    """Index of the body for every B-rep solid (by centroid and volume), -1 where nothing fits."""
    from scipy.optimize import linear_sum_assignment
    nb, ns = len(model.bodies), len(solids)
    if nb == 0 or ns == 0:
        return [-1] * ns
    own = [model.own_volume(b) for b in range(nb)]
    vmax = max(max(abs(v) for v, _c in own), 1e-300)
    cost = np.zeros((ns, nb))
    for i, (v, c) in enumerate(solids):
        ci = np.asarray(c, float) * scale - model.centre
        for b, (vb, cb) in enumerate(own):
            cost[i, b] = np.linalg.norm(ci - cb) / model.dmax + abs(v * scale ** 3 - vb) / vmax
    r, c = linear_sum_assignment(cost)
    out = [-1] * ns
    for i, b in zip(r, c):
        vb = own[b][0]
        if abs(solids[i][0] * scale ** 3 - vb) <= 0.05 * max(abs(vb), 1e-300) and cost[i, b] < 0.2:
            out[i] = int(b)
    return out


def _brep_records(model, res, solids, scale):
    m = _match_solids(model, solids, scale)
    allowed = set(model.candidate_pairs())
    recs = []
    for r in res:
        mem = [m[i] for i in r["members"]]
        if min(mem) < 0:
            continue
        mem = tuple(sorted(mem))
        if any(p not in allowed for p in itertools.combinations(mem, 2)):
            continue                                  # nested bodies replace the SLD, no priority needed
        V = None if r["vertices"] is None else np.asarray(r["vertices"], float) * scale
        recs.append(dict(members=mem, volume=r["volume"] * scale ** 3, area=r["area"] * scale ** 2, vertices=V,
                         triangles=r["triangles"], engine="brep"))
    return recs


def _mesh_records(model, res, bad=()):
    recs = []
    for r in res:
        V = None if r["vertices"] is None else np.asarray(r["vertices"], float) + model.centre
        recs.append(dict(members=tuple(r["members"]), volume=r["volume"], area=r["area"], vertices=V,
                         triangles=r["triangles"], engine="manifold"))
    return recs


def _overlap_job(py, job):
    import subprocess
    import tempfile
    script = os.path.join(_HERE, "overlaps.py")
    with tempfile.TemporaryDirectory() as tmp:
        jf, rf = os.path.join(tmp, "job.npz"), os.path.join(tmp, "result.npz")
        np.savez(jf, **job)
        with _NoErrorDialogs():
            r = subprocess.run([py, script, jf, rf], capture_output=True, text=True, encoding="utf-8",
                               errors="replace", timeout=_timeout(), env=_run_env(py), cwd=tmp)
        if r.returncode != 0 or not os.path.isfile(rf):
            raise RuntimeError(f"overlap analysis with {py} failed (exit code {r.returncode}):\n"
                               + (r.stderr or r.stdout or "").strip()[-1500:])
        from . import overlaps as ov
        return ov.load_result(rf)


def find_overlaps(model, path=None, deflection=1e-3, angular=0.1, scale=1.0, engine="auto", max_order=4,
                  artefact_thickness=None):
    """Find the parts of bodies that overlap partly and store them in ``model`` (:meth:`Model.set_overlaps`).

    engine: 'auto' (the first that works of :data:`OVERLAP_ENGINES`), 'brep' (OpenCASCADE booleans on the solids of
    the STEP file ``path``: exact volumes, so overlaps that exist only in the tessellation are recognised),
    'manifold' (manifold3d on the meshes), 'python' (either of them in another Python) or 'sampling' (depths only).
    ``scale``: nm per file unit (as for :func:`load_model`). ``artefact_thickness`` (nm): thinner overlaps are
    tessellation artefacts (default 2 x the STEP tolerance x the size of the model).
    Returns the engine used and a list of messages."""
    from . import overlaps as ov
    if artefact_thickness is None:
        artefact_thickness = 2.0 * deflection * model.dmax
    pairs = model.candidate_pairs()
    if not pairs:
        model.set_overlaps([], "none", artefact_thickness)
        return "none", ["no bodies touch or overlap"]
    is_step = bool(path) and os.path.splitext(str(path))[1].lower() in (".step", ".stp")
    order = list(OVERLAP_ENGINES) if engine == "auto" else [engine]
    notes = []
    for name in order:
        try:
            if name == "brep":
                if not (is_step and ov.have_ocp()):
                    raise ImportError("needs a STEP file and OCP in this Python")
                res, solids = ov.brep_overlaps(str(path), None, max_order, deflection, angular)
                recs = _brep_records(model, res, solids, scale)
            elif name == "manifold":
                if not ov.have_manifold():
                    raise ImportError("manifold3d is not installed in this Python")
                meshes = [model.body_mesh(b) for b in range(len(model.bodies))]
                res, bad = ov.mesh_overlaps(meshes, pairs, max_order)
                if bad:
                    notes.append("manifold3d rejected the mesh of " + ", ".join(model.bodies[b].name for b in bad)
                                 + " (not a closed 2-manifold)")
                recs = _mesh_records(model, res)
            elif name == "python":
                py = _find_python()
                if not py:
                    raise ImportError("no other Python with OCP found")
                if is_step:
                    job = dict(mode="brep", path=os.path.abspath(str(path)), deflection=deflection, angular=angular,
                               max_order=max_order, pairs=np.zeros((0, 2), int))
                    res, solids, _bad = _overlap_job(py, job)
                    recs = _brep_records(model, res, solids, scale)
                else:
                    job = dict(mode="mesh", max_order=max_order, pairs=np.array(pairs, int), n=len(model.bodies))
                    for b in range(len(model.bodies)):
                        job[f"V_{b}"], job[f"T_{b}"] = model.body_mesh(b)
                    res, _solids, _bad = _overlap_job(py, job)
                    recs = _mesh_records(model, res)
            else:
                recs = model.sample_overlaps()
                notes.append("no boolean engine: only penetration depths, overlaps cannot be resolved "
                             "(pip install manifold3d, or OCP for STEP files)")
            model.set_overlaps(recs, name, artefact_thickness)
            return name, notes
        except Exception as exc:  # noqa: BLE001 -- try the next engine
            notes.append(f"{name}: {exc}")
    model.set_overlaps([], "none", artefact_thickness)
    return "none", notes


def load(path, scale=None, unit=None, deflection=DEFAULT_DEFLECTION, angular=DEFAULT_ANGULAR, merge_coplanar=True,
         reader=None) -> Polyhedron:
    """Load an STL/STEP file (by extension) as a Polyhedron, lengths in nm.

    ``reader`` chooses the STEP reader (see :func:`read_step`)."""
    ext = os.path.splitext(str(path))[1].lower()
    if ext == '.stl':
        v, t = read_stl(path)
    elif ext in ('.step', '.stp'):
        v, t = read_step(path, deflection, angular, reader)
    else:
        raise ValueError(f"unsupported file type {ext!r} (use .stl, .step or .stp)")
    return Polyhedron.from_mesh(v * _scale_from(scale, unit), t, merge_coplanar=merge_coplanar)
