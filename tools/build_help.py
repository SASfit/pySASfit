"""Put the built HTML documentation into the package, so the extended help (F1) works in an installation.

    python tools/build_help.py            # build docs/_build/html with Sphinx, then copy it
    python tools/build_help.py --no-build # only copy an existing docs/_build/html

The copy goes to src/pysasfit/studio/help_html/ (package data, see pyproject.toml), where
:func:`pysasfit.studio.help.docs_root` finds it. In a source checkout this step is not needed: the help finds
docs/_build/html directly. Run it before packaging (tools/release.py, tools/pack.py).
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUILD = os.path.join(ROOT, "docs", "_build", "html")
TARGET = os.path.join(ROOT, "src", "pysasfit", "studio", "help_html")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--no-build", action="store_true", help="copy an existing docs/_build/html")
    a = ap.parse_args(argv)
    if not a.no_build:
        subprocess.run([sys.executable, "-m", "sphinx", "-b", "html", "-q", os.path.join(ROOT, "docs"), BUILD],
                       check=True)  # fmt: skip
    if not os.path.isfile(os.path.join(BUILD, "index.html")):
        sys.exit(f"no built documentation in {BUILD}")
    if os.path.isdir(TARGET):
        shutil.rmtree(TARGET)
    shutil.copytree(BUILD, TARGET, ignore=shutil.ignore_patterns(".buildinfo", ".doctrees", "_sources"))
    n = sum(len(f) for _, _, f in os.walk(TARGET))
    print(f"{n} files copied to {os.path.relpath(TARGET, ROOT)}")


if __name__ == "__main__":
    main()
