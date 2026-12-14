"""Build the whole documentation as one PDF book (docs/_build/latex/pySASfit.pdf).

    python tools/build_pdf.py            # LaTeX sources with Sphinx, then the PDF
    python tools/build_pdf.py --clean    # full rebuild (-E), e.g. after deleting or renaming pages
    python tools/build_pdf.py --tex-only # only the LaTeX sources (docs/_build/latex/pySASfit.tex)

or ``pixi run -e docs pdf``. The root of the book is docs/book.md; the LaTeX settings (XeLaTeX, A4, parts and
chapters) are in docs/conf.py (latex_* settings).

The PDF is made with
  * tectonic (conda-forge, in the pixi docs environment): a self-contained TeX engine that downloads the LaTeX
    packages and fonts it needs on first use and keeps them in its cache (needs internet on the first run), or
  * latexmk with XeLaTeX, if a TeX distribution (TeX Live, MiKTeX) is installed and tectonic is not.
SVG figures are converted to PDF by sphinxcontrib-svg2pdfconverter with rsvg-convert (librsvg).
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
BUILD = os.path.join(DOCS, "_build", "latex")
TEX = "pySASfit.tex"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--clean", action="store_true", help="full rebuild (sphinx -E)")
    ap.add_argument("--tex-only", action="store_true", help="only write the LaTeX sources")
    ap.add_argument("--engine", choices=("auto", "tectonic", "latexmk"), default="auto",
                    help="TeX engine for the PDF (default: tectonic if found, else latexmk)")
    a = ap.parse_args(argv)

    if not shutil.which("rsvg-convert"):
        print("warning: rsvg-convert not found: the SVG figures (function sheets) are left out of the PDF.\n"
              "         Install librsvg (pixi: part of the docs environment).", file=sys.stderr)
    cmd = [sys.executable, "-m", "sphinx", "-b", "latex", DOCS, BUILD]
    if a.clean:
        cmd.insert(3, "-E")
    subprocess.run(cmd, check=True)
    if a.tex_only:
        print(os.path.join(BUILD, TEX))
        return 0

    engine = a.engine
    if engine == "auto":
        engine = "tectonic" if shutil.which("tectonic") else "latexmk" if shutil.which("latexmk") else None
    if engine is None or not shutil.which(engine):
        sys.exit("no TeX engine found: install tectonic (pixi run -e docs pdf does this) or a TeX distribution "
                 "with latexmk and XeLaTeX")
    if engine == "tectonic":
        # -X compile: runs XeTeX as often as needed for the table of contents and the cross references
        run = ["tectonic", "-X", "compile", "--keep-logs", TEX]
    else:
        run = ["latexmk", "-pdfxe", "-interaction=nonstopmode", "-halt-on-error", TEX]
    subprocess.run(run, cwd=BUILD, check=True)
    pdf = os.path.join(BUILD, TEX[:-4] + ".pdf")
    print(pdf)
    return 0


if __name__ == "__main__":
    sys.exit(main())
