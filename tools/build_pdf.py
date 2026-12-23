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

rsvg-convert writes PDF 1.7, while XeTeX's PDF writer (xdvipdfmx, also inside tectonic) defaults to PDF 1.5 and
warns for every included figure ("Trying to include PDF file with version (1.7) ..."). The output version is
therefore set to 1.7 (``\\special{pdf:minorversion 7}`` before ``\\begin{document}``, see :func:`pdf_version`).

Further preamble lines (:data:`PREAMBLE_EXTRA`, inserted the same way) remove most remaining warnings: wider page
number column of the table of contents (four-digit pages), ``\\emergencystretch`` for paragraphs, no reports of
underfull boxes and of overfull boxes below 1 pt, Unicode ε in formulas as ``\\varepsilon``, the characters ⟨ ⟩ ⟂
from the math font (missing in some versions of FreeSans / FreeSerif Italic), and small caps in italics replaced
by upright small caps (FreeSerif has no italic small caps). Overfull lines: table columns are not squeezed below
5em (Sphinx squeezes long-text tables down to the width of three digits, so names, units and headers ran over),
and long names may break after an underscore, in text and in inline literals (``ff_deformed_ring_polymer__bz_``),
and after a hyphen in inline literals (``pysasfit-densitymulti``); display formulas wider than the line are scaled
to the line width (:func:`fit_equations`); the contents have room for section numbers such as 114.10.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = os.path.join(ROOT, "docs")
BUILD = os.path.join(DOCS, "_build", "latex")
TEX = "pySASfit.tex"


PDF_SPECIAL = r"\special{pdf:minorversion 7}"

#: LaTeX lines added before \begin{document} (see the module docstring)
PREAMBLE_EXTRA = r"""% --- added by tools/build_pdf.py: fewer LaTeX warnings ---
\makeatletter
\renewcommand{\@pnumwidth}{2.4em}% four-digit page numbers in the table of contents
\renewcommand{\@tocrmarg}{3.4em}
\makeatother
\setlength{\emergencystretch}{3em}% stretch the spaces of a paragraph instead of running into the margin
\hbadness=10000 \vbadness=10000 % underfull (loose) boxes are not reported
\hfuzz=1pt \vfuzz=1pt % overfull boxes below 1 pt are not reported
\Umathcode"03B5="0"1"22 % Unicode epsilon in formulas: \varepsilon of the math font
\usepackage{newunicodechar}
\newunicodechar{⟨}{\texorpdfstring{\ensuremath{\langle}}{<}}
\newunicodechar{⟩}{\texorpdfstring{\ensuremath{\rangle}}{>}}
\newunicodechar{⟂}{\texorpdfstring{\ensuremath{\perp}}{_|_}}
\DeclareFontShape{TU}{FreeSerif(0)}{m}{scit}{<->ssub * FreeSerif(0)/m/sc}{}
\DeclareFontShape{TU}{FreeSerif(0)}{b}{scit}{<->ssub * FreeSerif(0)/b/sc}{}
\setlength{\tymin}{7em}% tables: no column squeezed below 7em (Sphinx: three digits), so names and units fit
\newsavebox\pysasfitmathbox
\newcommand\pysasfitfitmath[1]{\sbox\pysasfitmathbox{$\displaystyle #1$}%
  \ifdim\wd\pysasfitmathbox>\linewidth\resizebox{\linewidth}{!}{\usebox\pysasfitmathbox}%
  \else\usebox\pysasfitmathbox\fi}% display formulas wider than the line are scaled to the line width
\makeatletter
\def\TY@warn#1{}% tabulary's "No suitable columns!" only says that all columns are narrower than \tymin
\protected\def\pysasfithyphen#1{-\kern\z@}% inline literals may break after a hyphen (pysasfit-densitymulti)
\renewcommand*{\sphinxhyphenininlineliteral}{\pysasfithyphen}
\renewcommand{\sphinxtableofcontentshook}{% contents: room for section numbers such as 114.10
  \renewcommand*\l@section{\@dottedtocline{1}{1.5em}{3.1em}}%
  \renewcommand*\l@subsection{\@dottedtocline{2}{4.6em}{4.1em}}}
\DeclareRobustCommand{\_}{\ifmmode\nfss@text{\textunderscore}\else\discretionary{\textunderscore}{}{\textunderscore}\fi}%
\let\pysasfit@upquote\sphinxupquote
\protected\def\pysasfitbreakunderscore{\def\_{\discretionary{\char"5F}{}{\char"5F}}}% (no @: the argument is rescanned)
\protected\def\sphinxupquote#1{\pysasfit@upquote{\pysasfitbreakunderscore#1}}% long names break after _ (also in code)
\makeatother
% --- end of tools/build_pdf.py additions ---
"""


_DISPLAY_MATH = re.compile(r"\\begin\{(equation\*?)\}(\s*(?:\\label\{[^}]*\}\s*)*)\\begin\{split\}(.*?)"
                           r"\\end\{split\}(\s*)\\end\{\1\}", re.S)


def fit_equations(text):
    """Display formulas (Sphinx: ``equation*`` + ``split``) as ``\\pysasfitfitmath{aligned}``: a formula wider than
    the line is scaled down to the line width instead of running into the margin. Returns (text, count)."""
    def rep(m):
        return (f"\\begin{{{m.group(1)}}}{m.group(2)}\\pysasfitfitmath{{\\begin{{aligned}}{m.group(3)}"
                f"\\end{{aligned}}}}{m.group(4)}\\end{{{m.group(1)}}}")
    return _DISPLAY_MATH.subn(rep, text)


def pdf_version(tex_path):
    """Patch the LaTeX file written by Sphinx: insert :data:`PDF_SPECIAL` (PDF 1.7, that of the figures from
    rsvg-convert) and :data:`PREAMBLE_EXTRA` before ``\\begin{document}``, and let wide display formulas shrink
    (:func:`fit_equations`). Once; nothing if already patched."""
    with open(tex_path, encoding="utf-8") as f:
        text = f.read()
    if PDF_SPECIAL in text or "\\begin{document}" not in text:
        return False
    text, _n = fit_equations(text)
    text = text.replace("\\begin{document}", PREAMBLE_EXTRA + PDF_SPECIAL
                        + "  % PDF 1.7 like the figures (tools/build_pdf.py)\n\\begin{document}", 1)
    with open(tex_path, "w", encoding="utf-8") as f:
        f.write(text)
    return True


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
    pdf_version(os.path.join(BUILD, TEX))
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
