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
Tectonic's XeTeX also opens every figure with the PDF reader of xdvipdfmx to get its size, before the special
takes effect, so it warned again in every XeTeX pass. The copies of the figures in docs/_build/latex therefore get
the header ``%PDF-1.5`` (:func:`figure_pdf_headers`; same length, nothing else in the file moves). The reader only
compares this header line, and the book itself is written as PDF 1.7, so the figures stay valid.

Further preamble lines (:data:`PREAMBLE_EXTRA`, inserted the same way) remove most remaining warnings: wider page
number column of the table of contents (four-digit pages), ``\\emergencystretch`` for paragraphs, no reports of
underfull boxes, of overfull boxes below 1 pt (lines) and below 3 pt (pages: a code block split across two pages
can end up to 3 pt too low), Unicode ε in formulas as ``\\varepsilon``, the characters ⟨ ⟩ ⟂
from the math font (missing in some versions of FreeSans / FreeSerif Italic), subscript letters such as ₙ as
``\\textsubscript`` where the font has no glyph for them (tectonic's FreeSerif Italic and FreeSans Bold lack ₙ,
"Alternating (AB)ₙ block copolymer"), and small caps in italics replaced
by upright small caps (FreeSerif has no italic small caps). Overfull lines: table columns are not squeezed below
5em (Sphinx squeezes long-text tables down to the width of three digits, so names, units and headers ran over),
and long names may break after an underscore, in text and in inline literals (``ff_deformed_ring_polymer__bz_``),
and after a hyphen in inline literals (``pysasfit-densitymulti``). Inline literals are never hyphenated otherwise
(``\\hyphenchar`` of the code font set to -1), so no hyphen appears that is not part of the name. Display formulas
wider than the line are scaled to the line width (:func:`fit_equations`); the contents have room for section
numbers such as 114.10. API signatures whose name fills more than two thirds of the line and which do not fit on
one line show one parameter per line (Sphinx would squeeze the parameters into the narrow rest of the line; ``maximum_signature_line_length`` in
docs/conf.py does the same for all long signatures, also in HTML). Section titles with a formula get a plain text
version for the PDF bookmarks (:func:`pdf_titles`; hyperref warned "Token not allowed in a PDF string").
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
\hfuzz=1pt \vfuzz=3pt % overfull lines below 1 pt and pages below 3 pt (split code blocks) are not reported
\Umathcode"03B5="0"1"22 % Unicode epsilon in formulas: \varepsilon of the math font
\usepackage{newunicodechar}
\newunicodechar{⟨}{\texorpdfstring{\ensuremath{\langle}}{<}}
\newunicodechar{⟩}{\texorpdfstring{\ensuremath{\rangle}}{>}}
\newunicodechar{⟂}{\texorpdfstring{\ensuremath{\perp}}{_|_}}
\protected\def\pysasfitsubchar#1#2{\ifmmode_{\mathrm{#2}}\else\iffontchar\font#1\relax\char#1\relax
  \else\textsubscript{#2}\fi\fi}% subscript letter: the glyph of the font, or \textsubscript if the font lacks it
\newunicodechar{ₐ}{\texorpdfstring{\pysasfitsubchar{"2090}{a}}{a}}
\newunicodechar{ₑ}{\texorpdfstring{\pysasfitsubchar{"2091}{e}}{e}}
\newunicodechar{ₒ}{\texorpdfstring{\pysasfitsubchar{"2092}{o}}{o}}
\newunicodechar{ₓ}{\texorpdfstring{\pysasfitsubchar{"2093}{x}}{x}}
\newunicodechar{ₕ}{\texorpdfstring{\pysasfitsubchar{"2095}{h}}{h}}
\newunicodechar{ₖ}{\texorpdfstring{\pysasfitsubchar{"2096}{k}}{k}}
\newunicodechar{ₗ}{\texorpdfstring{\pysasfitsubchar{"2097}{l}}{l}}
\newunicodechar{ₘ}{\texorpdfstring{\pysasfitsubchar{"2098}{m}}{m}}
\newunicodechar{ₙ}{\texorpdfstring{\pysasfitsubchar{"2099}{n}}{n}}
\newunicodechar{ₚ}{\texorpdfstring{\pysasfitsubchar{"209A}{p}}{p}}
\newunicodechar{ₛ}{\texorpdfstring{\pysasfitsubchar{"209B}{s}}{s}}
\newunicodechar{ₜ}{\texorpdfstring{\pysasfitsubchar{"209C}{t}}{t}}
\newunicodechar{ᵢ}{\texorpdfstring{\pysasfitsubchar{"1D62}{i}}{i}}
\newunicodechar{ᵣ}{\texorpdfstring{\pysasfitsubchar{"1D63}{r}}{r}}
\newunicodechar{ᵤ}{\texorpdfstring{\pysasfitsubchar{"1D64}{u}}{u}}
\newunicodechar{ᵥ}{\texorpdfstring{\pysasfitsubchar{"1D65}{v}}{v}}
\newunicodechar{ⱼ}{\texorpdfstring{\pysasfitsubchar{"2C7C}{j}}{j}}
\DeclareFontShape{TU}{FreeSerif(0)}{m}{scit}{<->ssub * FreeSerif(0)/m/sc}{}
\DeclareFontShape{TU}{FreeSerif(0)}{b}{scit}{<->ssub * FreeSerif(0)/b/sc}{}
\setlength{\tymin}{7em}% tables: no column squeezed below 7em (Sphinx: three digits), so names and units fit
\newsavebox\pysasfitmathbox
\newcommand\pysasfitfitmath[1]{\sbox\pysasfitmathbox{$\displaystyle #1$}%
  \ifdim\wd\pysasfitmathbox>\linewidth\resizebox{\linewidth}{!}{\usebox\pysasfitmathbox}%
  \else\usebox\pysasfitmathbox\fi}% display formulas wider than the line are scaled to the line width
\makeatletter
\def\TY@warn#1{}% tabulary's "No suitable columns!" only says that all columns are narrower than \tymin
\protected\def\pysasfithyphen#1{\discretionary{-}{}{-}}% inline literals may break after a hyphen (pysasfit-densitymulti)
\renewcommand*{\sphinxhyphenininlineliteral}{\pysasfithyphen}
\renewcommand{\sphinxtableofcontentshook}{% contents: room for section numbers such as 114.10
  \renewcommand*\l@section{\@dottedtocline{1}{1.5em}{3.1em}}%
  \renewcommand*\l@subsection{\@dottedtocline{2}{4.6em}{4.1em}}}
\DeclareRobustCommand{\_}{\ifmmode\nfss@text{\textunderscore}\else\discretionary{\textunderscore}{}{\textunderscore}\fi}%
\let\pysasfit@upquote\sphinxupquote
\protected\def\pysasfitbreakunderscore{\def\_{\discretionary{\char"5F}{}{\char"5F}}}% (no @: the argument is rescanned)
\protected\def\pysasfitnohyphenation{\hyphenchar\font\m@ne}% code font: no automatic hyphens (global per font)
\protected\def\sphinxupquote#1{{\let\sphinxbreaksafteractivelist\pysasfit@breaksafter
  \pysasfit@upquote{\pysasfitnohyphenation\pysasfitbreakunderscore#1}}}% long names break after _ and :
\edef\pysasfit@breaksafter{\unexpanded\expandafter{\sphinxbreaksafteractivelist}\noexpand\do\noexpand\:}
\def\pysasfitcamelbreak#1{\discretionary{}{\sphinxafterbreak}{}}% numberOf|Radial|Sampling|Points (literal_breaks)
\let\pysasfit@sigline\pysiglinewithargsret
\renewcommand{\pysiglinewithargsret}[3]{% API signature: long name and no room -> one parameter per line
  \let\pysasfit@next\pysasfit@sigline
  \settowidth{\py@argswidth}{\measuring@true#1\pysigarglistopen}%
  \ifdim\py@argswidth>\dimexpr(\linewidth+\labelwidth)*2/3\relax
    \settowidth{\py@argswidth}{\measuring@true#1\pysigarglistopen#2\pysigarglistclose#3}%
    \ifdim\py@argswidth>\dimexpr\linewidth+\labelwidth\relax\let\pysasfit@next\pysigwithonelineperarg\fi
  \fi
  \pysasfit@next{#1}{#2}{#3}}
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


_SECTION_LINE = re.compile(r"^\\(?:part|chapter|section|subsection|subsubsection|paragraph|subparagraph)\*?\{"
                           r".*\\protect\\\(.*$", re.MULTILINE)
_TITLE_MATH = re.compile(r"\\protect\\\((.+?)\\protect\\\)")
_FONT_ARG = re.compile(r"\\(?:mathbf|mathrm|mathit|mathsf|mathcal|boldsymbol|text|textrm|textit|operatorname)"
                       r"\s*\{([^{}]*)\}")
_SCRIPT = re.compile(r"([\^_])(?:\{([^{}]*)\}|(\S))")
_GREEK = ("alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta", "iota", "kappa", "lambda", "mu", "nu",
          "xi", "omicron", "pi", "rho", "varsigma", "sigma", "tau", "upsilon", "phi", "chi", "psi", "omega")
_TEX_SYMBOLS = {
    **{g: chr(0x3B1 + i) for i, g in enumerate(_GREEK)},
    **{g.capitalize(): chr(0x391 + i) for i, g in enumerate(_GREEK) if g != "varsigma"},
    "varepsilon": "ε", "vartheta": "ϑ", "varphi": "φ", "ell": "ℓ", "hbar": "ħ", "sim": "∼", "approx": "≈",
    "times": "×", "cdot": "·", "le": "≤", "leq": "≤", "ge": "≥", "geq": "≥", "ne": "≠", "neq": "≠", "pm": "±",
    "infty": "∞", "propto": "∝", "to": "→", "rightarrow": "→", "langle": "⟨", "rangle": "⟩", "perp": "⟂",
    "parallel": "∥", "partial": "∂", "nabla": "∇", "prime": "′", "AA": "Å", "circ": "°",
    "left": "", "right": "", "big": "", "Big": "", "mathbf": "", "mathrm": "", "mathit": "", "boldsymbol": "",
}
_SUPERSCRIPTS = dict(zip("0123456789+-=()niT′", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿⁱᵀ′"))
_SUBSCRIPTS = dict(zip("0123456789+-=()aehijklmnoprstuvx", "₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑₕᵢⱼₖₗₘₙₒₚᵣₛₜᵤᵥₓ"))


def _math_text(math):
    """Plain Unicode text of a short formula of a section title (``\\chi^2_r=1`` -> ``χ²ᵣ=1``)."""
    s = math
    while _FONT_ARG.search(s):
        s = _FONT_ARG.sub(r"\1", s)
    s = re.sub(r"\\[,;:! ]", " ", s)
    s = re.sub(r"\\([A-Za-z]+)( ?)", lambda m: _TEX_SYMBOLS.get(m.group(1), m.group(1) + m.group(2)), s)

    def script(m):
        body = m.group(2) if m.group(2) is not None else m.group(3)
        table = _SUPERSCRIPTS if m.group(1) == "^" else _SUBSCRIPTS
        return "".join(table[c] for c in body) if body and all(c in table for c in body) else body
    s = _SCRIPT.sub(script, s)
    s = re.sub(r"[{}\\$#%&^_~]", "", s)
    return re.sub(r"\s+", " ", s).strip()


def pdf_titles(text):
    """Section titles with a formula: ``\\texorpdfstring{formula}{plain text}``, so that the PDF bookmarks show the
    formula as text instead of hyperref warning "Token not allowed in a PDF string". Returns (text, count)."""
    def line(m):
        if "\\texorpdfstring" in m.group(0):
            return m.group(0)
        return _TITLE_MATH.sub(lambda f: "\\texorpdfstring{\\protect\\(" + f.group(1) + "\\protect\\)}{"
                               + _math_text(f.group(1)) + "}", m.group(0))
    return _SECTION_LINE.subn(line, text)


#: figure PDFs newer than PDF 1.5 (rsvg-convert: 1.7); see :func:`figure_pdf_headers`
_NEW_PDF_HEADER = re.compile(rb"%PDF-(?:1\.[6-9]|2\.0)")


def figure_pdf_headers(build_dir=BUILD):
    """Write ``%PDF-1.5`` into the header of the figure PDFs that Sphinx copied to the LaTeX build folder (see the
    module docstring). Only these copies change, not the figures in docs/ or Sphinx's cache (hidden folders), nor
    the book. Returns the number of files changed."""
    n = 0
    book = os.path.join(build_dir, TEX[:-4] + ".pdf")
    for dirpath, dirs, files in os.walk(build_dir):
        dirs[:] = [d for d in dirs if not d.startswith(".")]
        for name in files:
            path = os.path.join(dirpath, name)
            if not name.lower().endswith(".pdf") or os.path.normcase(path) == os.path.normcase(book):
                continue
            with open(path, "r+b") as f:
                if _NEW_PDF_HEADER.fullmatch(f.read(8)):
                    f.seek(0)
                    f.write(b"%PDF-1.5")
                    n += 1
    return n


_UPQUOTE = "\\sphinxupquote{"
_TEX_TOKEN = re.compile(r"(\\[A-Za-z@]+|\\.)")
_LONG_WORD = re.compile(r"[A-Za-z0-9]{12,}")
_CAMEL = re.compile(r"(?<=[a-z])(?=[A-Z])")


def _camel_breaks(word):
    """Break points (``\\pysasfitcamelbreak{}``) of a long camelCase name, at least 3 characters from both ends."""
    cuts = [m.start() for m in _CAMEL.finditer(word) if 3 <= m.start() <= len(word) - 3]
    return "\\pysasfitcamelbreak{}".join(word[a:b] for a, b in zip([0, *cuts], [*cuts, len(word)]))


def literal_breaks(text):
    """Inline literals (``\\sphinxupquote{...}``) are not hyphenated (see :data:`PREAMBLE_EXTRA`); long camelCase
    names (12 characters or more, e.g. ``numberOfRadialSamplingPoints``) get break points without a hyphen between
    their words instead, so that they fit into narrow table columns. Returns (text, count)."""
    head, sep, body = text.partition("\\begin{document}")
    if not sep:
        return text, 0
    out, i, n = [], 0, 0
    while (j := body.find(_UPQUOTE, i)) >= 0:
        k = m = j + len(_UPQUOTE)
        depth = 1
        while m < len(body) and depth:
            c = body[m]
            if c == "\\":
                m += 2
                continue
            depth += (c == "{") - (c == "}")
            m += 1
        inner = body[k:m - 1]
        parts = _TEX_TOKEN.split(inner)
        for p in range(0, len(parts), 2):  # even items: text between control sequences
            parts[p] = _LONG_WORD.sub(lambda w: _camel_breaks(w.group(0)), parts[p])
        new = "".join(parts)
        n += new != inner
        out += [body[i:k], new, "}"]
        i = m
    out.append(body[i:])
    return head + sep + "".join(out), n


def pdf_version(tex_path):
    """Patch the LaTeX file written by Sphinx: insert :data:`PDF_SPECIAL` (PDF 1.7, that of the figures from
    rsvg-convert) and :data:`PREAMBLE_EXTRA` before ``\\begin{document}``, let wide display formulas shrink
    (:func:`fit_equations`), give section titles with formulas a text version for the bookmarks
    (:func:`pdf_titles`) and long camelCase names in inline literals break points (:func:`literal_breaks`). Once;
    nothing if already patched."""
    with open(tex_path, encoding="utf-8") as f:
        text = f.read()
    if PDF_SPECIAL in text or "\\begin{document}" not in text:
        return False
    text, _n = fit_equations(text)
    text, _n = pdf_titles(text)
    text, _n = literal_breaks(text)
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
    figure_pdf_headers(BUILD)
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
