# SPDX-License-Identifier: GPL-3.0-or-later
"""Extended help: the reference sheet of a model function in the web browser (F1, the "?" buttons, Help menu).

The quick help stays where it is (tooltips with name and brief text, the grey brief line under each function, the
parameter tooltips, F3 pictures). The extended help opens the function's page of the HTML documentation
(``docs/studio_manual/functions/<plugin>/<function>.html``, written by ``tools/gen_plugin_sheets.py``) in the
default browser. Functions without a sheet get a generated page with what pySASstudio knows about them (label,
brief text, parameters with defaults and domains, C source, Python port) and a link to the sheets that exist.

Where the HTML documentation is looked for (first folder that contains ``index.html``):

1. the saved setting ``help_docs`` (a folder, or an http(s) base URL of published documentation);
2. the environment variable ``PYSASFIT_DOCS_HTML``;
3. ``help_html/`` inside this package (an installation that ships the built documentation);
4. in a source checkout: ``docs/_build/html`` and ``docs/html`` (``python -m sphinx -b html docs docs/_build/html``).
"""

from __future__ import annotations

import glob
import html
import math
import os
import re
import tempfile

from . import paths

__all__ = ["docs_root", "install_f1_filter", "open_function", "open_manual", "open_reference", "sheet_url"]

FUNCTIONS = "studio_manual/functions"
_ENV = "PYSASFIT_DOCS_HTML"


def _candidates():
    s = paths.get_setting("help_docs") if hasattr(paths, "get_setting") else None
    if s:
        yield str(s)
    if os.environ.get(_ENV):
        yield os.environ[_ENV]
    yield os.path.join(paths.PACKAGE_DIR, "help_html")
    src = os.path.dirname(os.path.dirname(os.path.dirname(paths.PACKAGE_DIR)))  # <repo>/src/pysasfit/studio -> <repo>
    yield os.path.join(src, "docs", "_build", "html")
    yield os.path.join(src, "docs", "html")


def docs_root():
    """Folder (or http(s) base URL) of the built HTML documentation, or None."""
    for c in _candidates():
        if c.startswith(("http://", "https://")):
            return c.rstrip("/")
        if os.path.isfile(os.path.join(c, "index.html")):
            return os.path.abspath(c)
    return None


def _names(name):
    out = [name]
    try:
        from . import ports

        o = ports.original(name)
        if o and o not in out:
            out.append(o)
    except Exception:  # noqa: BLE001, S110 -- not a port
        pass
    return out


def _url(root, rel):
    if root.startswith(("http://", "https://")):
        return f"{root}/{rel}"
    from pathlib import Path

    return Path(root, rel).resolve().as_uri()


def sheet_url(name, root=None):
    """URL of the reference sheet of ``name`` in the HTML documentation, or None if it has no sheet."""
    root = root or docs_root()
    if root is None:
        return None
    if root.startswith(("http://", "https://")):
        try:
            from . import ports

            spec = ports.get(name)
            parts = (spec.source or "").split("/")
            coll = parts[1] if len(parts) > 2 and parts[0] == "plugins" else None
            if spec.origin:  # models of other packages: pages in functions/<origin>/
                coll = re.sub(r"[^a-z0-9]+", "_", spec.origin.lower()).strip("_")
        except Exception:  # noqa: BLE001
            coll = None
        return f"{root}/{FUNCTIONS}/{coll}/{name}.html" if coll else None
    for n in _names(name):
        hits = glob.glob(os.path.join(root, *FUNCTIONS.split("/"), "*", f"{n}.html"))
        if hits:
            return _url(root, os.path.relpath(hits[0], root).replace(os.sep, "/"))
    return None


# ------------------------------------------------------------------------------------------ generated page
def _fmt(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return html.escape(str(v))
    if math.isinf(v):
        return "∞" if v > 0 else "−∞"
    return f"{v:g}"


def _info(name):
    try:
        from . import headers

        return headers.info(name)
    except Exception:  # noqa: BLE001
        return None


def _port(name):
    try:
        from . import ports

        return ports.get(name)
    except Exception:  # noqa: BLE001
        return None


def summary_page(name, info=None, root=None):
    """HTML text of the generated page of a function without a reference sheet."""
    info = info or _info(name)
    spec = _port(name)
    e = html.escape
    label = getattr(info, "label", "") or name
    brief = getattr(info, "brief", "") or ""
    rows = []
    descr = {p.name: p.description for p in getattr(info, "parameters", []) or []}
    if spec is not None:
        for i, prm in enumerate(spec.params):
            if prm.kind == "dummy":
                rows.append((i, prm.name, "unused", "", ""))
                continue
            d = descr.get(prm.name, "") or prm.doc
            dom = prm.bounds_text().replace("inf", "∞")
            rows.append((i, prm.name, d, _fmt(spec.defaults()[i]), dom))
    else:
        for i, p in enumerate(getattr(info, "parameters", []) or []):
            lo, hi = getattr(p, "bounds", (-math.inf, math.inf))
            rows.append((i, p.name, p.description, _fmt(p.default), f"[{_fmt(lo)}, {_fmt(hi)}]"))
    facts = []
    if info is not None:
        facts.append(("SASfit menu", f"{e(label)} (group <code>{e(info.group)}</code>)"))
        if getattr(info, "header", ""):
            facts.append(("Header", f"<code>{e(os.path.basename(info.header))}</code>"))
    if spec is not None:
        if spec.source:
            facts.append(("C source", f"<code>src/{e(spec.source)}</code>"))
        if spec.origin:
            facts.append(("Origin", f"model of {e(spec.origin)}, Python only (no SASfit C plugin)"))
        else:
            facts.append(("Python port", "yes" + ("" if spec.c_reference else " (C plugin known to deviate)")))
        if spec.psi_index is not None:
            facts.append(("Orientation", f"ψ-dependent, ψ = p[{spec.psi_index}]"))
    link = ""
    if root:
        link = (f'<p>Reference sheets that exist: <a href="{_url(root, FUNCTIONS + "/index.html")}">function '
                f"reference</a>.</p>")
    else:
        link = ("<p>The HTML documentation was not found. Build it with "
                "<code>python -m sphinx -b html docs docs/_build/html</code> in the pySASfit folder, or set "
                f"<code>{_ENV}</code> to the folder of a built documentation.</p>")
    trs = "".join(f"<tr><td>{i}</td><td><code>{e(n)}</code></td><td>{e(d)}</td><td>{e(v)}</td><td>{e(dm)}</td></tr>"
                  for i, n, d, v, dm in rows)
    fct = "".join(f"<tr><th>{k}</th><td>{v}</td></tr>" for k, v in facts)
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>{e(label)} – pySASstudio help</title>
<style>
body {{ font-family: system-ui, sans-serif; max-width: 860px; margin: 2em auto; padding: 0 1em; color: #191919; }}
h1 {{ margin-bottom: 0.1em; }} .sub {{ color: #666; margin-top: 0; }}
table {{ border-collapse: collapse; margin: 1em 0; width: 100%; }}
th, td {{ border-bottom: 1px solid #e3e3e3; padding: 4px 8px; text-align: left; vertical-align: top; }}
th {{ white-space: nowrap; }} code {{ background: #f3f3f3; padding: 0 3px; border-radius: 3px; }}
.note {{ background: #f4f8fd; border-left: 3px solid #257de0; padding: 0.6em 1em; }}
</style></head><body>
<h1>{e(label)}</h1><p class="sub"><code>{e(name)}</code></p>
<p>{e(brief)}</p>
<table>{fct}</table>
<h2>Parameters</h2>
<table><tr><th>p[i]</th><th>name</th><th>meaning</th><th>default</th><th>domain</th></tr>{trs}</table>
<p class="note">A reference sheet with sketch, mathematics, plots and references is not written yet for this
function. This page shows what pySASstudio knows about it.</p>
{link}
</body></html>
"""


def _write_summary(name, info=None, root=None):
    d = os.path.join(tempfile.gettempdir(), "pysasfit_help")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f"{name}.html")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(summary_page(name, info, root))
    from pathlib import Path

    return Path(path).resolve().as_uri()


def function_url(name, info=None):
    """URL to show for ``name``: its sheet, else a generated summary page (file URL)."""
    root = docs_root()
    return sheet_url(name, root) or plugin_sheet_url(name, info) or _write_summary(name, info, root)


def plugin_sheet_url(name, info=None):
    """The data sheet of a function of a Python plugin written by the plugin wizard (``docs/<plugin>.html`` next to
    the plugin file ``sasstudio_<plugin>.py``), or None."""
    fn = getattr(info, "header", "") or ""
    base = os.path.basename(fn)
    if not (base.startswith("sasstudio_") and base.endswith(".py")):
        return None
    html = os.path.join(os.path.dirname(fn), "docs", base[len("sasstudio_"):-3] + ".html")
    if not os.path.isfile(html):
        return None
    from pathlib import Path

    return Path(html).resolve().as_uri() + "#" + name.replace("_", "-")


# ------------------------------------------------------------------------------------------------ opening
def _open(url):
    try:
        from PySide6 import QtCore, QtGui

        if QtGui.QDesktopServices.openUrl(QtCore.QUrl(url)):
            return True
    except Exception:  # noqa: BLE001, S110 -- no Qt: the webbrowser module
        pass
    import webbrowser

    return webbrowser.open(url)


def open_function(name, info=None):
    """Open the extended help of function ``name`` in the browser; returns the URL."""
    if not name:
        return None
    url = function_url(name, info)
    _open(url)
    return url


def open_reference():
    """Open the index of the reference sheets (or a page saying how to build the documentation)."""
    root = docs_root()
    url = _url(root, FUNCTIONS + "/index.html") if root else _write_summary("ff_sphere", None, None)
    _open(url)
    return url


def open_manual():
    """Open the pySASstudio manual."""
    root = docs_root()
    url = _url(root, "studio_manual/index.html") if root else _write_summary("ff_sphere", None, None)
    _open(url)
    return url


# ------------------------------------------------------------------------------------------- F1 anywhere
def find_function(widget):
    """``(picker, name)`` of the function F1 is meant for, found from ``widget`` upwards: a picker itself; in a model
    panel the picker of the group (size distribution / form factor / structure factor) the widget is in, or of the
    tab that is shown. ``(None, None)`` if there is none."""
    from .picker import FunctionPicker

    chain, w = [], widget
    while w is not None:
        if isinstance(w, FunctionPicker):
            return w, w.current()
        chain.append(w)
        pickers = getattr(w, "picker", None)
        if isinstance(pickers, dict) and pickers:
            for role, box in getattr(w, "group", {}).items():
                if box in chain and role in pickers:
                    return pickers[role], pickers[role].current()
            inner = getattr(w, "inner", None)
            tab = inner.currentIndex() if inner is not None else 0
            pk = pickers.get("sq" if tab == 1 else "ff") or pickers.get("sq")
            return pk, (pk.current() if pk is not None else None)
        w = w.parentWidget()
    return None, None


_F1_FILTER = []


def install_f1_filter():
    """F1 anywhere in the studio opens the extended help of the function under the mouse (a picker, or the part of a
    model panel), or of the picker with the keyboard focus. Installed once; an open function menu handles F1 itself
    (the highlighted entry)."""
    if _F1_FILTER:
        return
    from PySide6 import QtCore, QtGui, QtWidgets

    class _F1(QtCore.QObject):
        def eventFilter(self, obj, ev):
            if (ev.type() == QtCore.QEvent.Type.KeyPress and ev.key() == QtCore.Qt.Key.Key_F1 and not ev.isAutoRepeat()
                    and QtWidgets.QApplication.activePopupWidget() is None):
                pk, name = find_function(QtWidgets.QApplication.widgetAt(QtGui.QCursor.pos()))
                if not name:
                    pk, name = find_function(QtWidgets.QApplication.focusWidget())
                if name:
                    open_function(name, pk.info_of(name) if hasattr(pk, "info_of") else None)
                    return True
            return False

    app = QtWidgets.QApplication.instance()
    if app is not None:
        f = _F1(app)
        app.installEventFilter(f)
        _F1_FILTER.append(f)
