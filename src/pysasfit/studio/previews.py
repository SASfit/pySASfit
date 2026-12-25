# SPDX-License-Identifier: GPL-3.0-or-later
"""F3 pictures of functions that are not polyhedra: a function (a plugin) registers ``fn(vector)`` for its name and the
function picker calls it with the current parameter vector (None: defaults) when F3 is pressed over the entry."""

_HOOKS = {}

#: parameter order of the plugin sq_lattice (its PARAMETERS) and the defaults used when no vector is given
_LATTICE_NAMES = ["lattice", "a", "b", "c", "alpha", "beta", "gamma", "D", "peak_shape", "peak_par", "broadening",
                  "sigma_DW", "hkl_max", "orientation", "u", "v", "w", "psi_zone", "D_psi", "psi_H", "psi", "npsi"]


def _lattice(vector, context=None):
    """Built in: F3 for the lattice plugin (works whichever copy of sasstudio_lattice.py is installed)."""
    from . import lattice_sq, lattice_view

    if vector is None:
        vector = [lattice_sq.LATTICE_NAMES.index("FCC (Fm3m)"), 30, 30, 30, 90, 90, 90, 400, 1, 0, 0, 0.05, 3, 0, 0, 0, 1,
                  0, 180, 0, 0, 90]
    lattice_view.preview_vector(vector, _LATTICE_NAMES, context=context)


_HOOKS["sq_lattice"] = _lattice
_BUILTIN = frozenset(_HOOKS)


def register(name, fn):
    """``fn(vector_or_None)`` or ``fn(vector_or_None, context)`` shows the picture of function ``name``. The built-in
    pictures cannot be replaced (a plugin file of an older version registers its own, which lacks the form factor)."""
    if name not in _BUILTIN:
        _HOOKS[name] = fn


def _polyhedron(name, vector):
    """F3 over a polyhedron form factor: the picture with the parameters that are set (sizes, Euler angles), not the defaults.
    False for other functions (the caller then falls back to the default picture / a hint)."""
    try:
        from .polyhedra import view
        from .ports import get, original

        spec = get(name)
    except Exception:  # noqa: BLE001 -- not a port: no picture
        return False
    if "libformfactor" not in (spec.source or ""):
        return False
    view.show(original(name), block=False, **{n: float(v) for n, v in zip(spec.parameters, vector)})
    return True


def show(name, params=None, context=None):
    """Call the hook of ``name`` (``params``: vector or a callable returning it; ``context``: dict or a callable returning
    ``{"ff": (name, vector)}`` of the form factor of the same contribution); False if there is none."""
    import inspect

    fn = _HOOKS.get(name)
    vec = params() if callable(params) else params
    if fn is None:
        return _polyhedron(name, vec) if vec is not None else False
    ctx = context() if callable(context) else context
    try:
        two = len(inspect.signature(fn).parameters) >= 2
    except (TypeError, ValueError):
        two = False
    fn(vec, ctx) if two else fn(vec)
    return True


# ---------------------------------------------------------------------------------------------------- F3 anywhere
def find_picker(widget):
    """The function picker F3 is meant for, found from ``widget`` (the one under the mouse, or the focused one) upwards:
    a picker itself; in a model panel the picker of the group the widget is in (form factor / size distribution /
    structure factor) or, for the rest of the panel, of the tab that is shown. None if there is none."""
    from .picker import FunctionPicker

    chain, w = [], widget
    while w is not None:
        if isinstance(w, FunctionPicker):
            return w
        chain.append(w)
        pickers = getattr(w, "picker", None)
        if isinstance(pickers, dict) and pickers:
            for role, box in getattr(w, "group", {}).items():          # the group (box) the widget is in
                if box in chain and role in pickers:
                    return pickers["ff"] if role == "sd" else pickers[role]       # a size distribution has no picture: the form factor's
            inner = getattr(w, "inner", None)                          # else: what the panel shows now
            tab = inner.currentIndex() if inner is not None else 0
            return pickers.get("sq" if tab == 1 else "ff") or pickers.get("sq")
        w = w.parentWidget()
    return None


_F3_FILTER = []


def install_f3_filter():
    """F3 anywhere in the studio shows the picture of the function under the mouse (a picker, or the part of a model panel), or of the
    picker with the keyboard focus. Without it F3 only acts on a picker button that has the focus (after a restart none has
    it until a function is chosen from its menu). Installed once; a menu that is open handles F3 itself."""
    if _F3_FILTER:
        return
    from PySide6 import QtCore, QtGui, QtWidgets

    class _F3(QtCore.QObject):
        def eventFilter(self, obj, ev):  # noqa: N802
            if (ev.type() == QtCore.QEvent.Type.KeyPress and ev.key() == QtCore.Qt.Key.Key_F3 and not ev.isAutoRepeat()
                    and QtWidgets.QApplication.activePopupWidget() is None):
                pk = find_picker(QtWidgets.QApplication.widgetAt(QtGui.QCursor.pos())) or find_picker(
                    QtWidgets.QApplication.focusWidget())
                if pk is not None and pk.current():
                    pk._preview(pk.current())
                    return True
            return False

    app = QtWidgets.QApplication.instance()
    if app is not None:
        f = _F3(app)
        app.installEventFilter(f)
        _F3_FILTER.append(f)
