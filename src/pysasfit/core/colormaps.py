# -*- coding: utf-8 -*-
"""Colour maps offered by the pySASfit tools, in groups, including perceptually uniform rainbow and diverging maps.

    from pysasfit.core import colormaps
    colormaps.fill_combo(combo)                      # a QComboBox with every map, grouped; DEFAULT selected
    ax.imshow(img, cmap=colormaps.get("cet_R4"))     # or cmap="cet_R4": the maps are registered in matplotlib

Perceptually uniform means equal steps in the data give equal perceived steps in colour, with no artificial
bands (the bright yellow and cyan lines of "jet") and lightness changing monotonically or symmetrically, so
structures are neither invented nor hidden.

Groups:

* sequential -- CET-L20 (the default of every tool since 2026-12-22: Kovesi's linear map black-blue-green-orange-
  yellow, lightness 20 to 95, perceptually uniform and with more colour contrast than viridis), matplotlib's
  uniform maps (viridis, cividis, inferno, magma, plasma), Crameri's lipari (dark blue-purple-orange-cream) and
  navia (dark blue-teal-green-cream), and gray;
* rainbow, perceptually uniform -- the CET rainbows of Kovesi (R1 blue-green-yellow-red-magenta and R2
  blue-green-yellow-red, both with lightness 35 to 85; R4 blue-green-yellow-red with lightness 10 to 90, more
  contrast) and Crameri's batlow / batlowK (rainbow-like, also readable with colour-vision deficiencies and
  in greyscale);
* diverging -- for signed data with a meaningful zero or reference (subtracted images, residuals, difference
  maps, SLD contrast): white centre (cet_D1 blue-white-red, cet_D1A, cet_D9 lighter, cet_D13 blue-white-green,
  vik, roma, cork, broc, coolwarm, RdBu_r), a diverging rainbow (cet_R3 blue-green-yellow | magenta-red, lightness
  symmetric about the centre) or dark centre (cet_D4 blue-black-red, berlin);
* not perceptually uniform -- turbo and jet, kept for comparison with older figures.

Use a diverging map with limits symmetric about the reference value (``vmin = -vmax``), otherwise the centre
colour does not mark zero.

The colour tables are in :mod:`pysasfit.core.colormap_data` (licences and references there: CET maps CC BY 4.0,
P. Kovesi; Scientific colour maps MIT, F. Crameri).
"""
from __future__ import annotations

__all__ = ["DEFAULT", "GROUPS", "LABELS", "DIVERGING", "register", "get", "default", "names", "is_diverging",
           "fill_combo"]

#: colour map of every image when nothing else is chosen (2026-12-22: CET-L20, was viridis)
DEFAULT = "cet_L20"

#: (group title, [map names]) in the order they are offered
GROUPS = [
    ("sequential", ["cet_L20", "viridis", "cividis", "inferno", "magma", "plasma", "lipari", "navia", "gray"]),
    ("rainbow, perceptually uniform", ["cet_R1", "cet_R2", "cet_R4", "batlow", "batlowK"]),
    ("diverging", ["cet_D1", "cet_D1A", "cet_D9", "cet_D13", "vik", "roma", "cork", "broc",
                                         "coolwarm", "RdBu_r", "cet_R3", "cet_D4", "berlin"]),
    ("not perceptually uniform", ["turbo", "jet"]),
]

#: short descriptions (tooltips)
LABELS = {
    "cet_L20": "CET-L20 black-blue-green-orange-yellow, lightness 20-95, perceptually uniform (Kovesi); default",
    "viridis": "blue-green-yellow, uniform (matplotlib default)",
    "cividis": "blue-yellow, uniform, also for red-green colour-vision deficiency",
    "inferno": "black-red-yellow, uniform",
    "magma": "black-purple-white, uniform",
    "plasma": "blue-purple-yellow, uniform",
    "lipari": "lipari: dark blue-purple-orange-cream, uniform, colour-vision-deficiency safe (Crameri)",
    "navia": "navia: dark blue-teal-green-cream, uniform, colour-vision-deficiency safe (Crameri)",
    "gray": "black to white",
    "cet_R1": "CET-R1 rainbow blue-green-yellow-red-magenta, lightness 35-85, perceptually uniform (Kovesi)",
    "cet_R2": "CET-R2 rainbow blue-green-yellow-red, lightness 35-85, perceptually uniform (Kovesi)",
    "cet_R3": "CET-R3 diverging rainbow blue-green-yellow-magenta-red, lightness symmetric about the centre (Kovesi)",
    "cet_R4": "CET-R4 rainbow blue-green-yellow-red, lightness 10-90, high contrast (Kovesi)",
    "batlow": "batlow: rainbow-like, uniform, colour-vision-deficiency and greyscale safe (Crameri)",
    "batlowK": "batlowK: batlow starting from black (Crameri)",
    "cet_D1": "CET-D1 diverging blue-white-red (Kovesi)",
    "cet_D1A": "CET-D1A diverging blue-white-red, higher contrast (Kovesi)",
    "cet_D9": "CET-D9 diverging blue-white-red, light (Kovesi)",
    "cet_D13": "CET-D13 diverging blue-white-green (Kovesi)",
    "vik": "vik: diverging blue-white-brown (Crameri)",
    "roma": "roma: diverging rainbow brown-yellow-white-blue (Crameri)",
    "cork": "cork: diverging blue-white-green (Crameri)",
    "broc": "broc: diverging blue-white-olive (Crameri)",
    "coolwarm": "coolwarm: diverging blue-grey-red (Moreland)",
    "RdBu_r": "RdBu_r: diverging blue-white-red (ColorBrewer; not strictly uniform)",
    "cet_D4": "CET-D4 diverging blue-black-red, dark centre (Kovesi)",
    "berlin": "berlin: diverging blue-black-red, dark centre (Crameri)",
    "turbo": "turbo: rainbow, smoother than jet but not perceptually uniform",
    "jet": "jet: classic rainbow, NOT perceptually uniform (false bands at cyan and yellow)",
}

#: maps for signed data
DIVERGING = frozenset(GROUPS[2][1])

_registered = False


def register():
    """Add the colour maps of :mod:`colormap_data` to matplotlib (once; a name matplotlib already has, such as
    berlin in matplotlib >= 3.10, is left as it is)."""
    global _registered
    if _registered:
        return
    import matplotlib
    from matplotlib.colors import ListedColormap
    from .colormap_data import TABLES
    for name, table in TABLES.items():
        if name in matplotlib.colormaps:
            continue
        rgb = [tuple(int(table[i + k:i + k + 2], 16) / 255.0 for k in (0, 2, 4)) for i in range(0, len(table), 6)]
        cm = ListedColormap(rgb, name=name)
        matplotlib.colormaps.register(cm)
        matplotlib.colormaps.register(cm.reversed(), name=name + "_r")
    _registered = True


def get(name):
    """The matplotlib colour map ``name`` (any matplotlib name, or one of the maps added here)."""
    register()
    import matplotlib
    return matplotlib.colormaps[name]


def default():
    """The default colour map (:data:`DEFAULT`) as a matplotlib colour map."""
    return get(DEFAULT)


def names():
    """Every offered map name, in the order of :data:`GROUPS`."""
    return [n for _g, ns in GROUPS for n in ns]


def is_diverging(name):
    n = str(name)
    return n in DIVERGING or n.removesuffix("_r") in DIVERGING or n + "_r" in DIVERGING


def fill_combo(combo, current=None, groups=None, extra=(), first=()):
    """Fill a ``QComboBox`` with the maps, a non-selectable header line before every group, the name as item
    text (so ``currentText()`` / ``findText()`` keep working) and a small preview of each map as its icon.
    ``groups``: titles of the groups to offer (default: all); ``extra``: further names (e.g. a map stored in
    an old session) appended under "other"; ``first``: (text, data) items put before the groups (e.g. "as
    central"). ``current`` is selected if offered (default and fallback: :data:`DEFAULT`, else the first item)."""
    from PySide6 import QtCore, QtGui
    register()
    combo.blockSignals(True)
    try:
        combo.clear()
        model = combo.model()
        offered = []
        for text, data in first:
            combo.addItem(text, data)
            offered.append(text)
        sel = [(g, ns) for g, ns in GROUPS if groups is None or g in groups]
        rest = [e for e in extra if e and e not in names()]
        if rest:
            sel.append(("other", rest))
        for title, ns in sel:
            combo.addItem(f"── {title} ──")
            it = model.item(combo.count() - 1)
            it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsSelectable & ~QtCore.Qt.ItemFlag.ItemIsEnabled)
            f = it.font()
            f.setItalic(True)
            it.setFont(f)
            for n in ns:
                try:
                    icon = _preview(n)
                except Exception:  # noqa: BLE001 -- unknown in this matplotlib: not offered
                    continue
                combo.addItem(icon, n, n)
                combo.setItemData(combo.count() - 1, LABELS.get(n, n), QtCore.Qt.ItemDataRole.ToolTipRole)
                offered.append(n)
        combo.setIconSize(QtCore.QSize(48, 12))
        # as wide as a short name (the headers are long); the open list shows everything in full
        combo.setSizeAdjustPolicy(combo.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        combo.setMinimumContentsLength(8)
        combo.view().setMinimumWidth(combo.view().sizeHintForColumn(0) + 24)
        i = combo.findText(current) if current else -1
        if i < 0:
            i = combo.findText(DEFAULT)
        if i < 0:
            i = combo.findText(offered[0]) if offered else -1
        combo.setCurrentIndex(i)
    finally:
        combo.blockSignals(False)
    return combo


_PREVIEWS = {}


def _preview(name, w=48, h=12):
    """``QIcon`` with a horizontal strip of the colour map."""
    if name in _PREVIEWS:
        return _PREVIEWS[name]
    from PySide6 import QtGui
    cm = get(name)
    img = QtGui.QImage(w, h, QtGui.QImage.Format.Format_RGB32)
    for x in range(w):
        r, g, b, _a = cm(x / (w - 1))
        c = QtGui.QColor.fromRgbF(r, g, b).rgb()
        for y in range(h):
            img.setPixel(x, y, c)
    icon = QtGui.QIcon(QtGui.QPixmap.fromImage(img))
    _PREVIEWS[name] = icon
    return icon
