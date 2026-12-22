"""Colour maps offered by the tools (pysasfit.core.colormaps): perceptually uniform rainbow and diverging maps."""
import os

import numpy as np
import pytest

from pysasfit.core import colormaps as C


def _lightness(cmap, n=64):
    """CIE L* of n samples (sRGB, D65)."""
    rgb = cmap(np.linspace(0, 1, n))[:, :3]
    lin = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    y = lin @ np.array([0.2126, 0.7152, 0.0722])
    return np.where(y > (6 / 29) ** 3, 116 * np.cbrt(y) - 16, y * (29 / 3) ** 3)


def test_every_offered_map_exists():
    for n in C.names():
        cm = C.get(n)
        assert cm.N >= 256 and cm.name.startswith(n.split("_")[0])
        assert C.get(n + "_r") is not None if n.startswith(("cet_", "batlow", "vik", "roma", "cork", "broc")) else True


def test_rainbows_span_a_wide_lightness_range():
    """The uniform rainbows use lightness as well as hue (unlike an isoluminant map)."""
    for name in ("cet_R1", "cet_R2", "cet_R4", "batlow"):
        L = _lightness(C.get(name))
        assert L.max() - L.min() > 40, name


@pytest.mark.parametrize("name", sorted(C.DIVERGING))
def test_diverging_maps_are_symmetric_in_lightness(name):
    L = _lightness(C.get(name), 65)
    assert abs(L[0] - L[-1]) < 12, name               # both ends equally dark (or light)
    mid = L[32]
    assert (mid > L[0] + 15) or (mid < L[0] - 15), name   # centre clearly lighter (or darker) than the ends
    assert C.is_diverging(name) and C.is_diverging(name + "_r") and not C.is_diverging("viridis")


def test_combo_groups_headers_not_selectable():
    pytest.importorskip("PySide6")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtCore, QtWidgets
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    cb = QtWidgets.QComboBox()
    C.fill_combo(cb, current="cet_D1", extra=["Spectral"])
    texts = [cb.itemText(i) for i in range(cb.count())]
    assert cb.currentText() == "cet_D1"
    heads = [i for i, t in enumerate(texts) if t.startswith("──")]
    assert len(heads) == len(C.GROUPS) + 1                        # + "other" for the extra map
    for i in heads:
        assert not (cb.model().item(i).flags() & QtCore.Qt.ItemFlag.ItemIsEnabled)
    assert "Spectral" in texts and texts.index("cet_R4") < texts.index("cet_D1")
    C.fill_combo(cb, current="no-such-map")
    assert cb.currentText() == C.DEFAULT == "cet_L20"
    C.fill_combo(cb)
    assert cb.currentText() == "cet_L20"


@pytest.mark.parametrize("name", ["cet_L20", "lipari", "navia"])
def test_new_sequential_maps_increase_in_lightness(name):
    """CET-L20 (default since 2026-12-22), Crameri lipari and navia: lightness rises monotonically, wide range."""
    L = _lightness(C.get(name), 64)
    assert np.all(np.diff(L) > 0), name
    assert L[-1] - L[0] > 70, name
    assert name in C.GROUPS[0][1] and C.get(name + "_r") is not None


def test_default_map():
    assert C.names()[0] == C.DEFAULT and C.default().name == "cet_L20"
