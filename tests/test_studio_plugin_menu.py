"""Python plugin files (sasstudio_<name>.py): menu placement, named choices, selectable peak shape."""
import os

import numpy as np
import pytest

pytest.importorskip("PySide6")

from pysasfit.studio import lattice_sq

PLUGINS = os.path.join(os.path.dirname(lattice_sq.__file__), "plugins")


def test_menu_names_and_peak_shape(monkeypatch):
    monkeypatch.setenv("PYSASFIT_STUDIO_PLUGINS", PLUGINS)
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from pysasfit.studio import explorer, groups

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ex = explorer.ModelExplorer(ff="ff_py_sphere", sq="sq_lattice")
    try:
        paths = {p.name: " | ".join(path) for path, p in groups.iter_functions(ex._menu_tree("sq"))}
        assert paths["sq_lattice"] == "Python plugins | scatter"
        assert paths["sq_hayter_pynn"] == "Python plugins | ferrofluid"
        panel = ex.panels()[0]
        rows = {r.name: r for r in panel.param_rows["sq"]}
        assert {n for n, r in rows.items() if r.combo is not None} == {"lattice", "peak_shape", "broadening", "orientation"}
        assert rows["lattice"].combo.currentText() == "FCC (Fm3m)"
        names = [rows["peak_shape"].combo.itemText(i) for i in range(rows["peak_shape"].combo.count())]
        assert names == lattice_sq.PEAK_NAMES
        q = np.linspace(0.05, 0.6, 100)
        rows["a"].set_value(20.0); rows["D"].set_value(150.0); rows["sigma_DW"].set_value(0.0)
        i1 = ex._compute(q)[0]
        rows["peak_shape"].combo.setCurrentIndex(names.index("Lorentzian"))
        app.processEvents()
        assert panel.contrib.vector("sq")[8] == 0.0
        assert not np.allclose(i1, ex._compute(q)[0])
        panel.contrib.vector("sq")[8] = names.index("Pearson VII")
        panel.sync_rows()
        assert rows["peak_shape"].combo.currentText() == "Pearson VII"
    finally:
        ex.close(); ex.deleteLater(); app.processEvents()


def test_hayter_pynn_selectable(monkeypatch):
    monkeypatch.setenv("PYSASFIT_STUDIO_PLUGINS", PLUGINS)
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from pysasfit.studio import explorer

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ex = explorer.ModelExplorer(ff="ff_py_sphere", sq="sq_hayter_pynn")
    try:
        assert np.all(np.isfinite(ex._compute(np.linspace(0.05, 1.0, 20))[0]))
    finally:
        ex.close(); ex.deleteLater(); app.processEvents()


def test_f3_shows_lattice_view_with_current_parameters(monkeypatch, tmp_path):
    """F3 on the structure-factor picker opens the lattice view for the *current* parameters (not the defaults), also
    with an old copy of the plugin file that does not register a view itself."""
    src = open(os.path.join(PLUGINS, "sasstudio_lattice.py"), encoding="utf-8").read()
    open(tmp_path / "sasstudio_lattice.py", "w", encoding="utf-8").write(src.split("\n\ndef _f3_view")[0])
    monkeypatch.setenv("PYSASFIT_STUDIO_PLUGINS", str(tmp_path))
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    monkeypatch.setenv("MPLBACKEND", "Agg")
    from PySide6 import QtWidgets

    from pysasfit.studio import explorer, lattice_view

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ex = explorer.ModelExplorer(ff="ff_py_ba_box_oriented", sq="sq_lattice")
    seen = []
    monkeypatch.setattr(lattice_view, "show", lambda block=False, **kw: seen.append(kw))
    try:
        panel = ex.panels()[0]
        rows = {r.name: r for r in panel.param_rows["sq"]}
        rows["a"].set_value(17.0)
        rows["lattice"].combo.setCurrentIndex(lattice_sq.LATTICE_NAMES.index("HCP (P6/mmc)"))
        rows["orientation"].combo.setCurrentIndex(1)
        app.processEvents()
        panel.picker["sq"]._preview("sq_lattice")
        assert seen and seen[0]["a"] == 17.0 and seen[0]["lattice"] == 6 and seen[0]["orientation"] == 1
        assert seen[0]["particle"]["name"] == "ff_py_ba_box_oriented"      # the form factor of the contribution is drawn
    finally:
        ex.close(); ex.deleteLater(); app.processEvents()


def test_f3_without_focus_on_the_picker_button(monkeypatch):
    """After a restart no picker button has the keyboard focus; F3 still shows the picture of the function the mouse is
    over (a picker, or the model panel) or the picker of the focused panel."""
    monkeypatch.setenv("PYSASFIT_STUDIO_PLUGINS", PLUGINS)
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    monkeypatch.setenv("MPLBACKEND", "Agg")
    from PySide6 import QtCore, QtWidgets
    from PySide6.QtTest import QTest

    from pysasfit.studio import explorer, lattice_view, previews

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ex = explorer.ModelExplorer(ff="ff_py_sphere", sq="sq_lattice")
    seen = []
    monkeypatch.setattr(lattice_view, "show", lambda block=False, **kw: seen.append(kw))
    try:
        panel = ex.panels()[0]
        # which picker F3 is meant for
        assert previews.find_picker(panel.picker["ff"].button) is panel.picker["ff"]
        panel.inner.setCurrentIndex(0)                                          # form-factor tab shown: its picker
        assert previews.find_picker(panel.inner) is panel.picker["ff"]
        assert previews.find_picker(panel.group["sq"]) is panel.picker["sq"]    # a group: its own picker, whatever tab
        assert previews.find_picker(panel.group["ff"]) is panel.picker["ff"]
        assert previews.find_picker(panel.group["sd"]) is panel.picker["ff"]
        panel.inner.setCurrentIndex(1)                                          # structure-factor tab shown
        assert previews.find_picker(panel.inner) is panel.picker["sq"]
        assert previews.find_picker(None) is None
        # a key press while the focus is somewhere in the panel (not on a picker button)
        ex.show()
        panel.inner.setFocus()
        app.processEvents()
        rows = panel.param_rows["sq"]
        rows[1].setFocus()                                                      # the "a" row
        app.processEvents()
        panel.picker["sq"].button.clearFocus()
        QTest.keyClick(QtWidgets.QApplication.focusWidget() or panel.inner, QtCore.Qt.Key.Key_F3)
        app.processEvents()
        assert seen and seen[-1]["lattice"] == 5
    finally:
        ex.close(); ex.deleteLater(); app.processEvents()


def test_f3_over_polyhedron_form_factor_uses_the_set_parameters(monkeypatch):
    monkeypatch.setenv("PYSASFIT_STUDIO_PLUGINS", PLUGINS)
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    monkeypatch.setenv("MPLBACKEND", "Agg")
    from PySide6 import QtWidgets

    from pysasfit.studio import explorer
    from pysasfit.studio.polyhedra import view

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    ex = explorer.ModelExplorer(ff="ff_py_ba_box_oriented", sq="sq_lattice")
    seen = []
    monkeypatch.setattr(view, "show", lambda name, block=True, **kw: seen.append((name, kw)))
    try:
        panel = ex.panels()[0]
        rows = {r.name: r for r in panel.param_rows["ff"]}
        rows["L"].set_value(23.0)
        rows["gamma_deg"].set_value(40.0)
        app.processEvents()
        panel.picker["ff"]._preview("ff_py_ba_box_oriented")
        assert seen and seen[-1][1]["L"] == 23.0 and seen[-1][1]["gamma_deg"] == 40.0     # not the defaults 12 and 0
    finally:
        ex.close(); ex.deleteLater(); app.processEvents()
