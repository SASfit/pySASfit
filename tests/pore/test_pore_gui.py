"""pyPOREsas panel: curves, calculation, 3D model, Python code, session."""
import os
import sys

import numpy as np
import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtWidgets  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from pycode_util import run_plot, run_script  # noqa: E402

from pysasfit.pore import example_path, simulated_series  # noqa: E402
from pysasfit.pore.core import D2O_SLD, H2O_SLD  # noqa: E402
from pysasfit.pore.gui import MainWindow, _guess_sld  # noqa: E402


@pytest.fixture
def win(tmp_path, monkeypatch):
    monkeypatch.setattr(MainWindow, "_session_path", staticmethod(lambda: str(tmp_path / "pore_session.json")))
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    yield w
    w.close()


def test_simulated_example(win):
    assert win.load_example("simulated") and win.table.rowCount() == 7
    assert win.result is None                                   # nothing is calculated before Calculate
    r = win.calculate()
    assert r.model == "closed" and abs(r.phi_open - 0.30) < 0.03 and abs(r.phi_closed - 0.05) < 0.01
    assert "closed porosity" in win.results.toPlainText()
    for c in (win.iq_canvas, win.contrast_canvas, win.partial_canvas):
        assert c.figure.axes and c.figure.axes[0].lines


def test_table_edits(win):
    win.set_series(simulated_series())
    win.table.item(0, 3).setText("50")                          # % D2O sets the SLD
    assert win.curves[0].rho == pytest.approx((H2O_SLD + D2O_SLD) / 2)
    win.table.item(0, 2).setText("0")
    assert win.curves[0].rho == 0 and win.table.item(0, 3).text() == ""
    win.table.item(1, 4).setText("0.25")
    assert win.curves[1].background == 0.25
    win.table.item(1, 4).setText("fit")
    assert win.curves[1].background is None
    from PySide6 import QtCore
    win.table.item(2, 0).setCheckState(QtCore.Qt.CheckState.Unchecked)
    assert not win.curves[2].use and win.calc_button.text().endswith("*")


def test_error_is_shown(win):
    win.set_series(simulated_series()[:2])
    win.model.setCurrentIndex(win.model.findData("closed"))
    assert win.calculate() is None and "at least 3" in win.status.text()


def test_structure_code_and_exports(win, tmp_path):
    win.load_example("simulated")
    win.n_box.setCurrentIndex(win.n_box.findData(64))
    st = win.build(wait=True)
    assert st is not None and win.result is not None and win.view3d.result is st
    ns = run_script(win.python_code(), tmp_path)
    assert ns["res"].phi_open == pytest.approx(win.result.phi_open, rel=1e-9)
    assert np.array_equal(ns["structure"].labels, st.labels)
    run_plot(win.python_code(), tmp_path)
    win.export_structure(str(tmp_path / "p.vtk"))
    win.export_results(str(tmp_path / "p.txt"))
    assert (tmp_path / "p.vtk").stat().st_size > 64**3
    assert "3D model" in (tmp_path / "p.txt").read_text(encoding="utf-8")


@pytest.mark.skipif(example_path() is None, reason="example data are in the source checkout")
def test_files_and_session(win, tmp_path):
    assert win.load_example("CPG20")
    win.calculate()
    code = win.python_code()
    assert run_script(code, tmp_path)["res"].phi_open == pytest.approx(win.result.phi_open)
    win.e_phi3d.setText("0.31")
    win.save_session()
    w = MainWindow()
    assert w.restore_session() and w.result is None
    assert [c.name for c in w.curves] == ["air", "D2O"] and w.options() == win.options()
    assert w.e_phi3d.text() == "0.31"
    w.close()
    f = os.path.join(os.path.dirname(example_path()), "CPG10_D2O.dat")
    win.set_series([])
    assert win.load_file(f) and win.curves[0].rho == D2O_SLD


def test_sld_from_the_file_name():
    assert _guess_sld("CPG20_air.dat")[0] == 0 and _guess_sld("x_D2O.dat")[0] == D2O_SLD
    assert _guess_sld("glass_H2O.dat")[0] == H2O_SLD
    assert _guess_sld("glass_60D2O.dat")[0] == pytest.approx(H2O_SLD + 0.6 * (D2O_SLD - H2O_SLD))
    assert _guess_sld("CPG10_D2O.dat")[0] == D2O_SLD             # 10 is the sample, not the D2O content
    assert _guess_sld("glass_60%_D2O.dat")[0] == _guess_sld("glass_60D2O.dat")[0]
    assert _guess_sld("glass_hairy.dat")[1].startswith("(not")


def test_launcher_tab():
    from pysasfit.gui.launcher import TOOLS, Launcher
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = Launcher(tools=[t for t in TOOLS if t[0] == "pyPOREsas"])
    assert w.tool("pyPOREsas") is not None and w.tabs.tabText(0) == "pyPOREsas"
    assert not w.sidebar.buttons["pyPOREsas"].icon().isNull()
    menu = next(a.menu() for a in w.menuBar().actions() if a.text().replace("&", "") == "File")
    menu.aboutToShow.emit()
    assert any("Add curves" in a.text().replace("&", "") for a in menu.actions())
    app.processEvents()
    w.close()


@pytest.mark.parametrize("name", ["multiple", "sesans", "texture", "texture_sesans"])
def test_examples_of_the_extensions(win, tmp_path, name):
    assert win.load_example(name)
    r = win.calculate()
    assert r is not None, win.status.text()
    assert abs(r.phi_open - (0.35 if name == "multiple" else 0.30)) < 0.02
    n = len(win.texture_canvas.figure.axes)
    assert n == (3 if "texture" in name else 1)
    if "texture" in name:
        assert "2D" in win.table.item(0, 5).text() and "axis at 30" in win.results.toPlainText()
    if "sesans" in name:
        assert "SESANS" in win.table.item(0, 5).text() and "SESANS" in win.results.toPlainText()
    ns = run_script(win.python_code(), tmp_path)
    assert ns["res"].phi_open == pytest.approx(r.phi_open, rel=1e-3)
    win.save_session()
    w = MainWindow()
    assert w.restore_session() and w.options() == win.options()
    assert w.calculate().phi_open == pytest.approx(r.phi_open, rel=1e-3)
    w.close()


def test_load_pattern_and_sesans(win, tmp_path):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from test_pore_extensions import write_ses

    from pysasfit.pore import simulated_coarse_pores, simulated_texture
    p = simulated_texture(d2o=(1,), pixels=64)[0][0].pattern
    f = tmp_path / "oriented_D2O.dat"
    np.savetxt(f, np.column_stack([p.qx, p.qy, p.I, p.sigma]))
    assert win.load_pattern(str(f)) and win.curves[0].rho == D2O_SLD and win.curves[0].pattern is not None
    c = simulated_coarse_pores()[0]
    win.set_series(c)
    win.table.selectRow(1)
    win.remove_sesans()
    assert win.curves[1].sesans is None and win.curves[0].sesans is not None
    assert win.attach_sesans(win.curves[1], write_ses(tmp_path / "a.ses", c[0].sesans)) and win.curves[1].sesans.path
    win.texture.setCurrentIndex(win.texture.findData("angle"))
    win.e_axis.setText("42")
    assert win.options().texture == "angle" and win.options().axis_deg == 42 and win.e_axis.isEnabled()


def test_sesans_directions_for_a_pattern(win, tmp_path):
    """Every file is added with its direction; one direction is not enough."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from test_pore_extensions import write_ses

    from pysasfit.pore import SesansSet, simulated_texture_sesans
    curves, o = simulated_texture_sesans(multiple=False)
    sets, curves[0].sesans = curves[0].sesans.sets, None
    win.set_series(curves, o)
    for n, s in enumerate(sets):
        f = write_ses(tmp_path / f"{n}.ses", s)
        assert win.attach_sesans(win.curves[0], f, s.angle)
        if n == 0:
            assert win.calculate() is None and "two different angles" in win.status.text()
    assert isinstance(win.curves[0].sesans, SesansSet) and "at 30°, 60°, 90°, 120°" in win.table.item(0, 5).text()
    assert win.calculate().phi_open == pytest.approx(0.30, abs=0.015)
    win.table.selectRow(0)
    win.remove_sesans()
    assert win.curves[0].sesans is None
