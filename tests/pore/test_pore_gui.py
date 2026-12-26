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


@pytest.mark.parametrize("name", ["multiple", "sesans", "tof", "texture", "texture_sesans"])
def test_examples_of_the_extensions(win, tmp_path, name):
    assert win.load_example(name)
    r = win.calculate()
    assert r is not None, win.status.text()
    assert abs(r.phi_open - (0.35 if name == "multiple" else 0.30)) < 0.02
    n = len(win.texture_canvas.figure.axes)
    assert n == (3 if "texture" in name else 1)
    if "texture" in name:
        assert "2D" in win.table.item(0, 5).text() and "axis at 30" in win.results.toPlainText()
    if "sesans" in name or name == "tof":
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


def _tof_files(folder):
    """The files of the first curve of the time-of-flight example, as an instrument writes them."""
    from pysasfit.core.sesans_io import save_sesans
    from pysasfit.pore import simulated_time_of_flight
    curves, o = simulated_time_of_flight()
    paths = [save_sesans(folder / f"setting{i}.ses", p.delta, p.G, p.dG, p.wavelength, 0.03, *p.acceptance)
             for i, p in enumerate(curves[0].sesans.parts)]
    curves[0].sesans = None
    return curves, o, [str(p) for p in paths]


def test_time_of_flight_files(win, tmp_path, monkeypatch):
    """Several files in one curve, chosen in the file dialog; table, plots, script and session of the SESANS panel."""
    from pysasfit.pore.sesans_panel import SesansDialog, SesansPanel, files
    curves, o, paths = _tof_files(tmp_path)
    win.set_series(curves[:1], o)
    win.model.setCurrentIndex(win.model.findData("single"))
    p = win.sesans_panel
    monkeypatch.setattr(SesansPanel, "isVisible", lambda self: True)
    p.draw()
    assert not p.content() and p.table.rowCount() == 0
    monkeypatch.setattr(QtWidgets.QFileDialog, "getOpenFileNames", staticmethod(lambda *a, **k: (paths, "")))
    monkeypatch.setattr(SesansDialog, "exec", lambda self: QtWidgets.QDialog.DialogCode.Accepted)
    win.table.selectRow(0)
    win.on_add_sesans()
    s = win.curves[0].sesans
    assert [os.path.basename(x.path) for x in s.parts] == ["setting0.ses", "setting1.ses", "setting2.ses"]
    assert "3 files" in win.table.item(0, 5).text() and p.table.rowCount() == 3
    assert [p.table.item(0, i).text() for i in (3, 4, 5, 6)] == ["0.25 … 1", "0.3", "4.8", "6.3"]
    win.attach_sesans(win.curves[0], paths[1])                 # the same file again is no second copy
    assert len(win.curves[0].sesans.parts) == 3
    assert "press Calculate" in p.canvas.figure.axes[1].texts[0].get_text()
    r = win.calculate()
    assert r.phi_open == pytest.approx(0.30, abs=0.012) and r.curves[0].sesans.missed > 0.05
    assert "missed it and were added" in p.text.text() and "longest against shortest wavelength" in p.text.text()
    assert len(p.canvas.figure.axes) == 3                      # data, deviation, colours of the wavelengths
    ns = run_script(win.python_code(), tmp_path)
    assert ns["res"].phi_open == pytest.approx(r.phi_open, rel=1e-9)
    # a new value in the table: the file is read again with it, the result is gone
    p.table.item(2, 5).setText("3")
    s = files(win.curves[0].sesans)[2]
    assert s.acceptance.tolist() == [3e-3, 6.3e-3] and s.load_options["theta_max"] == 3e-3 and win.result is None
    p.table.item(2, 6).setText("0")
    assert np.isnan(files(win.curves[0].sesans)[2].acceptance[1]) and p.table.item(2, 6).text() == "round"
    p.table.item(2, 5).setText("0")
    assert files(win.curves[0].sesans)[2].acceptance is None and p.table.item(2, 6).text() == "no limit"
    p.table.item(2, 4).setText("0.6")
    a, b = files(win.curves[0].sesans)[2], files(win.curves[0].sesans)[1]
    assert a.thickness == pytest.approx(0.06) and b.thickness == pytest.approx(0.03)
    p.table.item(2, 4).setText("x")
    assert "a number is needed" in p.text.text() and p.table.item(2, 4).text() == "0.6"
    p.use.setChecked(False)
    assert not win.options().detector
    win.save_session()
    w = MainWindow()
    assert w.restore_session() and w.options() == win.options() and not w.sesans_panel.use.isChecked()
    assert [x.thickness for x in files(w.curves[0].sesans)] == [x.thickness for x in files(win.curves[0].sesans)]
    w.close()
    p.table.selectRow(2)
    p.remove()
    assert len(files(win.curves[0].sesans)) == 2


def test_sesans_file_dialog(tmp_path):
    from pysasfit.pore import Sesans
    from pysasfit.pore.sesans_panel import SesansDialog, changed
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    path = _tof_files(tmp_path)[2][0]
    d = SesansDialog(None, path, "nm", 2)
    text = " ".join(x.text() for x in d.findChildren(QtWidgets.QLabel))
    assert "±4.8 × ±6.3 mrad" in text and "0.25 … 1 nm" in text and "all 3 files" in text
    assert d.options()["theta_max"] is None and d.options()["theta_max_y"] is None
    d.along.setText("2,5")
    d.across.setText("0")
    s = Sesans.load(path, **d.options())
    assert s.acceptance[0] == 2.5e-3 and np.isnan(s.acceptance[1]) and s.detector_text() == "±2.5 mrad, round"
    d.along.setText("0")
    assert Sesans.load(path, **d.options()).acceptance is None
    # data without a file: G follows the thickness, because the polarisation was measured
    x = Sesans(s.delta, s.G, s.dG, wavelength=s.wavelength, thickness=s.thickness)
    y = changed(x, thickness=2 * x.thickness, theta=(1e-3, 0))
    assert np.allclose(y.G, x.G / 2) and y.acceptance[0] == 1e-3 and np.isnan(y.acceptance[1])


def test_plan_in_time_of_flight(win, monkeypatch):
    p = win.shape_panel
    monkeypatch.setattr(type(p), "isVisible", lambda self: True)
    p._as_measured()
    assert "no SESANS data" in p.text.text()
    win.load_example("tof")
    p.lam.setText("0.5")
    p.strength.setText("1")
    p._as_measured()
    # the same material scatters 4 times as much at twice the wavelength
    assert [e.text() for e in p._plan_fields()] == ["1", "4", "400", "8000", "0.25", "4.8", "6.3"]
    win.calculate()
    p._fill()
    assert float(p.corr.text()) == pytest.approx(100, rel=0.05)
    z = p.plan()
    assert np.allclose(z["delta"], 8000 * z["wavelengths"] ** 2) and z["wavelengths"][0] == 0.25
    assert np.all(np.diff(z["missed"]) > 0) and z["missed"][-1] > 0.2 and np.abs(z["measured"] - z["P"]).max() > 0.01
    assert "miss the detector" in p.text.text() and "λ = 0.25" in p.canvas.figure.axes[1].get_xlabel()
    state = p.state()
    state["plan"] = state["plan"][:4]                          # as in older sessions
    p.set_state(state)
    p.lam_min.setText("2")
    p.draw()
    assert "shorter" in p.text.text()
    for e in (p.lam_min, p.theta_x, p.theta_y):
        e.setText("")
    z = p.plan()
    assert z["measured"] is None and np.ptp(z["wavelengths"]) == 0 and np.allclose(np.diff(z["delta"]), 8000 / 60)
