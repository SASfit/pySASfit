"""pySASstudio: the q resolution of a data set (4th column of the file, or a constant sigma_q/q) in the curve, its parts,
the fit, project files, "Copy Python code" and the exported data."""
import json
import os
import sys
import time

import numpy as np
import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.dirname(os.path.dirname(__file__)))
from pycode_util import run_script  # noqa: E402

from pysasfit.core.io import load_data  # noqa: E402
from pysasfit.core.resolution import PointResolution  # noqa: E402

Q = np.geomspace(0.01, 0.4, 60)
DQ = np.where(Q < 0.08, 0.004, 0.012) * (0.6 + 4 * Q)  # two detector settings
R0, SCALE, BG = 45.0, 1e-9, 0.02


def sphere(q, p):
    R, eta = p[0], p[1]
    x = np.asarray(q, float) * R
    with np.errstate(all="ignore"):
        f = np.where(x > 1e-6, 3 * (np.sin(x) - x * np.cos(x)) / x**3, 1.0)
    return (eta * 4 / 3 * np.pi * R**3 * f) ** 2


def smeared_sphere(q, s, R=R0, eta=1.0):
    """The Rician average by brute force: 20001 points for every q."""
    from scipy.special import i0e

    out = []
    for a, b in zip(q, s):
        x = np.linspace(max(a - 6 * b, 1e-9), a + 6 * b, 20001)
        w = x / b**2 * i0e(x * a / b**2) * np.exp(-0.5 * ((x - a) / b) ** 2)
        out.append(np.sum(w * sphere(x, [R, eta])) / np.sum(w))
    return np.array(out)


DATA = SCALE * smeared_sphere(Q, DQ) + BG


@pytest.fixture
def ex(tmp_path, monkeypatch):
    from PySide6 import QtWidgets

    from pysasfit.studio import register_python_function, unregister_python_function

    monkeypatch.setenv("PYSASFIT_SETTINGS", str(tmp_path / "settings.json"))
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    register_python_function("ff_pysphere", sphere, parameters=("R", "eta"), defaults=(R0, 1.0))
    from pysasfit.studio.explorer import ModelExplorer

    e = ModelExplorer(ff="ff_pysphere")
    e.panels()[0].scale_row.set_value(SCALE)
    e.bg_row.set_value(BG)
    yield e
    e.wait_calc()
    app.processEvents()
    e.close()
    unregister_python_function("ff_pysphere")


def write(path, *columns):
    np.savetxt(path, np.column_stack(columns), header="q I sigma sigma_q", fmt="%.12e")
    return str(path)


def fit(e):
    """R, scale and background fitted in the window; returns the summary."""
    from PySide6 import QtWidgets

    p = e.panels()[0]
    R = next(r for r in p.param_rows["ff"] if r.name == "R")
    R.lower.setText("30")
    R.upper.setText("60")
    R._on_bounds()
    for r in (R, p.scale_row, e.bg_row):
        r.set_fit(True, emit=True)
    e.fit_panel._fit_or_stop()
    t0 = time.time()
    while e.fit_panel._thread is not None and time.time() - t0 < 120:
        QtWidgets.QApplication.processEvents()
        time.sleep(0.01)
    return e.fit_panel._summary


def test_the_4th_column_of_a_file_smears_the_curve(ex, tmp_path):
    ex.fit_panel.load_files([write(tmp_path / "a.dat", Q, DATA, 0.01 * DATA, DQ)])
    d, box = ex.datasets[0], ex.resolution_box
    np.testing.assert_allclose(d["dq"], DQ)
    assert d["resolution"]["kind"] == "column" == box.kind.currentData() and "median" in box.info.text()
    total, parts = ex._compute(Q)
    np.testing.assert_allclose(total, DATA, rtol=1e-3)                 # the background is not smeared
    assert np.max(np.abs(SCALE * sphere(Q, [R0, 1.0]) + BG - DATA) / DATA) > 0.3
    ex._redraw()
    assert "smeared, σ_q/q = " in ex.status.text()
    q, I = ex._last                                                   # the grid of the plot: sigma_q in between
    np.testing.assert_allclose(I, SCALE * smeared_sphere(q, PointResolution(DQ, q=Q).sigma(q)) + BG, rtol=2e-3)
    ex.set_resolution("none")
    np.testing.assert_allclose(ex._compute(Q)[0], SCALE * sphere(Q, [R0, 1.0]) + BG, rtol=1e-10)
    assert "although the data have" in box.info.text() and box.kind.currentData() == "none"


def test_the_parts_add_up(ex, tmp_path):
    ex.add_contribution("ff_pysphere")
    p = ex.panels()[1]
    p.scale_row.set_value(3e-7)
    next(r for r in p.param_rows["ff"] if r.name == "R").set_value(12.0)
    ex.add_dataset(Q, DATA, 0.01 * DATA, dq=DQ)
    total, parts = ex._compute(Q)
    np.testing.assert_allclose(total, sum(parts) + BG, rtol=1e-10)
    np.testing.assert_allclose(parts[0], DATA - BG, rtol=1e-3)
    np.testing.assert_allclose(parts[1], 3e-7 * smeared_sphere(Q, DQ, 12.0), rtol=1e-3)
    np.testing.assert_allclose(ex.model_for(0)(Q), total, rtol=1e-10)  # what the fit uses


def test_fit_with_and_without_the_resolution(ex, tmp_path):
    from pysasfit.studio import export

    rng = np.random.default_rng(3)
    s = 0.02 * DATA
    ex.add_dataset(Q, DATA + rng.normal(0, s), s, "a.dat", dq=DQ)
    next(r for r in ex.panels()[0].param_rows["ff"] if r.name == "R").set_value(43.0)
    r = fit(ex)
    assert 0.6 < r.chi2_red < 1.5 and r.values["ff.R"] == pytest.approx(R0, abs=4 * r.errors["ff.R"])
    assert "q resolution: sigma_q/q = " in r.text()
    rows = dict(export._summary_pairs(r, ex.fit_panel._problem))
    assert rows["q resolution a.dat"].startswith("sigma_q/q = ")
    ex.set_resolution("none")
    r2 = fit(ex)
    assert r2.chi2_red > 20 * r.chi2_red and "resolution" not in r2.text()


@pytest.mark.parametrize("dq, text", [(None, "no 4th column"), (0 * Q, "resolution not determined"), (DATA * 1e3, "larger than q")])
def test_columns_that_are_no_resolution(ex, tmp_path, dq, text):
    """Files with 3 columns, with zeros (not determined) or with something else, e.g. the fit, in the 4th column."""
    ex.fit_panel.load_files([write(tmp_path / "a.dat", Q, DATA, 0.01 * DATA, *(() if dq is None else (dq,)))])
    box = ex.resolution_box
    assert ex.resolution_for(0) is None and box.kind.currentData() == "none" and text in box.info.text()
    assert not box.kind.model().item(1).isEnabled() and not box.from_file.isHidden()
    with pytest.raises(ValueError, match="4th column"):
        ex.set_resolution("column")
    np.testing.assert_allclose(ex._compute(Q)[0], SCALE * sphere(Q, [R0, 1.0]) + BG, rtol=1e-10)
    # sigma_q of another file for the same points, also for others in between
    with pytest.raises(ValueError, match="another file"):
        ex.load_dq(write(tmp_path / "far.dat", 10 * Q, DATA, DATA, DQ))
    with pytest.raises(ValueError, match="no 4th column"):
        ex.load_dq(write(tmp_path / "three.dat", Q, DATA, DATA))
    ex.load_dq(write(tmp_path / "b.dat", Q, DATA, DATA, DQ))
    assert box.kind.currentData() == "column" and box.from_file.isHidden()
    np.testing.assert_allclose(ex._compute(Q)[0], DATA, rtol=1e-3)
    ns = run_script(ex.python_code())                                 # the script holds the values
    np.testing.assert_allclose(ns["dq1"], DQ, rtol=1e-9)
    np.testing.assert_allclose(ns["model1"](ns["q1"]), DATA, rtol=1e-3)


def test_constant_width_and_fwhm(ex):
    want = SCALE * smeared_sphere(Q, 0.08 * Q) + BG
    ex.set_resolution("relative", percent=8.0)                        # also without data
    np.testing.assert_allclose(ex._compute(Q)[0], want, rtol=1e-3)
    with pytest.raises(ValueError):
        ex.set_resolution("column")
    ns = run_script(ex.python_code())
    np.testing.assert_allclose(ns["I"], ex._compute(ns["q"])[0], rtol=1e-6)
    ex.add_dataset(Q, DATA, 0.01 * DATA, "a")                         # no 4th column: the constant width stays
    assert ex.datasets[0]["resolution"]["kind"] == "relative" and ex.resolution_box.percent.value() == 8.0
    np.testing.assert_allclose(ex._compute(Q)[0], want, rtol=1e-3)
    ex.set_resolution(percent=8.0 * 2.3548200450309493, fwhm=True)
    np.testing.assert_allclose(ex._compute(Q)[0], want, rtol=1e-3)
    ex.set_resolution("relative", percent=8.0, fwhm=False)
    ex.add_dataset(Q, DATA, 0.01 * DATA, "b", dq=DQ)                  # its own column
    assert [d["resolution"]["kind"] for d in ex.datasets] == ["relative", "column"]


def test_every_data_set_has_its_own_resolution(ex):
    from PySide6 import QtWidgets

    ex.add_dataset(Q, DATA, 0.01 * DATA, "a", dq=DQ)
    ex.add_dataset(Q, DATA, 0.01 * DATA, "b")
    ex.current_ds = 1
    ex._load_bg(1)
    ex._load_tr(1)
    box = ex.resolution_box
    assert box.kind.currentData() == "none"
    box.kind.setCurrentIndex(box.kind.findData("relative"))           # as the user does it
    box.percent.setValue(5.0)
    QtWidgets.QApplication.processEvents()
    assert ex.datasets[1]["resolution"] == {"kind": "relative", "percent": 5.0, "fwhm": False}
    assert ex.datasets[0]["resolution"]["kind"] == "column"
    np.testing.assert_allclose(ex.model_for(0)(Q), DATA, rtol=1e-3)
    np.testing.assert_allclose(ex.model_for(1)(Q), SCALE * smeared_sphere(Q, 0.05 * Q) + BG, rtol=1e-3)
    assert ex.resolution_for(0) is ex.resolution_for(0)               # kept: its matrices are used again
    ex.remove_dataset(0)
    assert box.kind.currentData() == "relative" and len(ex._res_objs) <= 1


def test_points_outside_the_fit_range_and_without_q(ex):
    """Points that add_dataset drops take their sigma_q with them; a fit range uses the values of its points."""
    q, I, dq = (np.concatenate([[v], a]) for v, a in ((0.0, Q), (1.0, DATA), (0.5, DQ)))
    I[5] = np.nan
    ex.add_dataset(q, I, 0.01 * I, "a", dq=dq)
    keep = np.r_[1:5, 6:61]
    np.testing.assert_array_equal(ex.datasets[0]["dq"], dq[keep])
    sel = Q[20:40]
    np.testing.assert_allclose(ex.model_for(0)(sel), DATA[20:40], rtol=1e-3)


def test_projects(ex, tmp_path):
    from pysasfit.studio import project

    ex.add_dataset(Q, DATA, 0.01 * DATA, "a", dq=DQ)
    ex.set_resolution(fwhm=True)
    ex.add_dataset(Q, DATA, 0.01 * DATA, "b")
    ex.set_resolution("relative", k=1, percent=7.0)
    curves = [ex.model_for(k)(Q) for k in (0, 1)]
    d = json.loads(json.dumps(project.to_dict(ex)))
    ex.clear_data()
    project.load_dict(ex, d)
    np.testing.assert_allclose(ex.datasets[0]["dq"], DQ)
    assert ex.datasets[0]["resolution"] == {"kind": "column", "percent": 5.0, "fwhm": True} and ex.datasets[1]["dq"] is None
    for k in (0, 1):
        np.testing.assert_allclose(ex.model_for(k)(Q), curves[k], rtol=1e-12)
    # a project from before 2026-12-25: its fits were not smeared, and they stay so until the user switches it on
    for item in (*d["datasets"], d["data"], d):
        for key in ("dq", "dq_from_file", "resolution"):
            item.pop(key, None)
    ex.set_resolution("relative", k=0)
    project.load_dict(ex, d)
    assert [s["resolution"]["kind"] for s in ex.datasets] == ["none", "none"] and ex._res_global["kind"] == "none"
    np.testing.assert_allclose(ex.model_for(0)(Q), SCALE * sphere(Q, [R0, 1.0]) + BG, rtol=1e-12)


@pytest.mark.parametrize("mode", ["PS", "P"])
def test_python_code_with_the_file(ex, tmp_path, mode):
    ex.fit_panel.load_files([write(tmp_path / "a.dat", Q, DATA, 0.02 * DATA, DQ)])
    i = ex.mode_combo.findData(mode)
    ex.mode_combo.setCurrentIndex(i if i >= 0 else 0)
    code = ex.python_code()
    assert "dq1 = load_data(" in code and "PointResolution(dq1, q=q1)" in code
    ns = run_script(code)
    np.testing.assert_allclose(ns["model1"](ns["q1"]), DATA, rtol=1e-3)
    np.testing.assert_allclose(ns["I"], ex._compute(ns["q"])[0], rtol=1e-3)
    ex.set_resolution("none")
    assert "PointResolution" not in ex.python_code() and "dq1" not in ex.python_code()


def test_python_code_of_a_fit(ex, tmp_path):
    rng = np.random.default_rng(5)
    s = 0.02 * DATA
    ex.fit_panel.load_files([write(tmp_path / "a.dat", Q, DATA + rng.normal(0, s), s, DQ)])
    next(r for r in ex.panels()[0].param_rows["ff"] if r.name == "R").set_value(43.0)
    p = ex.panels()[0]
    R = next(r for r in p.param_rows["ff"] if r.name == "R")
    R.lower.setText("30")
    R.upper.setText("60")
    R._on_bounds()
    for r in (R, p.scale_row, ex.bg_row):
        r.set_fit(True, emit=True)
    ns = run_script(ex.python_code())
    r = fit(ex)
    assert ns["summary"].values["ff.R"] == pytest.approx(r.values["ff.R"], rel=1e-4)
    assert ns["summary"].chi2_red == pytest.approx(r.chi2_red, rel=1e-3) and "q resolution" in ns["summary"].text()


def test_multiple_scattering_with_the_resolution(ex):
    """MSAS: first the multiple scattering, then the resolution."""
    from pysasfit.studio.model import ModelFunction

    ex.add_dataset(Q, DATA, 0.01 * DATA, "a", dq=DQ)
    ex.set_transform("msas", thickness=1.0, wavelength=1.0)
    total, parts = ex._compute(Q)
    m = ex.model_for(0)
    sharp = ModelFunction(m.contributions, scales=m.scales, background=BG, transform=m.transform)
    x, W = m.smearing(Q)
    np.testing.assert_allclose(total, W @ (sharp(x) - BG) + BG, rtol=2e-3)
    np.testing.assert_allclose(parts[0], DATA - BG, rtol=1e-3)


def test_sesans_has_no_resolution_in_q(ex):
    delta = np.linspace(10.0, 300.0, 30)
    G = np.exp(-delta / 100)
    ex.add_dataset(delta, G, 0.01 * G, "s", dq=0.1 * delta, sesans={"G": (G, 0.01 * G), "P": (G, G), "lam": None, "options": {}})
    assert ex.datasets[0]["dq"] is None and ex.resolution_for(0) is None and ex.resolution_box.isHidden()
    assert ex.model_for(0).smearing(delta)[1] is None
    with pytest.raises(ValueError, match="Transform"):
        ex.set_resolution("relative")
    ex.add_dataset(Q, DATA, 0.01 * DATA, "a", dq=DQ)
    ex.current_ds = 1
    ex._load_tr(1)
    assert not ex.resolution_box.isHidden() and ex.resolution_box.kind.currentData() == "column"


def test_exported_data_keep_their_resolution(ex, tmp_path):
    """The 4th column of the file written is sigma_q (until 2026-12-25 it was the measured curve, which every tool
    would have read as the resolution)."""
    ex.add_dataset(Q, DATA, 0.01 * DATA, "a", dq=DQ)
    ex.bg_panel.sub_box.setChecked(True)
    ex._redraw()
    fn = ex.export_subtracted(str(tmp_path / "sub.dat"))[0]
    q, I, s, dq = load_data(fn)
    np.testing.assert_allclose(I, DATA - BG, rtol=1e-9)
    np.testing.assert_allclose(dq, DQ, rtol=1e-6)
    np.testing.assert_allclose(np.loadtxt(fn)[:, 4], DATA)
    ex.set_resolution("none")
    ex._redraw()
    q, I, s, dq = load_data(ex.export_subtracted(str(tmp_path / "sub2.dat"))[0])
    np.testing.assert_allclose(dq, 0.0)
    ex.fit_panel.load_files([str(tmp_path / "sub2.dat")])
    assert ex.datasets[1]["resolution"]["kind"] == "none"
