"""Save and reload of an explorer session (needs PySide6).

The two SASfit functions of the session are stand-ins in Python, so that the tests run without a C compiler (Windows);
where there is one, they run a second time with the mock SASfit library."""

import json
import os
import shutil

import numpy as np
import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def _sphere(q, p):
    """ff_sphere as in mock_sasfit/libsasfit.c."""
    x = np.asarray(q, float) * p[0]
    with np.errstate(all="ignore"):
        f = np.where(np.abs(x) < 1e-4, 1.0 / 3.0, (np.sin(x) - x * np.cos(x)) / x**3)
    return (p[3] * 4.0 * np.pi * p[0] ** 3 * f) ** 2


def _lognorm(x, p):
    """sd_LogNorm as in mock_sasfit/libsasfit.c."""
    x = np.asarray(x, float)
    N, s, P, R = p[:4]
    with np.errstate(all="ignore"):
        c = 1.0 / np.sqrt(2.0 * np.pi) / np.abs(s) / R ** (1.0 - P) / np.exp(0.5 * (s * (1.0 - P)) ** 2)
        return np.where(x > 0, N * c * x**-P * np.exp(-0.5 * (np.log(x / R) / s) ** 2), 0.0)


_sphere.vectorized = _lognorm.vectorized = True  # one call for all points
_STAND_INS = {"ff_sphere": (_sphere, ("R", "dummy1", "dummy2", "eta")), "sd_LogNorm": (_lognorm, ("N", "s", "p", "mu"))}


@pytest.fixture(params=["python", "library"] if shutil.which("gcc") or shutil.which("cc") else ["python"])
def explorer(request, isolated_settings, monkeypatch):
    from PySide6 import QtWidgets

    from pysasfit.studio import explorer as E
    from pysasfit.studio import functions, library, paths

    if request.param == "library":
        request.getfixturevalue("studio_lib")
    else:
        monkeypatch.setattr(library, "_LIB", None)
        monkeypatch.setattr(paths, "lib_dir_sources", lambda *_a, **_k: [])  # no SASfit library of this computer
        for name, (f, parameters) in _STAND_INS.items():
            functions.register_python_function(name, f, parameters=parameters)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = E.ModelExplorer("ff_sphere")
    yield w
    w.close()
    w.deleteLater()
    if request.param == "python":
        for name in _STAND_INS:
            functions.unregister_python_function(name)


def _session(w):
    """A mixture of two contributions with fit marks, bounds, constraints and data."""
    w.add_contribution("ff_sphere", "sd_LogNorm", None)
    p1, p2 = w.panels()
    p1.scale_row.set_value(1.7)
    p1.scale_row.set_fit(True, emit=True)
    rows = {r.name: r for r in p2.param_rows["sd"]}
    for name, value in ("N", 1.0), ("s", 0.2), ("p", 1.0), ("mu", 40.0):  # explicit: defaults differ per installation
        rows[name].set_value(value)
    rows["mu"].lower.setText("20")
    rows["mu"]._on_bounds()
    rows["mu"].set_fit(True, emit=True)
    w.bg_row.set_value(0.01)
    q = np.geomspace(0.02, 0.5, 40)
    sigma = np.full_like(q, 0.1)
    sigma[3] = np.nan  # missing errors must survive the round trip
    w.set_data(q, 1.0 / q**2, sigma, "x.dat")
    w.fit_panel.constraints.setPlainText("c1_scale < 5")
    w.fit_panel.priors.setPlainText("c2_sd_mu 40 5")
    w.logy.setChecked(False)
    return q


def test_round_trip(explorer, tmp_path):
    from pysasfit.studio import explorer as E

    q = _session(explorer)
    before = explorer.fit_selection()
    mu_before = explorer.panels()[1].contrib.vector("sd").copy()
    path = tmp_path / "session"
    assert explorer.save_project(path)
    assert explorer.project_path.endswith(".sasstudio")  # the suffix is added

    other = E.ModelExplorer("ff_sphere")
    try:
        assert other.open_project(explorer.project_path), other.status.text()
        assert len(other.panels()) == 2
        assert [p.names["sd"] for p in other.panels()] == [None, "sd_LogNorm"]
        assert other.fit_selection() == before  # fit ticks and bounds
        assert np.allclose(other.panels()[1].contrib.vector("sd"), mu_before)
        assert other.panels()[0].scale == 1.7
        assert other.bg_row.value == 0.01
        assert other.data["name"] == "x.dat" and other.data["q"].size == 40
        assert np.allclose(other.data["q"], q)
        assert np.isnan(other.data["sigma"][3])
        assert other.fit_panel.constraints.toPlainText() == "c1_scale < 5"
        assert other.fit_panel.priors.toPlainText() == "c2_sd_mu 40 5"
        assert not other.logy.isChecked()
    finally:
        other.close()


def test_loaded_model_gives_the_same_curve(explorer, tmp_path):
    from pysasfit.studio import explorer as E

    _session(explorer)
    q = np.geomspace(0.02, 0.4, 25)
    expected = explorer.build_model()(q)
    explorer.save_project(tmp_path / "p.sasstudio")
    other = E.ModelExplorer("ff_sphere")
    try:
        other.open_project(str(tmp_path / "p.sasstudio"))
        assert np.allclose(other.build_model()(q), expected, rtol=1e-9)
    finally:
        other.close()


def _as_before_2026_12_24(text):
    return text.replace("dihedral_deg", "alpha_deg")


def test_a_renamed_parameter_keeps_its_value(explorer):
    """The dihedral angle of the pyramids was called alpha_deg until 2026-12-24. Projects store the parameters by
    name: from an older project the angle, its fit mark and its bounds were dropped without a message, and the
    default (70 degrees) was used."""
    from pysasfit.studio import explorer as E
    from pysasfit.studio import project

    explorer.add_contribution("ff_py_ba_pyramid4", None, None)
    explorer.add_contribution("ff_py_ba_pyramid4_oriented", None, None)  # alpha_deg is an Euler angle here
    row = {r.name: r for r in explorer.panels()[1].param_rows["ff"]}["dihedral_deg"]
    row.set_value(55.0)
    row.lower.setText("40")
    row._on_bounds()
    row.set_fit(True, emit=True)
    rows3 = {r.name: r for r in explorer.panels()[2].param_rows["ff"]}
    rows3["dihedral_deg"].set_value(65.0)
    rows3["alpha_deg"].set_value(30.0)
    explorer.fit_panel.constraints.setPlainText("c2_ff_dihedral_deg < 80")
    new = json.loads(json.dumps(project.to_dict(explorer)))
    old = json.loads(json.dumps(new))
    old["contributions"][1] = json.loads(_as_before_2026_12_24(json.dumps(old["contributions"][1])))
    old["fit"]["constraints"] = _as_before_2026_12_24(old["fit"]["constraints"])
    assert old != new

    other = E.ModelExplorer("ff_sphere")
    try:
        project.load_dict(other, old)
        again = json.loads(json.dumps(project.to_dict(other)))
        assert again["contributions"] == new["contributions"]
        assert again["fit"]["constraints"] == "c2_ff_dihedral_deg < 80"
        assert other.fit_selection() == explorer.fit_selection()
    finally:
        other.close()


def test_a_renamed_parameter_in_all_parts_of_a_project():
    """Rows, distributed parameter, separate values per data set, constraints, priors and links; other contributions
    and a project with the present names stay as they are."""
    from pysasfit.studio.project import _current_parameter_names

    def pyramid(angle):
        return {"ff": "ff_py_ba_pyramid4", "sd": "sd_LogNorm", "sq": None, "distributed": angle,
                "parameters": {"ff": {"a": 1, "H": 2, angle: 3, "eta": 4}, "sd": {"mu": 5}, "sq": {}}}

    def project(angle, k, texts, others=()):
        return {"contributions": [*others, pyramid(angle)],
                "fit": {"constraints": texts[0], "priors": texts[1], "links": texts[2],
                        "local": [f"{k}.ff.H", f"{k}.ff.{angle}"]},
                "overrides": {"1": {f"{k}.ff.{angle}": 58.0, "background": 0.1}}}

    one = [t.replace("ANGLE", "alpha_deg") for t in ("ff_ANGLE < 80\nff_H < 2*ff_ANGLE", "c1_ff_ANGLE 60 5", "ff.ANGLE = 10 * P1")]
    old = project("alpha_deg", 0, one)
    kept = json.dumps(old)
    want = project("dihedral_deg", 0, [t.replace("alpha_deg", "dihedral_deg") for t in one])
    got = _current_parameter_names(old)
    assert got == want and list(got["contributions"][0]["parameters"]["ff"]) == ["a", "H", "dihedral_deg", "eta"]
    assert json.dumps(old) == kept  # the dictionary passed in is not changed
    assert _current_parameter_names(got) is got

    # second of two contributions: the Euler angle alpha_deg of the first one (oriented) is not touched
    oriented = {"ff": "ff_py_ba_pyramid4_oriented", "sd": None, "sq": None, "distributed": None,
                "parameters": {"ff": {"dihedral_deg": 70, "alpha_deg": 30}, "sd": {}, "sq": {}}}
    two = ["c1_ff_alpha_deg < 80\nc2_ff_ANGLE < 80", "c2.ff.ANGLE 60 5", "c1.ff.alpha_deg = P1\nc2.ff.ANGLE[1] = 10 * P1"]
    old = project("alpha_deg", 1, [t.replace("ANGLE", "alpha_deg") for t in two], [oriented])
    want = project("dihedral_deg", 1, [t.replace("ANGLE", "dihedral_deg") for t in two], [oriented])
    assert _current_parameter_names(old) == want


def test_the_stand_ins_agree_with_the_mock_library(explorer):
    """In Python and in C (where there is a compiler) the session has the same curve."""
    _session(explorer)
    q = np.array([0.02, 0.05, 0.1, 0.2])
    p1, p2 = explorer.panels()
    for p, R, eta in (p1, 25.0, 1e-3), (p2, 25.0, 2e-3):
        rows = {r.name: r for r in p.param_rows["ff"]}
        rows["R"].set_value(R)
        rows["eta"].set_value(eta)
    I = explorer.build_model()(q)
    np.testing.assert_allclose(I, [479018.53, 151338.25, 6219.1626, 365.53838], rtol=1e-6)


def test_the_file_is_plain_json_without_the_installation(explorer, tmp_path):
    _session(explorer)
    explorer.save_project(tmp_path / "p.sasstudio")
    d = json.loads((tmp_path / "p.sasstudio").read_text(encoding="utf-8"))
    assert d["format"] == "pysasfit-studio-project" and d["version"] == 1
    assert len(d["contributions"]) == 2 and d["data"]["name"] == "x.dat"
    assert None in d["data"]["sigma"]  # NaN is stored as null: valid JSON
    assert "installation" not in d  # the SASfit folder belongs to the computer, not to the project


def test_a_wrong_file_is_reported_not_raised(explorer, tmp_path):
    bad = tmp_path / "bad.sasstudio"
    bad.write_text('{"format": "something else"}', encoding="utf-8")
    assert explorer.open_project(str(bad)) is False
    assert "not a pySASfit studio project" in explorer.status.text()
    assert len(explorer.panels()) == 1  # the session is untouched

    bad.write_text("not json", encoding="utf-8")
    assert explorer.open_project(str(bad)) is False


def test_a_newer_format_is_refused(explorer, tmp_path):
    from pysasfit.studio import project

    d = project.to_dict(explorer)
    d["version"] = project.VERSION + 1
    with pytest.raises(ValueError, match="newer"):
        project.load_dict(explorer, d)


def test_unknown_optimiser_keeps_the_default(explorer, tmp_path):
    from pysasfit.studio import project

    d = project.to_dict(explorer)
    d["fit"]["backend"] = "not-installed-here"
    project.load_dict(explorer, d)
    assert explorer.fit_panel.backend.currentData() in explorer.fit_panel.available


def test_last_session_keeps_model_and_data_without_calculating(explorer, tmp_path, monkeypatch):
    """Closing and starting again: the model, its parameters and the data sets are back; the curve is not
    calculated until Calculate is pressed."""
    from PySide6 import QtWidgets

    from pysasfit.studio import explorer as E

    monkeypatch.setattr(E.ModelExplorer, "_session_path", staticmethod(lambda: str(tmp_path / "s.sasstudio")))
    monkeypatch.setattr(E.ModelExplorer, "_layout_path", staticmethod(lambda: str(tmp_path / "layout.json")))
    q = _session(explorer)
    before = explorer.fit_selection()
    explorer.save_session()                      # what closing the launcher does

    other = E.ModelExplorer("ff_sphere")
    try:
        calls = []
        monkeypatch.setattr(other, "_compute", lambda *a, **k: calls.append(1) or (_ for _ in ()).throw(AssertionError))
        assert other.restore_session()
        for _ in range(5):
            QtWidgets.QApplication.processEvents()
        assert not calls and not other._timer.isActive() and not other.calculating()   # nothing calculated
        assert other._pending and other.calc_btn.text() == "Calculate *"
        assert [p.label() for p in other.panels()] == [p.label() for p in explorer.panels()]
        assert other.panels()[0].scale_row.value == 1.7 and other.bg_row.value == 0.01
        assert other.fit_selection() == before
        assert len(other.datasets) == 1 and other.datasets[0]["name"] == "x.dat"
        np.testing.assert_allclose(other.datasets[0]["q"], q)
        assert other.datasets[0].get("artist") is not None           # the data are shown
        assert other.fit_panel.constraints.toPlainText() == "c1_scale < 5"
        monkeypatch.undo()
        monkeypatch.setattr(E.ModelExplorer, "_session_path", staticmethod(lambda: str(tmp_path / "s.sasstudio")))
        monkeypatch.setattr(E.ModelExplorer, "_layout_path", staticmethod(lambda: str(tmp_path / "layout.json")))
        other.calc_btn.click()                                        # the user asks: now it is calculated
        other.wait_calc()                                             # (in the background)
        assert other._last is not None and other.calc_btn.text() == "Calculate"
        other.forget_session()
        assert not (tmp_path / "s.sasstudio").exists()
    finally:
        other.close()
        other.deleteLater()


def test_automatic_recalculation_runs_in_the_background(explorer, monkeypatch):
    """Choosing a slow function must not freeze the window: the curve is calculated in a worker thread on a copy of
    the model; changes during the calculation are calculated once afterwards; a calculation in the window's thread
    waits for the running one."""
    import threading
    import time

    from PySide6 import QtWidgets

    from pysasfit.studio import model as M

    w = explorer
    w.autocalc.setChecked(True)
    w.logy.setChecked(False)                             # the mock library's curve need not be positive
    w.wait_calc()
    for _ in range(5):                                   # first layout and drawing of the window
        QtWidgets.QApplication.processEvents()
    w._timer.stop()                                      # a calculation the timer started meanwhile would use the
    w.wait_calc()                                        # unpatched intensity and keep _start_calc below waiting
    gate = threading.Event()
    threads = []
    orig = M.ScatteringContribution.intensity

    def slow(self, q):
        threads.append(threading.current_thread() is threading.main_thread())
        gate.wait(5.0)
        return orig(self, q)

    monkeypatch.setattr(M.ScatteringContribution, "intensity", slow)
    w._start_calc()
    assert w.calculating()
    t0 = time.perf_counter()
    for _ in range(5):                                   # the window reacts while the model is evaluated
        QtWidgets.QApplication.processEvents()
    assert time.perf_counter() - t0 < 1.0 and w.calculating()
    assert "calculating" in w.status.text()
    p = w.panels()[0]
    p.scale_row.set_value(2.5)                           # a change during the calculation: collected
    w._start_calc()
    assert w._calc_again
    gate.set()
    w.wait_calc()                                        # draws the first result, the second follows by the timer
    assert w._last is not None and threads and not threads[0], w.status.text()
    deadline = time.perf_counter() + 5.0
    while (w.calculating() or w._timer.isActive()) and time.perf_counter() < deadline:
        QtWidgets.QApplication.processEvents()
        time.sleep(0.01)
    w.wait_calc()
    monkeypatch.undo()
    q, I = w._last
    np.testing.assert_allclose(I, w.model_for(None)(q), rtol=1e-12)   # the curve belongs to the scale 2.5


def test_shutdown_waits_for_the_calculation_and_starts_no_new_one(explorer, monkeypatch):
    """The pySASfit launcher calls shutdown() when it closes and then destroys the window. A calculation thread still
    running then (it belongs to the window) aborts Python: shutdown() waits for it, as closing the window does, and
    afterwards neither the timer nor collected changes start a new one (2026-12-24)."""
    import threading

    from PySide6 import QtWidgets

    from pysasfit.studio import model as M

    w = explorer
    w.autocalc.setChecked(True)
    w.wait_calc()
    w._timer.stop()
    gate = threading.Event()
    orig = M.ScatteringContribution.intensity

    def slow(self, q):
        gate.wait(5.0)
        return orig(self, q)

    monkeypatch.setattr(M.ScatteringContribution, "intensity", slow)
    w._start_calc()
    th = w._calc
    assert th is not None and th.isRunning()
    w.panels()[0].scale_row.set_value(2.5)               # a change during the calculation: collected
    w._start_calc()
    assert w._calc_again
    threading.Timer(0.3, gate.set).start()
    w.shutdown()
    assert th.isFinished() and not w.calculating() and not w._timer.isActive()
    for _ in range(5):
        QtWidgets.QApplication.processEvents()
    w._on_timer()
    w._start_calc()
    assert not w.calculating()                           # shut down: nothing new in the background
    w.show()
    w._start_calc()                                      # shown again: calculates again
    assert w.calculating()
    w.wait_calc()


def test_the_2d_map_is_calculated_in_the_background_after_the_curve(explorer, monkeypatch):
    import threading
    import time

    from PySide6 import QtWidgets

    from pysasfit.studio import map2d

    w = explorer
    w.logy.setChecked(False)
    w.map_dock.show()
    w.map_panel.auto.setChecked(True)
    for _ in range(5):
        QtWidgets.QApplication.processEvents()
    w.wait_calc()
    seen = []
    orig = map2d.timed_map

    def spy(*a, **k):
        seen.append(threading.current_thread() is threading.main_thread())
        return orig(*a, **k)

    monkeypatch.setattr(map2d, "timed_map", spy)
    w.map_panel.request(force=True)
    deadline = time.perf_counter() + 10.0
    while (w.calculating() or w._timer.isActive() or w._map_pending) and time.perf_counter() < deadline:
        QtWidgets.QApplication.processEvents()
        time.sleep(0.01)
    w.wait_calc()
    assert seen and not any(seen)                         # computed outside the window's thread
    assert w.map_panel._data is not None and not w.map_panel.stale
