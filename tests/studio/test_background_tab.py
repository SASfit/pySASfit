"""The background as tab "0" of the explorer, and its correction factor C(q) (solid angle / flat panel)."""

import os

import numpy as np
import pytest

from pysasfit.studio import functions, ports
from pysasfit.studio.fitting import FitProblem, locate
from pysasfit.studio.model import ModelFunction, ScatteringContribution

SA = "sq_py_solid_angle_correction"
FP = "sq_py_flat_panel_correction"


@pytest.fixture(scope="module", autouse=True)
def _ports():
    ports.register_aliases()


def _guinier(q, p):
    return p[0] * np.exp(-((np.asarray(q, float) * p[1]) ** 2) / 3.0)


_guinier.vectorized = True


@pytest.fixture(scope="module")
def gfunc():
    functions.register_python_function("ff_bgtest_guinier", _guinier, parameters=["I0", "Rg"], defaults=[100.0, 5.0],
                                       label="Guinier (test)")  # fmt: skip
    yield "ff_bgtest_guinier"
    functions.unregister_python_function("ff_bgtest_guinier")


# ----------------------------------------------------------------------------------------------- model
def test_correction_factor_in_the_model(gfunc):
    q = np.geomspace(0.02, 8.0, 40)
    c = ScatteringContribution(gfunc, {"I0": 100.0, "Rg": 5.0})
    Ip = _guinier(q, [100.0, 5.0])
    m = ModelFunction([c], background=0.3, bg_A=1e-3, bg_alpha=4.0, bg_corr=SA, bg_corr_p={"lambda": 0.6, "T0": 0.5})
    C = functions.function(SA)(q, **{"lambda": 0.6, "T0": 0.5})
    bg = 0.3 + 1e-3 * q**-4
    assert C[0] == pytest.approx(1.0, abs=1e-5) and C[-1] < 0.9
    assert np.allclose(m(q), Ip + C * bg)
    assert np.allclose(m.background_intensity(q), C * bg)
    m.bg_corr_target = "all"
    assert np.allclose(m(q), C * (Ip + bg))
    parts, b = m.components(q)
    assert np.allclose(parts[0] * 1.0 + b, m(q))
    with pytest.raises(ValueError):
        m.bg_corr_target = "nonsense"
    # addresses of the correction parameters
    get, put = locate(m, "bg.corr.T0")
    assert get() == 0.5
    put(0.8)
    assert m.bg_corr_p[1] == 0.8
    with pytest.raises(KeyError):
        locate(ModelFunction([c]), "bg.corr.T0")
    # no correction: unchanged behaviour
    m0 = ModelFunction([c], background=0.3)
    assert m0.correction(q) is None and np.allclose(m0(q), Ip + 0.3)


@pytest.mark.parametrize("target", ["background", "all"])
def test_variable_projection_with_correction(gfunc, target):
    """background and bg.A stay linear with C(q): VP and the full search give the same result."""
    q = np.geomspace(0.05, 6.0, 80)
    corr = {"lambda": 0.6, "T0": 0.4}
    truth = ModelFunction([ScatteringContribution(gfunc, {"I0": 100.0, "Rg": 5.0})], background=0.5, bg_A=2e-3,
                          bg_alpha=3.0, bg_corr=SA, bg_corr_p=corr, bg_corr_target=target)  # fmt: skip
    I = truth(q)
    s = 0.01 * I + 1e-3
    results = []
    for vp in (False, True):
        m = ModelFunction([ScatteringContribution(gfunc, {"I0": 80.0, "Rg": 4.0})], background=0.1, bg_A=1e-3,
                          bg_alpha=3.0, bg_corr=SA, bg_corr_p=corr, bg_corr_target=target)  # fmt: skip
        prob = FitProblem()
        prob.add_dataset((q, I, s), m, name="d")
        prob.add_common("0.ff.I0", lower=0)
        prob.add_common("0.ff.Rg", lower=0.1)
        prob.add_common("background")
        prob.add_common("bg.A")
        prob.fit("scipy", vp=vp)
        results.append([p.value for p in prob.parameters])
        assert results[-1][2] == pytest.approx(0.5, rel=1e-4) and results[-1][3] == pytest.approx(2e-3, rel=1e-3)
    assert np.allclose(results[0], results[1], rtol=1e-4)


def test_correction_parameter_fitted(gfunc):
    q = np.geomspace(0.05, 9.0, 80)
    truth = ModelFunction([ScatteringContribution(gfunc, {"I0": 100.0, "Rg": 5.0})], background=2.0,
                          bg_corr=SA, bg_corr_p={"lambda": 0.6, "T0": 0.3})  # fmt: skip
    I = truth(q)
    m = ModelFunction([ScatteringContribution(gfunc, {"I0": 100.0, "Rg": 5.0})], background=2.0,
                      bg_corr=SA, bg_corr_p={"lambda": 0.6, "T0": 0.7})  # fmt: skip
    prob = FitProblem()
    prob.add_dataset((q, I, 0.001 * I), m, name="d")
    prob.add_common("bg.corr.T0", lower=0.01, upper=1.0)
    prob.add_common("background")
    prob.fit("scipy", vp=True)
    assert prob.parameters[0].value == pytest.approx(0.3, rel=1e-3)


def test_sesans_has_no_correction():
    from pysasfit.studio.hankel import make_transform

    m = ModelFunction([], background=0.1, bg_corr=SA, transform=make_transform("sesans"))
    assert m.correction(np.array([10.0, 100.0])) is None


# ------------------------------------------------------------------------------------------------ explorer
@pytest.fixture
def ex(gfunc, tmp_path):
    pytest.importorskip("PySide6")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from pysasfit.studio.explorer import ModelExplorer

    w = ModelExplorer(gfunc, qmin=0.02, qmax=5.0)
    w._autocalc = False
    yield w
    w.close()


def test_background_is_tab_zero(ex, gfunc):
    assert ex.tabs.widget(0) is ex.bg_panel and ex.tabs.tabText(0).startswith("0: background")
    assert len(ex.panels()) == 1 and ex.tabs.tabText(1).startswith("1: ")
    p = ex.panels()[0]
    ex.tabs.setCurrentIndex(0)
    assert ex.background_tab_shown() and ex.current_panel() is p and ex.current_contribution_index() == -1
    ex._remove_contribution()
    ex._copy_contribution()
    assert len(ex.panels()) == 1  # nothing removed or copied from the background tab
    ex.tabs.setCurrentIndex(1)
    ex._copy_contribution()
    assert len(ex.panels()) == 2 and ex.tabs.tabText(2).startswith("2: ")
    assert ex.bg_row is ex.bg_panel.bg_row and ex._row("bg.A") is ex.bgA_row


def test_correction_in_the_explorer(ex):
    bp = ex.bg_panel
    names = [a for a, *_ in ex.parameter_entries()]
    assert names[:3] == ["background", "bg.A", "bg.alpha"] and not any(a.startswith("bg.corr.") for a in names)
    bp.corr.setCurrentIndex(bp.corr.findData(SA))
    assert [r.name for r in bp.corr_rows] == ["lambda", "T0"] and not any(r.is_fit() for r in bp.corr_rows)
    names = [a for a, *_ in ex.parameter_entries()]
    assert "bg.corr.lambda" in names and "bg.corr.T0" in names
    ex.bg_row.set_value(0.5, emit=False)
    bp.corr_row("T0").set_value(0.4, emit=False)
    assert ex.value_of("bg.corr.T0") == 0.4 and ex._row("bg.corr.T0") is bp.corr_row("T0")
    m = ex.model_for(None)
    q = np.geomspace(0.05, 5, 20)
    C = functions.function(SA)(q, **{"lambda": bp.corr_row("lambda").value, "T0": 0.4})
    assert np.allclose(m.background_intensity(q), 0.5 * C)
    assert "C(q)" in ex.tabs.tabText(0)
    # switched off: no background parameters, the values are kept
    bp.on.setChecked(False)
    names = [a for a, *_ in ex.parameter_entries()]
    assert "background" not in names and "bg.corr.T0" not in names
    assert ex.model_for(None).background == 0.0 and ex.bg_row.value == 0.5
    ex.apply_model_values(ex.model_for(None))
    assert ex.bg_row.value == 0.5  # a fit with the background off does not overwrite its values
    # on the whole model: the correction parameters stay fittable while the background is off
    bp.target.setCurrentIndex(bp.target.findData("all"))
    assert "bg.corr.T0" in [a for a, *_ in ex.parameter_entries()]
    code = ex.python_code()
    assert "bg_corr='sq_py_solid_angle_correction'" in code and "bg_corr_target='all'" in code


def test_project_round_trip(ex, tmp_path):
    from pysasfit.studio import project

    bp = ex.bg_panel
    bp.corr.setCurrentIndex(bp.corr.findData(FP))
    bp.corr_row("T0sample").set_value(0.33, emit=False)
    bp.corr_row("T0sample").set_fit(True)
    bp.target.setCurrentIndex(bp.target.findData("all"))
    ex.bgA_row.set_value(0.2, emit=False)
    ex.tabs.setCurrentIndex(0)
    fn = str(tmp_path / "p.sasstudio")
    project.save(ex, fn)
    bp.corr.setCurrentIndex(0)
    ex.bgA_row.set_value(0.0, emit=False)
    ex.tabs.setCurrentIndex(1)
    project.load(ex, fn)
    assert bp.corr_name() == FP and bp.target.currentData() == "all"
    assert bp.corr_row("T0sample").value == 0.33 and bp.corr_row("T0sample").is_fit()
    assert ex.bgA_row.value == 0.2 and ex.background_tab_shown()


def test_old_project_without_background_tab(ex, tmp_path):
    from pysasfit.studio import project

    d = project.to_dict(ex)
    for key in ("bg_on", "bg_corr", "bg_corr_target", "bg_corr_rows"):
        d.pop(key)
    d["current"] = 0
    ex.bg_panel.corr.setCurrentIndex(ex.bg_panel.corr.findData(SA))
    project.load_dict(ex, d)
    assert ex.bg_panel.corr_name() is None and ex.bg_panel.on.isChecked()
    assert ex.current_contribution_index() == 0


def test_two_data_sets_share_the_kind_of_correction(ex):
    q = np.geomspace(0.05, 3, 30)
    ex.add_dataset(q, 1 + q * 0, 0.1 + q * 0, "a")
    ex.add_dataset(q, 2 + q * 0, 0.1 + q * 0, "b")
    bp = ex.bg_panel
    bp.corr.setCurrentIndex(bp.corr.findData(SA))
    bp.corr_row("T0").set_value(0.3, emit=False)
    ex._ds_changed(1)
    assert bp.corr_name() == SA  # the kind is common to the data sets
    bp.corr_row("T0").set_value(0.6, emit=False)  # the transmission is that of the data set
    ex._ds_changed(0)
    assert bp.corr_row("T0").value == 0.3
    assert ex.background_of(1)["bg_corr_p"][1] == 0.6
    assert ex.model_for(1).bg_corr_p[1] == 0.6 and ex.model_for(0).bg_corr_p[1] == 0.3


# --------------------------------------------------------------------------------- on/off and subtract
def _two(ex):
    """Two contributions (Guinier I0=100 Rg=5 and I0=20 Rg=1), background 0.5, data = the model."""
    ex.tabs.setCurrentIndex(1)
    ex._copy_contribution()
    p1, p2 = ex.panels()
    p2.contrib.ff_p[:2] = 20.0, 1.0
    ex.bg_row.set_value(0.5, emit=False)
    q = np.geomspace(0.02, 3.0, 40)
    I = ex.model_for(None)(q)
    ex.add_dataset(q, I, 0.01 * I, "d")
    return p1, p2, q, I


def test_contribution_switched_off(ex):
    p1, p2, q, I = _two(ex)
    p2.set_enabled(False)
    assert ex.model_for(None).active == [True, False] and ex.model_for(0).active == [True, False]
    names = [a for a, *_ in ex.parameter_entries()]
    assert "1.ff.I0" not in names and "0.ff.I0" in names  # the numbers of the others stay
    assert ex.tabs.tabText(ex.tabs.indexOf(p2)).endswith("(off)")
    assert np.allclose(ex.model_for(None)(q), _guinier(q, [100.0, 5.0]) + 0.5)
    assert "active=[True, False]" in ex.python_code()
    p2.set_subtracted(True)
    assert not p2.subtracted()  # only while on


def test_subtract_from_data(ex, tmp_path):
    p1, p2, q, I = _two(ex)
    p1.set_subtracted(True)
    ex.bg_panel.sub_box.setChecked(True)
    ex._redraw()
    qd, Is, sd, label = ex._subtracted[0]
    assert label == "c1, background"
    assert np.allclose(Is, _guinier(q, [20.0, 1.0]), rtol=1e-10, atol=1e-12)  # data − c1 − background = c2
    assert ex.datasets[0]["sub"] is not None and ex.rest_line.get_visible()
    xq, yr = ex.rest_line.get_data()
    assert np.allclose(yr, _guinier(np.asarray(xq), [20.0, 1.0]), rtol=1e-8)
    files = ex.export_subtracted(str(tmp_path / "sub.dat"))
    a = np.loadtxt(files[0])
    assert a.shape == (q.size, 5) and np.allclose(a[:, 1], Is) and np.allclose(a[:, 4], I)
    assert not a[:, 3].any()  # sigma_q as in every data file: not known here
    # nothing ticked: open symbols and dashed curve disappear
    p1.set_subtracted(False)
    ex.bg_panel.sub_box.setChecked(False)
    ex._redraw()
    assert ex.datasets[0].get("sub") is None and not ex.rest_line.get_visible() and ex._subtracted == {}


def test_on_and_subtract_in_projects(ex, tmp_path):
    from pysasfit.studio import project

    p1, p2, q, I = _two(ex)
    p2.set_enabled(False)
    p1.set_subtracted(True)
    ex.bg_panel.sub_box.setChecked(True)
    fn = str(tmp_path / "s.sasstudio")
    project.save(ex, fn)
    project.load(ex, fn)
    a, b = ex.panels()
    assert a.subtracted() and not b.enabled() and ex.bg_panel.subtracted()
