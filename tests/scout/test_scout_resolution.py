"""q resolution in the model search: without it the smearing of the instrument is taken for a size distribution."""
import json

import numpy as np
import pytest

from pysasfit import scout
from pysasfit.core.resolution import PointResolution, Resolution
from pysasfit.scout import reference
from pysasfit.scout.search import result_from_dict
from pysasfit.scout.store import ResultStore
from pysasfit.studio.model import ModelFunction, ScatteringContribution

Q = np.geomspace(0.005, 0.3, 70)
DQ = np.sqrt((0.04 * Q) ** 2 + 0.0008**2)                    # 4 % at high q (wavelength), 16 % at low q (geometry)
FAST = {"forms": ["sphere"], "structure_factor": "never", "reference": True, "starts": 4, "max_starts": 16}


@pytest.fixture(autouse=True)
def _reference_functions():
    reference.register()
    yield
    reference.unregister()


def curve(dq=DQ, width=None):
    """Spheres of R = 60 (LogNorm distribution of this width) measured with the resolution dq."""
    kw = {} if width is None else {"size_distribution": "sd_LogNorm", "distributed": "R",
                                   "sd_params": {"N": 1e-12, "s": width, "p": 1, "mu": 60}}  # fmt: skip
    m = ModelFunction([ScatteringContribution("ff_sphere", {"R": 60, "eta": 1}, **kw)], background=0.0,
                      resolution=PointResolution(dq, q=Q, size=60.0))  # fmt: skip
    if width is None:
        m.scales[0] = 1e-12
    y = m(Q)
    s = 0.02 * y + 1e-3 * y[-1]
    return y + np.random.default_rng(1).normal(0, s), s


@pytest.fixture(scope="module")
def mono_file(tmp_path_factory):
    reference.register()
    fn = tmp_path_factory.mktemp("res") / "mono.dat"
    np.savetxt(fn, np.column_stack([Q, *curve(), DQ]))
    reference.unregister()
    return str(fn)


@pytest.fixture(scope="module")
def smeared(mono_file):
    reference.register()
    r = scout.search(mono_file, **FAST)
    reference.unregister()
    return r


def test_the_dq_column_is_used(smeared):
    r = smeared
    assert r.best.label == "sphere" and 0.5 < r.best.chi2_red < 1.4 and r.best.weight > 0.99
    assert r.best.parameters["0.ff.R"] == pytest.approx(60.0, rel=2e-3)
    assert isinstance(r.resolution, PointResolution) and "median" in r.data["resolution"]
    assert "q resolution: sigma_q/q = 4.0" in r.text()


def test_without_it_the_smearing_becomes_a_size_distribution(mono_file):
    r = scout.search(mono_file, resolution=None, **FAST)
    assert r.best.label == "sphere + LogNorm" and r.best.chi2_red < 1.5
    assert r.best.parameters["0.sd.s"] == pytest.approx(0.042, abs=0.005)
    assert any("narrow size distribution" in n for n in r.notes) and r.resolution is None
    assert r.data["resolution"] == "not used (the data have dq values)"


def test_a_real_size_distribution_keeps_its_width():
    r = scout.search((Q, *curve(width=0.10), DQ), **FAST)
    assert r.best.label == "sphere + LogNorm" and r.best.parameters["0.sd.s"] == pytest.approx(0.10, abs=0.004)
    assert not any("narrow size distribution" in n for n in r.notes)


def test_constant_width_fwhm_and_objects():
    """The same resolution, given in four ways."""
    I, s = curve(dq=0.05 * Q)
    ref = scout.search((Q, I, s, 0.05 * Q), **FAST).best
    assert ref.label == "sphere"
    for data, kw in (((Q, I, s), {"resolution": 0.05}), ((Q, I, s, 2.35482 * 0.05 * Q), {"resolution_fwhm": True}),
                     ((Q, I, s), {"resolution": PointResolution(0.05, size=60.0)})):  # fmt: skip
        b = scout.search(data, **FAST, **kw).best
        assert b.label == "sphere" and b.parameters["0.ff.R"] == pytest.approx(ref.parameters["0.ff.R"], rel=1e-3)
    for bad in ("column", 0.0, 7):
        with pytest.raises(ValueError, match="resolution"):
            scout.search((Q, I, s), resolution=bad, **FAST)


def test_q_range_and_order_of_the_points(smeared, mono_file):
    """dq stays with its point when the data are cut or not sorted."""
    a = np.loadtxt(mono_file)[::-1]
    r = scout.search(tuple(a.T), q_range=(0.0, 0.2), **FAST)
    np.testing.assert_allclose(r.resolution.dq, DQ[Q <= 0.2], rtol=1e-6)
    assert r.best.label == "sphere" and r.best.parameters["0.ff.R"] == pytest.approx(60.0, rel=3e-3)


def test_model_and_protocol_keep_the_resolution(smeared, tmp_path):
    r = smeared
    reference.register()
    np.testing.assert_allclose(r.model(0)(Q), r.best.I_fit, rtol=1e-9)
    assert r.model(0)(np.linspace(0.01, 0.25, 33)).shape == (33,)                  # dq interpolated
    r.save(str(tmp_path / "p.json"))
    again = result_from_dict(json.loads((tmp_path / "p.json").read_text(encoding="utf-8")))
    np.testing.assert_allclose(again.model(0)(Q), r.best.I_fit, rtol=1e-9)
    assert again.options.resolution == "auto" and again.data["resolution"] == r.data["resolution"]


def test_store_tells_resolutions_apart(mono_file, tmp_path):
    """Fits are reused only with the same dq values, also for the resolution objects of a script (until 2026-12-25 the
    key held no dq values)."""
    I, s = curve()
    kw = {**FAST, "distributions": [], "store": str(tmp_path / "store")}
    first = scout.search(mono_file, **kw)
    assert not first.best.stored and scout.search(mono_file, **kw).best.stored
    assert not scout.search(mono_file, resolution=None, **kw).best.stored
    a = scout.search((Q, I, s), resolution=Resolution(DQ), **kw).best
    b = scout.search((Q, I, s), resolution=Resolution(2 * DQ), **kw).best
    assert not a.stored and not b.stored and b.chi2 != pytest.approx(a.chi2, rel=0.01)
    assert scout.search((Q, I, s), resolution=Resolution(DQ), **kw).best.stored
    st = ResultStore(str(tmp_path / "store"))
    did = first.store["data_id"]
    run = st.load_run(did, first.store["run"])
    np.testing.assert_allclose(run.model(0)(Q), first.best.I_fit, rtol=1e-9)
    assert np.loadtxt(tmp_path / "store" / "data" / did / "data.dat").shape == (Q.size, 4)


def test_a_stored_search_from_before_has_no_resolution(smeared):
    """Runs written until 2026-12-25 were fitted without smearing: their models stay as they were."""
    d = json.loads(json.dumps(smeared.as_dict()))
    del d["resolution"], d["data"]["resolution"], d["options"]["resolution_fwhm"]
    d["options"]["resolution"] = None
    r = result_from_dict(d)
    reference.register()
    assert r.resolution is None and r.options.resolution is None and r.model(0).resolution is None
    assert "q resolution: not used" in r.text()


def test_worker_processes(smeared, mono_file):
    r = scout.search(mono_file, jobs=2, **FAST)
    assert r.best.chi2 == pytest.approx(smeared.best.chi2, rel=1e-9)


def test_command_line(mono_file, capsys):
    from pysasfit.scout.cli import _resolution, main

    assert [_resolution(t) for t in ("auto", "none", "0.05", "5%")] == ["auto", None, 0.05, 0.05]
    fast = [mono_file, "--reference", "--forms", "sphere", "--no-distribution", "--sq", "never", "--starts", "3",
            "--max-starts", "3"]  # fmt: skip
    assert main([mono_file, "--features"]) == 0
    assert "q resolution: sigma_q/q = 4.0" in capsys.readouterr().out
    assert main([*fast, "--resolution", "4%"]) == 0
    assert "q resolution: sigma_q/q = 4 % (constant)" in capsys.readouterr().out
    assert main([*fast, "--resolution", "none"]) == 0
    assert "q resolution: not used (the data have dq values)" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        main([*fast, "--resolution", "500%"])
