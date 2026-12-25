"""pyPOREsas: invariants, porosity from one, two and more contrasts, 3D model, series files."""
import numpy as np
import pytest

from pysasfit.pore import Curve, Options, analyse, d2o_sld, example_path, invariant, load_series, save_series
from pysasfit.pore import multiple_scattering, simulated_series
from pysasfit.pore.model3d import CLOSED, OPEN, build, partials


def _db(q, a, V):
    """Debye-Bueche curve in 1/cm with <drho²> = V [1e20 cm^-4]."""
    return 0.1 * 8 * np.pi * a**3 * V / (1 + (q * a) ** 2) ** 2


def test_invariant_of_an_exact_curve():
    q = np.geomspace(1e-3, 5, 1500)
    for b, bkg in ((0.3, None), (0.3, 0.3), (0.0, 0.0)):
        I = _db(q, 10.0, 1.8) + b
        v = invariant(q, I, 0.01 * I, 2.0, bkg)
        assert v.variance == pytest.approx(1.8, rel=2e-3)
        assert v.background == pytest.approx(b, abs=1e-3)
    # S/V = phi (1-phi)/a for exp(-r/a): K = 0.1 8 pi V/a
    assert v.porod == pytest.approx(0.8 * np.pi * 1.8 / 10, rel=5e-3)


@pytest.mark.parametrize("bkg", [None, 0.1])
def test_invariant_error(bkg):
    q = np.linspace(0.02, 2, 100)
    I = _db(q, 10.0, 2.0) + 0.1
    s = 0.03 * I
    rng = np.random.default_rng(1)
    v = [invariant(q, I + rng.normal(0, s), s, 1.0, bkg) for _ in range(2000)]
    assert np.std([x.value for x in v]) == pytest.approx(v[0].sigma, rel=0.06)


def test_too_few_porod_points():
    q = np.linspace(0.1, 1, 20)
    with pytest.raises(ValueError, match="Porod"):
        invariant(q, 1 / q, 0.1 / q, 0.95)


@pytest.mark.parametrize("po, pc", [(0.30, 0.05), (0.12, 0.10), (0.42, 0.02)])
def test_open_and_closed_porosity(po, pc):
    r = analyse(simulated_series(po, pc, noise=0), Options(scan=False, scale_error=0))
    assert r.model == "closed"
    assert r.phi_open == pytest.approx(po, abs=0.004) and r.phi_closed == pytest.approx(pc, abs=0.002)
    assert r.rho_solid == pytest.approx(3.47, abs=0.03)
    assert r.parabola(r.rho) == pytest.approx(r.variance, rel=0.02)


def test_errors_cover_the_noise_and_the_scale():
    v = [analyse(simulated_series(seed=i), Options(scan=False, scale_error=0), n_mc=300) for i in range(40)]
    x, e = np.array([a.phi_open for a in v]), np.array([a.errors["phi_open"]["statistics"] for a in v])
    assert 0.6 < np.std(x) / np.median(e) < 1.6
    c = simulated_series(noise=0)
    a = analyse(c, Options(scan=False, scale_error=0.05))
    for k in c:
        k.I, k.dI = 1.05 * k.I, 1.05 * k.dI
    b = analyse(c, Options(scan=False, scale_error=0))
    assert abs(b.phi_open - a.phi_open) <= a.errors["phi_open"]["scale"] * 1.001
    assert a.errors["phi_open"]["scale"] > 0.01


def test_majority_phase_and_two_contrasts():
    c = [k for k in simulated_series(0.7, 0.0, noise=0) if k.name in ("0 % D2O", "100 % D2O")]
    r = analyse(c, Options(solid_majority=False, scan=False))
    assert r.model == "open" and r.phi_open == pytest.approx(0.7, abs=0.004)
    assert r.rho_solid == pytest.approx(3.47, abs=0.02)
    assert analyse(c, Options(scan=False)).phi_open == pytest.approx(0.3, abs=0.004)


def test_known_matrix_and_model_checks():
    c = simulated_series(0.25, 0.0, noise=0)
    r = analyse(c[-1:], Options(rho_solid=3.47, scan=False))
    assert r.model == "single" and r.phi_open == pytest.approx(0.25, abs=0.003)
    with pytest.raises(ValueError, match="at least 3"):
        analyse(c[:2], Options(model="closed"))
    with pytest.raises(ValueError, match="both sides"):
        analyse(c[-2:], Options(model="open"))
    with pytest.raises(ValueError, match="no curve"):
        analyse([])


def test_warnings():
    c = simulated_series(noise=0)
    r = analyse(c, Options(thickness=1.0))
    assert any("multiple scattering" in w for w in r.warnings)
    q = np.geomspace(0.02, 4, 100)
    assert multiple_scattering(q, _db(q, 5, 1), 1.2, 0.1) == pytest.approx(4 * multiple_scattering(q, _db(q, 5, 1), 0.6, 0.1))
    for k in c:                                   # absolute scale far too high: phi(1-phi) > 1/4
        k.I, k.dI = 1.5 * k.I, 1.5 * k.dI
    r = analyse(c)
    assert r.phi_open == 0.5 and any("1/4" in w for w in r.warnings)


def test_partials_separate_the_closed_pores():
    r = analyse(simulated_series(noise=0), Options(scan=False))
    p = partials(r)
    x = 0.05 / 0.7
    m = p.q < 1
    cc = 10 * (_db(p.q, 6.0, 0.21 * x**2) + _db(p.q, 2.5, 0.7 * x * (1 - x)))   # C_cc of the two terms
    assert np.allclose(p.oo[m], 10 * _db(p.q, 6.0, 0.21)[m], rtol=0.03)
    assert np.allclose(p.cc[m], cc[m], rtol=0.06)


@pytest.mark.parametrize("two", [True, False])
def test_structure(two):
    from scipy import ndimage as ndi
    r = analyse(simulated_series(), Options(scan=False))
    s = build(r, n=96, two_fields=two)
    assert s.phi_open == pytest.approx(r.phi_open, abs=1e-3) and s.phi_closed == pytest.approx(r.phi_closed, abs=1e-3)
    if two:
        assert not (ndi.binary_dilation(s.labels == OPEN) & (s.labels == CLOSED)).any()
        for _n, contrast, expected, dev in s.checks:
            assert contrast == pytest.approx(expected, abs=0.15) and dev < 0.35
    assert "connected network" in s.report()


def test_series_file_roundtrip(tmp_path):
    c = simulated_series()[:3]
    c[1].background = 0.1
    c[2].use = False
    p = tmp_path / "a.pores"
    save_series(p, c, Options(model="open", q_porod=0.7))
    d, o = load_series(p)
    assert o.model == "open" and o.q_porod == 0.7
    assert [k.background for k in d] == [None, 0.1, None] and [k.use for k in d] == [True, True, False]
    assert np.allclose(d[0].I, c[0].I) and d[2].rho == pytest.approx(c[2].rho)


def test_curve_without_error_column(tmp_path):
    f = tmp_path / "x.dat"
    np.savetxt(f, np.column_stack([np.linspace(0.01, 0.1, 20), np.linspace(5, 1, 20)]))
    c = Curve.load(f, d2o_sld(1.0), q_scale=10)
    assert c.q[-1] == pytest.approx(1.0) and np.allclose(c.dI, 0.03 * c.I)


@pytest.mark.skipif(example_path() is None, reason="example data are in the source checkout")
def test_porous_glass():
    """CPG20 (mercury porosity 0.314, pore size 16 nm), digitised from Dahl et al. 2024."""
    r = analyse(*load_series(example_path()))
    assert r.model == "open" and 0.22 < r.phi_open < 0.33 and 3.4 < r.rho_solid < 4.0
    assert abs(r.phi_open - 0.314) < 1.3 * r.errors["phi_open"]["total"]
    assert 14 < r.specific_surface()[1] < 21
    # invariants in the units of the paper (8 pi³ <drho²>, 1e-9 Å^-4): 0.311 for D2O, 0.65 ... 0.98 for air
    q = r.variance * 8 * np.pi**3 * 1e-3
    assert q[1] == pytest.approx(0.311, rel=0.02) and 0.62 < q[0] < 0.98
    s = build(r, n=128, phi_open=0.31)
    assert all(dev < 0.15 for *_x, dev in s.checks)
