"""pyPOREsas: multiple-scattering correction, SESANS below the first point, two-dimensional patterns of oriented pores."""
from dataclasses import replace

import numpy as np
import pytest

from pysasfit.pore import (
    Curve,
    Sesans,
    analyse,
    load_series,
    save_series,
    simulated_coarse_pores,
    simulated_multiple_scattering,
    simulated_texture,
)
from pysasfit.pore.model3d import CLOSED, build, partials
from pysasfit.pore.msas import NORMS, multiple_scattering_curve, single_scattering, tau_from_measured
from pysasfit.pore.series import _db
from pysasfit.pore.texture import components

A0, LAM, T = 20.0, 0.6, 0.12


def write_ses(path, s, lam=5.0, t=0.1):
    """SasView .ses file (lengths in Å)."""
    G, dG = s.G / 100, s.dG / 100                              # nm^-2 -> Å^-2
    rows = np.column_stack([10 * s.delta, G, dG, 0 * G + 1, 0 * G + lam])
    with open(path, "w") as fh:
        fh.write(f"FileFormatVersion 1.0\nThickness {t}\nThickness_unit cm\nTheta_zmax 0.1\nTheta_zmax_unit radians\n"
                 "SpinEchoLength_unit A\nDepolarisation_unit A-2 cm-1\nWavelength_unit A\n\nBEGIN_DATA\n"
                 "SpinEchoLength Depolarisation Depolarisation_error SpinEchoLength_error Wavelength\n")
        np.savetxt(fh, rows, fmt="%.8g")
    return str(path)


def _amp(tau):
    return tau / (LAM**2 * T * 2 * A0)                          # G(0) = 2 A a for A exp(-r/a)


# ---------------------------------------------------------------------------------- multiple scattering
@pytest.mark.parametrize("norm", list(NORMS))
@pytest.mark.parametrize("tau", [0.1, 0.5, 1.5])
def test_single_scattering_recovered(norm, tau):
    from pysasfit.core.hankel import MSASTransform
    q = np.geomspace(0.01, 2, 120)
    m = MSASTransform(T, LAM, norm)
    k = m.weights(q)[0]
    A = _amp(tau)
    meas = m.multiple(q, A * _db(k, A0), A * _db(q, A0))
    I, t, J, _info = single_scattering(q, meas, LAM, T, norm)
    assert t == pytest.approx(tau, rel=3e-3)
    assert np.allclose(I, A * _db(q, A0), rtol=0.012)
    d = np.zeros(q.size)
    d[40] = 1e-4 * meas[40]
    num = (single_scattering(q, meas + d, LAM, T, norm)[0] - I) / d[40]
    assert np.allclose(num, J[:, 40], atol=1e-4 * np.abs(num).max())


def test_against_a_random_walk():
    """Neutrons with Poisson-distributed numbers of scattering events: no Hankel transform involved."""
    rng = np.random.default_rng(1)
    n, tau = 2_000_000, 0.8
    k = rng.poisson(tau, n)
    x, y = np.zeros(n), np.zeros(n)
    for s in range(1, k.max() + 1):
        m = np.flatnonzero(k >= s)
        u, p = rng.random(m.size), 2 * np.pi * rng.random(m.size)
        q = np.sqrt(u / (1 - u)) / A0                           # q/(1 + q²a²)²
        x[m] += q * np.cos(p)
        y[m] += q * np.sin(p)
    e = np.geomspace(0.008, 0.4, 25)
    I = np.histogram(np.hypot(x, y)[k > 0], e)[0] / n / (T * np.pi * np.diff(e**2) * (LAM / 2 / np.pi) ** 2)
    qc = np.sqrt((e[1:] ** 2 + e[:-1] ** 2) / 2)
    kk = np.geomspace(1e-4, 60, 400)
    model, t = multiple_scattering_curve(qc, kk, _amp(tau) * _db(kk, A0), LAM, T, "incident")
    assert t == pytest.approx(tau, rel=5e-3) and np.allclose(I / model, 1, atol=0.05)


def test_impossible_scattering_is_refused():
    assert tau_from_measured(1.2, "incident") == np.inf
    assert tau_from_measured(1.2, "transmission") == pytest.approx(np.log(2.2))
    q = np.geomspace(0.01, 2, 60)
    with pytest.raises(ValueError, match="normalisation"):
        single_scattering(q, _amp(1.2) * _db(q, A0), LAM, T, "incident")


@pytest.mark.parametrize("norm", list(NORMS))
def test_porosity_with_multiple_scattering(norm):
    c, o = simulated_multiple_scattering(norm=norm)
    r = analyse(c, o)
    assert r.phi_open == pytest.approx(0.35, abs=0.01) and r.rho_solid == pytest.approx(3.47, abs=0.02)
    assert r.alternative[0] != norm and abs(r.alternative[1][0] - 0.35) > 0.05
    off = analyse(c, replace(o, ms_correct=False))
    assert abs(off.phi_open - 0.35) > 0.05 and any("multiple scattering" in w for w in off.warnings)
    assert off.tau[0] == pytest.approx(r.tau[0], rel=0.02)      # tau does not need the correction
    assert "corrected for multiple scattering" in r.report()


def test_error_of_the_corrected_invariant():
    c, o = simulated_multiple_scattering(noise=0)
    c = [replace(x, dI=0.03 * x.I) for x in c]
    rng = np.random.default_rng(3)
    o = replace(o, scan=False, scale_error=0)
    v = [analyse([replace(x, I=x.I + rng.normal(0, x.dI)) for x in c], o, n_mc=5).variance for _ in range(150)]
    assert np.allclose(np.std(v, axis=0), analyse(c, o, n_mc=5).variance_sigma, rtol=0.25)


# ---------------------------------------------------------------------------------- SESANS
def test_sesans_quantities():
    c, _o = simulated_coarse_pores(noise=0)
    s = c[0].sesans
    A = 0.1 * 0.3 * 0.7 * 3.47**2
    assert s.saturated and s.plateau()[0] == pytest.approx(2 * A * 400, rel=0.02)
    q = np.array([5e-4, 1e-3, 2e-3, 4e-3])
    assert np.allclose(s.intensity(q)[0], A * _db(q, 400.0), rtol=0.12)


@pytest.mark.parametrize("multiple", [False, True])
def test_low_q_from_sesans(multiple):
    c, o = simulated_coarse_pores(multiple=multiple)
    r = analyse(c, o)
    assert abs(r.phi_open - 0.30) < 0.02 and 0.3 < r.invariants[0].low_fraction < 0.45
    without = analyse([replace(x, sesans=None) for x in c], o)
    assert abs(without.phi_open - 0.30) > 0.04
    assert r.sesans[0]["tau"][0] == pytest.approx(1.01, abs=0.05)
    if multiple:
        assert r.tau[0] == pytest.approx(r.sesans[0]["tau"][0], rel=0.05)


def test_gap_between_sesans_and_curve_warns():
    c, o = simulated_coarse_pores(multiple=False)
    for x in c:
        s = x.sesans
        m = s.delta > 800
        x.sesans = Sesans(s.delta[m], s.G[m], s.dG[m], s.name)
    assert any("needed: below 625 nm" in w for w in analyse(c, replace(o, ms_correct=False)).warnings)


def test_sesans_without_plateau_warns():
    c, o = simulated_coarse_pores(size=2500.0, multiple=False)
    assert any("no plateau" in w for w in analyse(c, o).warnings)


# ---------------------------------------------------------------------------------- texture
@pytest.mark.parametrize("stretch", [3.0, 1 / 3])
def test_average_over_all_directions(stretch):
    c, _o = simulated_texture(stretch_open=stretch, phi_closed=0, background=0, noise=1e-6, d2o=(1,))
    q, t = components(c[0].pattern, 30.0)
    mu, w = np.polynomial.legendre.leggauss(300)
    mu, w = (mu + 1) / 2, w / 2
    ex = np.array([np.sum(w * stretch * _db(x * np.sqrt((stretch * mu) ** 2 + 1 - mu**2), 6.0)) for x in q])
    ex *= 0.1 * 0.21 * (6.36 - 3.47) ** 2
    m = lambda y: np.trapezoid(q**2 * y, q)  # noqa: E731
    assert m(t.Il[:, 0]) == pytest.approx(m(ex), rel=0.01)
    assert abs(m(t.ring) / m(ex) - 1) > 0.15 and t.asymmetry < 0.02


def test_porosity_of_oriented_pores():
    c, o = simulated_texture()
    r = analyse(c, o)
    assert r.axis == pytest.approx(30, abs=0.5)
    assert r.phi_open == pytest.approx(0.30, abs=0.012) and r.phi_closed == pytest.approx(0.05, abs=0.006)
    ring = analyse([Curve(x.q, x.I, x.dI, x.rho, x.name) for x in c], o)
    assert ring.phi_open < 0.2
    wrong = analyse(c, replace(o, texture="layer"))
    assert wrong.axis == pytest.approx(120, abs=0.5) and abs(wrong.phi_open - 0.3) > 0.05
    assert any("direction of the axis" in w for w in r.warnings)


def test_tilted_texture_is_noticed():
    """Two populations with different axes: no mirror symmetry about a common axis."""
    a, o = simulated_texture(axis=0.0, phi_closed=0, d2o=(1,), noise=0.01)
    b, _o = simulated_texture(axis=50.0, phi_closed=0, d2o=(1,), noise=0.01, size_open=12.0)
    p = a[0].pattern
    p.I = p.I + b[0].pattern.I
    r = analyse([Curve.from_pattern(p, 6.36)], o)
    assert any("not symmetric" in w for w in r.warnings)


def test_partials_and_oriented_structure():
    c, o = simulated_texture(stretch_open=3.0, stretch_closed=1.0)
    r = analyse(c, o)
    p = partials(r)
    i = np.argmin(np.abs(p.q - 0.15))
    assert p.direction("oo", 1.0)[i] / p.direction("oo", 0.0)[i] < 0.25          # long open pores
    j = np.argmin(np.abs(p.q - 0.4))
    assert p.direction("cc", 1.0)[j] / p.direction("cc", 0.0)[j] == pytest.approx(1, abs=0.25)   # round closed pores
    s = build(r, n=96)
    x, y, z = s.chords()
    assert s.oriented and 2 * x / (y + z) > 1.7 and y == pytest.approx(z, rel=0.15)
    x, y, z = s.chords(CLOSED)
    assert 2 * x / (y + z) == pytest.approx(1, abs=0.25)
    assert "along the axis" in s.report()


# ---------------------------------------------------------------------------------- files
def test_series_files(tmp_path):
    for f in (simulated_coarse_pores, lambda: simulated_texture(d2o=(0, 1), pixels=64)):
        c, o = f()
        p = save_series(str(tmp_path / "a.pores"), c, o)
        c2, o2 = load_series(p)
        assert o2 == o and [x.name for x in c2] == [x.name for x in c]
        assert (c2[0].sesans is None) == (c[0].sesans is None) and (c2[0].pattern is None) == (c[0].pattern is None)
        assert analyse(c2, o2).phi_open == pytest.approx(analyse(c, o).phi_open, rel=1e-4)


def test_pattern_and_sesans_files(tmp_path):
    c, o = simulated_texture(d2o=(0, 1), pixels=64)
    for x in c:
        p = x.pattern
        np.savetxt(tmp_path / f"{x.rho:.2f}.dat", np.column_stack([p.qx, p.qy, p.I, p.sigma]))
        x2 = Curve.load_2d(str(tmp_path / f"{x.rho:.2f}.dat"), x.rho)
        assert np.allclose(x2.I, x.I, rtol=1e-6)
        x3 = Curve.load_2d(str(tmp_path / f"{x.rho:.2f}.dat"), x.rho, q_scale=10)
        assert np.allclose(x3.q, 10 * x.q)
    s = simulated_coarse_pores(noise=0)[0][0].sesans
    s2 = Sesans.load(write_ses(tmp_path / "coarse.ses", s))
    assert np.allclose(s2.delta, s.delta, rtol=1e-6) and np.allclose(s2.G, s.G, rtol=1e-5)
    s3 = Sesans.load(str(tmp_path / "coarse.ses"), thickness_cm=0.2, delta_unit="nm")
    assert s3.load_options == {"thickness_cm": 0.2, "delta_unit": "nm"} and np.allclose(s3.delta, 10 * s.delta, rtol=1e-6)
