"""Multiple scattering and SESANS of textured samples: core (random walk as an independent check) and its use in pyPOREsas."""
from dataclasses import replace

import numpy as np
import pytest
from scipy.special import k1

from pysasfit.core import ms2d
from pysasfit.pore import (
    Sesans,
    SesansSet,
    analyse,
    load_series,
    save_series,
    simulated_texture,
    simulated_texture_sesans,
)
from pysasfit.pore.msas import multiple_scattering_curve

A, S, AXIS = 20.0, 3.0, 25.0                                  # correlation length, stretch, direction of the long axis
LAM, T = 0.6, 0.1


def pattern(q, psi, tau, a=A, s=S):
    """Exponential correlation exp(-r/a) stretched by s along AXIS."""
    x = psi - np.radians(AXIS)
    u2 = (a * q) ** 2 * ((s * np.cos(x)) ** 2 + np.sin(x) ** 2)
    return tau / (LAM**2 * T) * s * 4 * np.pi * a**2 / (1 + u2) ** 2


def shape(d, chi, a=A, s=S):
    """phi/tau for a shift d along chi [deg]."""
    x = np.radians(np.asarray(chi) - AXIS)
    z = np.maximum(d / a * np.sqrt((np.cos(x) / s) ** 2 + np.sin(x) ** 2), 1e-9)
    return z * k1(z)


def walk(tau, n, a=A, s=S, seed=1):
    """q of neutrons after a Poisson distributed number of scattering events (random walk, no transform)."""
    rng = np.random.default_rng(seed)
    N = rng.poisson(tau, n)
    q = np.zeros((n, 2))
    for j in range(1, N.max() + 1):
        i = np.flatnonzero(N >= j)
        w = rng.random(i.size)
        u, p = np.sqrt(w / (1 - w)) / a, 2 * np.pi * rng.random(i.size)
        x, y = u * np.cos(p) / s, u * np.sin(p)
        t = np.radians(AXIS)
        q[i, 0] += x * np.cos(t) - y * np.sin(t)
        q[i, 1] += x * np.sin(t) + y * np.cos(t)
    return N, q


GRID = ms2d.log_grid(0.003, 1.0)


@pytest.fixture(scope="module")
def field():
    return lambda tau, n=64: pattern(GRID[:, None], ms2d.psi_grid(n)[None], tau)


# ------------------------------------------------------------------------------------------------ core
def test_transform_against_closed_form(field):
    r, F, F0 = ms2d._forward(GRID, field(1.0))
    m = (r > 0.5) & (r < 500)
    ref = shape(r[m, None], np.degrees(ms2d.psi_grid(64))[None])
    assert LAM**2 * T * F0 == pytest.approx(1, abs=1e-6)
    assert np.abs(LAM**2 * T * F[m] - ref).max() < 2e-4


@pytest.mark.parametrize("norm", ms2d.NORMS)
@pytest.mark.parametrize("tau", [0.3, 1.0, 3.0])
def test_correction_inverts_the_forward_model(field, norm, tau):
    I = field(tau)
    y, t = ms2d.multiple_pattern(GRID, I, LAM, T, norm)
    D, c, t2, clipped = ms2d.single_pattern(GRID, y, LAM, T, norm)
    m = (GRID > 0.003) & (GRID < 1.0)
    assert t == pytest.approx(tau, rel=1e-5) and t2 == pytest.approx(tau, rel=1e-3) and clipped == 0
    assert np.abs((y / c - D - I)[m] / I[m].mean(1)[:, None]).max() < 2e-3 * tau


def test_isotropic_limit_is_the_one_dimensional_formula():
    I = pattern(GRID, 0.0, 1.0, s=1.0)
    y, _t = ms2d.multiple_pattern(GRID, np.repeat(I[:, None], 8, 1), LAM, T)
    q = np.geomspace(0.004, 0.8, 20)
    k = np.geomspace(1e-4, 30, 400)
    ref, _t = multiple_scattering_curve(q, k, pattern(k, 0.0, 1.0, s=1.0), LAM, T)
    assert np.interp(np.log(q), np.log(GRID), y[:, 3]) == pytest.approx(ref, rel=3e-3)


@pytest.mark.parametrize("tau", [0.5, 2.0])
def test_multiple_pattern_against_random_walk(field, tau):
    n = 4_000_000
    N, q = walk(tau, n)
    q = q[N > 0]
    y, _t = ms2d.multiple_pattern(GRID, field(tau), LAM, T, "incident")
    r, p = np.hypot(*q.T), np.arctan2(q[:, 1], q[:, 0]) % np.pi
    e = np.geomspace(0.005, 0.3, 13)
    a = np.linspace(0, np.pi, 13)
    H = np.histogram2d(r, p, [e, a])[0]
    # model: lambda^2 t/(2 pi)^2 int I d^2q over the cell, both halves of the detector
    g = np.linspace(0, 1, 9)
    M = np.empty(H.shape)
    for i in range(12):
        lq = np.log(e[i]) + g * np.log(e[i + 1] / e[i])
        for j in range(12):
            w = a[j] + g * (a[j + 1] - a[j])
            v = ms2d.at(GRID, y, np.exp(lq)[:, None], w[None, :]) * np.exp(2 * lq)[:, None]
            M[i, j] = np.trapezoid(np.trapezoid(v, w, axis=1), lq)
    M *= 2 * n * LAM**2 * T / (2 * np.pi) ** 2
    z = (H - M) / np.sqrt(M + (0.003 * M) ** 2)
    assert np.mean(z**2) < 1.5 and np.abs(z).max() < 5


def test_sesans_against_random_walk(field):
    d = np.array([5.0, 20.0, 60.0, 200.0, 1000.0])
    tau = 1.5
    I = field(tau)
    _N, q = walk(tau, 2_000_000)
    kk = 2 * np.pi / LAM
    blur = ms2d.EDGE * np.random.default_rng(2).uniform(-1, 1, q.shape)      # position in the beam over half the detector
    for chi in (AXIS, AXIS + 30, AXIS + 90):
        t = np.radians(chi)
        al, ac = q @ [np.cos(t), np.sin(t)], q @ [-np.sin(t), np.cos(t)]
        P = np.exp(ms2d.sesans_log_p(GRID, I, d, chi, LAM, T))
        assert P == pytest.approx(np.exp(tau * (shape(d, chi) - 1)), abs=2e-4)
        assert P == pytest.approx(np.cos(al[:, None] * d).mean(0), abs=3e-3)
        acc = (4e-3, 2e-3)                                     # small detector: many neutrons miss it
        m = np.all(np.abs(np.column_stack([al, ac]) / (kk * np.sin(acc)) + blur) < 1, axis=1)
        m0, far = ms2d.sesans_missed(GRID, I, d, chi, LAM, T, acc)
        assert m.mean() < 0.97 and m0 == pytest.approx(1 - m.mean(), abs=2e-3)
        assert far == pytest.approx(np.mean(~m[:, None] * np.cos(al[:, None] * d), axis=0), abs=2e-3)
        P = ms2d.sesans_polarisation(GRID, I, d, chi, LAM, T, acc)
        assert P == pytest.approx(np.cos(al[m, None] * d).mean(0), abs=4e-3)


def test_errors(field):
    with pytest.raises(ValueError, match="logarithmic"):
        ms2d.transform(np.linspace(1, 2, 10), np.ones((10, 4)))
    with pytest.raises(ValueError, match="normalisation"):
        ms2d.multiple_pattern(GRID, field(1.0), LAM, T, "x")
    with pytest.raises(ValueError, match="neutrons would be scattered"):
        ms2d.single_pattern(GRID, field(1.5), LAM, T, "incident")


# ------------------------------------------------------------------------------------------------ pyPOREsas
def _single(tau, norm="transmission", size=20.0, **kw):
    curves, o = simulated_texture_sesans(tau=tau, norm=norm, size=size, **kw)
    curves[0].sesans = None
    return curves, o


@pytest.mark.parametrize("norm", ms2d.NORMS)
@pytest.mark.parametrize("tau", [0.3, 1.5])
def test_porosity_of_an_oriented_sample(norm, tau):
    curves, o = _single(tau, norm)
    r = analyse(curves, o)
    assert r.phi_open == pytest.approx(0.30, abs=0.012)
    assert r.tau[0] == pytest.approx(tau, rel=0.05)
    u = analyse(curves, replace(o, ms_correct=False))
    assert abs(u.phi_open - 0.30) > 0.025
    # the components are those of the single scattering too
    one, _o = _single(tau, norm, multiple=False)
    t, x = r.curves[0].texture, analyse(one, replace(o, ms_correct=False)).curves[0].texture
    m = r.curves[0].q < 0.3
    assert (t.Il[m, 1] / t.Il[m, 0]) == pytest.approx(x.Il[m, 1] / x.Il[m, 0], abs=0.12)
    assert "corrected for multiple scattering" in r.report()


def test_contrast_series_of_patterns_with_correction():
    curves, o = simulated_texture()
    o = replace(o, thickness=0.05, wavelength=0.6)
    a, b = analyse(curves, o), analyse(curves, replace(o, ms_correct=True))
    assert b.phi_open < a.phi_open and max(b.tau) < 0.3


@pytest.mark.parametrize("multiple", [False, True])
def test_directional_sesans_fills_the_low_q_part(multiple, tmp_path):
    curves, o = simulated_texture_sesans(multiple=multiple)
    r = analyse(curves, o)
    true = 0.21 * (6.36 - 3.47) ** 2
    assert r.variance[0] == pytest.approx(true, rel=0.03)
    s = r.sesans[0]
    assert s["tau"][0] == pytest.approx(1.0, abs=0.03) and s["saturated"] and s["scale"] == pytest.approx(1, abs=0.06)
    if multiple:
        assert r.tau[0] == pytest.approx(1.0, abs=0.04)
    assert "0°, 30°, 60°, 90° to the axis" in r.report()
    p = save_series(tmp_path / "x.pores", curves, o)
    c2, o2 = load_series(p)
    assert isinstance(c2[0].sesans, SesansSet) and [x.angle for x in c2[0].sesans.sets] == [30, 60, 90, 120]
    assert analyse(c2, o2).phi_open == pytest.approx(r.phi_open, rel=2e-3)
    curves[0].sesans = None
    assert abs(analyse(curves, o).variance[0] / true - 1) > 0.06


def test_sesans_set_needs_directions():
    curves, _o = simulated_texture_sesans()
    z = curves[0].sesans.sets
    with pytest.raises(ValueError, match="two different angles"):
        SesansSet(z[:1], 30.0).plateau()
    with pytest.raises(ValueError, match="direction"):
        SesansSet([replace(z[0], angle=None)], 30.0).theta()
    with pytest.raises(ValueError, match="axis"):
        SesansSet(z).theta()
    iso = [Sesans(s.delta, z[3].G, s.dG, angle=s.angle) for s in z]          # the same curve in all directions
    q = np.geomspace(0.005, 0.02, 5)
    orders, Il = SesansSet(iso, 30.0).harmonics(q)
    assert list(orders) == [0, 2, 4, 6] and np.abs(Il[:, 1:]).max() < 0.12 * Il[:, 0].min()
    assert SesansSet(iso, 30.0).intensity(q)[0] == pytest.approx(z[3].intensity(q)[0], rel=0.05)
