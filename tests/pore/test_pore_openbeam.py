"""pyPOREsas: single scattering from simulated runs without beam stop (neutron by neutron)."""
import numpy as np
import pytest

from pysasfit.pore import Options, analyse, merge_runs, open_beam
from pysasfit.pore.msas import multiple_scattering_curve, single_scattering
from pysasfit.pore.series import _db

LAM, T = 0.6, 0.1
K0 = 2 * np.pi / LAM
SB, DQ, N = 0.0177, 0.0098, 128
BG = 0.004 / N**2


def _run(n, rng, layers, trans):
    """Counts of ``n`` neutrons behind layers (tau, a) with the scattering law q/(1 + q²a²)²."""
    m = rng.binomial(n, trans)
    x, y = rng.normal(0, SB, m), rng.normal(0, SB, m)
    for tau, a in layers:
        k = rng.poisson(tau, m)
        for s in range(1, k.max() + 1):
            i = np.flatnonzero(k >= s)
            u, p = rng.random(i.size), 2 * np.pi * rng.random(i.size)
            q = np.sqrt(u / (1 - u)) / a
            x[i] += q * np.cos(p)
            y[i] += q * np.sin(p)
    e = (np.arange(N + 1) - N / 2) * DQ
    return np.histogram2d(y, x, [e, e])[0] + rng.poisson(n * BG, (N, N))


@pytest.fixture(scope="module")
def grid():
    ax = (np.arange(N) - N / 2 + 0.5) * DQ
    return np.hypot(*np.meshgrid(ax, ax)).ravel()


@pytest.mark.parametrize("tau", [0.5, 2.0])
def test_single_scattering_with_a_broad_beam(grid, tau):
    rng = np.random.default_rng(2)
    a, cont, n1, n2 = 30.0, (0.05, 3.0), 2_000_000, 8_000_000
    runs = [[_run(n, rng, lay, t).ravel() for n in (n1, n2)] for lay, t in (((cont, (tau, a)), 0.57), ((cont,), 0.95))]
    (s, ds), (c, dc) = (merge_runs(grid, (r[0], n1, BG), (r[1], n2, BG), 0.07) for r in runs)
    ob = open_beam(grid, s, ds, c, dc, DQ, LAM, T)
    assert ob.T == pytest.approx(0.60, abs=0.004)
    assert ob.tau_seen == pytest.approx(tau, abs=0.04 + 0.03 * tau)          # structures much smaller than r_max
    A = tau / (LAM**2 * T * 2 * a)
    m = (ob.q > 0.025) & (ob.q < 0.15)                          # partly inside the direct beam
    assert np.median(ob.I[m] / (A * _db(ob.q[m], a))) == pytest.approx(1, abs=0.06)
    o = Options(model="single", rho_solid=3.47, scan=False, q_porod=0.3)
    assert analyse([ob.curve(0.0)], o).invariants[0].value / (2 * np.pi**2 * A) == pytest.approx(1, abs=0.08)


def test_hidden_scattering_is_counted_as_unscattered():
    """First point far above 1/size: a constant intensity below it would mean more than 100 % scattering."""
    from pysasfit.pore import Curve
    q, a, tau = np.geomspace(0.07, 2, 80), 60.0, 1.0
    k = np.geomspace(1e-4, 60, 500)
    A = tau / (LAM**2 * T * 2 * a)
    I = multiple_scattering_curve(q, k, A * _db(k, a), LAM, T, "incident")[0]
    with pytest.raises(ValueError, match="normalisation"):
        single_scattering(q, 60 * I, LAM, T, "incident")
    c = [Curve(q, 3 * I, 0.02 * I, 0.0, "x", 0.0)]
    o = Options(model="single", rho_solid=3.47, scan=False, wavelength=LAM, thickness=T, ms_correct=True, ms_norm="incident")
    r = analyse(c, o)
    assert 0 < r.tau[0] < 6
    y = analyse([Curve(q, I, 0.02 * I, 0.0, "x", 0.0)], o).single[0][1]
    m = (q > 0.25) & (q < 0.8)                                  # near the first point up to 20 % remain
    assert np.allclose(y[m] / (A * _db(q[m], a)), 1, atol=0.06)
