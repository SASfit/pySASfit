"""Polynomial pieces with exact Bessel integrals and Q points chosen for the function (pysasfit.core.hankel_pieces) against closed forms."""
import warnings

import numpy as np
import pytest
from scipy import special
from scipy.integrate import quad

from pysasfit.core import hankel
from pysasfit.core import hankel_pieces as pieces


@pytest.fixture(autouse=True)
def _builtin_defaults():
    hankel.set_defaults(reset=True)
    yield
    hankel.set_defaults(reset=True)


def debye(size):
    """I(Q) of a correlation function exp(-r/size) and 2 pi [G(d) - G(0)]."""
    def G(d):
        u = np.asarray(d, float) / size
        z = np.log(u / 2) + np.euler_gamma
        near = u * u / 2 * (z - 0.5) + u**4 / 16 * (z - 1.25)
        return np.where(u < 0.02, near, u * special.k1(u) - 1) / (2 * size**2)

    return lambda k: 1 / (1 + (k * size) ** 2) ** 2, G


def _projected(xi):
    """G(d)/G(0) - 1 of a sphere, xi = d/diameter, without cancellation for small xi."""
    xi = np.asarray(xi, float)
    s = np.sqrt(np.maximum(1 - xi * xi, 0))
    v = -xi * xi / (1 + s) * (1 + xi * xi / 2) + xi * xi / 2 + 2 * xi * xi * (1 - xi * xi / 4) * np.log(np.maximum(xi, 1e-300) / (1 + s))
    return np.where(xi < 1, v, -1.0)


def spheres(diameter, width, n=1201):
    """Spheres with a normal distribution of sizes; ``width`` 0: one size."""
    u = np.linspace(-4, 4, n) if width else np.zeros(1)
    r = 0.5 * diameter * (1 + width * u)
    w = np.exp(-u * u / 2)
    w = w / w.sum() * (r / r.mean()) ** 6

    def intensity(k):
        x = np.asarray(k, float)[:, None] * r
        with np.errstate(all="ignore"):
            f = np.where(x > 1e-2, 3 * (np.sin(x) - x * np.cos(x)) / x**3, 1 - x * x / 10)
        return f * f @ w

    return intensity, lambda d: sum(wi * 9 / (4 * ri**2) * _projected(np.asarray(d) / (2 * ri)) for wi, ri in zip(w, r))


# --------------------------------------------------------------------------- the integrals
def test_integrals_over_a_cell():
    """k^(n+1) J_n(k x) has the integral k^(n+1) J_(n+1)(k x)/x: from the smallest to very large arguments, whole cells and parts."""
    rng = np.random.default_rng(1)
    m = 400
    a = 10 ** rng.uniform(-3, 1, m)
    b = a * 10 ** rng.uniform(1e-3, 0.33, m)
    x = 10 ** rng.uniform(-4, 3.5, m) / (b - a)
    top = np.where(rng.random(m) < 0.5, b, a + (b - a) * rng.uniform(0.1, 1, m))
    for kernel, n in (("j0", 0), (2, 2), (6, 6)):
        c = np.array([np.polynomial.legendre.poly2leg(np.polynomial.polynomial.polypow([(p + q) / 2, (q - p) / 2], n + 1)) for p, q in zip(a, b)])
        if n + 1 > pieces.DEGREE:                              # as far as the polynomials of a cell go
            M = pieces.moments(x, a, top, a, b, kernel, n + 1)
        else:
            M = pieces.moments(x, a, top, a, b, kernel)[:, :n + 2]
        F = lambda k: k ** (n + 1) * special.jv(n + 1, k * x) / x  # noqa: E731,B023
        size = np.maximum(b ** (n + 1) * (top - a) * np.minimum(1, (b * x) ** n + 0 * x), np.abs(F(top)) + np.abs(F(a)))
        assert np.abs((c * M).sum(1) - (F(top) - F(a))).max() < 1e-9 * size.max()
        assert np.median(np.abs((c * M).sum(1) - (F(top) - F(a))) / size) < 1e-12


def test_kernel_j0_minus_1_for_small_arguments():
    x = np.array([1e-8, 1e-4, 0.3, 0.99, 1.01, 5.0])
    assert np.allclose(pieces.j0m1(x)[:2], [-2.5e-17, -2.5e-9 * (1 - 1.25e-9 / 2)], rtol=1e-12)
    assert np.allclose(pieces.j0m1(x)[2:], special.j0(x[2:]) - 1, rtol=1e-13)


@pytest.mark.parametrize("p", [2.5, 3.0, 4.0, 4.5, 6.0])
def test_power_law_tail(p):
    """int_1^inf s^(1-p) [J0(s u) - 1] ds: the same value on both sides of the change of formula, and against quad."""
    v = pieces._above(np.array([0.4999999, 0.5000001]), 1.0, "j0m1", p)
    assert v[0] == pytest.approx(v[1], abs=2e-6)
    exact = quad(lambda s: s ** (1 - p) * (special.j0(0.2 * s) - 1), 1, 300, limit=500)[0]
    rest = -(300 ** (2 - p)) / (p - 2)                         # J0 averages out there
    assert pieces._above(np.array([0.2]), 1.0, "j0m1", p)[0] == pytest.approx(exact + rest, rel=2e-3)


# --------------------------------------------------------------------------- SESANS
CURVES = {"Debye": debye(1.0), "10 %": spheres(1.0, 0.1), "3 %": spheres(1.0, 0.03)}


@pytest.mark.parametrize("curve", CURVES)
@pytest.mark.parametrize("deltas", [np.geomspace(1e-5, 1e-3, 7), np.array([1e-3]), np.geomspace(1e-2, 10, 40), np.geomspace(30, 3000, 9)],
                         ids=["far below the size", "one", "around the size", "far above"])
def test_sesans_has_the_wanted_relative_accuracy_at_every_length(curve, deltas):
    f, G = CURVES[curve]
    points = []
    for tolerance, limit in ((1e-3, 1e-3), (1e-4, 3e-4)):
        T = hankel.SESANSTransform("G", tolerance=tolerance)
        g = T.g_from(deltas, f)
        assert np.abs(2 * np.pi * g / G(deltas) - 1).max() < limit
        assert T.info["error"] < 2 * tolerance and T.info["complete"]
        points.append(T.info["points"])
    assert points[0] < 500 and points[0] <= points[1] <= T.max_points


def test_two_very_different_sizes():
    """Small particles next to large ones: their scattering lies far above the first Q range, and counts in G(0)."""
    (f1, g1), (f2, g2) = debye(0.01), debye(100.0)
    f, G = lambda k: 1e-4 * f1(k) + 1e4 * f2(k), lambda d: 1e-4 * g1(d) + 1e4 * g2(d)
    d = np.geomspace(30, 3000, 20)
    T = hankel.SESANSTransform("G")
    assert np.abs(2 * np.pi * T.g_from(d, f) / G(d) - 1).max() < 1e-3


def test_fftlog_and_fixed_grid_far_below_the_size():
    f, G = debye(1.0)
    d = np.geomspace(1e-4, 1e-2, 9)
    for kw, limit in (({"method": "fftlog"}, 1e-4), ({"tolerance": 0}, 2e-3)):
        assert np.abs(2 * np.pi * hankel.SESANSTransform("G", **kw).g_from(d, f) / G(d) - 1).max() < limit
    with pytest.warns(UserWarning, match="larger than the support"):
        hankel.SESANSTransform("G", method="qdht").g_from(d, f)


def test_largest_q_inside_a_cell():
    """Every spin-echo length with its own limit (time of flight): the integral ends exactly there."""
    f, _G = CURVES["10 %"]
    d = np.array([1e-3, 0.05, 0.3, 2.0, 20.0])
    qm = np.array([9.7, 31.3, 4.44, 17.0, 2.9])
    T = hankel.SESANSTransform("G", q_accept=qm, accept_delta=d)
    g = T.g_from(d, f)
    for i in range(d.size):
        e = quad(lambda k: float(f(np.array([k]))[0]) * k * float(pieces.j0m1(k * d[i])), 0, qm[i], limit=400, epsrel=1e-10)[0]
        assert g[i] == pytest.approx(e / (2 * np.pi), rel=5e-4)


def test_oscillation_with_the_period_of_the_points_is_noticed():
    """I(Q) of spheres of almost one size: at some Q the oscillation has the spacing of the points as period and looks smooth."""
    f, G = spheres(1.0, 0.01, 1201)
    d = np.geomspace(1e-4, 1e-3, 5)
    T = hankel.SESANSTransform("G")
    assert np.abs(2 * np.pi * T.g_from(d, f) / G(d) - 1).max() < 1e-3


def test_estimate_and_warning_when_the_points_do_not_suffice():
    f, G = spheres(1.0, 0.0)
    d = np.array([1e-3, 1e-2])
    T = hankel.SESANSTransform("G", max_points=300)
    with pytest.warns(UserWarning, match="do not resolve I"):
        g = T.g_from(d, f)
    error = np.abs(2 * np.pi * g / G(d) - 1).max()
    assert T.info["points"] <= 300 and 0.01 < T.info["error"] < 1 and error < 3 * T.info["error"]


def test_polymer_needs_a_limit():
    f = lambda k: 1 / (1 + k * k)                              # Q^-2: G(0) grows with the logarithm of the largest Q  # noqa: E731
    with pytest.warns(UserWarning, match="falls more slowly"):
        T = hankel.SESANSTransform("G")
        T.g_from(np.geomspace(0.1, 10, 9), f)
    assert not T.info["complete"]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        T = hankel.SESANSTransform("G", q_accept=50.0)
        T.g_from(np.geomspace(0.1, 10, 9), f)
    assert T.info["complete"]


def test_points_are_kept_while_they_suffice():
    d = np.geomspace(0.01, 10, 30)
    T = hankel.SESANSTransform("G")
    calls = []

    def at(size):
        def f(k):
            calls.append(k.size)
            return debye(size)[0](k)
        return f

    T.g_from(d, at(1.0))
    k = T.weights(d)[0]
    calls.clear()
    g = T.g_from(d, at(1.02))                                  # nearly the same curve: one call with the same points
    assert calls == [k.size] and T.weights(d)[0] is k
    assert np.allclose(2 * np.pi * g, debye(1.02)[1](d), rtol=2e-3)
    T.hold = True
    T.g_from(d, at(1e-4))
    assert T.weights(d)[0] is k                                # during a fit: never new points
    T.hold = False
    g = T.g_from(d, at(1e-4))
    assert T.weights(d)[0] is not k and np.allclose(2 * np.pi * g, debye(1e-4)[1](d), rtol=1e-3)


def test_function_with_both_signs():
    """A cross term: G(d) - G(0) vanishes at one length, which must not ask for endless accuracy there."""
    (f1, g1), (f2, g2) = debye(1.0), debye(3.0)
    d = np.geomspace(0.01, 30, 40)
    T = hankel.SESANSTransform("G")
    g = 2 * np.pi * T.g_from(d, lambda k: f1(k) - 20 * f2(k))
    e = g1(d) - 20 * g2(d)
    assert e.min() < 0 < e.max() and np.abs(g - e).max() < 1e-3 * np.abs(e).max() and T.info["points"] < 700


def test_several_functions_each_with_its_own_accuracy():
    """Contributions of very different strength: the scale factors may change in a fit."""
    curves = [debye(0.2), spheres(3.0, 0.1)]
    d = np.geomspace(1e-3, 10, 30)
    T = hankel.SESANSTransform("G")
    T.adapt(d, lambda k: np.array([1e-9 * curves[0][0](k), curves[1][0](k)]))
    k, W = T.weights(d)
    for f, G in curves:
        assert np.abs(2 * np.pi * (W @ f(k)) / G(d) - 1).max() < 1e-3


# --------------------------------------------------------------------------- multiple scattering
@pytest.mark.parametrize("tau", [0.3, 4.0])
@pytest.mark.parametrize("name", ["Debye", "10 %", "one size"])
def test_multiple_scattering_with_chosen_points(name, tau):
    """The default method against FFTLog with many points, over six decades of the intensity."""
    f = {"Debye": debye(60.0), "10 %": spheres(40.0, 0.1), "one size": spheres(40.0, 0.0)}[name][0]
    lam, t, q = 0.6, 0.1, np.geomspace(5e-3, 1.5, 50)
    G0 = -hankel.SESANSTransform("G", tolerance=1e-5).g_from(np.array([1e5]), f)[0]
    I = lambda k: tau / (lam**2 * t * G0) * f(np.asarray(k, float))  # noqa: E731
    T = hankel.MSASTransform(t, lam)
    y = T.intensity_from(q, I)
    fine = hankel.MSASTransform(t, lam, method="fftlog", n_points=16384).intensity_from(q, I)
    assert T.last_tau == pytest.approx(tau, rel=3e-4)
    assert np.abs(y / fine - 1).max() < (3e-3 if name == "one size" else 1e-3) and np.median(np.abs(y / fine - 1)) < 1e-4
    assert T.info["error"] < 2e-3 and T.info["points"] < (2000 if name == "one size" else 500)


def test_fftlog_asks_the_model_only_where_it_matters():
    q = np.geomspace(0.01, 1, 20)
    k = hankel.MSASTransform(0.1, 0.6, method="fftlog").weights(q)[0]
    assert k[0] >= 1e-7 * 0.99 and k[-1] <= 30 * 1.01


# --------------------------------------------------------------------------- arrays for compiled code
def test_weights_in_compiled_code():
    numba = pytest.importorskip("numba")

    @numba.njit
    def signal(k, W, size):
        out = np.zeros(W.shape[0])
        for j in range(k.size):
            f = 1 / (1 + (k[j] * size) ** 2) ** 2
            for i in range(W.shape[0]):
                out[i] += W[i, j] * f
        return out

    f, G = debye(1.0)
    d = np.geomspace(1e-3, 10, 25)
    k, W = hankel.SESANSTransform("G").weights(d, f)
    assert np.allclose(2 * np.pi * signal(k, W, 1.0), G(d), rtol=1e-3)


@pytest.mark.parametrize("on_gpu", [False, True])
def test_weights_as_plain_arrays(on_gpu):
    """The transforms as matrix products, as in the manual; with CuPy: pixi run -e gpu-dev pytest tests/core/test_hankel_pieces.py"""
    from pysasfit.core import gpu

    if on_gpu and not gpu.available()[0]:
        pytest.skip(gpu.available()[1])
    ops = gpu.ops(on_gpu)
    f, G = debye(1.0)
    d = np.geomspace(1e-3, 10, 25)
    k, W = (ops.asarray(a) for a in hankel.SESANSTransform("G").weights(d, f))
    assert np.allclose(2 * np.pi * ops.asnumpy(W @ (1 / (1 + k * k) ** 2)), G(d), rtol=1e-3)

    lam, t, q = 0.6, 0.1, np.geomspace(0.02, 3, 30)
    T = hankel.MSASTransform(t, lam)
    k, _r, (Wkr, Wrq) = T.weights(q, lambda k: 500 * f(k))
    k, Wkr, Wrq = ops.asarray(k), ops.asarray(Wkr), ops.asarray(Wrq)
    phi = lam**2 * t * (Wkr @ (500 / (1 + k * k) ** 2))
    y = ops.xp.exp(-phi[0]) * (500 * ops.asarray(f(q)) + 2 * np.pi / (lam**2 * t) * (Wrq @ (ops.xp.expm1(phi[1:]) - phi[1:])))
    assert float(phi[0]) > 1 and np.allclose(ops.asnumpy(y), T.intensity_from(q, lambda k: 500 * f(k)), rtol=1e-9)
