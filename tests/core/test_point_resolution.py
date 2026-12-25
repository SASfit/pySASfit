"""The pinhole resolution on a q grid that follows its width: PointResolution and the Resolution of the tools."""
import pickle

import numpy as np
import pytest

from pysasfit.core.resolution import (
    GaussianResolution,
    PointResolution,
    Resolution,
    SlitResolution,
    dq_problem,
    for_size,
    resolution_text,
    smearing_matrix,
)


def sphere(q, R):
    x = q * R
    return (3.0 * (np.sin(x) - x * np.cos(x)) / x**3) ** 2


def smeared(q, s, f, kernel="rician"):
    """Reference: the convolution on 6001 points within +-7 sigma of every q."""
    from scipy.special import i0e

    out = np.empty(q.size)
    for i, (a, b) in enumerate(zip(q, s)):
        k = np.linspace(max(a - 7 * b, 1e-9), a + 7 * b, 6001)
        w = np.exp(-0.5 * ((k - a) / b) ** 2)
        if kernel == "rician":
            w = w * k / b**2 * i0e(k * a / b**2)
        out[i] = np.trapezoid(w * f(k), k) / np.trapezoid(w, k)
    return out


Q = np.geomspace(0.003, 0.5, 100)


@pytest.mark.parametrize("kernel", ["rician", "gaussian"])
@pytest.mark.parametrize("R", [60.0, 300.0])
@pytest.mark.parametrize("rel", [0.0005, 0.002, 0.01, 0.03, 0.1])
def test_accuracy_for_spheres_on_a_log_grid(rel, R, kernel):
    """From narrow (SAXS) to wide resolutions, with the minima of a large sphere: 0.1 % at nine of ten points."""
    s = rel * Q
    x, W = PointResolution(s, q=Q, size=R, kernel=kernel).setup(Q)
    d = np.abs(W @ sphere(x, R) / smeared(Q, s, lambda k: sphere(k, R), kernel) - 1.0)
    assert np.quantile(d, 0.9) < 1.5e-3 and d.max() < 5e-3
    assert x.size < 6 * Q.size and np.all(np.diff(x) >= 0) and np.all(x > 0)
    np.testing.assert_allclose(W.sum(axis=1), 1.0, rtol=1e-12)


def linear_grid(q, s, n=3, nSigma=3.0):
    """The operator of pyOZgui (and of pySASfit until 2026-12-25): a linear grid with n nodes per point."""
    from scipy.special import i0e

    lo, hi = max(np.min(q - nSigma * s), 1e-3 * q.min()), np.max(q + nSigma * s)
    x = np.unique(np.concatenate([np.linspace(lo, hi, n * q.size), q]))
    a, b = q[:, None], s[:, None]
    W = x / b**2 * np.exp(-0.5 * ((x - a) / b) ** 2) * i0e(x * a / b**2) * np.gradient(x)
    return x, W / W.sum(axis=1, keepdims=True)


def merged():
    """Three detector settings: the same q measured with a small and with a large dq."""
    q = np.concatenate([np.geomspace(0.003, 0.03, 40), np.geomspace(0.02, 0.15, 45), np.geomspace(0.1, 0.5, 40)])
    s = np.repeat([0.0008, 0.004, 0.012], [40, 45, 40])
    o = np.argsort(q)
    return q[o], s[o]


LIN = np.linspace(0.005, 0.5, 200)
DATA = {"log 0.2 %": (Q, 0.002 * Q), "log 3 %": (Q, 0.03 * Q), "log 10 %": (Q, 0.1 * Q),
        "linear 3 %": (LIN, 0.03 * LIN),                       # at low q the kernels do not overlap, at high q they do
        "the same dq": (Q, np.full(Q.size, 0.0015)), "wide at low q": (Q, np.hypot(0.0017, 0.03 * Q)), "merged": merged()}


@pytest.mark.parametrize("R", [60.0, 300.0])
@pytest.mark.parametrize("name", DATA)
def test_resolution_of_the_tools_is_accurate(name, R):
    """0.1 % at nine of ten points and 0.5 % in the minima, with fewer nodes than the linear grid had."""
    q, s = DATA[name]
    x, W = Resolution(s, size=R).setup(q)
    d = np.abs(W @ sphere(x, R) / smeared(q, s, lambda k: sphere(k, R)) - 1.0)
    assert np.quantile(d, 0.9) < 1e-3 and d.max() < 5e-3
    assert x.size <= linear_grid(q, s)[0].size * 1.3 and np.all(np.diff(x) >= 0)
    np.testing.assert_allclose(W.sum(axis=1), 1.0, rtol=1e-12)


def test_better_than_the_linear_grid_for_large_particles():
    s = 0.03 * Q
    ref = smeared(Q, s, lambda k: sphere(k, 300.0))
    err = [np.max(np.abs(W @ sphere(x, 300.0) / ref - 1.0)) for x, W in
           (linear_grid(Q, s), Resolution(s, size=300.0).setup(Q), PointResolution(s, q=Q, size=300.0).setup(Q))]
    assert err[0] > 0.05 and max(err[1:]) < 0.005


def test_pyozsolver_uses_the_same_operator():
    from pysasfit.oz.polydisperse_fit import Resolution as OZResolution

    s = 0.05 * Q
    r = OZResolution(Q, 2.3548200450309493 * s, fwhm=True, size=100.0)
    x, W = Resolution(s, size=100.0).setup(Q)
    np.testing.assert_allclose(r.Qext, x, rtol=1e-12)
    np.testing.assert_allclose(r(sphere(r.Qext, 100.0)), W @ sphere(x, 100.0), rtol=1e-9)
    np.testing.assert_allclose(r.dQ, s, rtol=1e-12)
    with pytest.raises(ValueError):
        OZResolution(Q, s[1:])


def test_oversample_is_the_smallest_number_of_nodes_per_point():
    for rel in (0.0005, 0.03, 0.2):
        for n in (3, 10, 30):
            x, W = Resolution(rel * Q, oversample=n, size=60.0).setup(Q)
            assert x.size > 0.7 * n * Q.size                                               # nodes without weight are left out
            f = smeared(Q, rel * Q, lambda k: 1.0 / (1.0 + (50.0 * k) ** 2))
            np.testing.assert_allclose(W @ (1.0 / (1.0 + (50.0 * x) ** 2)), f, rtol=1.5e-3)


def test_the_range_of_the_model_evaluation():
    """nSigma beyond the first and the last point, and never below a thousandth of the first q."""
    for s in (0.002 * Q, 0.05 * Q, np.full(Q.size, 0.004)):
        for n in (3.0, 5.0):
            x, _ = Resolution(s, nSigma=n, size=60.0).setup(Q)
            assert x[0] >= max(np.min(Q - n * s), 1e-3 * Q[0]) * (1 - 1e-12) and x[-1] <= np.max(Q + n * s) * (1 + 1e-12)


def test_points_far_apart_and_large_particles():
    """Ten points, 2 R sigma up to 30: every point has equidistant nodes of its own."""
    q = np.geomspace(0.003, 0.5, 10)
    x, W = Resolution(0.03 * q, size=1000.0).setup(q)
    np.testing.assert_allclose(W @ sphere(x, 1000.0), smeared(q, 0.03 * q, lambda k: sphere(k, 1000.0)), rtol=5e-3)
    q, s = np.array([0.01]), np.array([0.001])                                              # a single point
    x, W = smearing_matrix(q, s, size=60.0)
    np.testing.assert_allclose(W @ sphere(x, 60.0), smeared(q, s, lambda k: sphere(k, 60.0)), rtol=1e-3)


def test_for_size_fills_in_the_size_once():
    r = Resolution(0.03 * Q)
    c = for_size(r, 300.0)
    assert (r.size, c.size, c.kernel) == (None, 300.0, "rician") and for_size(c, 10.0) is c
    p = PointResolution(0.03, size=None)
    p.setup(Q)
    assert for_size(p, 50.0).setup(Q)[0].size != p.setup(Q)[0].size                       # not the grid kept for no size
    slit = SlitResolution(0.1)
    assert for_size(slit, 300.0) is slit and for_size(None, 300.0) is None


def test_merged_settings_with_different_resolution():
    """Points of three detector settings overlap: the same q with a small and a large dq."""
    q, s = merged()
    x, W = PointResolution(s, q=q, size=60.0).setup(q)
    d = np.abs(W @ sphere(x, 60.0) / smeared(q, s, lambda k: sphere(k, 60.0)) - 1.0)
    assert np.quantile(d, 0.9) < 1e-3 and d.max() < 0.005


def test_points_without_dq_are_not_smeared():
    s = np.where(Q < 0.02, 0.0, 0.05 * Q)
    x, W = PointResolution(s, q=Q, size=60.0).setup(Q)
    y = W @ sphere(x, 60.0)
    np.testing.assert_allclose(y[Q < 0.02], sphere(Q[Q < 0.02], 60.0), rtol=1e-12)
    assert np.max(np.abs(y / sphere(Q, 60.0) - 1.0)) > 0.1
    x, W = PointResolution(np.zeros(Q.size), q=Q).setup(Q)
    np.testing.assert_allclose(W @ sphere(x, 60.0), sphere(Q, 60.0), rtol=1e-12)


def test_other_q_values_scalar_width_and_fwhm():
    s = 0.05 * Q
    r = PointResolution(s, q=Q, size=60.0)
    k = np.linspace(0.01, 0.3, 57)
    np.testing.assert_allclose(r.sigma(k), 0.05 * k, rtol=3e-3)                   # interpolated
    c = PointResolution(0.05, size=60.0)                                          # dq/q
    a, b = (W @ sphere(x, 60.0) for x, W in (r.setup(k), c.setup(k)))
    np.testing.assert_allclose(a, b, rtol=5e-3)
    f = PointResolution(2.3548200450309493 * s, q=Q, size=60.0, fwhm=True)
    np.testing.assert_allclose(f.sigma(Q), s, rtol=1e-12)


def test_wrong_input():
    for kw in ({"dq": np.ones(3)}, {"dq": np.ones(3), "q": np.ones(4)}, {"dq": 0.05, "q": Q}, {"dq": -0.1},
               {"dq": np.full(100, np.nan), "q": Q}, {"dq": 0.05, "kernel": "box"}):  # fmt: skip
        with pytest.raises(ValueError):
            PointResolution(**kw)


def test_copies_give_the_same_matrix():
    r = PointResolution(0.04 * Q + 1e-4, q=Q, size=100.0)
    x, W = r.setup(Q)
    assert r.setup(Q.copy())[1] is W                                              # kept for the next evaluation
    for c in (pickle.loads(pickle.dumps(r)), PointResolution.from_dict(r.as_dict())):
        assert not c._kept
        y, V = c.setup(Q)
        np.testing.assert_array_equal(x, y)
        np.testing.assert_array_equal(W, V)


def test_sigma_at_the_measured_points_and_between_them():
    """Two settings overlap: exact at every measured point, also in a cut or longer list of q; smooth in between."""
    q, s = merged()
    q[60] = q[61]                                                                 # the same q measured with both settings
    r = PointResolution(s, q=q)
    np.testing.assert_array_equal(r.sigma(q), s)
    np.testing.assert_array_equal(r.sigma(q[30:80]), s[30:80])
    np.testing.assert_array_equal(r.sigma(np.array([float(f"{v:.6g}") for v in q])), s)      # q of a text file
    grid = np.geomspace(0.0035, 0.45, 150)
    both = r.sigma(np.concatenate([grid, q]))
    np.testing.assert_array_equal(both[150:], s)
    o = np.random.default_rng(0).permutation(q.size)
    np.testing.assert_array_equal(np.sort(r.sigma(q[o])), np.sort(s))
    jump = np.abs(np.diff(np.log(both[:150])))                                    # 0.0008 -> 0.004: a factor of 5 in all
    assert jump.max() < np.log(5) / 2 and both[:150].min() >= 0.0008 and both[:150].max() <= 0.012


def test_which_4th_column_is_a_resolution():
    assert dq_problem(Q, 0.1 * Q) == "" and dq_problem(Q, np.where(Q < 0.0035, 0.0, 0.1 * Q)) == ""
    assert dq_problem(Q, np.full(Q.size, 0.0019)) == ""                           # 63 % at the first point
    for dq, text in ((None, "no 4th column"), (0 * Q, "not determined"), (-0.1 * Q, "negative"),
                     (np.where(Q > 0.4, np.nan, 0.1 * Q), "missing"), (100 * sphere(Q, 60.0), "larger than q")):  # fmt: skip
        assert text in dq_problem(Q, dq)


def test_description_of_a_resolution():
    assert resolution_text(None) == "none"
    assert resolution_text(PointResolution(0.05)) == "sigma_q/q = 5 % (constant)"
    assert resolution_text(PointResolution(0.1 * Q, q=Q)) == "sigma_q/q = 10 ... 10 %, median 10 %"
    assert resolution_text(GaussianResolution(2.3548200450309493 * 0.1 * Q, fwhm=True), Q).startswith("sigma_q/q = 10 ")
    assert "Resolution" in resolution_text(Resolution(0.1 * Q)) and "Slit" in resolution_text(SlitResolution(0.1))


def test_smearing_matrices_are_kept():
    r = PointResolution(0.05)
    points = [Q[k:] for k in range(12)]
    W = [r.setup(k)[1] for k in points]
    assert all(r.setup(k)[1] is w for k, w in zip(points, W)) and len(r._kept) == 12
    r.setup(Q[20:])
    assert len(r._kept) == 12 and r.setup(Q)[1] is not W[0]                       # the one not used for longest is gone
    c = Resolution(0.05 * Q)
    a = c.setup(Q)[1]
    assert c.setup(Q)[1] is a
    c.nSigma = 4.0                                                                # other options: another matrix
    assert c.setup(Q)[1] is not a
    c.dq = 0.06 * Q
    assert not np.array_equal(c.setup(Q)[0], r.setup(Q)[0])


@pytest.mark.parametrize("make", [lambda: PointResolution(0.03), lambda: PointResolution(0.03 * Q, q=Q), lambda: Resolution(0.03 * Q)])
def test_the_grid_follows_the_size_in_steps(make):
    """The size of the particles is known only when the model is evaluated (pySASstudio): the grid is made for 1.5 times
    the size and does not change with every step of a fit."""
    r = make()
    x, W = r.setup(Q, 200.0)
    for size in (60.0, 180.0, 299.0):
        assert r.setup(Q, size)[1] is W
    y, V = r.setup(Q, 301.0)                                                      # larger than 1.5 x 200
    assert y.size > x.size and r.setup(Q, 250.0)[1] is V                          # stays with the new one
    assert r.setup(Q, 40.0)[0].size < x.size                                      # much smaller particles: fewer nodes
    np.testing.assert_allclose(V @ sphere(y, 301.0), smeared(Q, 0.03 * Q, lambda k: sphere(k, 301.0)), rtol=2e-3)
    fixed = for_size(make(), 50.0)
    assert fixed.setup(Q, 300.0)[1] is fixed.setup(Q)[1]                          # a size given counts


@pytest.mark.parametrize("rel", [0.002, 0.05, 0.1])
def test_data_over_five_decades(rel):
    """USANS and SANS together, size of the particles not known: the number of nodes stays reasonable."""
    q = np.geomspace(1e-5, 1.0, 500)
    x, W = PointResolution(rel, size=1.5 * np.pi / q[0]).setup(q)
    assert x.size < 9000 and W.nbytes < 4e7

    def porod(k):  # large particles whose oscillations are washed out
        return 1.0 / (1.0 + (k * 3e4) ** 2) ** 2

    np.testing.assert_allclose(W @ porod(x), smeared(q, rel * q, porod), rtol=2e-3)
