"""Batch 10 / sdists (2026-11-24): johnsondistribution, generalized_johnson_distribution, generalized_beta,
lognorm_fp, skew_normal, exponentially_modified_gaussian, spline, sd_p_guwelop, sd_fractal_series1/2/3.

C intensity against the (fixed) C code of port_reference; C CDFs and the C statistics where the C code defines
them; internal consistency of the complete statistics ``_v`` (normalisation, F = int p, Q(F(x)) = x, q p = 1,
median / Bowley / Moors from Q, mean and variance against quadrature, mode = maximum of p); closed forms (beta,
lognormal moments, power-law series); the GSL spline types against independent checks (natural end conditions,
Steffen monotonicity)."""

from __future__ import annotations

import ctypes
import importlib.util
import math
import os

import numpy as np
import pytest
from scipy import integrate, stats

from pysasfit.studio.ports import get, sample_parameters
from pysasfit.studio.ports import sdists as S

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = [s["name"] for s in S.SPECS]
SD = [n for n in NAMES if n.startswith("sd_")]


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]  # fmt: skip


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_b10s", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_b10s")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _ref(lib, name, kind=""):
    f = getattr(lib, "sasfit_" + name + kind)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)] + ([ctypes.c_int] if kind == "_v" else [])

    def call(x, p, *a):
        s = _Param()
        s.p[: len(p)] = [float(v) for v in p[:50]]
        v = f(float(x), ctypes.byref(s), *a)
        if s.errStatus:
            raise RuntimeError(s.errStr.decode())
        return v

    return call


def _grid(spec, p):
    if spec.name.startswith(("sd_johnson_sb",)):
        return np.linspace(p[3] - 1, p[3] + abs(p[4]) + 1, 301)
    return np.concatenate([np.linspace(0.01, 5, 60), np.linspace(5, 200, 300)])


@pytest.mark.parametrize("name", NAMES)
def test_intensity_against_c(portref, name):
    spec = get(name)
    c = _ref(portref, name)
    for p in sample_parameters(spec, 8, seed=3):
        x = _grid(spec, p)
        py = spec.intensity(x, p)
        cc = np.array([c(xi, p) for xi in x])
        scale = np.nanmax(np.abs(cc)) + 1e-300
        np.testing.assert_allclose(py, cc, rtol=0, atol=max(spec.rtol, 1e-13) * scale, err_msg=name, equal_nan=True)


# C CDFs (_f) that are defined: name -> multiply the port's F by N?
C_CDF = {"sd_johnson_sn": True, "sd_johnson_su": True, "sd_johnson_sl": True, "sd_johnson_sb": True,
         "sd_g_n_pdf": True, "sd_g_l_pdf": True, "sd_g_c_pdf": True, "sd_g_n_pdf_s": True, "sd_g_l_pdf_s": True,
         "sd_g_c_pdf_s": True, "sd_std_beta": True, "sd_std_lognorm": True, "sd_shifted_lognorm": True,
         "sd_wgb2": True, "sd_p_guwelop": True}  # fmt: skip


@pytest.mark.parametrize("name", sorted(C_CDF))
def test_cdf_against_c(portref, name):
    spec = get(name)
    c = _ref(portref, name, "_f")
    for p in sample_parameters(spec, 5, seed=4):
        x = _grid(spec, p)
        x = x[(x > 0.05)]
        if name.endswith("_s"):
            x = x[x > p[1]]  # C: log of a negative number below l
        py = spec.volume(x, p, 4) / (1.0 if C_CDF[name] else p[0])
        cc = np.array([c(xi, p) for xi in x])
        np.testing.assert_allclose(py, cc, rtol=1e-9, atol=1e-12 * max(1.0, abs(p[0])), err_msg=name)


def test_std_beta_and_guwelop_v_against_c(portref):
    for name, sels in (("sd_std_beta", (0, 1, 2, 5, 6, 7, 8, 9, 10)), ("sd_p_guwelop", (0, 1, 2, 8, 9, 10))):
        spec = get(name)
        c = _ref(portref, name, "_v")
        for p in sample_parameters(spec, 5, seed=5):
            if name == "sd_std_beta":
                p[4], p[5] = p[4] + 1.0, p[5] + 1.0  # p, q > 1: interior mode
            for d in sels:
                for u in (0.1, 0.37, 0.8):
                    np.testing.assert_allclose(float(spec.volume(np.array([u]), p, d)[0]), c(u, p, d), rtol=1e-9,
                                               err_msg=f"{name} dist={d}")  # fmt: skip
            # PROBABILITY / CUMULATIVE: N p(x), N F(x) (std_beta since 2026-12-12)
            for d in (3, 4):
                u = float(spec.volume(np.array([0.5]), p, 1)[0])
                np.testing.assert_allclose(float(spec.volume(np.array([u]), p, d)[0]), c(u, p, d), rtol=1e-9)


def _stats(name, p):
    v = lambda u, d: float(get(name).volume(np.array([u], float), p, d)[0])  # noqa: E731
    return v


@pytest.mark.parametrize("name", SD)
def test_statistics_consistency(name):
    spec = get(name)
    for p in sample_parameters(spec, 3, seed=6):
        v = _stats(name, p)
        assert v(0, 0) in (1.0, 3.0)
        Q = lambda y: v(y, 1)  # noqa: E731
        n = float(spec.volume(np.array([Q(1 - 1e-15)]), p, 4)[0])  # N F(x_max) = N
        xs = [Q(y) for y in (0.05, 0.3, 0.5, 0.71, 0.95)]
        for y, x in zip((0.05, 0.3, 0.5, 0.71, 0.95), xs):
            assert v(x, 4) / n == pytest.approx(y, rel=1e-7, abs=1e-9), (name, y)
            # quantile density q = 1/p
            assert v(y, 2) * v(x, 3) / n == pytest.approx(1.0, rel=1e-6), (name, y)
        # F = int p between two quantiles
        a, b = xs[1], xs[3]
        ip = integrate.quad(lambda t: v(t, 3), a, b, limit=200, epsrel=1e-11)[0]
        assert ip / n == pytest.approx(0.41, rel=1e-6), name
        assert v(0, 8) == pytest.approx(Q(0.5), rel=1e-12)
        q1, q2, q3 = Q(0.25), Q(0.5), Q(0.75)
        assert v(0, 9) == pytest.approx((q3 + q1 - 2 * q2) / (q3 - q1), rel=1e-9, abs=1e-12)
        e = [Q(k / 8) for k in (1, 2, 3, 5, 6, 7)]
        assert v(0, 10) == pytest.approx((e[5] - e[3] + e[2] - e[0]) / (e[4] - e[1]), rel=1e-9)
        # mode: no larger density at the quantiles
        m = v(0, 5)
        pm = v(m, 3) if np.isfinite(m) else 0.0
        if pm > 0 and np.isfinite(pm):  # not at an end point where p is cut / diverges
            for y in np.linspace(0.02, 0.98, 49):
                assert v(Q(y), 3) <= pm * (1 + 1e-7) + 1e-300, (name, y)


# moments by direct quadrature of x p(x) (where they exist)
MOM = ["sd_johnson_sn", "sd_johnson_su", "sd_johnson_sb", "sd_johnson_sl", "sd_g_n_pdf", "sd_g_n_pdf_b", "sd_g_l_pdf_b",
       "sd_g_c_pdf_b", "sd_std_beta", "sd_wgb1", "sd_wgb2", "sd_gb", "sd_std_lognorm", "sd_shifted_lognorm",
       "sd_lognorm_fp", "sd_bilognorm", "sd_skew_normal", "sd_exponentially_modified_gaussian", "sd_akima8",
       "sd_cspline8", "sd_steffen8", "sd_p_guwelop", "sd_fractal_series1", "sd_fractal_series2", "sd_fractal_series3"]  # fmt: skip


@pytest.mark.parametrize("name", MOM)
def test_mean_variance_quadrature(name):
    spec = get(name)
    for p in sample_parameters(spec, 1, seed=7):
        v = _stats(name, p)
        if name == "sd_wgb2" and 2 >= abs(p[1]) * abs(p[5]) - p[3]:
            continue
        lo, hi = v(1e-13, 1), v(1 - 1e-13, 1)
        pts = [v(y, 1) for y in (1e-6, 0.01, 0.1, 0.5, 0.9, 0.99, 1 - 1e-6)]
        n = v(hi, 4)
        f = lambda t, k: t**k * v(t, 3) / n  # noqa: E731
        m1 = sum(integrate.quad(f, a, b, args=(1,), limit=300, epsrel=1e-12)[0] for a, b in zip([lo] + pts, pts + [hi]))
        m2 = sum(integrate.quad(lambda t: (t - m1) ** 2 * v(t, 3) / n, a, b, limit=300, epsrel=1e-12)[0]
                 for a, b in zip([lo] + pts, pts + [hi]))  # fmt: skip
        if name in ("sd_g_l_pdf_b", "sd_g_c_pdf_b", "sd_g_n_pdf_b"):
            # the mass is piled up against l and u: the density quadrature is unreliable -> midpoint rule in y
            xq = np.array([v(y, 1) for y in (np.arange(20000) + 0.5) / 20000])
            m1, m2 = xq.mean(), xq.var()
            assert v(0, 6) == pytest.approx(m1, rel=1e-4) and v(0, 7) == pytest.approx(m2, rel=1e-3), name
            continue
        if name == "sd_johnson_sl":  # heavy lognormal tail: closed form
            lam, d, g = abs(p[4]), p[5], p[6]
            m1 = p[3] + lam * math.exp(-d * g + d * d / 2)
            m2 = lam**2 * math.exp(-2 * d * g) * math.exp(d * d) * math.expm1(d * d)
            assert v(0, 6) == pytest.approx(m1, rel=1e-8) and v(0, 7) == pytest.approx(m2, rel=2e-6), name
            continue
        assert v(0, 6) == pytest.approx(m1, rel=1e-6), name
        assert v(0, 7) == pytest.approx(m2, rel=2e-5), name


def test_moment_existence():
    # Cauchy based: no mean; logistic: mean only for delta < 1; wgb2: k-th moment for k < a q - k
    assert not np.isfinite(_stats("sd_g_c_pdf", [1, 0, 100, 10, 3, 0.5, 0])(0, 6))
    assert not np.isfinite(_stats("sd_g_l_pdf", [1, 0, 100, 10, 3, 1.2, 0])(0, 6))
    assert np.isfinite(_stats("sd_g_l_pdf", [1, 0, 100, 10, 3, 0.5, 0])(0, 6))
    assert _stats("sd_wgb2", [1, 1.0, 10, 0.0, 2.0, 1.5])(0, 7) == np.inf


def test_closed_forms():
    p = [2.0, 1.0, 9.0, 0.0, 2.5, 4.0]
    v = _stats("sd_std_beta", p)
    b = stats.beta(2.5, 4.0, loc=1.0, scale=8.0)
    assert v(0, 6) == pytest.approx(b.mean(), rel=1e-13) and v(0, 7) == pytest.approx(b.var(), rel=1e-13)
    assert v(0, 5) == pytest.approx(1 + 8 * 1.5 / 4.5, rel=1e-13)
    # std_lognorm: E[X^n] = mu^n exp(s^2 n (2 - 2p + n)/2) (Xn of lognorm_fp)
    p = [1.0, 0.4, 1.5, 20.0]
    v = _stats("sd_std_lognorm", p)
    assert v(0, 6) == pytest.approx(S._xn(1, [0, 0.4, 1.5, 20.0]), rel=1e-9)
    assert v(0, 7) + v(0, 6) ** 2 == pytest.approx(S._xn(2, [0, 0.4, 1.5, 20.0]), rel=1e-9)
    # lognorm_fp sphere: N <V> = fp with <R^3> = Xn(3)
    q = [0.05, 0.3, 1.0, 15.0, 0.0, 0.0, 1.0]
    nn = S.lognorm_fp_norm(q)
    assert nn * 4 / 3 * math.pi * S._xn(3, q) * 1e21 == pytest.approx(0.05, rel=1e-13)
    # power-law series: continuous, total N
    for name, p in (("sd_fractal_series2", [2.0, 1.0, 1.5, 10.0, 2.5, 100.0]),
                    ("sd_fractal_series3", [2.0, 1.0, 1.5, 10.0, 2.5, 30.0, 0.7, 100.0])):  # fmt: skip
        segs = S._fs_segments(name, p)
        assert sum(s[0] for s in segs) == pytest.approx(2.0, rel=1e-13)
        f = get(name).intensity
        for _, _, lo, hi in segs[:-1]:
            assert f(np.array([hi * (1 - 1e-12)]), p)[0] == pytest.approx(f(np.array([hi * (1 + 1e-12)]), p)[0], rel=1e-9)
        assert integrate.quad(lambda t: f(np.array([t]), p)[0], 1.0, 100.0, points=[10.0, 30.0], limit=200)[0] == pytest.approx(2.0, rel=1e-9)


def test_splines():
    p = [5.0, 95.0, 1.0, 2.0, 1.5, 3.0, 0.5, 0.2, 1.0, 0.8]
    xs = 5.0 + np.arange(10) * 10.0
    ys = np.array([0.0] + p[2:] + [0.0])
    for kind in ("akima", "cspline", "steffen"):
        f = get(f"ff_{kind}8").intensity
        np.testing.assert_allclose(f(xs, p), ys, atol=1e-14)  # interpolating
        assert f(np.array([4.9, 95.1]), p).tolist() == [0.0, 0.0]
        assert get(f"ff_{kind}8").intensity(np.array([50.0]), [95.0, 5.0] + p[2:])[0] == 0.0  # xmin > xmax (C)
    # natural cubic spline: s'' = 0 at both ends
    s = S._spline("cspline", p)
    assert abs(s(5.0, 2)) < 1e-12 and abs(s(95.0, 2)) < 1e-12
    # Steffen: monotone between monotone data (no overshoot)
    t = np.linspace(5, 95, 2001)
    st = get("ff_steffen8").intensity(t, p)
    for i in range(9):
        m = (t >= xs[i]) & (t <= xs[i + 1])
        assert st[m].min() >= min(ys[i], ys[i + 1]) - 1e-12 and st[m].max() <= max(ys[i], ys[i + 1]) + 1e-12
    # size distribution: N F(xmax) = integral of the spline
    v = _stats("sd_cspline8", p)
    assert v(95.0, 4) == pytest.approx(integrate.quad(lambda x: s(x), 5, 95, points=list(xs[1:-1]))[0], rel=1e-12)


def test_truncated_normalisation():
    # skew normal / EMG: N p integrates to N on x >= 0 (C normalisation 1 - F(0))
    for name, p in (("sd_skew_normal", [2.0, 6.0, 5.0, -3.0]), ("sd_exponentially_modified_gaussian", [2.0, 3.0, 4.0, 5.0])):
        f = get(name).intensity
        assert integrate.quad(lambda t: f(np.array([t]), p)[0], 0, np.inf, limit=200)[0] == pytest.approx(2.0, rel=1e-9)
        assert _stats(name, p)(1e9, 4) == pytest.approx(2.0, rel=1e-12)
