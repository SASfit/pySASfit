"""Batch 10, sub-batch peaks (2026-11-24): the 74 functions of SASfit's peak plugin.

C comparison against the fixed C code (port_reference/sasfit_src/peak), the area of the area versions
(int (I - backgr) dx = A), the height of the amplitude versions at the mode (= A), and the statistics ``_v``
(normalisation, cumulative function, quantile, moments, mode)."""

from __future__ import annotations

import ctypes
import importlib.util
import hashlib
import math
import os

import numpy as np
import pytest
from scipy import integrate

from pysasfit.studio.ports import peaks
from pysasfit.studio.ports.distributions import (CUMULATIVE, EXCESS_KURTOSIS, MEAN, MEDIAN, MODE, PROBABILITY,
                                                  QUANTILE, QUANTILE_DENS, SKEWNESS, TYPE, VARIANCE)  # fmt: skip

HERE = os.path.dirname(os.path.abspath(__file__))
SPECS = {s["name"]: s for s in peaks.SPECS}
NAMES = sorted(SPECS)


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]  # fmt: skip


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_peaks", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_peaks")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _sample(spec, rng):
    p = np.zeros(6)
    for i, (a, b, sc) in spec["sample"].items():
        p[i] = math.exp(rng.uniform(math.log(a), math.log(b))) if sc == "log" else rng.uniform(a, b)
    return p


def _params(name, n=6, seed=0):
    rng = np.random.default_rng(int(hashlib.md5(name.encode()).hexdigest()[:8], 16) + seed)  # reproducible (str hash is salted)
    return [_sample(SPECS[name], rng) for _ in range(n)]


# power-law tails: scipy's closed-form variance is the reference, quadrature of the tails is not precise enough
# power-law tails; the Voigt profile has the Lorentzian 1/x^2 tails (added 2026-12-24 after a failure on Windows)
_HEAVY = ("lorentzian", "f_variance", "loglogistic", "student_t", "pearsonVII", "pearsonIV", "inverted_gamma",
          "voigt")


def test_count():
    assert len(SPECS) == 74


@pytest.mark.parametrize("name", NAMES)
def test_against_c(portref, name):
    s = SPECS[name]
    f = getattr(portref, "sasfit_" + name)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]
    x = np.linspace(-3, 6, 61)
    for p in _params(name):
        y = s["intensity"](x, p)
        c = []
        for xi in x:
            st = _Param()
            st.p[:6] = list(p)
            c.append(f(xi, ctypes.byref(st)))
            assert not st.errStatus, st.errStr
        np.testing.assert_allclose(y, c, rtol=max(s["rtol"], 1e-13), atol=1e-300)


def _shape_v(name, p):
    s = SPECS[name]
    return lambda u, d: np.asarray(s["volume"](np.atleast_1d(np.asarray(u, float)), p, d), float)


# scipy ppf/quad of these shapes take > 10 s per case: run them with PYSASFIT_SLOW_TESTS=1
_SLOW = ("exponentially_modified_gaussian", "giddings", "lorentzian")
_slow = pytest.mark.skipif(not os.environ.get("PYSASFIT_SLOW_TESTS"), reason="slow (set PYSASFIT_SLOW_TESTS=1)")


def _p(names):
    return [pytest.param(n, marks=_slow) if any(s in n for s in _SLOW) else n for n in names]


@pytest.mark.parametrize("name", _p([n for n in NAMES if n.endswith("_area")]))
def test_area_is_A(name):
    s = SPECS[name]
    for p in _params(name, 1):  # one set: the quantile end points and the tail quadrature are slow
        v = _shape_v(name, p)
        f = lambda x: float(s["intensity"](np.array([x]), p)[0] - p[5])  # noqa: E731
        q = v(np.array([1e-9, 1e-6, 1e-3, 0.05, 0.25, 0.5, 0.75, 0.95, 0.999, 1 - 1e-6, 1 - 1e-9]), QUANTILE)
        pts = np.unique(np.clip(np.concatenate([q, [v(0.0, MODE)[0]]]), q[0], q[-1]))
        pts = np.concatenate([[-np.inf], pts, [np.inf]])
        heavy = any(h in name for h in _HEAVY)  # power-law tails: quad is slow and less precise there
        eps = 1e-8 if heavy else 1e-11
        tot = sum(integrate.quad(f, a, b, limit=400, epsabs=0, epsrel=eps)[0] for a, b in zip(pts[:-1], pts[1:]))
        tol = 1e-5 if heavy else 1e-7
        assert abs(tot - p[0]) <= tol * p[0] + 2e-9 * p[0], (name, p, tot)


@pytest.mark.parametrize("name", [n for n in NAMES if n.endswith("_amplitude")])
def test_height_is_A(name):
    s = SPECS[name]
    for p in _params(name, 3):
        m = _shape_v(name, p)(0.0, MODE)[0]
        y = float(s["intensity"](np.array([m]), p)[0] - p[5])
        assert y == pytest.approx(p[0], rel=1e-9), (name, p)
        xs = m + np.linspace(-1, 1, 41) * 0.05
        assert np.all(s["intensity"](xs, p) - p[5] <= p[0] * (1 + 1e-12))


@pytest.mark.parametrize("name", _p(NAMES))
def test_statistics(name):
    for p in _params(name, 1, seed=7):
        v = _shape_v(name, p)
        assert v(0.0, TYPE)[0] == PROBABILITY
        y = np.array([0.05, 0.25, 0.5, 0.75, 0.95])
        x = v(y, QUANTILE)
        np.testing.assert_allclose(v(x, CUMULATIVE), y, rtol=1e-8, atol=1e-10)
        np.testing.assert_allclose(v(y, QUANTILE_DENS) * v(x, PROBABILITY), 1.0, rtol=1e-8)
        assert v(0.0, MEDIAN)[0] == pytest.approx(x[2], rel=1e-9, abs=1e-12)
        q = v(np.arange(1, 8) / 8.0, QUANTILE)
        assert v(0.0, SKEWNESS)[0] == pytest.approx((q[5] + q[1] - 2 * q[3]) / (q[5] - q[1]), rel=1e-8, abs=1e-10)
        assert v(0.0, EXCESS_KURTOSIS)[0] == pytest.approx((q[6] - q[4] + q[2] - q[0]) / (q[5] - q[1]), rel=1e-8)
        # F(x2) - F(x1) = int p
        a, b = x[0], x[-1]
        pi = integrate.quad(lambda t: float(v(t, PROBABILITY)[0]), a, b, limit=400, epsabs=0, epsrel=1e-10)[0]
        assert pi == pytest.approx(0.9, rel=1e-7)
        # mode = maximum of p
        m = v(0.0, MODE)[0]
        pm = v(m, PROBABILITY)[0]
        assert np.all(v(m + np.linspace(-1, 1, 21) * 1e-2 * (b - a), PROBABILITY) <= pm * (1 + 1e-10))
        # mean / variance against quadrature of x p(x) (where they exist)
        mean, var = v(0.0, MEAN)[0], v(0.0, VARIANCE)[0]
        if np.isfinite(mean) and np.isfinite(var) and not any(h in name for h in _HEAVY):
            pts = v(np.array([1e-13, 1e-9, 1e-6, 1e-3, 0.05, 0.25, 0.5, 0.75, 0.95, 0.999, 1 - 1e-6, 1 - 1e-9, 1 - 1e-13]), QUANTILE)
            pts = np.unique(pts[np.isfinite(pts)])
            m1 = sum(integrate.quad(lambda t: t * float(v(t, PROBABILITY)[0]), u, w, limit=400)[0] for u, w in zip(pts[:-1], pts[1:]))
            m2 = sum(integrate.quad(lambda t: (t - mean) ** 2 * float(v(t, PROBABILITY)[0]), u, w, limit=400)[0]
                     for u, w in zip(pts[:-1], pts[1:]))  # fmt: skip
            sc = b - a
            assert m1 == pytest.approx(mean, abs=1e-6 * sc)
            assert m2 == pytest.approx(var, rel=1e-4, abs=1e-8 * sc * sc)


def test_c_fixes_documented_values():
    """Spot checks of the fixed C behaviour."""
    # Voigt area: sigma is the Gaussian FWHM, gamma the Lorentzian HWHM; area = A
    s = SPECS["peak_voigt_area"]
    p = np.array([2.0, 0.0, 1.0, 0.3, 0, 0.0])
    tot = integrate.quad(lambda x: float(s["intensity"](np.array([x]), p)[0]), -np.inf, np.inf, limit=500)[0]
    assert tot == pytest.approx(2.0, rel=1e-7)
    # log-logistic: the mode moves with the location x0
    s = SPECS["peak_loglogistic_amplitude"]
    p0, p1 = np.array([1.0, 0.0, 1.5, 0.4, 0, 0]), np.array([1.0, 2.0, 1.5, 0.4, 0, 0])
    m0 = SPECS["peak_loglogistic_area"]["volume"](np.array([0.0]), p0, MODE)[0]
    m1 = SPECS["peak_loglogistic_area"]["volume"](np.array([0.0]), p1, MODE)[0]
    assert m1 - m0 == pytest.approx(2.0)
    assert s["intensity"](np.array([m1]), p1)[0] == pytest.approx(1.0)
    # logit amplitude at mu = 0: height A at x = (xmin + xmax)/2
    s = SPECS["peak_logit_amplitude"]
    assert s["intensity"](np.array([0.5]), np.array([3.0, 0.0, 1.0, 0.0, 0.8, 0.1]))[0] == pytest.approx(3.1)
