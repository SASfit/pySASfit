"""Batch 10 / profiles (2026-11-28): metalog and t_r_y form factors (size-distributed spheres and radial profiles
N (1 - F(x)) with their sphere / cylinder cross-section / planar transforms).

C comparison against the fixed C code (port_reference), independent quadratures in x (scipy) for the profile
transforms and in y for metaloglog_sphere (its C reference evaluates y = 1 exactly in the shim integrator)."""

from __future__ import annotations

import ctypes
import hashlib
import importlib.util
import math
import os

import numpy as np
import pytest
from scipy import integrate, optimize, special

from pysasfit.studio.ports import get, profiles
from pysasfit.studio.ports.distributions import _EGUWL, _FGLD, _NLC, _WLE, _Metalog

HERE = os.path.dirname(os.path.abspath(__file__))
SPECS = {d["name"]: d for d in profiles.SPECS}
NAMES = sorted(SPECS)


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_prof", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_prof")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _c(lib, name, x, p):
    f = getattr(lib, "sasfit_" + name)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]
    out = []
    for xi in x:
        s = _Param()
        s.p[: len(p)] = [float(v) for v in p]
        out.append(f(float(xi), ctypes.byref(s)))
        assert not s.errStatus, s.errStr
    return np.array(out)


def _params(name, n=2, seed=0):
    rng = np.random.default_rng(int(hashlib.md5(name.encode()).hexdigest()[:8], 16) + seed)
    d = SPECS[name]
    out = []
    for _ in range(n):
        p = np.zeros(len(d["parameters"]))
        for i, (a, b, _sc) in d["sample"].items():
            p[i] = rng.uniform(a, b)
        out.append(p)
    return out


def test_count():
    assert len(NAMES) == 35


@pytest.mark.parametrize("name", [n for n in NAMES if n != "ff_metaloglog_sphere"])
def test_against_c(portref, name):
    s = get(name)
    x = np.array([0.0, 0.5, 3.0, 10.0, 25.0, 45.0]) if name.endswith("_profile") else np.geomspace(1e-3, 0.5, 8)
    for p in _params(name):
        y = s.intensity(x, p)
        c = _c(portref, name, x, p)
        # oscillating transforms: deviations relative to the largest value
        # fgld transforms: the C reference integrates (1-y) Q'(y) with Q' ~ y^-1 near y = 0 in y (single q values
        # off by a few 1e-6); the port agrees with an independent x quadrature to 1e-15 (test_fgld_plateau_and_profile)
        tol = 1e-5 if "fgld_profile_" in name else 1e-7
        np.testing.assert_allclose(y, c, rtol=tol, atol=tol * np.max(np.abs(c)), err_msg=name)


def test_metaloglog_sphere_quadrature():
    """Power-law tail of the radii (R ~ (1-y)^-a2): reference in t = logit y with M(t) exact, up to t = 200."""
    s = get("ff_metaloglog_sphere")
    p = _params("ff_metaloglog_sphere", 1)[0]
    a, bl = p[4:14], min(p[1], p[2])
    for q in (1e-3, 0.05, 0.3):
        def f(t):
            y = special.expit(t)
            c = y - 0.5
            M = a[0] + a[1] * t + a[2] * c * t + a[3] * c  # a5 ... a10 = 0 in the sample
            R = bl + math.exp(M)
            u = q * R
            ph = 3 * (math.sin(u) - u * math.cos(u)) / u**3 if u > 1e-2 else 1 - u * u / 10 + u**4 / 280
            return p[0] * R ** (6 - p[3]) * (4 / 3 * math.pi * ph) ** 2 * special.expit(t) * special.expit(-t)

        ref = integrate.quad(f, -60, 200, limit=8000, epsabs=0, epsrel=1e-12)[0]
        assert s.intensity(np.array([q]), p)[0] == pytest.approx(ref, rel=1e-8), q


def _shape(name, p):
    if name.startswith("ff_metalog_"):
        kind = {"clipped": "plain", "log": "log", "logit": "logit"}[name.split("_")[2]]
        return _Metalog(p[4:14], 0.0, max(0.0, p[2]), kind), 1.0
    base = name[3:].split("_profile")[0]
    d = {"fgld": lambda: _FGLD(p[4], p[5], p[6], p[8]), "egu_w_l": lambda: _EGUWL(p[4], p[5], p[6], p[7], p[8]),
         "w_l_e": lambda: _WLE(p[4], p[5], p[6]), "n_l_c": lambda: _NLC(p[4], p[7], p[8])}[base]()
    return d, p[3]


def _cdf_by_root(d, x):
    """Independent F(x): root of Q(y) = x (brentq in t = logit y)."""
    g = lambda t: float(d.Q(np.array([1 / (1 + math.exp(-t))]))[0]) - x  # noqa: E731
    if g(-45) >= 0:
        return 0.0
    if g(45) <= 0:
        return 1.0
    t = optimize.brentq(g, -45, 45, xtol=1e-15, maxiter=2000)
    return 1 / (1 + math.exp(-t))


_TRANSFORMS = [n for n in NAMES if n.endswith(("_profile_sphere", "_PcsCyl", "_PcsPlanar")) and "fgld" not in n]


@pytest.mark.parametrize("name", _TRANSFORMS)
def test_profile_transform_x_quadrature(name):
    s = get(name)
    p = _params(name, 1, seed=3)[0]
    d, r = _shape(name, p)
    bu = max(0.0, p[2])
    x0 = 0.0
    if name.startswith("ff_metalog_clipped"):
        x0 = max(0.0, float(d.Q(np.array([1e-300]))[0]))
    closed = not name.startswith("ff_metalog")
    geo = "sphere" if name.endswith("_sphere") else ("cyl" if name.endswith("PcsCyl") else "planar")
    for q in (1e-3, 0.2):
        def f(x):
            F = float(d.cdf(np.array([x]))[0]) if closed else _cdf_by_root(d, x)
            u = q * r * x
            k = {"sphere": 4 * math.pi * x * x * (math.sin(u) / u if u else 1.0),
                 "cyl": 2 * math.pi * x * float(special.j0(u)),
                 "planar": 2 * math.cos(u)}[geo]
            return p[0] * (1 - F) * k

        pts = [x0 + h for h in (1e-8, 1e-6, 1e-4, 1e-2, 1.0) if x0 + h < bu]  # F ~ x^a near the lower end
        ref = integrate.quad(f, x0, bu, points=pts, limit=2000, epsabs=0, epsrel=1e-12)[0]
        ref *= r ** {"sphere": 3, "cyl": 2, "planar": 1}[geo]
        a = s.amplitude(np.array([q]), p)[0]
        assert a == pytest.approx(ref, rel=1e-8, abs=1e-10 * abs(ref) + 1e-300), (name, q)


def test_fgld_plateau_and_profile():
    """bl above Q(0+): constant density N (1 - F(bl)) inside bl r (sphere volume (bl r)^3, C fix)."""
    p = np.array([1.3, 6.0, 12.5, 1.2, 1.0, 10.0, 1.0, 0.0, 0.5])
    d = _FGLD(p[4], p[5], p[6], p[8])
    prof = get("ff_fgld_profile")
    x = np.array([0.0, 3.0, 6.0, 8.0, 12.0, 13.0])
    F = np.array([_cdf_by_root(d, max(xi, p[1])) for xi in x])
    np.testing.assert_allclose(prof.intensity(x, p), np.where(x > p[2], 0.0, p[0] * (1 - F)), rtol=1e-12)
    for name, w, dim in (("ff_fgld_profile_sphere", lambda x, u: 4 * math.pi * x * x * (math.sin(u) / u if u else 1), 3),
                         ("ff_fgld_profile_PcsPlanar", None, 1)):
        q = 0.05
        bl = 0.0 if w is None else p[1]  # PcsPlanar: C sets bl = 0
        F0 = _cdf_by_root(d, bl)
        x0 = max(bl, float(d.Q(np.array([1e-300]))[0]))
        kern = w or (lambda x, u: 2 * math.cos(u))
        main = integrate.quad(lambda x: p[0] * (1 - _cdf_by_root(d, x)) * kern(x, q * p[3] * x), x0, p[2],
                              limit=500, epsabs=0, epsrel=1e-11)[0]
        plat = integrate.quad(lambda x: p[0] * (1 - F0) * kern(x, q * p[3] * x), 0, bl, epsabs=0, epsrel=1e-12)[0] if bl else 0
        ref = (main + plat) * p[3] ** dim
        assert get(name).amplitude(np.array([q]), p)[0] == pytest.approx(ref, rel=1e-9)


def test_profile_functions():
    for name in ("ff_metalog_clipped_profile", "ff_metalog_log_profile", "ff_metalog_logit_profile",
                 "ff_egu_w_l_profile", "ff_w_l_e_profile", "ff_n_l_c_profile"):
        p = _params(name, 1)[0]
        d, _ = _shape(name + "_sphere", p) if name.startswith("ff_metalog") else _shape(name, p)
        x = np.array([0.5, 5.0, 15.0])
        bl = 0.0 if name.startswith(("ff_metalog", "ff_egu")) else min(p[1], p[2])  # constant below bl
        F = np.array([_cdf_by_root(d, max(xi, bl)) for xi in x])
        np.testing.assert_allclose(get(name).intensity(x, p), p[0] * (1 - F), rtol=1e-9, atol=1e-14, err_msg=name)


def test_wle_tail_stable():
    """-log(1 - F_Lindley) without cancellation: the w_l_e tail survives beyond theta x ~ 37 (2026-11-28 fix)."""
    d = _WLE(1.5, 0.5, 1.6)
    x = np.array([30.0, 60.0])
    S = 1 - d.cdf(x)
    tmp = 1.6 * (1.5 * x - np.log1p(1.5 * x / 2.5))
    np.testing.assert_allclose(S, np.exp(-(tmp**0.5)), rtol=1e-6)
    assert np.all(S > 0)
