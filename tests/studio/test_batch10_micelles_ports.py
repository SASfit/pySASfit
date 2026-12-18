"""Batch 10, micelles sub-batch (2026-11-27): rings, confined polymers, bottle brushes, Boucher planar, sphere_2nd
+R^-a_Rc, broken worm star, Jülich core-shell micelle, rod-like micelle + PRISM, PEGylated vesicles.

C comparison against the (fixed) C code; log-normal size distributions at σ = 0 (C truncates the range with
find_LogNorm_int_range: 1e-4 for σ > 0, checked loosely), plus independent references (mpmath, scipy quadrature,
limits and identities)."""

from __future__ import annotations

import ctypes
import importlib.util
import math
import os
import zlib

import mpmath as mp
import numpy as np
import pytest
from scipy import integrate, special

from pysasfit.studio.ports import get
from pysasfit.studio.ports import micelles_b10 as M

HERE = os.path.dirname(os.path.abspath(__file__))
SPECS = {d["name"]: d for d in M.SPECS}
_LN0 = {"ff_boucher_planar": (1,), "ff_vesicle_peg_piecew_const": (1, 3),
        "ff_vesicle_peg_piecew_const_thin_approx": (1, 3), "ff_vesicle_peg_gaussian_thin_approx": (1, 3)}


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_b10m", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_b10m")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _ref(lib, name):
    f = getattr(lib, "sasfit_" + name)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]

    def ref(q, p):
        out = []
        for x in q:
            s = _Param()
            s.p[: len(p)] = [float(v) for v in p]
            out.append(f(float(x), ctypes.byref(s)))
            if s.errStatus:
                raise RuntimeError(s.errStr.decode())
        return np.array(out)

    return ref


def _sample(name, rng):
    d = SPECS[name]
    p = np.array([q.default for q in get(name).params])
    for i, (a, b, sc) in d["sample"].items():
        p[i] = math.exp(rng.uniform(math.log(a), math.log(b))) if sc == "log" else rng.uniform(a, b)
    for i in _LN0.get(name, ()):
        p[i] = 0.0
    if name == "ff_rodlike_micelle_plusprism":
        p[9] = rng.choice([1, 2, 3, 4, 5, 11, 12, 13, 14, 15])
    return p


def _q(name):
    if "profile" in name:
        return np.linspace(0.0, 60.0, 31)
    if name == "ff_juelichcoreshell":
        return np.geomspace(1e-3, 0.3, 12)
    return np.geomspace(1e-3, 0.5, 21)


@pytest.mark.parametrize("name", sorted(SPECS))
def test_against_c(portref, name):
    rng = np.random.default_rng(zlib.crc32(name.encode()))
    ref = _ref(portref, name)
    rtol = max(SPECS[name]["rtol"], 1e-10)
    for _ in range(3):
        p = _sample(name, rng)
        q = _q(name)
        np.testing.assert_allclose(SPECS[name]["intensity"](q, p), ref(q, p), rtol=rtol, atol=0, err_msg=str(p))


@pytest.mark.parametrize("name", ["ff_bottlebrush_emp", "ff_bottlebrush_sim", "ff_boucher_planar"])
def test_amplitude_against_c(portref, name):
    ref = _ref(portref, name + "_f")
    p = np.array([q.default for q in get(name).params])
    if name == "ff_boucher_planar":
        p[1] = 0.0
    q = _q(name)
    np.testing.assert_allclose(SPECS[name]["amplitude"](q, p), ref(q, p), rtol=1e-9)


@pytest.mark.parametrize("name,idx", [("ff_boucher_planar", (1,)), ("ff_vesicle_peg_piecew_const", (1, 3)),
                                      ("ff_vesicle_peg_piecew_const_thin_approx", (1,)),
                                      ("ff_vesicle_peg_gaussian_thin_approx", (3,))])
def test_lognormal_against_truncated_c(portref, name, idx):
    """σ > 0: C integrates over the truncated range of find_LogNorm_int_range (1e-4 ... 1e-3)."""
    p = np.array([q.default for q in get(name).params])
    for i in idx:
        p[i] = 0.1 if i == 1 else 0.05
    q = np.geomspace(1e-3, 0.3, 9)
    np.testing.assert_allclose(SPECS[name]["intensity"](q, p), _ref(portref, name)(q, p), rtol=2e-3)


def test_defaults_valid():
    for name in SPECS:
        s = get(name)
        p = np.array([q.default for q in s.params])
        s.validate(p)
        y = s.intensity(_q(name), p)
        assert np.all(np.isfinite(y)) and np.any(y != 0), name


# ------------------------------------------------------------------------------------------- independent checks
def test_rings():
    q = np.geomspace(1e-3, 1.0, 15)
    u = q * 12.0
    ref = [float(mp.sqrt(2) / ui * mp.quad(lambda t: mp.e ** (t * t), [0, ui / mp.sqrt(2)]) * mp.e ** (-(ui**2) / 2))
           for ui in u]
    np.testing.assert_allclose(M.ringpolymer_casassa(q, [12.0, 0, 0, 2.0]), 2.0 * np.array(ref), rtol=1e-12)
    P1 = np.array(ref)
    np.testing.assert_allclose(M.daisylikering(q, [12.0, 4.0, 0, 2.0]), 2.0 * (P1 + 3 * P1 * P1) / 4, rtol=1e-12)
    for f in (M.daisylikering, M.mmemberedtwistedring):
        assert f(np.array([0.0]), [12.0, 3.3, 0, 2.5])[0] == pytest.approx(2.5)
    # non-integer m: linear between floor(m) and floor(m)+1
    a, b, c = (M.mmemberedtwistedring(q, [12.0, m, 0, 1.0]) for m in (3.0, 3.25, 4.0))
    np.testing.assert_allclose(b, 0.75 * a + 0.25 * c, rtol=1e-13)


@pytest.mark.parametrize("D", [0.7, 1.0, 2.0, 2.00001, 3.0, 4.0, 5.3])
def test_polymer_confined_hyp2f2(D):
    q = np.geomspace(1e-4, 1.0, 20)
    R0 = 15.0
    ref = [float(mp.hyp2f2(D / 2, 1, 1.5, 3, -((qi * R0) ** 2) / 6)) for qi in q]
    np.testing.assert_allclose(M.polymer_confined(q, [R0, D, 1.0]), ref, rtol=1e-9)


def test_dolgushev_against_dblquad_and_forward():
    p = np.array([1.0, 50.0, 3.0, 40.0, 1.3])
    qi = 0.07
    f = lambda nu, mu: float(M._dk_kernel(qi, np.array(mu), np.array(nu), p))
    ref = p[4] * math.sqrt(math.pi) * integrate.dblquad(f, 0, 1, lambda m: m, lambda m: 1, epsabs=0, epsrel=1e-12)[0]
    assert M.dolgushev_krutyeva(np.array([qi]), p)[0] == pytest.approx(ref, rel=1e-11)
    # I(0) = I0 for the integral (fixed factor 2) and |I0| for the discrete branch
    assert M.dolgushev_krutyeva(np.array([0.0]), p)[0] == pytest.approx(1.3, rel=1e-12)
    pm = p.copy()
    pm[4] = -1.3
    assert M.dolgushev_krutyeva(np.array([0.0]), pm)[0] == pytest.approx(1.3, rel=1e-12)


def test_dolgushev_continuum_equals_discrete():
    # 2026-12-12: the continuous chain (cubature branch) is the continuum limit of the discrete Rouse sums with the
    # same d, l, N (before: coefficient 1 at cosh a and a too small by 2 sqrt(N): I(q) grew with q)
    q = np.array([0.01, 0.03, 0.06, 0.1])
    for d in (20.0, 40.0, 200.0):
        p = np.array([1.0, d, 4.0, 200.0, 1.0])
        pm = p.copy()
        pm[4] = -1.0
        np.testing.assert_allclose(M.dolgushev_krutyeva(q, p), M.dolgushev_krutyeva(q, pm), rtol=2e-3)
    # no confinement (d -> inf): the Debye function of R² = N l²
    p = np.array([1.0, 1e9, 4.0, 200.0, 1.0])
    z = (q * 4.0) ** 2 * 200.0 / 6.0
    np.testing.assert_allclose(M.dolgushev_krutyeva(q, p), 2 * (np.expm1(-z) + z) / z**2, rtol=1e-9)
    # strong confinement: I(q) decreases monotonically
    p = np.array([1.0, 5.0, 4.0, 1000.0, 1.0])
    v = M.dolgushev_krutyeva(np.geomspace(1e-3, 1.0, 30), p)
    assert np.all(np.diff(v) < 0)


def test_dolgushev_large_q():
    # 2026-12-18: the integrand is concentrated in t = nu - mu <~ 6/(q² N l²): the former 96 x 96 grid on the triangle
    # was 30 % low at q R0 = 400. Free chain = Debye function up to q R0 = 10^3; strong confinement against dblquad.
    q = np.geomspace(1.0, 25.0, 6)
    p = np.array([1.0, 1e9, 4.0, 100.0, 1.0])
    z = (q * 4.0) ** 2 * 100.0 / 6.0
    np.testing.assert_allclose(M.dolgushev_krutyeva(q, p), 2 * (np.expm1(-z) + z) / z**2, rtol=1e-9)
    p = np.array([1.0, 0.4, 4.0, 100.0, 1.0])
    for qi in (2.0, 10.0):
        def inner(t, qi=qi):  # mu in [0, 1 - t] with the boundary layers (width ~1/a) at both chain ends
            f = lambda mu: float(M._dk_kernel(qi, np.array(mu), np.array(mu + t), p))  # noqa: E731
            L = 1.0 - t
            pts = [0.0, 1e-6 * L, 1e-4 * L, 1e-2 * L, 0.5 * L, L - 1e-2 * L, L - 1e-4 * L, L - 1e-6 * L, L]
            return sum(integrate.quad(f, x0, x1, epsabs=0, epsrel=1e-11, limit=200)[0]
                       for x0, x1 in zip(pts[:-1], pts[1:]))

        tp = [0.0, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1.0]
        ref = sum(integrate.quad(inner, x0, x1, epsabs=0, epsrel=1e-10, limit=200)[0] for x0, x1 in zip(tp[:-1], tp[1:]))
        ref *= p[4] * math.sqrt(math.pi)
        assert M.dolgushev_krutyeva(np.array([qi]), p)[0] == pytest.approx(ref, rel=1e-7)

def test_dolgushev_discrete_free_chain():
    # Rouse eigenvectors cos(p π (n - 1/2)/N): without confinement B_nm = |n - m| l²/6 exactly
    N, l = 50, 3.0
    pp = np.arange(1, N)
    X23 = 1.0 / (24 * N / (l * l) * np.sin(math.pi * pp / (2 * N)) ** 2)
    c = np.cos(np.outer(pp, np.arange(1, N + 1) - 0.5) * math.pi / N)
    B = 2 * np.tensordot(X23, (c[:, :, None] - c[:, None, :]) ** 2, axes=1)
    n = np.arange(N)
    np.testing.assert_allclose(B, np.abs(n[:, None] - n[None, :]) * l * l / 6, atol=1e-12)


def test_bottlebrush_hankel():
    p = np.array([1.0, 10.0, 1.3, 40.0, 5.0])
    for qi in (0.0, 0.05, 0.3):
        g = lambda r: 2 * math.pi * r * float(M.bottlebrush_profile_emp(np.array([r]), p)[0]) * special.j0(qi * r)  # noqa: B023
        ref = integrate.quad(g, 0, 10, epsrel=1e-13)[0] + integrate.quad(g, 10, 400, limit=800, epsrel=1e-13)[0]
        assert M.bottlebrush_emp_f(np.array([qi]), p)[0] == pytest.approx(ref, rel=1e-10)
    p = np.array([1.0, 10.0, 2.0, 40.0, 2.0])
    for qi in (0.0, 0.05, 0.3):
        g = lambda r: 2 * math.pi * r * float(M.bottlebrush_profile_sim(np.array([r]), p)[0]) * special.j0(qi * r)  # noqa: B023
        ref = integrate.quad(g, 0, 300, limit=800, epsrel=1e-13)[0]
        assert M.bottlebrush_sim_f(np.array([qi]), p)[0] == pytest.approx(ref, rel=1e-10)


def test_boucher_planar_is_fourier_of_profile():
    p = np.array([18.0, 0.0, 0, 3.2, 0, 0, 0, 1.7])
    for qi in (0.01, 0.2, 0.7):
        g = lambda x: p[7] * float(M.profile_boucher_planar(np.array([x]), p)[0]) * math.cos(qi * x)  # noqa: B023
        ref = 2 * integrate.quad(g, 0, p[0] / 2, epsrel=1e-13, limit=200)[0]
        assert M.boucher_planar_f(np.array([qi]), p)[0] == pytest.approx(ref, rel=1e-9)
        assert M.boucher_planar(np.array([qi]), p)[0] == pytest.approx(ref**2, rel=1e-9)


def test_sphere_2nd_is_sphere_rc_with_core_volume():
    p = np.array([5.0, 900.0, 400.0, 6.0, 1.0, 0.0, 2.0, 5.0, 40.0, 4.0, 0.1, 0.0])
    q = np.geomspace(1e-3, 0.5, 9)
    pr = p.copy()
    pr[1] = 500.0
    np.testing.assert_allclose(M.sphere_2nd_r_a_rc(q, p), get("ff_sphere_r__a_rc").intensity(q, pr), rtol=1e-14)


def test_broken_worms_star_single_arm_is_koyama():
    q = np.geomspace(1e-3, 1.0, 12)
    np.testing.assert_allclose(M.broken_worms_star(q, [2.0, 150.0, 20.0, 0, 1.0]),
                               get("ff_koyama_worm").intensity(q, [20.0, 150.0, 0, 2.0]), rtol=1e-12)


def test_rod_micelle_orientation_average_cylinder():
    """eps = 1, no shell contrast, phi -> 0: orientation-averaged homogeneous cylinder."""
    R, L = 20.0, 150.0
    p = np.array([R, 1.0, L, 5.0, 2.0, 1.0, 1.0, 1e-12, 1.0, 5.0])
    for qi in (0.01, 0.05, 0.2):
        def g(a):
            u, v = qi * R * math.sin(a), qi * L / 2 * math.cos(a)  # noqa: B023
            A = math.pi * R * R * L * 1.0 * (2 * special.j1(u) / u if u else 1.0) * (math.sin(v) / v if v else 1.0)
            return A * A * math.sin(a)
        ref = integrate.quad(g, 0, math.pi / 2, epsrel=1e-12, limit=400)[0]
        assert M.rodlike_micelle_plusprism(np.array([qi]), p)[0] == pytest.approx(ref, rel=1e-8)


def test_vesicle_variants_identical():
    p = np.array([q.default for q in get("ff_vesicle_peg_piecew_const").params])
    q = np.geomspace(1e-3, 0.3, 7)
    a = get("ff_vesicle_peg_piecew_const").intensity(q, p)
    for n in ("ff_vesicle_peg_piecew_const_thin_approx", "ff_vesicle_peg_gaussian_thin_approx"):
        np.testing.assert_array_equal(get(n).intensity(q, p), a)


def test_twisted_ring_guinier():
    """P_m(q) is even in q: P(q)/P(0) = 1 - (qRg_m)²/3 + O(q⁴), no linear term (fixed 2026-12-10)."""
    import numpy as np
    from pysasfit.studio.ports.micelles_b10 import mmemberedtwistedring
    p = [10.0, 4.0, 0.0, 1.0]
    q = np.array([1e-4, 2e-4])
    d = 1.0 - mmemberedtwistedring(q, p) / mmemberedtwistedring(np.array([0.0]), p)[0]
    assert d[1] / d[0] == pytest.approx(4.0, rel=1e-3)
