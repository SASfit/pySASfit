"""Local planar micelles (plugin local_planar_micelles: DISC / SphULV / EllULV / CylULV + Chain(RW), implemented
2026-12-10) and CopolymerMicelleR^-a (libsasfit sasfit_ff_CoPolymerMicelleSphericalProfile, fixed 2026-12-10).

C comparison against the new C code, plus independent references: forward scattering, scipy quadrature of the
orientation averages, the spheroid surface, the Kratky-Porod limit, the planar formula of DISC+Chains(RW) of
libsasfit, the three parametrisations against each other and the corona space constraint."""

from __future__ import annotations

import ctypes
import importlib.util
import math
import os

import numpy as np
import pytest
from scipy import integrate, special

from pysasfit.studio.ports import get
from pysasfit.studio.ports import planar_micelles as M

HERE = os.path.dirname(os.path.abspath(__file__))
SPECS = {d["name"]: d for d in M.SPECS}


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_lpm", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_lpm")))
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
    p = np.array([q.default for q in get(name).params] + [0.0] * 2)
    for i, (a, b, sc) in SPECS[name]["sample"].items():
        p[i] = math.exp(rng.uniform(math.log(a), math.log(b))) if sc == "log" else rng.uniform(a, b)
    return p


_Q = np.concatenate([[0.0], np.geomspace(1e-4, 3.0, 40)])


@pytest.mark.parametrize("name", sorted(SPECS))
def test_port_matches_c(portref, name):
    ref = _ref(portref, name)
    rng = np.random.default_rng(abs(hash(name)) % 2**32)
    for _ in range(12):
        p = _sample(name, rng)
        c = ref(_Q, p)
        y = get(name)(_Q, p)
        np.testing.assert_allclose(y, c, rtol=1e-9, atol=1e-12 * np.max(np.abs(c)), err_msg=f"{name} {p}")


_LP = [n for n in SPECS if n != "ff_CoPolymerMicelleSphericalProfile"]


def _shape(name):
    return {"disc": "disc", "sphulv": "sph", "ellulv": "ell", "cylulv": "cyl"}[name[3:].split("_")[0]]


def _variant(name):
    return "nagg" if name.endswith("_nagg") else ("lc" if name.endswith(("_lc", "_tc")) else "plain")


@pytest.mark.parametrize("name", _LP)
def test_forward_scattering(name):
    """I(0) = Nagg² (rs + rc)², Nagg = 2 S nagg, L_core (1 - xsolv_core) = 2 nagg V_core."""
    p = _sample(name, np.random.default_rng(3))
    shape, var = _shape(name), _variant(name)
    a, b = p[9], (0.0 if shape in ("disc", "sph") else p[10])
    x = 1.0 - p[6]
    if var == "plain":
        nagg, vc = p[1], p[0] * x / (2.0 * p[1])
    elif var == "lc":
        nagg, vc = p[0] * x / (2.0 * p[1]), p[1]
    else:
        nagg, vc = p[0], p[1]
    N = 2.0 * M.surface(shape, a, b) * nagg
    expect = N * N * (vc * (p[3] - p[5]) + p[2] * (p[4] - p[5])) ** 2
    assert get(name)(np.array([0.0, 1e-9]), p) == pytest.approx([expect, expect], rel=1e-12)


@pytest.mark.parametrize("shape", ["disc", "sph", "ell", "cyl"])
def test_parametrisations_agree(shape):
    base = {"disc": "disc", "sph": "sphulv", "ell": "ellulv", "cyl": "cylulv"}[shape]
    p = np.array([6.0, 0.02, 800.0, 1.5, 0.8, 0.1, 0.3, 3.0, 1.0, 120.0, 1.7 if shape == "ell" else 90.0, 0.0])
    vc = p[0] * (1.0 - p[6]) / (2.0 * p[1])
    q = np.geomspace(1e-3, 2.0, 25)
    plain = get(f"ff_{base}_chain_rw_")(q, p)
    p_lc = p.copy()
    p_lc[1] = vc
    lc = get(f"ff_{base}_chain_rw__{'lc' if shape == 'disc' else 'tc'}")(q, p_lc)
    p_n = p.copy()
    p_n[0], p_n[1] = p[1], vc
    nagg = get(f"ff_{base}_chain_rw__nagg")(q, p_n)
    np.testing.assert_allclose(lc, plain, rtol=1e-13)
    np.testing.assert_allclose(nagg, plain, rtol=1e-13)


def test_disc_equals_libsasfit_planar_formula():
    """DISC+Chain(RW) (plain) = DISC+Chains(RW) of libsasfit (sasfit_planar_gauss_chains, written out here)."""
    Lc, nagg, vb, ec, eb, es, xs, rg, d, D = 5.0, 0.03, 600.0, 1.2, 0.9, 0.2, 0.25, 2.5, 1.1, 150.0
    q = np.geomspace(1e-3, 2.0, 30)
    vc = Lc * (1 - xs) / (2 * nagg)
    N = 2 * math.pi * D * D / 4 * nagg
    rs, rc = vc * (ec - es), vb * (eb - es)
    R = D / 2
    pp = 2 / (q * R) ** 2 * (1 - special.j1(q * D) / (q * R))
    u = (q * rg) ** 2
    fc = 2 * (np.expm1(-u) + u) / u**2
    w = -np.expm1(-u) / u
    fs = np.sin(q * Lc / 2) / (q * Lc / 2)
    cs = np.cos(q * (Lc / 2 + d * rg))
    ref = pp * N * N * rs * rs * fs**2 + N * rc * rc * fc + pp * N * (N - 1) * rc * rc * (w * cs) ** 2 \
        + 2 * pp * N * N * rs * rc * w * fs * cs
    y = get("ff_disc_chain_rw_")(q, [Lc, nagg, vb, ec, eb, es, xs, rg, d, D, 0.0])
    np.testing.assert_allclose(y, ref, rtol=1e-8)  # J1 cancellation of the plain formula at small q D


@pytest.mark.parametrize("eps", [0.2, 0.5, 0.9, 1.1, 2.0, 5.0])
def test_spheroid_surface(eps):
    a = 3.0
    num = 2 * math.pi * integrate.quad(lambda t: a * math.sin(t) * math.hypot(a * math.cos(t), eps * a * math.sin(t)),
                                       0, math.pi, epsabs=0, epsrel=1e-13)[0]  # fmt: skip
    assert M.surface("ell", a, eps) == pytest.approx(num, rel=1e-12)


@pytest.mark.parametrize("q", [1e-3, 0.05, 0.3, 1.5, 3.0])
def test_pprime_quadrature(q):
    R, eps, H = 80.0, 0.6, 150.0

    def ell(al):  # thin shell of ff_ellipsoidal_shell_0, normalised (2026-12-23)
        s2 = math.sin(al) ** 2
        g2 = s2 + (eps * math.cos(al)) ** 2
        x = q * R * math.sqrt(g2)
        phi = 3 * (math.sin(x) - x * math.cos(x)) / x**3
        a = phi + 3 * eps * (eps * (1 - s2) + s2) / (g2 * (1 + 2 * eps)) * (math.sin(x) / x - phi)
        return a * a * math.sin(al)

    def cyl(al):
        x, y = q * R * math.sin(al), q * H * math.cos(al) / 2
        xi = R / (R + H) * (2 * special.j1(x) / x if x else 1.0) * math.cos(y) \
            + H / (R + H) * special.j0(x) * (math.sin(y) / y if y else 1.0)
        return xi * xi * math.sin(al)

    kw = {"limit": 2000, "epsabs": 0, "epsrel": 1e-12}
    assert M.pprime(q, "ell", R, eps)[0] == pytest.approx(integrate.quad(ell, 0, math.pi / 2, **kw)[0], rel=1e-9)
    assert M.pprime(q, "cyl", R, H)[0] == pytest.approx(integrate.quad(cyl, 0, math.pi / 2, **kw)[0], rel=1e-9)
    assert M.pprime(q, "ell", R, 1.0)[0] == pytest.approx(M.pprime(q, "sph", R)[0], rel=1e-14)


def test_pprime_limits():
    for shape, a, b in (("disc", 100.0, 0.0), ("sph", 50.0, 0.0), ("ell", 50.0, 2.0), ("cyl", 50.0, 200.0)):
        assert M.pprime(np.array([0.0, 1e-7]), shape, a, b) == pytest.approx([1.0, 1.0], abs=1e-10)
    # Kratky-Porod: thin surfaces of equal area scatter alike at q >> 1/size (mean over oscillations)
    q = np.linspace(0.5, 1.5, 4001)
    R = 100.0
    sph = np.mean(M.pprime(q, "sph", R) * q * q)
    disc = np.mean(M.pprime(q, "disc", 4 * R) * q * q)  # disc face pi D²/4 = 4 pi R²
    assert sph == pytest.approx(1 / (2 * R * R), rel=1e-2)
    assert disc == pytest.approx(1 / (2 * R * R), rel=1e-2)


def test_ell_ulv_pprime_is_the_thin_ellipsoidal_shell():
    """EllULV uses the P' of the thin spheroidal shell of ff_ellipsoidal_shell_0 (as ThinEllShell), normalised."""
    from pysasfit.studio.ports import thin_objects as T

    q = np.geomspace(1e-4, 1.0, 40)
    for eps in (0.4, 2.0):
        ref = T.thin_ellipsoidal_shell_pprime(q, 50.0, eps, 0.0) / (4 * math.pi / 3 * (1 + 2 * eps) * 50.0**2) ** 2
        np.testing.assert_allclose(M.pprime(q, "ell", 50.0, eps), ref, rtol=1e-13)


@pytest.mark.parametrize("eps,tol", [(0.5, 0.04), (0.8, 0.015), (1.25, 0.03), (2.0, 0.12)])
def test_ell_ulv_pprime_close_to_uniform_layer(eps, tol):
    """P' of a thin layer of uniform thickness on the spheroid (surface integral) vs the thin-shell P' used by EllULV."""
    R = 50.0
    xm, wm = np.polynomial.legendre.leggauss(160)
    mu, wm = 0.5 * (xm + 1), 0.5 * wm
    xt, wt = np.polynomial.legendre.leggauss(320)
    th, wt = 0.5 * math.pi * (xt + 1), 0.5 * math.pi * wt
    ds = 2 * math.pi * R * np.sin(th) * np.hypot(eps * R * np.sin(th), R * np.cos(th)) * wt
    q = np.linspace(0.004, 0.4, 60)
    uni = np.array([np.sum(wm * ((special.j0(qi * R * np.outer(np.sqrt(1 - mu * mu), np.sin(th)))
                                  * np.cos(qi * eps * R * np.outer(mu, np.cos(th)))) @ ds / ds.sum()) ** 2) for qi in q])
    np.testing.assert_allclose(M.pprime(q, "ell", R, eps), uni, rtol=tol)


def test_ell_ulv_reduces_to_sph_ulv():
    p = np.array([0.02, 300.0, 800.0, 1.5, 0.8, 0.1, 0.3, 3.0, 1.0, 120.0, 1.0])
    q = np.geomspace(1e-3, 2.0, 20)
    np.testing.assert_allclose(get("ff_ellulv_chain_rw__nagg")(q, p), get("ff_sphulv_chain_rw__nagg")(q, p[:10]),
                               rtol=1e-13)  # fmt: skip


def test_volumes():
    p = np.array([6.0, 0.02, 800.0, 1.5, 0.8, 0.1, 0.3, 3.0, 1.0, 120.0, 90.0])
    v = get("ff_cylulv_chain_rw_").volume
    assert v(np.array([6.0]), p, 0)[0] == pytest.approx((2 * math.pi * 120.0**2 + 2 * math.pi * 120.0 * 90.0) * 6.0)
    assert v(np.array([50.0]), p, 9)[0] == pytest.approx((2 * math.pi * 50.0**2 + 2 * math.pi * 50.0 * 90.0) * 6.0)


# ---------------------------------------------------------------------------------------------- CopolymerMicelleR^-a
_CPM = "ff_CoPolymerMicelleSphericalProfile"


def test_copolymer_forward_scattering():
    p = np.array([8.0, 200.0, 900.0, 1.2, 0.7, 0.1, 2.0, 20.0, 80.0, 8.0])
    nagg = 4 / 3 * math.pi * p[0] ** 3 / p[1]
    expect = nagg**2 * (p[1] * (p[3] - p[5]) + p[2] * (p[4] - p[5])) ** 2
    assert get(_CPM)(np.array([0.0]), p)[0] == pytest.approx(expect, rel=1e-12)


@pytest.mark.parametrize("rc,vc,vsh,alpha,t", [(8.0, 200.0, 900.0, 2.5, 20.0), (5.0, 50.0, 2000.0, 1.0, 40.0),
                                              (10.0, 100.0, 300.0, 3.0, 8.0), (10.0, 100.0, 300.0, 2.9, 1.0)])
def test_copolymer_corona_constraint(rc, vc, vsh, alpha, t):
    nagg = 4 / 3 * math.pi * rc**3 / vc
    tt, ae = M._corona(rc, t, alpha, nagg, vsh)
    cap = rc**ae * M._rma_norm(rc, rc + tt, ae)
    if tt > t:  # compact corona
        assert ae == 0.0 and cap == pytest.approx(nagg * vsh, rel=1e-12)
    elif ae < alpha:  # alpha reduced to the value that fits
        assert cap == pytest.approx(nagg * vsh, rel=1e-10)
    else:
        assert cap >= nagg * vsh


def test_copolymer_corona_amplitude():
    rc, rm, alpha = 6.0, 30.0, 1.7
    for q in (0.0, 0.05, 0.4, 2.0):
        num = integrate.quad(lambda r, q=q: r ** (2 - alpha) * (math.sin(q * r) / (q * r) if q else 1.0), rc, rm,
                             limit=500, epsabs=0, epsrel=1e-13)[0]  # fmt: skip
        den = integrate.quad(lambda r: r ** (2 - alpha), rc, rm, epsabs=0, epsrel=1e-13)[0]
        assert M.corona_amplitude(np.array([q]), rc, rm, alpha)[0] == pytest.approx(num / den, rel=1e-11, abs=1e-14)


def test_worm_exv_matches_c(portref):
    ref = _ref(portref, "ff_WormLikeChainEXV")
    q = np.concatenate([[0.0], np.geomspace(1e-3, 5.0, 40)])
    for L, b in ((80.0, 8.0), (10.0, 20.0), (500.0, 2.0)):
        np.testing.assert_allclose(M.worm_like_chain_exv(q, L, b), ref(q, [1.0, L, b, 0.0]), rtol=1e-12)
