"""The last C templates of the plugins, filled in 2026-12-11 (patch 15p): local_cyl_micelle (18), the vesicles of
sphericalshells (3), icosahedra/hexahedra opo (4), sphere_smooth_interface+R^-a_Nagg, Boolean intersection model,
spheroid with two gamma distributions, carved triaxial ellipsoidal shell and the t_r_y distributions G-C{E},
LL-L{GL}, P-W{GL}, E-L{LL}.

Ports against the new C code, plus independent references (forward scattering, limits that reduce to other models,
mpmath divided differences, scipy quadrature, brute-force averages)."""

from __future__ import annotations

import ctypes
import importlib.util
import math
import os

import mpmath as mp
import numpy as np
import pytest
from scipy import integrate, special, stats

from pysasfit.studio.ports import cyl_micelles as CM
from pysasfit.studio.ports import distributions as DI
from pysasfit.studio.ports import get
from pysasfit.studio.ports import opo as OPO
from pysasfit.studio.ports import stochastic as ST
from pysasfit.studio.ports import triax_ellip_shell as TES
from pysasfit.studio.ports import vesicles as VE
from pysasfit.studio.ports import worms as WO

HERE = os.path.dirname(os.path.abspath(__file__))


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_15p", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_15p")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _c(lib, name, x, p, suffix="", dist=None):
    f = getattr(lib, "sasfit_" + name + suffix)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)] + ([ctypes.c_int] if dist is not None else [])
    out = []
    for v in x:
        s = _Param()
        s.p[: len(p)] = [float(u) for u in p]
        out.append(f(float(v), ctypes.byref(s)) if dist is None else f(float(v), ctypes.byref(s), dist))
        if s.errStatus:
            raise RuntimeError(s.errStr.decode())
    return np.array(out)


def _sample(spec_dict, rng):
    name = spec_dict["name"]
    p = np.array([q.default for q in get(name).params] + [0.0] * 4)
    for i, (a, b, sc) in spec_dict["sample"].items():
        p[i] = math.exp(rng.uniform(math.log(a), math.log(b))) if sc == "log" else rng.uniform(a, b)
    return p


def _close(y, c, rtol):
    np.testing.assert_allclose(y, c, rtol=rtol, atol=1e-13 * np.max(np.abs(c)))


# ---------------------------------------------------------------------------------------------- C comparison
_Q = np.concatenate([[0.0], np.geomspace(1e-4, 3.0, 30)])
_FAST = [d for d in CM.SPECS + VE.SPECS]


@pytest.mark.parametrize("d", _FAST, ids=[d["name"] for d in _FAST])
def test_port_matches_c(portref, d):
    rng = np.random.default_rng(abs(hash(d["name"])) % 2**32)
    for _ in range(6):
        p = _sample(d, rng)
        _close(get(d["name"])(_Q, p), _c(portref, d["name"], _Q, p), 1e-9)


@pytest.mark.parametrize("name", ["ff_hexahedra__opo_", "ff_icosahedra__opo_", "ff_hexahedra__opo_random_",
                                  "ff_icosahedra__opo_random_", "ff_sphere_smooth_interface_r__a_nagg",
                                  "ff_boolean_intersection_model", "ff_spheroid_w_dbl_sz_distr",
                                  "ff_carved_triax_ellip_shell"])  # fmt: skip
def test_other_ports_match_c(portref, name):
    d = next(s for m in (OPO, TES) for s in m.SPECS if s["name"] == name) if name not in (
        "ff_sphere_smooth_interface_r__a_nagg", "ff_boolean_intersection_model") else None
    rng = np.random.default_rng(7)
    q = np.array([0.0, 1e-3, 0.03, 0.2, 0.6])
    for _ in range(2 if "random" in name or "carved" in name else 4):
        if d is not None:
            p = _sample(d, rng)
        elif name.startswith("ff_sphere"):
            p = [rng.uniform(5, 200), rng.uniform(0.5, 20), rng.uniform(100, 2000), rng.uniform(0.5, 6), 1.0, 0.3,
                 rng.uniform(0, 2.9), rng.uniform(1, 20), 40.0, 4.0, 0.2, 0.0, rng.uniform(0, 3)]
        else:
            p = [1.0, rng.uniform(0.1, 0.9), rng.uniform(5, 30), rng.uniform(0.05, 0.5)]
        p = np.asarray(p, float)
        rtol = 2e-3 if "boolean" in name else 1e-8
        _close(get(name)(q, p), _c(portref, name, q, p), rtol)  # q = 0: C forward branch (2026-12-12)


_SDS = {"sd_g_c_e__": [1.3, 0, 60, 0, 2, 2, 0.7], "sd_ll_l_gl__": [1.1, 0, 60, 0, 10, 2, 0.5, 2],
        "sd_p_w_gl__": [0.9, 0.8, 1.5, 2, 8], "sd_e_l_ll_": [1.2, 0, 0, 0, 0.5, 1.2, 0.8]}


@pytest.mark.parametrize("name", list(_SDS))
def test_distributions_match_c(portref, name):
    p = _SDS[name]
    x = np.linspace(0.0, 59.0, 40)
    y = np.linspace(0.01, 0.99, 20)
    sp = get(name)
    _close(sp(x, p), _c(portref, name, x, p), 1e-12)
    for dist, arg in ((4, x), (1, y), (2, y), (8, np.array([0.0])), (9, np.array([0.0])), (10, np.array([0.0]))):
        _close(sp.volume(arg, p, dist), _c(portref, name, arg, p, "_v", dist), 1e-12)


# ---------------------------------------------------------------------------------------------- local_cyl_micelle
@pytest.mark.parametrize("d", CM.SPECS, ids=[d["name"] for d in CM.SPECS])
def test_cyl_micelles_forward_scattering(d):
    p = _sample(d, np.random.default_rng(11))
    name = d["name"]
    kind = name[3:].split("_rc")[0].split("_nagg")[0]
    var = "nagg" if name.endswith("_nagg") else ("rc" if name.endswith("_rc") else "plain")
    x = 0.0 if kind == "rod_exp" else p[6]
    if kind.startswith("cyl"):
        H = p[9]
        if var == "plain":
            R = p[0]
            N = p[1] * (2 * math.pi * R * H + 2 * math.pi * R * R)
            vc = math.pi * R * R * H * (1 - x) / N
        elif var == "rc":
            vc = p[1]
            N = math.pi * p[0] ** 2 * H * (1 - x) / vc
        else:
            N, vc = p[0], p[1]
    else:
        _, N, vc = CM._rod_core(var, p[0], p[1], x, p[9])
    expect = (N * vc * (p[3] - p[5]) + N * p[2] * (p[4] - p[5])) ** 2
    assert get(name)(np.array([0.0]), p)[0] == pytest.approx(expect, rel=1e-12)


def test_rod_pp_and_kholodenko():
    q = np.geomspace(1e-4, 2.0, 30)
    H = 150.0
    ref = [integrate.quad(lambda u, qq=qq: (np.sinc(qq * H * u / 2 / np.pi)) ** 2, 0, 1, epsabs=0, epsrel=1e-13,
                          limit=500)[0] for qq in q]  # fmt: skip
    np.testing.assert_allclose(CM.rod_pp(q, H), ref, rtol=1e-10)
    # Kholodenko worm: as the worms port below its cut-off (pi/(qL) beyond 10 pi/b)
    b, L = 20.0, 1000.0
    qq = np.geomspace(1e-3, 1.0, 20)
    np.testing.assert_allclose(CM.kholodenko(qq, b, L), WO.kholodenko(qq, b, L), rtol=1e-9)


# ---------------------------------------------------------------------------------------------- vesicles
def test_bilayered_vesicle_is_shell_sum():
    q = np.geomspace(1e-3, 1.0, 20)
    Rc, th, tt, es, eh, et = 40.0, 1.5, 3.0, 6.0, 2.0, -0.4

    def K(r, eta):
        x = q * r
        return 4 * np.pi / 3 * r**3 * eta * 3 * (np.sin(x) - x * np.cos(x)) / x**3

    F = K(Rc + 2 * th + tt, eh - es) + K(Rc + th + tt, et - eh) + K(Rc + th, eh - et) + K(Rc, es - eh)
    np.testing.assert_allclose(get("ff_bilayered_vesicle")(q, [Rc, th, tt, es, eh, et]), F * F, rtol=1e-10)


def test_rnd_mlv_concentric_and_random_walk():
    q = np.geomspace(1e-3, 0.5, 15)
    p = [40.0, 4.0, 6.0, 0.0, 1.0, 0.0, 4, 0.0, 0.0]
    R = 40.0 + np.arange(4) * 10.0
    F = sum(VE._k(q, r + 4.0, 1.0) - VE._k(q, r, 1.0) for r in R)
    np.testing.assert_allclose(get("ff_rnd_multilamellar_vesicle")(q, p), F * F, rtol=1e-12)
    # displacement average = brute-force random walk (steps uniform in [0, a], isotropic directions)
    p[3] = 0.8
    rng = np.random.default_rng(3)
    nmc = 20000
    steps = rng.uniform(0, 0.8 * 6.0, (nmc, 3))
    v = rng.normal(size=(nmc, 3, 3))
    v /= np.linalg.norm(v, axis=2, keepdims=True)
    pos = np.concatenate([np.zeros((nmc, 1, 3)), np.cumsum(steps[:, :, None] * v, axis=1)], axis=1)
    Fi = np.array([VE._k(q, r + 4.0, 1.0) - VE._k(q, r, 1.0) for r in R])  # (4, q)
    d = np.linalg.norm(pos[:, :, None, :] - pos[:, None, :, :], axis=-1)  # (mc, 4, 4)
    j0 = np.sinc(q[None, None, None, :] * d[..., None] / np.pi).mean(axis=0)
    mc = np.einsum("iq,jq,ijq->q", Fi, Fi, j0)
    np.testing.assert_allclose(get("ff_rnd_multilamellar_vesicle")(q, p), mc, rtol=2e-2)


def test_rnd_mlv2_reduces_to_mlv1_and_mc_is_consistent():
    q = np.geomspace(1e-3, 0.5, 12)
    p2 = [4.0, 0.0, 40.0, 0.0, 4, 0.0, 6.0, 0.0, 0.5, 1.0]
    p1 = [40.0, 4.0, 6.0, 0.5, 1.0, 0.0, 4, 0.0, 0.0]
    np.testing.assert_allclose(get("ff_rnd_multilamellar_vesicle_2")(q, p2), get("ff_rnd_multilamellar_vesicle")(q, p1),
                               rtol=1e-12)  # fmt: skip
    # tiny thickness fluctuations: Monte Carlo -> deterministic value
    p2[1] = p2[7] = 1e-6
    np.testing.assert_allclose(VE.rnd_mlv2(q, p2, nav=20), get("ff_rnd_multilamellar_vesicle")(q, p1), rtol=1e-5)


# ---------------------------------------------------------------------------------------------- opo
def test_icosahedron_amplitude_against_mpmath():
    mp.mp.dps = 40

    def dd(x):
        x = [mp.mpf(v) for v in x]
        s = 0
        for k in range(4):
            pr = 1
            for j in range(4):
                if j != k:
                    pr *= x[k] - x[j]
            s += mp.e ** (1j * x[k]) / pr
        return s

    rng = np.random.default_rng(5)
    for Q in rng.normal(size=(4, 3)) * np.array([[1.0], [3.0], [8.0], [0.2]]):
        ref = sum(6 * vt * (1j * dd([0] + [float(Q @ OPO._ICO_V[i]) for i in f]))
                  for f, vt in zip(OPO._ICO_F, OPO._ICO_VT))  # fmt: skip
        assert OPO.F_icosahedron(Q[None, :])[0] == pytest.approx(float(mp.re(ref)), rel=1e-11, abs=1e-12)
    assert OPO.F_icosahedron(np.zeros((1, 3)))[0] == pytest.approx(OPO.ICO_VOLUME, rel=1e-14)


def test_hexahedron_is_parallelepiped_of_half_size():
    q = np.geomspace(1e-3, 1.0, 10)
    p = [10.0, 1, 0, 0, 1.3, 0, 1, 0, 0.7, 0, 0, 1, 1.0, 0.0, 20.0, 30.0, 10.0, 15.0]
    ph = list(p)
    ph[0] = 5.0
    np.testing.assert_allclose(get("ff_hexahedra__opo_")(q, p), get("ff_parallelepiped_opo")(q, ph), rtol=1e-12)
    np.testing.assert_allclose(get("ff_hexahedra__opo_random_")(q, p[:14]),
                               get("ff_parallelepiped_opo_random")(q, ph[:14]), rtol=1e-6)  # fmt: skip


# ---------------------------------------------------------------------------------------------- others
def test_smooth_interface_limit():
    q = np.geomspace(1e-3, 1.0, 12)
    p = [60.0, 300.0, 900.0, 1.5, 0.8, 0.1, 2.0, 10.0, 40.0, 4.0, 0.2, 0.0, 0.0]
    np.testing.assert_allclose(get("ff_sphere_smooth_interface_r__a_nagg")(q, p), get("ff_sphere_r__a_nagg")(q, p[:12]),
                               rtol=1e-12)  # fmt: skip


def test_boolean_intersection_against_quad():
    p = [1.0, 0.4, 10.0, 0.2]
    f1 = 1 - math.sqrt(0.6)
    solid = (1 - f1) ** 2

    def gam(r):
        sc = 1 - 2 * f1 + f1 * f1 * math.exp(float(ST.theta_k(np.array([r]), f1, 10.0, 0.2)[0]))
        return (sc * sc - solid * solid) / ((1 - solid) * solid)

    assert gam(0.0) == pytest.approx(1.0, rel=1e-12)
    for q in (0.01, 0.1):
        ref = integrate.quad(lambda r, q=q: 4 * math.pi * r * r * gam(r) * (math.sin(q * r) / (q * r)), 0, 200, limit=400,
                             epsabs=0, epsrel=1e-11)[0]  # fmt: skip
        assert get("ff_boolean_intersection_model")(np.array([q]), p)[0] == pytest.approx(ref, rel=1e-8)


# I(0) by 30-digit mpmath quadrature of int 4 pi r^2 gamma(r) dr (2026-12-12)
_BOOL_I0 = [("ff_boolean_intersection_model", [1.0, 0.3, 10.0, 0.2], 3153.80601588444),
            ("ff_boolean_union_model", [1.0, 0.3, 10.0, 0.2], 4455.39246163493),
            ("ff_boolean_union_model", [1.0, 0.7, 5.0, 0.5], 13065.6170135932),
            ("ff_boolean_union_model", [1.0, 0.1, 20.0, 0.35], 60119.918556624),
            ("ff_dead_leaves_model", [1.0, 0.3, 10.0, 0.2], 4241.54769017307),
            ("ff_dead_leaves_model", [1.0, 0.7, 5.0, 0.5], 8307.92521112794),
            ("ff_boolean_union_model", [1.0, 0.3, 10.0, 0.0], 2673.62917082542824)]  # monodisperse, closed covariogram


@pytest.mark.parametrize("name,p,ref", _BOOL_I0)
def test_boolean_forward_scattering(portref, name, p, ref):
    """C used to return NaN at q = 0 (Ooura transform divides by q) and lost ~1e-8 to 1+erf cancellation in ThetaK."""
    p = np.asarray(p, float)
    c0 = _c(portref, name, np.array([0.0]), p)[0]
    assert c0 == pytest.approx(ref, rel=1e-11)
    assert get(name)(np.array([0.0]), p)[0] == pytest.approx(ref, rel=1e-8)
    if p[3] > 0:  # continuity with the Ooura branch (intdeo is poor for narrow / monodisperse radii)
        assert _c(portref, name, np.array([1e-5]), p)[0] == pytest.approx(c0, rel=1e-7)


def test_dbl_spheroid_narrow_limit():
    """Narrow gamma distributions (k -> inf): the monodisperse randomly oriented spheroid (shape mean of both axes)."""
    q = np.array([0.02, 0.1, 0.3])
    k = 4000.0
    p = [12.0, k, 8.0, k, 1.0]
    Rp, Re = 12.0 * k / (k - 1), 8.0 * k / (k - 1)  # means of the gamma distributions

    def mono(qq):
        f = lambda mu: (4 * np.pi / 3 * Re * Re * Rp * OPO._sds_phi(qq * math.sqrt(Re * Re * (1 - mu * mu) + Rp * Rp * mu * mu))) ** 2
        return integrate.quad(f, 0, 1, epsabs=0, epsrel=1e-12)[0]

    np.testing.assert_allclose(get("ff_spheroid_w_dbl_sz_distr")(q, p), [mono(x) for x in q], rtol=2e-3)


def test_carved_shell_limits_and_amplitude():
    # complete homothetic shell of a sphere: analytic
    q = np.array([1e-3, 0.1, 0.4])
    R, r0 = 8.0, 0.5

    def K(r):
        x = q * r
        return 4 * np.pi / 3 * r**3 * 3 * (np.sin(x) - x * np.cos(x)) / x**3

    shell = K(R) - K(r0 * R)
    np.testing.assert_allclose(get("ff_carved_triax_ellip_shell")(q, [R, R, R, r0, np.pi / 2, 0, 1.0, 0.0]), shell**2,
                               rtol=1e-11)  # fmt: skip
    # belt amplitude against a direct cubature in the unit-sphere frame
    qp, mu, alpha = 5.0, 0.6, 0.7
    qz, qr = qp * mu, qp * math.sqrt(1 - mu * mu)
    f = lambda lam, r: special.j0(qr * r * math.cos(lam)) * math.cos(qz * r * math.sin(lam)) * math.cos(lam) * r * r
    ref = 4 * math.pi * integrate.dblquad(f, r0, 1.0, 0.0, alpha, epsabs=0, epsrel=1e-12)[0]
    assert TES.carved_amplitude(np.array([qp]), np.array([mu]), r0, alpha)[0] == pytest.approx(ref, rel=1e-10)
    assert TES.carved_amplitude(np.array([0.0]), np.array([1.0]), r0, alpha)[0] == pytest.approx(
        4 * math.pi / 3 * (1 - r0**3) * math.sin(alpha), rel=1e-14)


@pytest.mark.parametrize("cls,args", [(DI._GCE, (2.0, 2.0, 0.7)), (DI._LLLGL, (10.0, 2.0, 0.5, 2.0)),
                                      (DI._PWGL, (0.8, 1.5, 2.0, 8.0)), (DI._ELLL, (0.5, 1.2, 0.8))])  # fmt: skip
def test_try_distributions_consistent(cls, args):
    d = cls(*args)
    lo = -np.inf if not np.isfinite(d.lo) else d.lo
    tot = integrate.quad(lambda x: float(d.pdf(np.array([x]))[0]), lo, np.inf, limit=500, epsabs=0, epsrel=1e-11)[0]
    assert tot == pytest.approx(1.0, rel=1e-9)
    for y in (0.1, 0.5, 0.9):
        x0 = float(d.Q(np.array([y]))[0])
        assert float(d.cdf(np.array([x0]))[0]) == pytest.approx(y, rel=1e-12)
        assert integrate.quad(lambda x: float(d.pdf(np.array([x]))[0]), lo, x0, limit=500, epsabs=0,
                              epsrel=1e-11)[0] == pytest.approx(y, rel=1e-9)  # fmt: skip


def test_try_special_cases():
    x = np.linspace(-5, 25, 31)
    np.testing.assert_allclose(DI._LLLGL(10.0, 2.0, 1.0, 1.0).pdf(x), stats.logistic.pdf(x, 10.0, 2.0), rtol=1e-12)
    xp = np.linspace(0.1, 25, 31)
    np.testing.assert_allclose(DI._PWGL(1.0, 1.0, 2.0, 8.0).pdf(xp), stats.weibull_min.pdf(xp, 2.0, scale=8.0), rtol=1e-12)
    np.testing.assert_allclose(DI._GCE(2.0, 1.0, 1.0).pdf(x), stats.cauchy.pdf(x, scale=2.0), rtol=1e-12)
