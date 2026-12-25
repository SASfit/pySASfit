"""Batch 10 / sqliquid (2026-11-27): liquid-state structure factors against the C reference (port_reference) and
independent checks (PY compressibility, high-q limits, Akima tables against GSL)."""

from __future__ import annotations

import ctypes
import ctypes.util
import importlib.util
import math
import os
import zlib

import numpy as np
import pytest

from pysasfit.studio import ports
from pysasfit.studio.ports import sqliquid as M

HERE = os.path.dirname(os.path.abspath(__file__))
SPECS = {d["name"]: d for d in M.SPECS}


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_sql", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_sql")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _c(lib, name, q, p):
    f = getattr(lib, "sasfit_" + name)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]
    out = []
    for x in q:
        s = _Param()
        s.p[: len(p)] = [float(v) for v in p]
        out.append(f(float(x), ctypes.byref(s)))
        if s.errStatus:
            return None
    return np.array(out)


def _sample(d, rng):
    p = np.zeros(len(d["parameters"]))
    for i, (a, b, sc) in d["sample"].items():
        p[i] = math.exp(rng.uniform(math.log(a), math.log(b))) if sc == "log" else rng.uniform(a, b)
    return p


_NO_C = {f"sq_sq_oz_{n}" for n in range(1, 7)}  # tables filled through xarr/yarr (not in the shim)


@pytest.mark.parametrize("name", [n for n in SPECS if n not in _NO_C])
def test_against_c(portref, name):
    d = SPECS[name]
    if name == "sq_clusteryukawa":
        try:
            ports.get("sq_paracrystal_1d_random")
        except KeyError:
            pytest.skip("needs the port of sq_paracrystal_1d_random (sub-batch sqother)")
    rng = np.random.default_rng(zlib.crc32(name.encode()))
    n_ok = 0
    for _ in range(10):
        p = _sample(d, rng)
        x = np.linspace(2.01, 8.0, 30) * p[0] if "potential" in name else np.linspace(0.5, 6.0, 30) * p[0] if name.endswith("_gr") else np.geomspace(0.1, 20.0, 30) / max(p[0], 1e-3)
        c = _c(portref, name, x, p)
        if c is None:  # C refuses the parameters (e.g. no solution of the MSA)
            continue
        if name in ("sq_two_yukawa", "sq_one_yukawa", "sq_clusteryukawa") and np.min(c) <= 0:
            continue  # unphysical root branch: the root selection of C (cpoly) and numpy may differ
        try:
            y = d["intensity"](x, p)
        except ValueError:
            if name.startswith("sq_RFA") and np.all(c == 1.0):
                continue  # C: no solution -> returns 1 (with a message)
            raise
        scale = np.maximum(np.abs(c), 1e-3 * np.max(np.abs(c)))
        np.testing.assert_array_less(np.abs(y - c) / scale, max(d["rtol"], 1e-13), err_msg=f"{name} {p}")
        n_ok += 1
    assert n_ok >= 2, f"{name}: too few parameter sets accepted by C"


def test_py_compressibility_and_high_q():
    # Percus-Yevick: S(0) = (1-eta)^4/(1+2 eta)^2; all hard-sphere variants -> 1 for q -> inf
    for eta in (0.05, 0.2, 0.4):
        assert M.hs_py(np.array([0.0]), 5.0, eta)[0] == pytest.approx((1 - eta) ** 4 / (1 + 2 * eta) ** 2, rel=1e-12)
        for k in ("py", "lhr", "mv", "4_3", "cs", "gh"):
            y = SPECS[f"sq_hard_sphere__{k}_"]["intensity"](np.array([200.0]), np.array([5.0, eta]))
            assert abs(y[0] - 1) < 2e-3


def test_rfa_carnahan_starling_compressibility():
    # RFA with the CS equation of state: S(q->0) = chi_CS = (1-eta)^4/(1+4eta+4eta^2-4eta^3+eta^4)
    # (the C code cancels for q sigma < ~0.01; the port uses a Taylor series from a Cauchy integral there)
    for eta in (0.1, 0.3):
        y = SPECS["sq_hard_sphere__cs_"]["intensity"](np.array([0.0, 1e-6]), np.array([5.0, eta]))
        assert y[1] == pytest.approx(y[0], rel=1e-9)
        y = y[0]
        assert y == pytest.approx((1 - eta) ** 4 / (1 + 4 * eta + 4 * eta**2 - 4 * eta**3 + eta**4), rel=1e-6)


def test_sticky_zero_fp_and_rmsa_s0():
    q = np.linspace(0.01, 1.0, 7)
    assert np.all(SPECS["sq_sticky_hard_sphere"]["intensity"](q, np.array([10.0, 0.0, 1.0])) == 1.0)
    # RMSA: S(0) = -1/a (exact), continuous across the small-K series (K <= 0.02)
    p = np.array([30.0, 20.0, 0.05, 298.0, 0.01, 78.0])
    s = SPECS["sq_RMSA"]["intensity"](np.array([0.0, 0.0199 / 60.0, 0.0201 / 60.0]), p)
    # the jump across K = 0.02 is the truncation error of the series; 1e-6 until 2026-12-24, slightly more with the
    # Windows libm
    assert abs(s[1] - s[2]) < 5e-6 * s[1] and abs(s[0] - s[1]) < 1e-3 * s[0]


def test_oz_table_against_gsl_akima():
    path = ctypes.util.find_library("gsl")
    if path is None:
        pytest.skip("libgsl not found")
    g = ctypes.CDLL(path)
    g.gsl_spline_alloc.restype = ctypes.c_void_p
    g.gsl_spline_alloc.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
    g.gsl_spline_init.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.c_size_t]
    g.gsl_spline_eval.restype = ctypes.c_double
    g.gsl_spline_eval.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_void_p]
    ak = ctypes.c_void_p.in_dll(g, "gsl_interp_akima")
    x = np.linspace(0.1, 20, 37) ** 1.2
    y = 1 - np.sin(x) / x + 0.1 * np.cos(2 * x)
    s = g.gsl_spline_alloc(ak, len(x))
    g.gsl_spline_init(s, (ctypes.c_double * len(x))(*x), (ctypes.c_double * len(y))(*y), len(x))
    xs = np.linspace(x[0], x[-1], 300)
    c = np.array([g.gsl_spline_eval(s, v, None) for v in xs])
    try:
        M.set_oz_table(3, x, y)
        np.testing.assert_allclose(SPECS["sq_sq_oz_3"]["intensity"](xs / 2.0, np.array([1.0])), c, rtol=0, atol=1e-13)
        assert SPECS["sq_sq_oz_3"]["intensity"](np.array([x[-1]]), np.array([1.0]))[0] == 1.0  # outside: 1
        assert SPECS["sq_sq_oz_4"]["intensity"](np.array([1.0]), np.array([1.0]))[0] == 1.0  # no table: 1
    finally:
        M.clear_oz_table()


def test_defaults_valid():
    for name in SPECS:
        if name == "sq_clusteryukawa":
            continue
        s = ports.get(name)
        p = np.array([q.default for q in s.params])
        s.validate(p)
        x = np.linspace(2.5, 6, 5) * p[0] if "potential" in name else np.geomspace(0.01, 1, 5)
        assert np.all(np.isfinite(s.intensity(x, p))), name


def test_rmsa_large_screening_branch_is_continuous():
    """k > 15 uses the asymptotic solution; with W56 = M5 L6 - L5 M6 it joins the full solve smoothly."""
    import math
    import numpy as np
    from pysasfit.studio.ports.sqliquid import rmsa_solve, rmsa_sq
    K = np.array([0.5, 2.0, 2 * math.pi, 10.0])
    for phi, gek in ((0.05, 0.5), (0.2, 2.0), (0.35, 2.0)):
        lo = rmsa_sq(K, rmsa_solve(phi, gek, 14.9999))
        hi = rmsa_sq(K, rmsa_solve(phi, gek, 15.0001))
        np.testing.assert_allclose(hi, lo, rtol=1e-3)


_SMALLQ = ["sq_hard_sphere__py_", "sq_hard_sphere_hard_shell_py", "sq_hard_sphere__gh_", "sq_sticky_hard_sphere",
           "sq_sticky_hard_sphere_2", "sq_square_well_potential", "sq_thin_square_well_potential",
           "sq_hard_sphere__cs_", "sq_hard_sphere__mv_", "sq_hard_sphere__4_3_", "sq_hard_sphere__lhr_",
           "sq_two_piecewise_constant"]


@pytest.mark.parametrize("name", _SMALLQ)
def test_small_q_against_c(portref, name):
    # 2026-12-12: the closed forms cancelled as 1/(q sigma)^n (PY wrong for 1e-6 < 2qR < 0.05, sticky series
    # wrong, square wells garbage for q sigma < 0.1, RFA variants ~1e16 at q 2R = 1e-6); C and port now use kernels
    # with Taylor series or Cauchy's integral formula
    spec = ports.get(name)
    p = np.array(spec.defaults(), float)[: len(spec.parameters)]
    p[0] = 50.0
    x = np.r_[0.0, np.geomspace(1e-9, 3.0, 40)] / 100.0
    c = _c(portref, name, x, p)
    y = spec.intensity(x, p)
    np.testing.assert_allclose(y, c, rtol=max(spec.rtol, 1e-12))
    np.testing.assert_allclose(y[:20], y[0], rtol=1e-6)  # flat for q sigma <= ~1e-4


def test_gh_compressibility_is_carnahan_starling():
    # Verlet-Weis/Henderson-Grundke: S(0) = chi_CS by construction (2026-12-12: sign error in m, S(0) was 0.146 at
    # eta = 0.2 and negative at eta = 0.4); close to the RFA with the CS equation of state at all q
    q = np.r_[0.0, np.linspace(1e-4, 0.2, 400)]
    for eta in (0.1, 0.2, 0.3, 0.4):
        chi = (1 - eta) ** 4 / (1 + 4 * eta + 4 * eta**2 - 4 * eta**3 + eta**4)
        y = SPECS["sq_hard_sphere__gh_"]["intensity"](q, [50.0, eta])
        assert y[0] == pytest.approx(chi, rel=1e-12)
        cs = SPECS["sq_hard_sphere__cs_"]["intensity"](q[1:], [50.0, eta])
        assert np.max(np.abs(y[1:] - cs)) < 0.05


def test_sticky_and_square_well_s0_analytic():
    fp, tau = 0.2, 1.0
    eps = tau + fp / (1 - fp)
    gam = fp * (1 + fp / 2) / (3 * (1 - fp) ** 2)
    lam = 6 / fp * (eps - math.sqrt(eps * eps - gam))
    mu = lam * fp * (1 - fp)
    s0 = (1 - fp) ** 4 / (1 + 2 * fp - mu) ** 2
    assert SPECS["sq_sticky_hard_sphere"]["intensity"](np.array([0.0, 1e-8]), [50.0, fp, tau]) == pytest.approx(s0, rel=1e-12)
    e, lm = 0.5, 1.5
    alpha = ((1 + 2 * fp) ** 2 + fp**3 * (fp - 4)) / (1 - fp) ** 4
    beta = -fp / 3 * (18 + 20 * fp - 12 * fp**2 + fp**4) / (1 - fp) ** 4
    c0 = -24 * fp * (alpha / 3 + beta / 4 + fp * alpha / 12 - e * (lm**3 - 1) / 3)
    y = SPECS["sq_square_well_potential"]["intensity"](np.array([0.0]), [50.0, fp, e, lm])
    assert y[0] == pytest.approx(1 / (1 - c0), rel=1e-12)


def test_c_reentrant_in_threads(portref):
    # 2026-12-13: hard_spheres RFA/GH no longer use or overwrite the caller's parameter set, ORPA's cache and the
    # two-piecewise warm start are thread-local. ctypes releases the GIL, so the C functions really run in parallel.
    import threading

    q = np.linspace(0.001, 0.3, 120)
    shared = _Param()
    shared.p[:2] = [50.0, 0.4]
    f = getattr(portref, "sasfit_sq_hard_sphere__gh_")
    f.restype, f.argtypes = ctypes.c_double, [ctypes.c_double, ctypes.POINTER(_Param)]
    ref = np.array([f(float(x), ctypes.byref(shared)) for x in q])
    orpa = [[50.0, 0.1, 0.3, 1.5], [30.0, 0.25, 0.5, 1.3]]
    orpa_ref = [_c(portref, "sq_square_well_nonlin_orpa", q, p) for p in orpa]
    bad = []

    def work(i):
        for _ in range(5):
            y = np.array([f(float(x), ctypes.byref(shared)) for x in q])
            if not np.allclose(y, ref, rtol=1e-12):
                bad.append(("gh", i))
            y = _c(portref, "sq_square_well_nonlin_orpa", q, orpa[i % 2])
            if not np.allclose(y, orpa_ref[i % 2], rtol=1e-12):
                bad.append(("orpa", i))

    threads = [threading.Thread(target=work, args=(i,)) for i in range(6)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert not bad
    assert list(shared.p[:2]) == [50.0, 0.4]


def test_rmsa_against_sasview_hayter_msa():
    # 2026-12-13: the conversion to Hayter-Penfold's gamma lacked exp(k) (contact potential exp(-k) too small).
    # Reference: SasView hayter_msa 1.1 (Hayter's original routines), radius, charge, phi, T, salt, eps_r.
    q = np.array([0.002, 0.02, 0.04, 0.06, 0.1])
    f = ports.get("sq_RMSA").intensity
    ref1 = [0.14365475, 0.22123102, 0.62911601, 1.1739849, 0.95589488]
    ref2 = [0.04344743, 0.13913922, 1.38228778, 0.90886205, 1.00438271]
    assert np.allclose(f(q, np.array([30, 20, 0.05, 298.15, 0.01, 78.4])), ref1, rtol=1e-6)
    assert np.allclose(f(q, np.array([50, 30, 0.1, 298, 0.001, 78])), ref2, rtol=1e-6)


def test_one_yukawa_is_hayter_penfold_msa():
    # Without rescaling the one-Yukawa MSA with K = -(contact potential), Z = kappa sigma is the Hayter-Penfold MSA.
    qs = np.array([0.5, 2.0, 4.0, 6.0, 7.0, 9.0, 12.0])
    for eta, gek, k in [(0.1, 2.0, 3.0), (0.2, 1.0, 1.5)]:
        a = M.rmsa_sq(qs, M.rmsa_solve(eta, gek, k))
        b = M.sq_one_yukawa_coeffs(qs, k, -gek, eta, *M.one_yukawa_solve(k, -gek, eta))
        assert np.allclose(a, b, rtol=1e-10, atol=1e-12)


def test_two_yukawa_reference_values():
    # MatLab TYSQ22 values quoted in SasView's two_yukawa.py (K > 0 attractive here, the opposite of SasView).
    s = ports.get("sq_two_yukawa").intensity(np.array([0.0012513, 0.0311018]), np.array([50, 6, 0.1, -2, 0.5, 0.1, 0]))
    assert np.allclose(s, [0.242317237668712, 0.869463023177384], rtol=1e-7)


def test_two_yukawa_potential_has_1_over_r():
    u = ports.get("sq_two_yukawa_potential").intensity(np.array([100.0, 150.0]), np.array([50, 6, 0.1, -1, 0.5, 0, 0]))
    x = 1.5
    assert u[0] == pytest.approx(-6 + 1)
    assert u[1] == pytest.approx((-6 * math.exp(-10 * (x - 1)) + math.exp(-2 * (x - 1))) / x)


def test_c_yukawa_leaves_parameters_alone(portref):
    # 2026-12-13: sq_two_yukawa swapped K1/K2 in the caller's parameters when lambda1 > lambda2 (every second call
    # failed) and wrote phi and the molarity back (phi then followed R^3). Same parameter block for all q now.
    q = np.linspace(0.005, 0.08, 6)
    for name, p in [("sq_two_yukawa", [50, -1, 0.5, 6, 0.1, 0.2, 0]), ("sq_two_yukawa", [50, 6, 0.1, -1, 0.5, 0.2, 0]),
                    ("sq_one_yukawa", [50, -1, 0.5, 0, 0, 0.1, 0])]:
        f = getattr(portref, "sasfit_" + name)
        f.restype, f.argtypes = ctypes.c_double, [ctypes.c_double, ctypes.POINTER(_Param)]
        s = _Param()
        s.p[:7] = p
        shared = np.array([f(float(x), ctypes.byref(s)) for x in q])
        assert list(s.p[:7]) == [float(v) for v in p]
        assert np.allclose(shared, _c(portref, name, q, p), rtol=1e-12)
        assert np.allclose(shared, ports.get(name).intensity(q, np.array(p, float)), rtol=1e-6)


def test_c_yukawa_reentrant_in_threads(portref):
    # 2026-12-13: the solver globals of 2Y_TwoYukawa.c, the work arrays of cpoly and the caches are thread-local
    # (before: wrong results and heap corruption, "unaligned tcache chunk", with several threads)
    import threading

    q = np.linspace(0.002, 0.15, 30)
    rng = np.random.default_rng(3)
    sets = [("sq_two_yukawa", [R, 6, 0.1, -1, 0.5, phi, 0]) for R, phi in zip(rng.uniform(30, 60, 12), rng.uniform(0.05, 0.2, 12))]
    sets += [("sq_one_yukawa", [R, -1, 0.5, 0, 0, phi, 0]) for R, phi in zip(rng.uniform(30, 60, 12), rng.uniform(0.05, 0.2, 12))]
    ref = [_c(portref, n, q, p) for n, p in sets]
    bad = []

    def work(i):
        for k in range(len(sets)):
            j = (k + 5 * i) % len(sets)
            y = _c(portref, sets[j][0], q, [v * (1 + 1e-9 * i) if m == 5 else v for m, v in enumerate(sets[j][1])])
            if not np.allclose(y, ref[j], rtol=1e-6):
                bad.append((i, j))

    threads = [threading.Thread(target=work, args=(i,)) for i in range(6)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    assert not bad
