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
    assert abs(s[1] - s[2]) < 1e-6 * s[1] and abs(s[0] - s[1]) < 1e-3 * s[0]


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
