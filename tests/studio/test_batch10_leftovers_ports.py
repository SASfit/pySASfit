"""Batch 10 / leftovers (2026-11-28): sq_two_piecewise_constant, robertus_shs (3), ff_RYPolydisperseYukawa and
ff_vesicle_peg_laplace against the C reference (port_reference build) and independent limits."""

from __future__ import annotations

import ctypes
import importlib.util
import os

import numpy as np
import pytest

from pysasfit.studio import ports
from pysasfit.studio.ports import _vesicle_peg_laplace_expr as vpe
from pysasfit.studio.ports import leftovers

HERE = os.path.dirname(os.path.abspath(__file__))


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]  # fmt: skip


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_lo", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_lo")))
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
        assert not s.errStatus, s.errStr
    return np.array(out)


def _defaults(name):
    return np.array([prm.default for prm in ports.get(name).params])


def test_registered_and_defaults_valid():
    for d in leftovers.SPECS:
        s = ports.get(d["name"])
        p = _defaults(d["name"])
        s.validate(p)
        y = s.intensity(np.geomspace(1e-3, 0.3, 5), p)
        assert np.all(np.isfinite(y)), d["name"]


# ---- two-step potential ----------------------------------------------------------------------------------------
_TPC = [[10.0, 0, 0.2, 2.0, 0.5, 2.0, -0.3], [3.2, 0, 0.18, 0.11, -0.75, 0.37, 0.29], [15.0, 0, 0.3, 4.0, 1.0, 3.0, 0.5]]


@pytest.mark.parametrize("p", _TPC)
def test_two_piecewise_against_c(portref, p):
    q = np.geomspace(0.3, 20.0, 15) / (2 * p[0])  # 2qR > 0.3: C loses digits below ~1e-2
    np.testing.assert_allclose(ports.get("sq_two_piecewise_constant").intensity(q, p),
                               _c(portref, "sq_two_piecewise_constant", q, p), rtol=1e-8)  # fmt: skip


def test_two_piecewise_small_q_series():
    p = np.array(_TPC[0])
    k = np.array([0.24, 0.26])  # either side of the series threshold 2qR = 0.25
    y = ports.get("sq_two_piecewise_constant").intensity(k / (2 * p[0]), p)
    assert abs(y[1] - y[0]) < 1e-3 * abs(y[0])
    y0 = ports.get("sq_two_piecewise_constant").intensity(np.array([1e-9, 1e-6]), p)
    assert y0[0] == pytest.approx(y0[1], rel=1e-9)


def test_two_piecewise_hard_sphere_limit():
    # no wells (E = 0): RFA = PY hard spheres
    p = np.array([10.0, 0, 0.25, 2.0, 0.0, 2.0, 0.0])
    q = np.geomspace(0.02, 1.0, 10)
    np.testing.assert_allclose(ports.get("sq_two_piecewise_constant").intensity(q, p),
                               ports.get("sq_hard_sphere__py_").intensity(q, [10.0, 0.25]), rtol=1e-8)  # fmt: skip


# ---- Robertus SHS ----------------------------------------------------------------------------------------------
@pytest.mark.parametrize("dist", [1, 2, 3, 4, 5])
def test_robertus_coreshell_against_c(portref, dist):
    p = np.array([30, 0.15, 0.25, 0.8, dist, 12, 3, 3e-6, 1e-6, 0, 55, 0.12, 0.6])
    q = np.geomspace(1e-3, 0.3, 10)
    np.testing.assert_allclose(ports.get("ff_RobertusSHS_CoreShell").intensity(q, p),
                               _c(portref, "ff_RobertusSHS_CoreShell", q, p), rtol=1e-9)  # fmt: skip


def test_robertus_fuzzy_and_demo_against_c(portref):
    q = np.geomspace(1e-3, 0.3, 10)
    p = np.array([40, 0.2, 0.3, 0.5, 2, 10, 2.0, 3e-6, 0.5e-6, 55, 0.1, 0.5])
    np.testing.assert_allclose(ports.get("ff_RobertusSHS_Fuzzy").intensity(q, p),
                               _c(portref, "ff_RobertusSHS_Fuzzy", q, p), rtol=1e-9)  # fmt: skip
    p = np.array([30, 0.12, 0.2, 1.5, 9, 2e-6])
    np.testing.assert_allclose(ports.get("ff_RobertusSHS_GenericDemo").intensity(q, p),
                               _c(portref, "ff_RobertusSHS_GenericDemo", q, p), rtol=1e-9)  # fmt: skip


@pytest.mark.parametrize("tau", [1000.0, 1.0, 0.3])
def test_robertus_monodisperse_is_baxter(tau):
    R, phi, drho = 30.0, 0.2, 1e-6
    q = np.geomspace(1e-3, 0.2, 8)
    x = phi / (np.pi / 6 * (2 * R) ** 3)
    F = 4 * np.pi * drho * (np.sin(q * R) - q * R * np.cos(q * R)) / q**3
    S = ports.get("sq_sticky_hard_sphere").intensity(q, [R, phi, tau])
    y = ports.get("ff_RobertusSHS_GenericDemo").intensity(q, [R, 0.0, phi, tau, 3, drho])
    np.testing.assert_allclose(y, x * F**2 * S, rtol=1e-7)


def test_robertus_large_nclass_newton_krylov():
    q = np.geomspace(1e-3, 0.3, 6)
    p = np.array([30, 0.15, 0.25, 0.8, 2, 40, 3, 3e-6, 1e-6, 0, 55, 0.12, 0.6])
    a = ports.get("ff_RobertusSHS_CoreShell").intensity(q, p)  # 820 unknowns: hybr
    p[5] = 52  # 1378 unknowns: Newton-Krylov
    b = ports.get("ff_RobertusSHS_CoreShell").intensity(q, p)
    np.testing.assert_allclose(a, b, rtol=1e-3)  # finer discretisation of the same distribution


# ---- RY polydisperse Yukawa ------------------------------------------------------------------------------------
@pytest.mark.parametrize("p", [[100, 0.1, 0.05, 30, 0.71, 1.0, 3, 1.0], [100, 0.0, 0.05, 30, 0.71, 1.0, 3, 1.0],
                               [150, 0.2, 0.08, 50, 0.71, 0.5, 4, 2.0]])  # fmt: skip
def test_ry_polydisperse_yukawa_against_c(portref, p):
    q = np.geomspace(1e-3, 0.2, 12)
    np.testing.assert_allclose(ports.get("ff_RYPolydisperseYukawa").intensity(q, p),
                               _c(portref, "ff_RYPolydisperseYukawa", q, p), rtol=1e-6)  # fmt: skip


def test_ry_hard_sphere_py_limit():
    # tiny valence and alpha -> 0: Percus-Yevick hard spheres (S(0) = (1-phi)^4/(1+2phi)^2) up to the grid error
    phi = 0.3
    y = ports.get("ff_RYPolydisperseYukawa").intensity(np.array([1e-4]), [1.0, 0.0, phi, 1e-3, 0.71, 1e-6, 1, 1.0])
    assert y[0] == pytest.approx((1 - phi) ** 4 / (1 + 2 * phi) ** 2, rel=0.05)


# ---- vesicle_peg_laplace ---------------------------------------------------------------------------------------
@pytest.mark.parametrize("sig", [(0.0, 0.0), (0.1, 0.0), (0.0, 0.1)])
def test_vesicle_peg_laplace_against_c(portref, sig):
    p = _defaults("ff_vesicle_peg_laplace")
    p[1], p[3] = sig
    q = np.concatenate([[1e-5, 1e-4, 3e-4], np.geomspace(2e-3, 0.5, 8)])
    y = leftovers._ff_vesicle_peg_laplace(q, p, c_compat=True)
    # sigma > 0: C integrates with sasfit_integrate (QAGS, relative error ~1e-8)
    np.testing.assert_allclose(y, _c(portref, "ff_vesicle_peg_laplace", q, p), rtol=1e-8 if sig == (0.0, 0.0) else 1e-7)


def test_vesicle_bilayer_shell_limits():
    Ri, Ro, si, so = 150.0, 152.0, 0.3, 0.4
    thr = 0.1 / (Ro + 5 * so)
    a, b = vpe.fbilayer(thr * 0.999, Ri, Ro, si, so), vpe.fbilayer(thr * 1.001, Ri, Ro, si, so)
    assert abs(a - b) < 2e-5 * abs(a)  # small-q series continues the general formula
    assert vpe.fbilayer(1e-7, Ri, Ro, si, so) == pytest.approx(vpe.vbilayer(Ri, Ro, si, so), rel=1e-9)
    assert vpe.vbilayer(Ri, Ro, si, si) == pytest.approx(vpe.vbilayer(Ri, Ro, si, si * (1 + 1e-5)), rel=1e-4)
