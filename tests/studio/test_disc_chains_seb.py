"""DISC+Chains(RW) of libsasfit (sasfit_ff/disc_rwbrush, plain / _Lc / _nagg) and DISC+Chain(RW) of the plugin
local_planar_micelles: the chains sit on both faces (N = 2 S n_agg, n_agg per face), so the core holds 2 n_agg core
blocks per face area, L_core (1 - xsolv_core) = 2 n_agg V_core. libsasfit _Lc and _nagg lacked the 2 until
2026-12-23 (_Lc: twice the chains, I(0) 4x; _nagg: core half as thick).

Cross-check with pySEBpolymers: a SolidCylinder (diameter D, thickness L_core) with N Gaussian chains grafted at
random points on either face ("ends"), core excess from the geometry S L_core (1 - x) (eta_core - eta_sol). With d = 0
(chains start at the surface, as in SEB) all three parametrisations of the same object must agree with SEB up to the
local planar approximation (P'(q) of the thin disc times the planar cross-section terms)."""

from __future__ import annotations

import ctypes
import importlib.util
import math
import os

import numpy as np
import pytest

from pysasfit.seb import Structure
from pysasfit.studio.ports import get

HERE = os.path.dirname(os.path.abspath(__file__))

D, LC, N, VB, EC, EB, ES, X, RG = 120.0, 4.0, 904, 10.0, 1.0, 2.0, 0.0, 0.2, 2.0
S = math.pi * D * D / 4
NAGG = N / (2 * S)  # chains per nm² and face
VC = LC * (1 - X) / (2 * NAGG)  # core block volume from the material balance
Q = np.concatenate([[0.0], np.geomspace(3e-3, 0.5, 30)])


def _inputs():
    rest = [VB, EC, EB, ES, X, RG, 0.0, D, 0.0]
    return {"": [LC, NAGG, *rest], "_lc": [LC, VC, *rest], "_nagg": [NAGG, VC, *rest]}


@pytest.fixture(scope="module")
def seb():
    s = Structure("disc")
    s.add("SolidCylinder", "core")
    for i in range(N):
        s.link("GaussianPolymer", f"chain{i}.end1", f"core.ends#a{i}", tag="chain")
    return s.form_factor(Q, {"R_core": D / 2, "L_core": LC, "Rg_chain": RG,
                             "beta_core": S * LC * (1 - X) * (EC - ES), "beta_chain": VB * (EB - ES)},
                         normalized=False)  # fmt: skip


@pytest.mark.parametrize("suffix", ["", "_lc", "_nagg"])
def test_plugin_disc_parametrisations_agree_with_seb(seb, suffix):
    y = get(f"ff_disc_chain_rw_{suffix}")(Q, _inputs()[suffix])
    assert y[0] == pytest.approx(seb[0], rel=1e-10)  # I(0) = (N (rs + rc))²: material balance with the factor 2
    r = y[1:] / seb[1:]
    assert np.all((r > 0.98) & (r < 1.0 + 1e-6)), r  # local planar approximation (P' of the thin disc)


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_disc", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_disc")))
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
        assert not s.errStatus, s.errStr.decode()
    return np.array(out)


@pytest.mark.parametrize("suffix", ["", "_lc", "_nagg"])
def test_libsasfit_disc_agrees_with_seb_and_plugin(portref, seb, suffix):
    p = _inputs()[suffix][:10]
    c = _c(portref, f"ff_disc_rwbrush{suffix}", Q, p)
    assert c[0] == pytest.approx(seb[0], rel=1e-10)  # was 4x for _lc before 2026-12-23
    np.testing.assert_allclose(c, get(f"ff_disc_chain_rw_{suffix}")(Q, p + [0.0]), rtol=1e-8)
