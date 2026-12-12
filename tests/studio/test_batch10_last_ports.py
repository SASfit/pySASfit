"""Batch 10 / last (2026-12-10): ff_mlv_frielinghaus (theory 36) and sq_s_pp_mc_pickering (Monte Carlo) against the
C reference (port_reference build) and independent checks."""

from __future__ import annotations

import ctypes
import importlib.util
import os

import numpy as np
import pytest

from pysasfit.studio import ports
from pysasfit.studio.ports import last

HERE = os.path.dirname(os.path.abspath(__file__))


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]  # fmt: skip


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_last", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_last")))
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


# n, nw, rhoW, rho1, rho2, sig1, sig2, Rmain, zz, Rshift
_MLV = [
    [5.0, 0.0, 6.36e10, -0.3e10, 1.5e10, 10.0, 5.0, 300.0, 20.0, 150.0],
    [3.4, 1.2, 6.36e10, 0.0, 2e10, 8.0, 12.0, 250.0, 8.0, 40.0],  # Schulz with az <= 10, Gaussian n weights
    [7.0, 0.3, 0.5e10, 3e10, 1e10, 15.0, 6.0, 420.0, 30.0, 300.0],
    [1.0, 0.0, 6.36e10, 1e10, 2e10, 10.0, 5.0, 200.0, 15.0, 120.0],  # n = 1: small-k branch everywhere
    [4.0, 0.0, 6.36e10, -0.3e10, 1.5e10, 10.0, 5.0, 300.0, -1.0, 200.0],  # zz <= -0.99: no size distribution
]


@pytest.mark.parametrize("p", _MLV)
def test_mlv_frielinghaus_against_c(portref, p):
    q = np.geomspace(2e-3, 0.4, 25)
    yc = _c(portref, "ff_mlv_frielinghaus", q, p)
    yp = ports.get("ff_mlv_frielinghaus").intensity(q, np.array(p), c_compat=True)
    np.testing.assert_allclose(yp, yc, rtol=5e-5)  # single-precision C: cancellation in the layer sum
    # double precision differs from the single-precision C code only by the rounding of q (phase errors)
    yd = ports.get("ff_mlv_frielinghaus").intensity(q, np.array(p))
    np.testing.assert_allclose(yd, yc, rtol=5e-3)
    assert np.all(yd > 0)


def test_mlv_frielinghaus_c_writes_phi_and_background(portref):
    f = portref.sasfit_ff_mlv_frielinghaus
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]
    s = _Param()
    s.p[:10] = _MLV[0]
    f(0.01, ctypes.byref(s))
    assert s.p[48] == 1e20 and s.p[49] == 0.0  # p[MAXPAR-2] = phi, p[MAXPAR-1] = background (as the port assumes)


def _mc(pp, nav=None, seed=None, q=None):
    old = last.MC_NAV, last.MC_SEED
    try:
        if nav is not None:
            last.MC_NAV = nav
        if seed is not None:
            last.MC_SEED = seed
        q = np.linspace(1e-5, 0.08, 25) if q is None else q
        return q, ports.get("sq_s_pp_mc_pickering").intensity(q, np.array(pp, float))
    finally:
        last.MC_NAV, last.MC_SEED = old


def test_pickering_mc_random_equals_analytic_on_average():
    pp = [100.0, 10.0, 0.5, 12.0, 0.0]
    q, y = _mc(pp, nav=4000)
    ya = ports.get("sq_s_pp_pickering").intensity(q, np.array(pp[:4]))
    np.testing.assert_allclose(y, ya, atol=0.04)  # MC error ~ (n-1)/sqrt(nav)/n^0.5 order 0.01
    assert y[0] == pytest.approx(pp[3], rel=1e-3)  # S(0) = n


def test_pickering_mc_reproducible_and_seed_dependent():
    pp = [80.0, 12.0, 0.3, 10.0, 1.0]
    _, a = _mc(pp, nav=200, seed=1)
    _, b = _mc(pp, nav=200, seed=1)
    _, c = _mc(pp, nav=200, seed=2)
    np.testing.assert_array_equal(a, b)
    assert np.max(np.abs(a - c)) > 1e-6


def test_pickering_mc_excluded_volume():
    d = last._pickering_distances(60.0, 15.0, 0.5, 15, 1.0, 50, 7)
    assert d.min() >= 2 * 15.0
    d0 = last._pickering_distances(60.0, 15.0, 0.5, 15, 0.0, 50, 7)
    assert d0.min() < 2 * 15.0  # without excluded volume the particles overlap


@pytest.mark.parametrize("exvol", [0.0, 1.0])
def test_pickering_mc_against_c(portref, exvol):
    # C: GSL generators seeded with the time, Nav = iter_4_mc (1000 in the shim); statistical agreement only
    pp = [100.0, 10.0, 0.5, 12.0, exvol]
    q, yp = _mc(pp, nav=1000)
    yc = _c(portref, "sq_s_pp_mc_pickering", q, pp)
    np.testing.assert_allclose(yp, yc, atol=0.12)
    assert yc[0] == pytest.approx(pp[3], rel=1e-3)


# ---- 2026-12-10: th36 structure factor by eq. (11) of Frielinghaus, Phys. Rev. E 76, 051603 (2007) --------------
def _S11_matrix(qa, K, n):
    """Direct double sum of eq. (11) (without prefactor): sum_ij a_i a_j K^|i-j| / qa^2, a_j = j sin(j qa)."""
    j = np.arange(1, n + 1)
    a = j * np.sin(j * qa)
    return a @ (K ** np.abs(j[:, None] - j[None, :])) @ a / qa**2


@pytest.mark.parametrize("n", [1, 2, 5, 17, 60])
def test_shell_sum_equals_eq11_double_sum(n):
    rng = np.random.default_rng(n)
    for qa, K in zip(rng.uniform(0.01, 12.0, 40), np.r_[rng.uniform(-0.1, 1.0, 37), 0.0, 1.0, 0.999999]):
        assert last._shell_sum(np.array(qa), np.array(K), n) == pytest.approx(_S11_matrix(qa, K, n), rel=1e-10, abs=1e-12)


def test_shell_sum_limits_of_the_paper():
    """K = 1: eq. (13) / sv = (sum_j j sin(j qa))^2/qa^2 (concentric shells); K = 0: sum_j j^2 sin^2(j qa)/qa^2;
    qa -> 0: sum_ij i^2 j^2 K^|i-j|."""
    n = 9
    j = np.arange(1, n + 1)
    for qa in (0.03, 1.0, np.pi / 2, 2.9, np.pi - 1e-9, 7.0):
        assert last._shell_sum(np.array(qa), np.array(1.0), n) == pytest.approx(np.sum(j * np.sin(j * qa)) ** 2 / qa**2, rel=1e-12)
        assert last._shell_sum(np.array(qa), np.array(0.0), n) == pytest.approx(np.sum((j * np.sin(j * qa)) ** 2) / qa**2, rel=1e-12)
    for K in (0.0, 0.4, 1.0):
        lim = (j**2) @ (K ** np.abs(j[:, None] - j[None, :])) @ (j**2)
        assert last._shell_sum(np.array(0.0), np.array(K), n) == pytest.approx(lim, rel=1e-12)
        assert last._shell_sum(np.array(1e-5), np.array(K), n) == pytest.approx(lim, rel=1e-6)


@pytest.mark.parametrize("rshift", [0.0, 0.1, 1.0, 5.0, 10.0, 20.0, 49.0, 100.0])
def test_mlv_frielinghaus_small_shifts_monodisperse_equal_eq11(rshift):
    """zz <= -0.99: I = phi 4e-24 pi r0^2 6/(n(n+1)(2n+1)) 2 pi fv^2 sv with sv from the direct double sum of eq. (11).
    Small Rshift (allowed by the paper, dR <= R/N) gave negative values and spikes with the old closed form."""
    n, r0 = 10, 100.0
    q = np.geomspace(1e-3, 0.3, 300)
    p = np.array([n, 0.0, 0.0, 6e10, 0.0, 10.0, 10.0, r0, -1.0, rshift])  # rho2 = rhoW: fv = drho1 sig1 exp(..)
    y = ports.get("ff_mlv_frielinghaus").intensity(q, p)
    fv = 6e10 * 10.0 * np.exp(-0.5 * q * q * 100.0)
    x = q * rshift
    K = np.where(x < 1e-2, 1 - x * x / 10, 3 * (np.sin(x) - x * np.cos(x)) / np.where(x < 1e-2, 1.0, x) ** 3)
    sv = np.array([_S11_matrix(qq * r0, kk, n) for qq, kk in zip(q, K)])
    ref = 1e20 * 4e-24 * np.pi * r0 * r0 * 6.0 / (n * (n + 1) * (2 * n + 1)) * 2 * np.pi * fv * fv * sv
    np.testing.assert_allclose(y, ref, rtol=1e-7)  # 1e-8 differences only in the deep minima (cancellation)
    assert np.all(y >= 0)


@pytest.mark.parametrize("rshift", [0.0, 0.1, 1.0, 5.0, 10.0, 20.0, 49.0, 100.0])
def test_mlv_frielinghaus_small_shifts_polydisperse_positive_and_smooth(rshift):
    q = np.geomspace(1e-3, 0.3, 1500)
    p = np.array([10.0, 0.0, 0.0, 6e10, 0.0, 10.0, 10.0, 100.0, 20.0, rshift])  # fv without zeros (rho2 = rhoW)
    y = ports.get("ff_mlv_frielinghaus").intensity(q, p)
    assert np.all(np.isfinite(y)) and np.all(y > 0)
    assert np.max(np.abs(np.diff(np.log(y)))) < 0.5  # 1500 log points over 2.5 decades: no spikes


def test_mlv_frielinghaus_concentric_limit_is_continuous():
    q = np.geomspace(2e-3, 0.3, 200)
    p = np.array([6.0, 0.0, 0.0, 6e10, 0.0, 10.0, 10.0, 120.0, -1.0, 0.0])
    y0 = ports.get("ff_mlv_frielinghaus").intensity(q, p)
    p[9] = 1e-3
    np.testing.assert_allclose(ports.get("ff_mlv_frielinghaus").intensity(q, p), y0, rtol=1e-4)


_MLV_SMALL_SHIFT = [
    [10.0, 0.0, 0.0, 6e10, 0.0, 10.0, 10.0, 100.0, -1.0, 5.0],
    [10.0, 0.0, 6.36e10, -0.3e10, 1.5e10, 10.0, 5.0, 300.0, 20.0, 10.0],
    [4.0, 0.8, 6.36e10, 0.0, 2e10, 8.0, 12.0, 250.0, -1.0, 0.0],
]


@pytest.mark.parametrize("p", _MLV_SMALL_SHIFT)
def test_mlv_frielinghaus_small_shift_against_c(portref, p):
    q = np.geomspace(2e-3, 0.4, 40)
    yc = _c(portref, "ff_mlv_frielinghaus", q, p)
    yp = ports.get("ff_mlv_frielinghaus").intensity(q, np.array(p), c_compat=True)
    np.testing.assert_allclose(yp, yc, rtol=5e-5)
    assert np.all(yc > 0)
