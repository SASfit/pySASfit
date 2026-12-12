"""Batch 10 / aniso (2026-11-25): azimuthal I(ψ) functions, tiltsans1, def_rnd_oriented_gGc, dab_1d_2d,
dab_epsilon, test_hankel_gdab, vifor.

C comparison against the (fixed) C code of port_reference. The long-structure functions are compared with the
plain-QAGS integrator of the shim (the graded reference integrator evaluates the 1/sqrt kernels at the end point
and returns nan); ff_hankel2_gdab is not compared with C (a double numerical Hankel transform, minutes per point)
but with its closed form. Independent checks: normalisations, deg/rad consistency, orientation averages."""

from __future__ import annotations

import ctypes
import importlib.util
import math
import os

import numpy as np
import pytest
from scipy import integrate, special

from pysasfit.studio.ports import aniso, get, sheared

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = [d["name"] for d in aniso.SPECS]


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]  # fmt: skip


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_b10an", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_b10an")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _cref(lib, name, x, p):
    f = getattr(lib, "sasfit_" + name)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]
    out = []
    for xi in x:
        s = _Param()
        s.p[: len(p)] = [float(v) for v in p]
        out.append(f(float(xi), ctypes.byref(s)))
        if s.errStatus:
            raise RuntimeError(s.errStr.decode())
    return np.array(out)


def _sample(d, rng):
    p = np.zeros(len(d["parameters"]))
    for i, (lo, hi, mode) in d["sample"].items():
        p[i] = math.exp(rng.uniform(math.log(lo), math.log(hi))) if mode == "log" else rng.uniform(lo, hi)
    return p


def _x(name):
    if name.startswith("ff_azimuthal_sheared"):
        return np.array([0.0, 37.0, 90.0, 215.0])
    if "_deg" in name:
        return np.linspace(0.0, 350.0, 8)
    if "_rad" in name:
        return np.linspace(0.0, 6.0, 8)
    if name == "ff_tiltsans1":
        return np.linspace(15000.0, 40000.0, 5)
    if name == "ff_hankel_gdab_":
        return np.array([0.5, 2.0, 10.0, 40.0])
    return np.geomspace(1e-3, 0.5, 6)


@pytest.mark.parametrize("name", [n for n in NAMES if n != "ff_hankel2_gdab"])
def test_against_c(portref, name):
    d = next(s for s in aniso.SPECS if s["name"] == name)
    long = name.startswith("ff_longstructures")
    portref.shim_set_integrator(1 if long else 0)
    try:
        rng = np.random.default_rng(abs(hash(name)) % 2**32)
        nsets = 1 if "sheared" in name else 4
        tol = 1e-9 if long else (1e-9 if "sheared" in name else 1e-10)
        for _ in range(nsets):
            p = _sample(d, rng)
            x = _x(name)
            c = _cref(portref, name, x, p)
            py = get(name).intensity(x, p)
            np.testing.assert_allclose(py, c, rtol=tol, atol=0, err_msg=f"{name} p={p}")
    finally:
        portref.shim_set_integrator(0)


def test_defaults_valid():
    for name in NAMES:
        s = get(name)
        p = np.array(s.defaults()[: len(s.parameters)])
        s.validate(p)
        x = np.linspace(10000.0, 30000.0, 3) if name == "ff_tiltsans1" else (
            np.linspace(0.0, 1.5, 4) if ("deg" in name or "rad" in name or "azimuthal" in name) else np.linspace(0.01, 0.3, 4))
        assert np.all(np.isfinite(s.intensity(x, p))), name


# ---- independent checks --------------------------------------------------------------------------------------------
@pytest.mark.parametrize("kappa", [-4.0, -0.5, 0.0, 0.7, 5.0, 15.0])
def test_odf_normalisation(kappa):
    for odf in (aniso.maier_saupe_odf, aniso.onsager_odf):
        n = integrate.quad(lambda t: float(odf(t, kappa)) * math.sin(t), 0, math.pi, epsrel=1e-12)[0]
        expect = 1.0 if odf is aniso.maier_saupe_odf else 1.0 / (2 * math.pi)
        assert n == pytest.approx(expect, rel=1e-9), (odf, kappa)


@pytest.mark.parametrize("u", ["deg", "rad"])
def test_azimuthal_means_and_units(u):
    full = 360.0 if u == "deg" else 2 * math.pi
    x = np.linspace(0, full, 4001)[:-1]
    conv = (lambda a: a) if u == "rad" else np.degrees
    for name, p in ((f"ff_maiersaupe__{u}_", [0.0, 1.0, 3.0, conv(0.3)]),
                    (f"ff_affine_shrinkage_{u}", [0.0, 1.0, 2.5, conv(0.3)]),
                    (f"ff_longstructures__kratky_ms_{u}_", [0.0, 1.0, 4.0, conv(0.3)]),
                    (f"ff_longstructures__ln_onsager_{u}_", [0.0, 1.0, 4.0, conv(0.3)])):  # fmt: skip
        y = get(name).intensity(x, np.array(p, float))
        assert y.mean() == pytest.approx(1.0, rel=2e-3 if "longstr" in name else 1e-9), name
    # deg and rad versions agree (C fixes of the rad versions 2026-11-25)
    for stem in ("maiersaupe__", "affine_shrinkage_", "elliptically_averaged_", "longstructures__kratky_onsager_",
                 "longstructures__ln_ms_"):
        sfx = "" if stem == "affine_shrinkage_" else "_"
        pd = np.array([0.2, 1.3, 2.0, 25.0] + ([1.5] if stem.startswith("ell") else []))
        if stem.startswith("ell"):
            pd = np.array([1.0, 0.6, 0.2, 2.0, 25.0])
        pr = pd.copy()
        pr[-1] = math.radians(pd[-1])
        xd = np.linspace(0, 300, 7)
        yd = get(f"ff_{stem}deg{sfx}").intensity(xd, pd)
        yr = get(f"ff_{stem}rad{sfx}").intensity(np.radians(xd), pr)
        np.testing.assert_allclose(yd, yr, rtol=1e-9, err_msg=stem)


def test_kratky_ms_analytic_equals_integral():
    xd = np.linspace(0, 170, 9)
    for kappa in (-3.0, 0.5, 6.0):
        yd = get("ff_longstructures__kratky_ms_deg_").intensity(xd, np.array([0.0, 1.0, kappa, 10.0]))
        yr = get("ff_longstructures__kratky_ms_rad_").intensity(np.radians(xd), np.array([0.0, 1.0, kappa, math.radians(10.0)]))
        np.testing.assert_allclose(yd, yr, rtol=1e-9)


def test_azimuthal_sheared_is_sheared_port():
    p = np.array([10.0, 2.0, 80.0, 1.0, 2.0, 0.0, 0.05, 0.0, 3.0, 0.0, 0.0])
    psi = np.array([0.0, 30.0, 75.0])
    a = get("ff_azimuthal_sheared_cylinders_onsager").intensity(psi, p)
    b = np.array([sheared.sheared_intensity(np.array([0.05]), np.r_[p[:6], ps, p[7:]], shape="cylinder", kind="onsager")[0]
                  for ps in psi])  # fmt: skip
    np.testing.assert_allclose(a, b, rtol=1e-12)


def test_dab_epsilon_orientation_average():
    q = np.array([1e-4, 0.01, 0.05, 0.2])
    for eps in (0.3, 1.0, 2.5):
        p = np.array([20.0, eps, 0.0, 1.3])
        y = get("ff_dab_epsilon").intensity(q, p)
        pref = (p[3] * eps * (2 * p[0]) ** 3 * math.pi) ** 2
        ref = [pref * integrate.quad(lambda m: 1 / (1 + (qi * p[0]) ** 2 * (1 - m * m + eps * eps * m * m)) ** 2, 0, 1,
                                     epsrel=1e-13)[0] for qi in q]  # fmt: skip
        np.testing.assert_allclose(y, ref, rtol=1e-6)


def test_hankel_gdab_closed_forms():
    p = np.array([8.0, 1.5, 0.0, 0.7])
    gdab = get("ff_g_dab").intensity
    q = np.geomspace(1e-3, 1.0, 5)
    np.testing.assert_allclose(get("ff_hankel2_gdab").intensity(q, p), gdab(q, p), rtol=1e-12)
    for r in (1.0, 7.0, 30.0):
        f = lambda k: (special.j0(k * r) - 1.0) * k * float(gdab(np.array([k]), p)[0])  # noqa: E731
        ref = sum(integrate.quad(f, a, b, epsrel=1e-11, limit=400)[0] for a, b in ((0, 1), (1, 20), (20, np.inf)))
        assert get("ff_hankel_gdab_").intensity(np.array([r]), p)[0] == pytest.approx(ref / (2 * math.pi), rel=1e-7)


def test_def_rnd_oriented_gGc_isotropic_limit():
    q = np.geomspace(1e-3, 0.5, 6)
    a = get("ff_def_rnd_oriented_gGc").intensity(q, np.array([15.0, 15.0, 0.55, 2.0]))
    b = get("ff_generalized_gaussian_coil").intensity(q, np.array([15.0, 0.55, 2.0]))
    np.testing.assert_allclose(a, b, rtol=1e-13)


def test_tiltsans1_modes():
    rot = np.array([20000.0, 28000.0])
    lam = get("ff_tiltsans1").intensity(rot, np.array([1.0, 0.5, 58.38, 1.0]))
    two_theta = get("ff_tiltsans1").intensity(rot, np.array([1.0, 0.5, 58.38, 0.0]))
    np.testing.assert_allclose(two_theta, 2 * np.degrees(np.arcsin(lam / (2 * 58.38))), rtol=1e-14)
