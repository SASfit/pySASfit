"""Batch 10 / magnetic (2026-11-28): ferrofluid, langevin_polaris, magnetic_correlation, mie, msans, sesans.

C comparison against the (fixed) C code of tests/studio/port_reference (the Mie routines MIEV0/DMiLay of
sasfit_common are f2c code: built here into a separate library when libf2c is available), and independent checks:
basis terms of the ferrofluid against the C channels, mpmath for G(z) of the generalised Gaussian coil, a dense
quadrature for the wavelength average of langevin_polaris, limits of the Mie solutions."""

from __future__ import annotations

import ctypes
import glob
import hashlib
import importlib.util
import math
import os
import shutil
import subprocess

import mpmath as mp
import numpy as np
import pytest

from pysasfit.studio import polarisation as pol
from pysasfit.studio import ports
from pysasfit.studio.ports import magnetic_b10 as M

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, "port_reference")
NAMES = [d["name"] for d in M.SPECS]
SPECD = {d["name"]: d for d in M.SPECS}


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]  # fmt: skip


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_mag", os.path.join(REF, "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_mag")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


@pytest.fixture(scope="module")
def mieref(tmp_path_factory):
    cc = shutil.which("gcc") or shutil.which("cc")
    if cc is None or not os.path.exists("/usr/include/f2c.h"):
        pytest.skip("no libf2c (f2c.h) for the Mie reference (MIEV0, DMiLay)")
    out = os.path.join(str(tmp_path_factory.mktemp("mieref")), "libmieref.so")
    srcs = sorted(glob.glob(os.path.join(REF, "sasfit_src", "mie", "ref_only", "*.c")))
    cmd = [cc, "-O2", "-shared", "-fPIC", "-I", os.path.join(REF, "shim"), "-I", os.path.join(REF, "sasfit_src", "mie"),
           "-o", out, *srcs, "-lgsl", "-lgslcblas", "-lf2c", "-lm"]  # fmt: skip
    try:
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    except (subprocess.CalledProcessError, OSError):
        pytest.skip("the Mie reference does not build")
    return ctypes.CDLL(out)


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


def _params(name, n, seed=0):
    rng = np.random.default_rng(int(hashlib.md5(name.encode()).hexdigest()[:8], 16) + seed)
    spec = ports.get(name)
    out = []
    while len(out) < n:
        p = spec.defaults().copy()
        for i, (a, b, sc) in SPECD[name]["sample"].items():
            p[i] = math.exp(rng.uniform(math.log(a), math.log(b))) if sc == "log" else rng.uniform(a, b)
        if not spec.check(p):
            out.append(p)
    return out


def _x(name):
    if "langevin" in name or "tisane" in name:
        return np.linspace(1e-4, 3e-3, 5)
    if name.startswith("ff_gz") or "c_r__" in name:
        return np.linspace(0.5, 300.0, 9)
    if "profile" in name:
        return np.linspace(0.1, 15.0, 9)
    if "mie" in name:
        return np.linspace(1e-4, 0.015, 6)
    if "msas" in name:
        return np.geomspace(1e-5, 2e-2, 6)
    return np.geomspace(1e-3, 5.0, 9)


# C tolerances (relative to max |I| of the curve): the C quadratures are the limit for these
_TOL = {"ff_msas_ggc": 3e-3, "ff_gz_ggc": 1e-4, "ff_miesphere": 3e-5, "ff_mieshell": 3e-5}
_LANGEVIN_TOL = 5e-4  # C: QAGS over the jumps of the adiabatic sign (the port integrates between the jumps)


@pytest.mark.parametrize("name", NAMES)
def test_against_c(portref, mieref, name):
    lib = mieref if "mie" in name else portref
    x = _x(name)
    n = 1 if ("langevin" in name or "tisane" in name or "msas" in name or "POLARIS" in name) else 2
    tol = _TOL.get(name, _LANGEVIN_TOL if ("langevin" in name or "tisane" in name) else 1e-8)
    for p in _params(name, n):
        c = _cref(lib, name, x, p)
        y = np.asarray(ports.get(name).intensity(x, p), float)
        ok = np.isfinite(c)  # the reference Hankel transform of msas_gdab fails at a few q
        scale = np.max(np.abs(c[ok]))
        np.testing.assert_allclose(y[ok], c[ok], rtol=tol, atol=tol * scale, err_msg=f"{name} {p}")


def test_ferrofluid_channels_are_basis_terms():
    """C channels (moment labels) = combinations of the basis terms; pol combination = SASfit weights."""
    for model in ("rw", "saw", "parabolic"):
        name = f"ff_ff_chain_{model}_psi"
        p = _params(name, 1)[0]
        q = np.geomspace(1e-2, 3, 7)
        T = ports.get(name).terms(q, p)
        ch = {c: ports.get(f"ff_ff_chain_{model}_psi_{c}").intensity(q, p) for c in ("pp", "mm", "pm", "mp")}
        np.testing.assert_allclose(ch["pp"], T[0] - 2 * T[1] + T[2], rtol=1e-12)
        np.testing.assert_allclose(ch["mm"], T[0] + 2 * T[1] + T[2], rtol=1e-12)
        np.testing.assert_allclose(ch["pm"], T[3], rtol=1e-12)
        np.testing.assert_allclose(ch["mp"], T[3], rtol=1e-12)
        P = p[14]
        tot = ports.get(name).intensity(q, p)
        np.testing.assert_allclose(tot, 0.5 * (1 + P) * (ch["pp"] + ch["pm"]) + 0.5 * (1 - P) * (ch["mm"] + ch["mp"]), rtol=1e-12)
        # Moon-Riste-Koehler: I++ (spin parallel to the field) = C "mm"
        with pol.active(pol.Polarisation(quantity="pp")):
            np.testing.assert_allclose(ports.get(name).intensity(q, p), ch["mm"], rtol=1e-12)
        cross = ports.get(f"ff_ff_chain_{model}_cross_term").intensity(q, p)
        np.testing.assert_allclose(cross, P * (ch["pp"] - ch["mm"]), rtol=1e-12, atol=1e-12 * np.max(np.abs(ch["pp"])))


def test_ferrofluid_no_moment_alignment():
    """alpha = 0: random moments (S1 = S2 = 0), I_pp = I_mm and the spin-flip part is 2/3 F_M^2 (1 - sin²ψ/2)."""
    name = "ff_ff_chain_rw_psi"
    p = ports.get(name).defaults().copy()
    p[11] = 0.0
    q = np.geomspace(1e-2, 3, 5)
    T = ports.get(name).terms(q, p)
    np.testing.assert_allclose(T[1], 0.0, atol=0)
    st = M._FF(p, "rw")
    _, FM, _ = st.amplitudes(q)
    s2 = math.sin(math.radians(p[13])) ** 2
    np.testing.assert_allclose(T[2], FM**2 * s2 / 3.0, rtol=1e-12)
    np.testing.assert_allclose(T[3], FM**2 * (2.0 / 3.0 - s2 / 3.0), rtol=1e-12)


def test_parabolic_profile_normalised():
    """The parabolic brush profile holds the brush volume: 4π ∫ φ r² dr = 4π V_brush n_agg R_tot², R_tot = R_core + t_shell; A(0) = 1."""
    p = ports.get("ff_ff_chain_parabolic_psi").defaults().copy()
    for tau in (-0.04, 0.0, 0.2):
        p[17] = tau
        st = M._FF(p, "parabolic")
        x, w = M._gl_graded(st.rtot, st.rtot + st.zmax)
        assert np.sum(w * 4 * np.pi * x**2 * st.profile(x)) == pytest.approx(4 * np.pi * p[3] * p[2] * (p[0] + p[1]) ** 2, rel=1e-10)
        assert st.acor(np.array([1e-7]))[0] == pytest.approx(1.0, rel=1e-9)


def test_gz_ggc_against_mpmath():
    mp.mp.dps = 40
    Rg, nu, I0 = 50.0, 0.4, 1.3
    for z in (1e-2, 0.5, 5.0, 60.0):
        w = mp.mpf(3) / 4 * mp.mpf(z) ** 2 / ((1 + 3 * mp.mpf(nu) + 2 * mp.mpf(nu) ** 2) * mp.mpf(Rg) ** 2)
        G0 = I0 * 3 * mp.pi / ((1 - 5 * mp.mpf(nu) ** 2 + 4 * mp.mpf(nu) ** 4) * Rg**2)
        Gz = I0 * 4 * mp.pi / (mp.mpf(nu) * z * z) * (w ** (1 / (2 * mp.mpf(nu))) * mp.gammainc(1 - 1 / (2 * mp.mpf(nu)), w)
                                                     - w ** (1 / mp.mpf(nu)) * mp.gammainc(1 - 1 / mp.mpf(nu), w))  # fmt: skip
        ref = float((Gz - G0) / (2 * mp.pi) ** 2)
        assert M.gz_ggc(np.array([z]), np.array([Rg, nu, 0, I0]))[0] == pytest.approx(ref, rel=1e-6 if z < 0.1 else 1e-11)


def test_gz_limits():
    p = np.array([20.0, 0, 0, 1.5])
    G0 = 2 * math.pi * 20.0**4 * 1.5**2
    assert M.gz_sphere(np.array([50.0]), p)[0] == pytest.approx(-G0)
    assert M.gz_sphere(np.array([0.0]), p)[0] == 0.0
    # DAB: G(z)/G0 = u K1(u) -> 0 for large u
    assert M.gz_dab(np.array([2000.0]), np.array([20.0, 0, 0, 1.0]))[0] == pytest.approx(-16 * math.pi * 20.0**4, rel=1e-12)
    # generalised DAB with H = 1/2 is the DAB model with a = xi (V and G0 consistent): (G - G0)/G0 equal
    a = 30.0
    g1 = M.gz_generalized_dab(np.array([5.0, 40.0]), np.array([a, 0.5, 0, 1.0])) / M._gz_norm("gdab", [a, 0.5, 0, 1.0])
    g2 = M.gz_dab(np.array([5.0, 40.0]), np.array([a, 0, 0, 1.0])) / M._gz_norm("dab", [a, 0, 0, 1.0])
    np.testing.assert_allclose(g1, g2, rtol=1e-6)


def test_langevin_wavelength_average_dense():
    name = "ff_langevin_static"
    p = _params(name, 1)[0]
    st = M._LP(p, True, False)
    t0 = 6e-4
    lc, w = st.LAMC, st.LAMC * st.DLL
    lam = np.linspace(lc - w, lc + w, 400001)
    tri = np.clip(1 - np.abs(lam - lc) / w, 0, None) / w
    ref = np.trapezoid(st.kernel(np.full_like(lam, t0), lam) * tri, lam)
    assert ports.get(name).intensity(np.array([t0]), p)[0] == pytest.approx(ref, rel=2e-6)


def test_langevin_monochromatic():
    """D_LAM_LAM = 0: lambda = LAM_CENTER (C fixed: lambda = t, zero-width triangle)."""
    p = ports.get("ff_langevin").defaults().copy()
    p[12] = 0.0
    st = M._LP(p, False, False)
    t = np.array([3e-4, 1e-3])
    np.testing.assert_allclose(ports.get("ff_langevin").intensity(t, p), st.kernel(t, p[11]), rtol=1e-14)


def test_mie_limits():
    # coated sphere with equal indices = homogeneous sphere of the outer radius
    lam, R, dR = 500.0, 80.0, 30.0
    p_sh = np.array([R, dR, lam, 1.3, -0.01, 1.3, -0.01, 0.3])
    p_sp = np.array([R + dR, lam, 1.3, 0.01, 0.3])
    q = np.linspace(1e-4, 0.02, 5)
    np.testing.assert_allclose(M._mieshell(q, p_sh), M._miesphere(q, p_sp), rtol=1e-9)
    # MIEV0: the sign of Im(m) does not matter
    p2 = p_sp.copy()
    p2[3] = -p2[3]
    np.testing.assert_allclose(M._miesphere(q, p2), M._miesphere(q, p_sp), rtol=1e-14)
    # Rayleigh limit at q -> 0: |S|² = x^6 |(m²-1)/(m²+2)|²
    x = 2 * math.pi * 2.0 / lam
    m = 1.3
    ray = x**6 * ((m * m - 1) / (m * m + 2)) ** 2
    assert M._miesphere(np.array([1e-8]), np.array([2.0, lam, m, 0.0, 0.0]))[0] == pytest.approx(ray, rel=1e-4)


def test_spin_misalignment_iq_is_transform_of_cr():
    """I(q) = int 4π r² C(r) sin(qr)/(qr) dr (the C code also provides I(q) in closed form)."""
    from scipy import integrate

    p = np.array([1.2, 0.8, 4.0, 6.0])
    for q in (0.05, 0.3, 1.0):
        f = lambda r: 4 * math.pi * r * r * M._cr_spin(np.array([r]), p)[0] * math.sin(q * r) / (q * r)
        val = sum(integrate.quad(f, a, b, limit=400, epsabs=0, epsrel=1e-11)[0] for a, b in ((1e-9, 12.0), (12.0, 400.0)))
        assert M._iq_spin(np.array([q]), p)[0] == pytest.approx(val, rel=1e-6)
