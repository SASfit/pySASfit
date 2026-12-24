"""Batch 10, sub-batch lattice (2026-11-28): ordered_particle_systems (54 structure factors of ordered mesophases,
isotropic and oriented) and paracryst_hex_cyl.

C comparison against the (fixed) C code, plus independent checks: reciprocal lattice, structure factors |F_hkl|²,
normalisation of the radial and of the azimuthal peaks (the latter on the sphere |q| = g, which checks the K fix of
the Pearson VII shape), rotation matrix, the two Psi modes and the psi override, Bragg positions, direct 2D
paracrystal formula."""

from __future__ import annotations

import ctypes
import importlib.util
import math
import os

import numpy as np
import pytest
from scipy import integrate

from pysasfit.studio.ports import get, lattice, sample_parameters

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = [d["name"] for d in lattice.SPECS]


class _Param(ctypes.Structure):
    _fields_ = [
        ("p", ctypes.c_double * 50),
        ("errStatus", ctypes.c_int),
        ("errStr", ctypes.c_char * 256),
        ("kernelSelector", ctypes.c_int),
    ]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_lattice",
                                                  os.path.join(HERE, "port_reference", "build.py"))  # fmt: skip
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_lattice")))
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
        s.p[: len(p)] = [float(v) for v in p[:50]]
        out.append(f(float(x), ctypes.byref(s)))
        assert not s.errStatus, s.errStr.decode()
    return np.array(out)


@pytest.mark.parametrize("name", NAMES)
def test_against_c(portref, name):
    s = get(name)
    q = np.linspace(0.02, 1.2, 25) if name.startswith("sq_") else np.linspace(0.01, 1.0, 12)
    for k in range(2):
        p = np.array(sample_parameters(s, 1, seed=k)[0])
        y = s.intensity(q, p)
        c = _c(portref, name, q, p)
        np.testing.assert_allclose(y, c, rtol=max(s.rtol, 1e-12), atol=1e-300, err_msg=f"{name} p={p[:14]}")


def test_defaults_valid():
    for name in NAMES:
        s = get(name)
        p = np.array([prm.default for prm in s.params])
        s.validate(p)
        assert np.all(np.isfinite(s.intensity(np.linspace(0.01, 0.8, 9), p))), name


# ------------------------------------------------------------------------------------------------------ lattices
@pytest.mark.parametrize("kind", ["sc", "bcc", "bct", "fcc", "hcp"])
def test_reciprocal_lattice_3d(kind):
    lat = lattice.lattice(kind, 20.0, 0.0, 27.0)
    # a_i . b_j = 2 pi delta_ij, with the direct vectors rebuilt from the reciprocal ones
    rec = lat["rec"]
    direct = 2 * math.pi * np.linalg.inv(rec).T
    assert np.allclose(direct @ rec.T, 2 * math.pi * np.eye(3))
    assert abs(abs(np.linalg.det(direct)) - lat["vd"]) < 1e-9 * lat["vd"]


def test_structure_factor_extinctions():
    f2, g = lattice.reflections(lattice.lattice("fcc", 10.0), 2, iso=True)
    hkl = np.rint(g @ np.linalg.inv(lattice.lattice("fcc", 10.0)["rec"])).astype(int)
    mixed = np.array([len({abs(v) % 2 for v in r}) > 1 for r in hkl])
    assert np.allclose(f2[mixed], 0.0, atol=1e-20) and np.allclose(f2[~mixed], 16.0)
    f2, g = lattice.reflections(lattice.lattice("bcc", 10.0), 2, iso=True)
    hkl = np.rint(g @ np.linalg.inv(lattice.lattice("bcc", 10.0)["rec"])).astype(int)
    odd = hkl.sum(axis=1) % 2 == 1
    assert np.allclose(f2[odd], 0.0, atol=1e-20) and np.allclose(f2[~odd], 4.0)


def test_hex_first_peak():
    a = 20.0
    _, g = lattice.reflections(lattice.lattice("hex", a), 1, iso=True)
    gm = np.sqrt((g * g).sum(axis=1))
    assert np.isclose(gm.min(), 4 * math.pi / (math.sqrt(3) * a))
    assert np.sum(np.isclose(gm, gm.min())) == 6


def test_rotation_matrix():
    R = lattice.rotation(30.0, -20.0, 70.0)
    assert np.allclose(R @ R.T, np.eye(3)) and np.isclose(np.linalg.det(R), 1.0)
    # yaw only: rotation about z
    Rz = lattice.rotation(90.0, 0.0, 0.0)
    assert np.allclose(Rz @ [1, 0, 0], [0, 1, 0])


# --------------------------------------------------------------------------------------------------- peak shapes
@pytest.mark.parametrize("shape", ["gaussian", "lorentzian", "pearson"])
@pytest.mark.parametrize("aniso", [False, True])
def test_radial_peak_normalised(shape, aniso):
    for nu in (1.0, 2.7):
        tot = integrate.quad(lambda x: float(lattice.peak(shape, np.array([x]), 0.03, nu, aniso)[0]), -np.inf, np.inf,
                             limit=400, epsabs=0, epsrel=1e-11)[0]  # fmt: skip
        assert tot == pytest.approx(1.0, rel=1e-8)


@pytest.mark.parametrize("shape", ["gaussian", "lorentzian", "pearson"])
def test_azimuthal_peak_normalised_on_sphere(shape):
    """2 pi g² ∫_0^π L_ψ(g ψ) sin ψ dψ = 1 (for the Pearson VII shape only with the fixed K argument)."""
    for g, dpsi, nu in ((0.3, 0.02, 1.0), (0.1, 0.05, 3.5), (0.6, 0.2, 2.0)):
        f = lambda t: float(lattice._psi_peak(shape, np.array([g * t]), g, dpsi, nu)[0]) * math.sin(t)  # noqa: E731
        w = dpsi / g
        tot = integrate.quad(f, 0, math.pi, points=[w, 4 * w, 16 * w], limit=500, epsabs=0, epsrel=1e-12)[0]
        assert 2 * math.pi * g * g * tot == pytest.approx(1.0, rel=1e-9)


def test_k_norm_limits():
    assert lattice.k_norm("gaussian", 0.0) == pytest.approx(2.0)
    assert lattice.k_norm("lorentzian", 1e-12) == pytest.approx(2.0)
    a = 1e5  # narrow: ∫ ψ exp(-a ψ²) = 1/(2a)
    assert lattice.k_norm("gaussian", a) == pytest.approx(1 / (2 * a), rel=1e-4)


# ---------------------------------------------------------------------------------------------- structure factors
def test_iso_bragg_position_and_large_q():
    s = get("sq_sc_iso_gaussian")
    p = np.zeros(13)
    p[0], p[3], p[4], p[6], p[12] = 20.0, 0.0, 0.005, 1.0, 3
    q100 = 2 * math.pi / 20.0
    q = np.linspace(0.8 * q100, 1.2 * q100, 401)
    y = s.intensity(q, p)
    assert abs(q[np.argmax(y)] - q100) < 2e-3 * q100
    # Debye-Waller: S -> 1 far beyond the peaks with sigma_a > 0
    p[3] = 0.5
    assert s.intensity(np.array([3.0]), p)[0] == pytest.approx(1.0, abs=1e-12)


def test_lam_iso_direct_sum():
    s = get("sq_lam_iso_lorentzian")
    a, d, cl, m = 25.0, 0.01, 1.3, 4
    p = np.zeros(13)
    p[0], p[4], p[6], p[12] = a, d, cl, m
    q = np.linspace(0.05, 1.0, 17)
    z = sum(d / (2 * math.pi) / ((q - 2 * math.pi * h / a) ** 2 + (d / 2) ** 2) for h in range(1, m + 1)) * cl / a
    assert np.allclose(s.intensity(q, p), z, rtol=1e-13)


def test_aniso_psi_modes_and_override():
    s = get("sq_hex_aniso_gaussian")
    p = np.array([20.0, 0, 0, 0.02, 0.01, 0.03, 0, 10.0, 80.0, 5.0, 35.0, 0.6, 3])
    q = np.linspace(0.2, 0.6, 9)
    a = s.intensity(q, p)
    # psi override (2D maps, radians) equals the psi parameter
    p2 = p.copy()
    p2[10] = 0.0
    assert np.allclose(s.intensity(q, p2, psi=math.radians(35.0)), a, rtol=1e-13)
    # Psi < 0: x is the detector angle in degrees at q = -Psi
    for qi, ai in zip(q, a):
        p3 = p.copy()
        p3[10] = -qi
        assert s.intensity(np.array([35.0]), p3)[0] == pytest.approx(ai, rel=1e-13)


def test_aniso_orientation_changes_pattern():
    s = get("sq_hex_aniso_lorentzian")
    p = np.array([20.0, 0, 0, 0.0, 0.01, 0.03, 0, 0.0, 90.0, 0.0, 0.0, 0.6, 2])
    q = np.linspace(0.2, 0.8, 61)
    y0 = s.intensity(q, p)
    p[10] = 90.0
    y1 = s.intensity(q, p)
    assert not np.allclose(y0, y1)


# ---------------------------------------------------------------------------------------------- paracryst_hex_cyl
def test_paracryst_monodisperse_direct():
    s = get("ff_paracryst_hex_cyl_perp")
    R, A, da = 5.0, 18.0, 0.15
    p = np.array([R, 0.0, 0, 0, A, da, 1.0])
    q = np.array([0.05, 0.3, 0.7])
    from scipy import special

    F = math.pi * R * R * 2 * special.j1(q * R) / (q * R)  # 2026-12-24: factor 2 (cross-section amplitude)

    def S(qi):
        def zz(t):
            qa1, qa2 = -A * qi * math.cos(t - math.pi / 6), A * qi * math.sin(t)
            Fm = math.exp(-0.5 * da * da * (qa1 ** 2 + qa2 ** 2))
            return ((1 - Fm ** 2) / (1 - 2 * Fm * math.cos(qa1) + Fm ** 2)) * ((1 - Fm ** 2) / (1 - 2 * Fm * math.cos(qa2) + Fm ** 2))

        return integrate.quad(zz, 0, math.pi, limit=2000, epsabs=0, epsrel=1e-12)[0] / math.pi

    ref = np.array([F[i] ** 2 * S(qi) for i, qi in enumerate(q)])
    assert np.allclose(s.intensity(q, p), ref, rtol=1e-9)


def test_paracryst_disorder_limit():
    """da_ratio -> large: S -> 1, I = <F²> = P_cs of ff_pcs_homogeneouscyl (unit contrast)."""
    s = get("ff_paracryst_hex_cyl_perp")
    p = np.array([5.0, 0.0, 0, 0, 20.0, 50.0, 1.0])
    q = np.array([0.3, 0.6])
    F = 2 * math.pi * 25.0 * np.array([lattice._jinc(np.array([x * 5.0]))[0] for x in q])
    assert np.allclose(s.intensity(q, p), F ** 2, rtol=1e-10)
    pcs = get("ff_pcs_homogeneouscyl").intensity(q, np.array([5.0, 0, 0, 0, 0, 0, 0, 1.0, 0, 0.0]))
    assert np.allclose(s.intensity(q, p), pcs, rtol=1e-10)


def test_paracryst_rnd_is_perp_times_rod():
    from pysasfit.studio.ports.thin_objects import rod_pprime

    p = np.array([5.0, 0.1, 0, 0, 20.0, 0.1, 1.0, 120.0, 0.0])
    q = np.array([0.05, 0.4])
    assert np.allclose(get("ff_paracryst_hex_cyl_rnd").intensity(q, p),
                       get("ff_paracryst_hex_cyl_perp").intensity(q, p) * rod_pprime(q, 120.0, 0.0), rtol=1e-14)  # fmt: skip
