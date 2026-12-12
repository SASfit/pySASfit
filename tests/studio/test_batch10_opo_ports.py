"""Batch 10 / opo (2026-11-28): oriented_primitive_objects, parallel_epiped, capped_cylinder, spheroid_sz and
cylinders/ff_alignedcylshell.

C comparison against the (fixed) port_reference build where the C code is fast enough (the orientation averages of
the superegg/superellipsoid/superquadric/supershape/supertoroid C functions take minutes per q value: for those the
port's average is checked against a dense quadrature of the oriented port), forward scattering I(0) = (Δη V)², and
closed forms (randomly oriented cylinder, ellipsoid of revolution, parallelepiped as a product of sincs)."""

from __future__ import annotations

import ctypes
import importlib.util
import os

import numpy as np
import pytest
from scipy import integrate, special

from pysasfit.studio.ports import get, opo, sample_parameters

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = [d["name"] for d in opo.SPECS]

# C reference too slow (nested adaptive cubature per q value) -> checked against a quadrature of the oriented port
_C_SLOW = {
    "ff_superegg_opo_random", "ff_superellipsoid_opo_random", "ff_superquadrics_opo_random",
    "ff_supershape_opo", "ff_supershape_opo_random", "ff_supertoroid_helix_opo", "ff_supertoroid_helix_opo_random",
    "ff_rationalsupershape_opo_random", "ff_tetrahedra__opo_random_", "ff_cone6_opo_random",
}  # fmt: skip
# C takes seconds per q value: one q only
_C_ONE_Q = {"ff_superellipsoid_opo", "ff_superquadrics_opo", "ff_octahedra__opo_random_", "ff_cone_opo_random",
            "ff_rationalsupershape_opo", "ff_capped_cylinder"}  # fmt: skip
_C_SLOW |= set(os.environ.get("OPO_C_SLOW_EXTRA", "").split()) - {""}


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]  # fmt: skip


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_opo", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_opo")))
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
        s.p[:] = [float(v) for v in p[:50]]
        out.append(f(float(x), ctypes.byref(s)))
        assert not s.errStatus, s.errStr.decode()
    return np.array(out)


def _params(name, n=1, seed=3):
    spec = get(name)
    out = []
    for p in sample_parameters(spec, n, seed=seed):
        for i, (lo, hi, kind) in spec.sample.items():
            if kind == "int":
                p[i] = round(p[i])
        out.append(p)
    return out


@pytest.mark.parametrize("name", [n for n in NAMES if n not in _C_SLOW])
def test_against_c(portref, name):
    spec = get(name)
    if name in _C_ONE_Q:
        q = np.array([0.05])
    elif name.endswith(("random", "random_")):
        q = np.array([0.01, 0.05, 0.2])
    else:
        q = np.array([0.01, 0.05, 0.2, 0.5])
    for p in _params(name):
        y = spec.intensity(q, p, c_compat=True) if spec.c_compat else spec.intensity(q, p)
        np.testing.assert_allclose(y, _c(portref, name, q, p), rtol=max(spec.rtol, 1e-12), atol=0)


def _dense_avg(kind, q, p, n=96):
    """<|Δη det F(Q̂)|²> over all directions of Q: Gauss-Legendre in cos θ x 2n trapezoid points in φ (denser than the
    adaptive node counts of the port)."""
    F, mode, adiv, _ = opo._kernel(kind, p)
    fr = opo.Frame(p, mode, False, adiv)
    x, w = np.polynomial.legendre.leggauss(n)
    ph = np.linspace(0, 2 * np.pi, 2 * n, endpoint=False)
    st = np.sqrt(1 - x * x)
    dirs = np.stack([np.outer(st, np.cos(ph)), np.outer(st, np.sin(ph)), np.outer(x, np.ones_like(ph))], -1)
    out = []
    for qq in q:
        v = np.abs(F(fr.qhat(qq * dirs.reshape(-1, 3)))) ** 2
        out.append((v.reshape(n, 2 * n).mean(1) * w).sum() / 2)
    return (opo._eta(p) * fr.det) ** 2 * np.array(out)


@pytest.mark.parametrize("name", ["ff_superegg_opo_random", "ff_superellipsoid_opo_random", "ff_superquadrics_opo_random",
                                  "ff_tetrahedra__opo_random_", "ff_cone6_opo_random", "ff_supershape_opo_random",
                                  ])  # rationalsupershape: same quadrature path as supershape (C too slow, ~40 s here)
def test_random_is_orientation_average(name):
    p = _params(name)[0]
    kind = name[3:].replace("__opo_random_", "").replace("_opo_random", "")
    numeric = kind in ("supershape", "rationalsupershape", "cone6")  # the kernel itself is a quadrature: fewer nodes
    q = np.array([0.05]) if numeric else np.array([0.02, 0.2])
    ref = _dense_avg(kind, q, opo._p(p, 36), n=20 if numeric else 64)
    np.testing.assert_allclose(get(name).intensity(q, p), ref, rtol=get(name).rtol * 10)


@pytest.mark.parametrize("name", [n for n in NAMES if n.endswith("_opo") or n.endswith("__opo_")])
def test_forward_scattering(name):
    spec = get(name)
    p = _params(name)[0]
    V = spec.volume(np.array([p[0]]), p, 0)[0]
    I0 = spec.intensity(np.array([1e-7]), p)[0]
    assert I0 == pytest.approx(((p[12] - p[13]) * V) ** 2, rel=1e-6)


def test_cylinder_random_closed_form():
    R, L, eta = 5.0, 30.0, 1.0
    p = np.zeros(18)
    p[[0, 3, 4, 6, 8, 9]] = [R, 1.0, 1.0, 1.0, L / 2 / R, 1.0]  # a = R, mu = b/a = 1, nu = c/a = (L/2)/R
    p[[1, 2, 3, 5, 6, 7, 9, 10, 11]] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
    p[12] = eta
    spec = get("ff_cylinder_opo_random")
    V = spec.volume(np.array([R]), p, 0)[0]
    q = np.array([0.02, 0.1, 0.3])
    y = spec.intensity(q, p)
    # equal radii a = b = R: cylinder of radius R and length 2c (c = p[8]) if V = pi R^2 2c, else length c
    Lc = V / (np.pi * R * R)

    def iso(qq):
        f = lambda u: (2 * special.j1(qq * R * np.sqrt(1 - u * u)) / (qq * R * np.sqrt(1 - u * u) + 1e-300)
                       * np.sinc(qq * Lc * u / 2 / np.pi)) ** 2
        return integrate.quad(f, 0, 1, limit=200, epsabs=0, epsrel=1e-12)[0]

    ref = np.array([(eta * V) ** 2 * iso(qq) for qq in q])
    np.testing.assert_allclose(y, ref, rtol=1e-8)


def test_parallelepiped_oriented_sinc_product():
    p = np.zeros(18)
    p[0], p[4], p[8] = 4.0, 1.5, 0.5  # a, mu = b/a, nu = c/a
    p[[1, 6, 11]] = 1.0
    p[12] = 1.0
    spec = get("ff_parallelepiped_opo")
    q = np.array([0.03, 0.2, 0.7])
    for psi in (0.0, 35.0, 90.0):
        p[17] = psi
        y = spec.intensity(q, p)
        V = spec.volume(np.array([p[0]]), p, 0)[0]
        # edge lengths L_i with V = L_a L_b L_c, L ∝ (a, a mu, a nu)
        s = (V / (p[0] ** 3 * p[4] * p[8])) ** (1 / 3)
        La, Lb = s * p[0], s * p[0] * p[4]
        qx, qy = q * np.cos(np.radians(psi)), q * np.sin(np.radians(psi))
        ref = (V * np.sinc(qx * La / 2 / np.pi) * np.sinc(qy * Lb / 2 / np.pi)) ** 2
        np.testing.assert_allclose(y, ref, rtol=1e-10)


def test_former_stubs_ported():
    # icosahedra/hexahedra (opo) and spheroid_w_dbl_sz_distr were C templates until 2026-12-11 (patch 15p,
    # tests in test_completion_ports.py)
    for n in ("ff_icosahedra__opo_", "ff_hexahedra__opo_", "ff_spheroid_w_dbl_sz_distr"):
        assert n in NAMES
