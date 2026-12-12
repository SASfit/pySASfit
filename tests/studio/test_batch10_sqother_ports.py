"""Batch 10, sub-batch sqother (2026-11-27): structure factors of multi_lamellar, sq_1d, two_dim_fluid, hard_spheres_1d,
fractal_obj, thin_objects (P'(q) and worms), random_flight, simple_clusters, solid_angle, scaling, pra, powerlawsq,
mass_fractal_w_nn_pertub and oneyukawafractalwith_nn.

C comparison against the (fixed) C code for q > 0, plus independent references: brute-force quadrature, direct
sums, Faddeeva closed form vs numerical orientation average, mpmath for 1F1, S(0) limits."""

from __future__ import annotations

import ctypes
import importlib.util
import math
import os

import mpmath as mp
import numpy as np
import pytest
from scipy import integrate, special

from pysasfit.studio.ports import get, sample_parameters, sqother

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = [d["name"] for d in sqother.SPECS]


class _Param(ctypes.Structure):
    _fields_ = [
        ("p", ctypes.c_double * 50),
        ("errStatus", ctypes.c_int),
        ("errStr", ctypes.c_char * 256),
        ("kernelSelector", ctypes.c_int),
    ]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_sqother",
                                                  os.path.join(HERE, "port_reference", "build.py"))  # fmt: skip
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_sqother")))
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


def _has_port(name):
    try:
        get(name)
        return True
    except KeyError:
        return False


@pytest.mark.parametrize("name", NAMES)
def test_against_c(portref, name):
    if name == "sq_oneyukawa_on_fractal_incl_nn" and not _has_port("sq_one_yukawa"):
        pytest.skip("needs sq_one_yukawa (sub-batch sqliquid)")
    s = get(name)
    q = np.geomspace(1e-3, 0.5, 25)
    n_ok = 0
    for k in range(4):
        p = np.array(sample_parameters(s, 1, seed=k)[0])
        try:
            y = s.intensity(q, p)
        except ValueError:
            continue  # e.g. no one-Yukawa solution for the sampled set
        c = _c(portref, name, q, p)
        tol = max(1e-9, 10 * s.rtol) if s.c_integrates else 1e-9
        np.testing.assert_allclose(y, c, rtol=tol, atol=1e-300, err_msg=f"{name} p={p[:10]}")
        n_ok += 1
    assert n_ok >= 2


def test_defaults_valid():
    for name in NAMES:
        if name == "sq_oneyukawa_on_fractal_incl_nn" and not _has_port("sq_one_yukawa"):
            continue
        s = get(name)
        p = np.array([prm.default for prm in s.params])
        s.validate(p)
        assert np.all(np.isfinite(s.intensity(np.geomspace(1e-3, 0.5, 7), p))), name


# ----------------------------------------------------------------------------------------------- multi lamellar
def _direct(model, q, d, x, n):
    if n <= 0:
        return np.zeros_like(q)
    s = np.full_like(q, float(n))
    for k in range(1, n):
        c = np.cos(k * q * d)
        if model == "thermal":
            c = c * np.exp(-(q * x) ** 2 / 2)
        elif model == "para":
            c = c * np.exp(-k * (q * x) ** 2 / 2)
        elif model == "caille":
            c = c * np.exp(-(q * d / (2 * math.pi)) ** 2 * x * (np.euler_gamma + math.log(math.pi * k)))
        s += 2 * (n - k) * c
    return s


@pytest.mark.parametrize("model,name", [("perfect", "perfect_ordered"), ("thermal", "thermaldisorder"),
                                        ("para", "paracrystalline"), ("caille", "modifiedcaille")])  # fmt: skip
def test_lamellar_sums_and_sign(model, name):
    q = np.linspace(1e-3, 0.6, 37)
    p = np.array([7.3, 31.0, 1.7, 0.2])
    y = get("sq_" + name).intensity(q, p)
    ref = 0.2 + 0.7 * _direct(model, q, p[1], p[2], 7) + 0.3 * _direct(model, q, p[1], p[2], 8)
    np.testing.assert_allclose(y, ref, rtol=1e-12)
    # the sign of N selects the C algorithm only
    np.testing.assert_allclose(get("sq_" + name).intensity(q, p * [-1, 1, 1, 1]), y, rtol=1e-12)
    # perfect order: Fejér kernel sin²(N x)/sin²(x)
    if model == "perfect":
        x = q * p[1] / 2
        f = lambda n: (np.sin(n * x) / np.sin(x)) ** 2  # noqa: E731
        np.testing.assert_allclose(y, 0.2 + 0.7 * f(7) + 0.3 * f(8), rtol=1e-9)


@pytest.mark.parametrize("name", ["perfect_ordered", "thermaldisorder", "paracrystalline", "modifiedcaille"])
def test_lamellar_sd_bruteforce(name):
    single = get("sq_" + name)
    sd = get("sq_" + name + "_sd")
    p = np.array([11.2, 86.0, 0.7, 0.9])
    mu = abs(p[0])
    s = math.sqrt(mu)
    for qq in (0.001, 0.05, 0.5):
        f = lambda x: math.exp(-((x - mu) / s) ** 2 / 2) / (s * math.sqrt(2 * math.pi)) * \
            (single.intensity(np.array([qq]), np.array([x, p[1], p[2], 0.0]))[0])  # noqa: E731
        pts = np.arange(math.ceil(mu - 2 * s), math.floor(mu + 12 * s) + 1)
        ref = integrate.quad(f, mu - 2 * s, mu + 12 * s, points=pts, limit=500)[0] + p[3]
        assert sd.intensity(np.array([qq]), p)[0] == pytest.approx(ref, rel=1e-9)


# ------------------------------------------------------------------------------------------------- paracrystal 1d
def test_paracrystal_random_vs_orientation_average():
    p = np.array([40.0, 3.0, 9.4])
    q = np.array([1e-3, 0.02, 0.1, 0.4])
    al = get("sq_paracrystal_orig_1d_aligned")
    ref = []
    for qq in q:
        f = lambda c: al.intensity(np.array([qq]), np.array([*p, 0.0, 0.0, 0.0]), psi=math.acos(c))[0]  # noqa: E731
        ref.append(integrate.quad(f, 0, 1, limit=400, epsabs=0, epsrel=1e-12)[0])
    for name in ("sq_paracrystal_1d_random", "sq_paracrystal_orig_1d_random"):
        np.testing.assert_allclose(get(name).intensity(q, p), ref, rtol=1e-10)
    # small sigma / D: the C erfi form overflowed (fixed); the Faddeeva form stays finite and positive
    y = get("sq_paracrystal_1d_random").intensity(np.array([1e-7, *q]), np.array([100.0, 0.01, 40.0]))
    assert np.all(np.isfinite(y)) and np.all(y > 0) and y[0] == pytest.approx(40.0, rel=1e-6)


def test_paracrystal_fractional_N():
    t = np.linspace(0.0, 0.5, 11)
    S = sqother._pc_aligned_S
    y = sqother.sq_paracrystal_1d_aligned(t, np.array([20.0, 2.0, 5.25, 0.0, 0.0, 0.0]))
    np.testing.assert_allclose(y, 0.75 * S(t, 20.0, 2.0, 5) + 0.25 * S(t, 20.0, 2.0, 6), rtol=1e-13)
    assert sqother.sq_paracrystal_1d_aligned(np.array([0.0]), np.array([20.0, 2.0, 5.25, 0, 0, 0]))[0] == pytest.approx(5.25)


# ----------------------------------------------------------------------------------------------- 2D / 1D fluids
def test_disks_random_is_average_of_aligned():
    q = np.array([0.01, 0.1, 0.3])
    for base in ("rosenfeld", "guo"):
        al = get(f"sq__d_hard_disks__{base}_aligned")
        rnd = get(f"sq__d_hard_disks__{base}_random")
        p = np.array([5.0, 0.3])
        ref = []
        for qq in q:
            # aligned: in-plane q sin(gamma); plane normal (theta=90, phi=0) and psi = gamma
            f = lambda c: al.intensity(np.array([qq]), np.array([5.0, 0.3, 90.0, 0.0, 0.0]),  # noqa: E731
                                       psi=math.acos(c))[0]
            ref.append(integrate.quad(f, 0, 1, limit=200, epsabs=0, epsrel=1e-11)[0])
        np.testing.assert_allclose(rnd.intensity(q, p), ref, rtol=1e-8)


def test_hs1d_compressibility():
    for eta in (0.1, 0.5, 0.8):
        y = get("sq_one_d_hard_spheres_random_orient").intensity(np.array([1e-6]), np.array([3.0, eta]))
        assert y[0] == pytest.approx((1 - eta) ** 2, rel=1e-8)  # 1D hard rods: S(0) = (1 - eta)²


# --------------------------------------------------------------------------------------------------- fractals
def test_fractal_gaussian_mpmath():
    p = np.array([3.0, 400.0, 1.7])
    q = np.geomspace(1e-3, 0.5, 9)
    y = get("sq_mass_fractal__gaussian_cut_off_").intensity(q, p)
    r0, xi, D = p
    ref = [1 + float(mp.gamma(D / 2) * D / 2 * (xi / r0) ** D * mp.hyp1f1(D / 2, 1.5, -(qq * xi) ** 2 / 4)) for qq in q]
    np.testing.assert_allclose(y, ref, rtol=1e-12)


def test_fractal_limits():
    r0, xi, D = 2.0, 50.0, 2.3
    y0 = get("sq_mass_fractal__exp_cut_off_").intensity(np.array([0.0, 1e-7]), np.array([r0, xi, D]))
    assert y0[0] == pytest.approx(1 + special.gamma(D + 1) * (xi / r0) ** D, rel=1e-12)
    assert y0[1] == pytest.approx(y0[0], rel=1e-9)
    # exp(-(x/xi)^1) cut-off of the general function = closed form exp cut-off
    q = np.geomspace(1e-3, 1.0, 8)
    a = get("sq_mass_fractal__exp__x_a__cut_off_").intensity(q, np.array([r0, xi, D, 1.0]))
    b = get("sq_mass_fractal__exp_cut_off_").intensity(q, np.array([r0, xi, D]))
    np.testing.assert_allclose(a[q * xi <= 100], b[q * xi <= 100], rtol=1e-9)


def test_nn_shell_forward_scattering():
    p = np.array([5.0, 3.0, 100.0, 2.0, 120.0])
    assert get("sq_mass_fractal_incl__nn_pertubation").intensity(np.array([0.0]), p)[0] == pytest.approx(120.0)
    for kind in ("rlca", "dlca"):
        y = get(f"sq_{kind}_incl_nn_pertubation").intensity(np.array([0.0, 1e-6]), np.array([5.0, 300.0]))
        np.testing.assert_allclose(y, 300.0, rtol=1e-6)  # S(0) = N by construction of c


# ---------------------------------------------------------------------------------------------------- thin objects
def test_thin_shell_lognormal_quad():
    R, sg = 30.0, 0.2
    q = np.array([0.01, 0.1, 0.3])
    y = get("sq_p__q___thin_spherical_shell").intensity(q, np.array([R, 0.0, sg]))
    for qq, yy in zip(q, y):
        f = lambda x: (4 * math.pi * x * x * np.sinc(qq * x / math.pi)) ** 2 * \
            math.exp(-math.log(x / R) ** 2 / (2 * sg * sg)) / (math.sqrt(2 * math.pi) * sg * x)  # noqa: E731
        ref = integrate.quad(f, R * math.exp(-10 * sg), R * math.exp(10 * sg), limit=500, epsrel=1e-12)[0]
        assert yy == pytest.approx(ref, rel=1e-9)


def test_worm_limits_and_prism():
    p = np.array([20.0, 1000.0, 1.0, 0.0, 0.0, 0.0])
    y = get("sq_p__q___worm_ps3_RPA").intensity(np.array([0.0, 0.01]), p)
    w = get("sq_p__q___worm_ps3_").intensity(np.array([0.0, 0.01]), p[:3])
    np.testing.assert_allclose(y, w, rtol=1e-14)  # beta = 0
    assert w[0] == pytest.approx(1000.0 ** 2)
    # PRISM3: 3 j1(u)/u on both sides of u = 1 (C used the series up to |u| < 1)
    u = np.array([0.5, 0.999, 1.001, 2.0])
    c = sqother._cq_prism3(u / 2.0, np.array([0, 0, 0, 0, 1.0, 0]))
    np.testing.assert_allclose(c, 3 * (np.sin(u) - u * np.cos(u)) / u ** 3, rtol=1e-13)


def test_worm_exponential_length_distribution(portref):
    p = np.array([10.0, 200.0, 1.0, 0.5, 0.0, 1.0])
    q = np.array([0.003, 0.03, 0.2])
    np.testing.assert_allclose(get("sq_p__q___worm_ps3_RPA").intensity(q, p), _c(portref, "sq_p__q___worm_ps3_RPA", q, p),
                               rtol=1e-8)  # fmt: skip


# ---------------------------------------------------------------------------------------------------- misc
def test_random_flight_direct_sum():
    q = np.array([1e-5, 1e-3, 0.05, 0.3])
    D, n = 20.0, 12.0
    a = np.sinc(q * D / math.pi)
    ref = 1 + 2 / n * sum((n - k) * a ** k for k in range(1, 12))
    np.testing.assert_allclose(get("sq_random_flight").intensity(q, np.array([D, n])), ref, rtol=1e-13)
    assert get("sq_random_flight").intensity(np.array([0.0]), np.array([D, 12.5]))[0] == pytest.approx(12.5)


def test_solid_angle_limit():
    y = get("sq_solid_angle_correction").intensity(np.array([0.0, 1e-8]), np.array([0.6, 0.7]))
    np.testing.assert_allclose(y, 1.0, rtol=1e-12)
    assert get("sq_solid_angle_correction").intensity(np.array([0.3]), np.array([0.6, 1.0]))[0] == \
        pytest.approx(math.cos(2 * math.asin(0.3 * 0.6 / (4 * math.pi))) ** 3)


def test_clusters_forward():
    assert get("sq_cluster__linear_chain_").intensity(np.array([0.0]), np.array([5.0, 7.0]))[0] == pytest.approx(7.0)
    assert get("sq_cluster__tetrahedron_").intensity(np.array([0.0]), np.array([5.0, 4.0]))[0] == pytest.approx(4.0)
