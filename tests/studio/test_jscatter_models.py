"""Regression tests of the Jscatter models (Python-only ports jscatter_polymers / jscatter_shapes, 2026-12-23).

Without Jscatter: limiting cases, relations to SASfit ports, analytic forward scattering and volumes. With Jscatter
installed (``pip install jscatter``): agreement with Jscatter 1.9 where both use the same definitions; the
documented differences (q√6 of the ORZ models, chain volume of the corona model, ...) are converted.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from pysasfit.studio import ports
from pysasfit.studio.ports import jscatter_polymers as jp
from pysasfit.studio.ports import jscatter_shapes as jsh

NAMES = sorted(d["name"] for d in jp.SPECS + jsh.SPECS)
S6 = math.sqrt(6.0)


def I(name, q, p):
    return ports.get(name)(np.asarray(q, float), np.asarray(p, float))


def F(name, q, p):
    return ports.get(name).amplitude(np.asarray(q, float), np.asarray(p, float))


def rel(a, b):
    return float(np.max(np.abs(np.asarray(a) / np.asarray(b) - 1.0)))


# --------------------------------------------------------------------------------------------- registration
def test_registered_as_python_only_jscatter_models():
    from pysasfit.studio import functions, groups
    from pysasfit.studio.ports import check

    assert len(NAMES) == 21
    names = ports.register_aliases()
    for n in NAMES:
        s = ports.get(n)
        assert s.origin == "Jscatter" and not s.c_reference and not check.has_c_function(n)
        a = ports.alias(n)
        assert a in names
        info = functions._PYTHON_FUNCTIONS[a][0]
        assert groups._menu_path(info)[0] == "Jscatter models"
        assert "Jscatter model" in info.brief


@pytest.mark.parametrize("name", NAMES)
def test_defaults_finite_positive(name):
    s = ports.get(name)
    p = s.defaults()[: len(s.parameters)]
    assert s.check(p) == []
    v = s(np.logspace(-2, 0.7, 40), p)
    assert np.all(np.isfinite(v)) and np.all(v >= 0)


# ------------------------------------------------------------------------------------------------- polymers
def test_star_with_two_or_one_arm_is_the_linear_chain():
    q = np.logspace(-2, 1, 50)
    for g in (0.0, 0.6, -0.3):
        assert rel(I("ff_js_star_orz", q, [2, 12, 0.7, g, 1]), I("ff_js_linear_chain_orz", q, [25, 0.7, g, 1])) < 1e-13
        assert rel(I("ff_js_star_orz", q, [1, 12, 0.7, g, 1]), I("ff_js_linear_chain_orz", q, [13, 0.7, g, 1])) < 1e-13


def test_bead_chains_tend_to_the_continuous_models():
    l, N = 0.5, 500
    q = np.logspace(-3, math.log10(0.2 / l), 60)
    assert rel(I("ff_js_linear_chain_orz", q, [N, l, 0, 1]), I("ff_gauss", q, [math.sqrt(N * l * l / 6), 0, 1])) < 2e-5
    assert rel(I("ff_js_ring_orz", q, [N, l, 1]),
               I("ff_ringpolymerCasassa", q, [math.sqrt(N * l * l / 12), 0, 0, 1])) < 2e-5  # fmt: skip
    f, n = 5, 400
    rg = math.sqrt(n * l * l * (3 * f - 2) / (6 * f))
    assert rel(I("ff_js_star_orz", q, [f, n, l, 0, 1]), I("ff_benoitstar", q, [1, rg, 0, 0, f])) < 4e-3


@pytest.mark.parametrize(("kind", "name", "p"), [("lin", "ff_js_linear_chain_orz", [30, 0.5, 0.5]),
                                                 ("star", "ff_js_star_orz", [4, 10, 0.5, 0.5]),
                                                 ("ring", "ff_js_ring_orz", [40, 0.5])])  # fmt: skip
def test_orz_radius_of_gyration(kind, name, p):
    q = np.array([1e-4, 2e-4])
    y = I(name, q, [*p, 1.0])
    rg2 = -3.0 * math.log(y[1] / y[0]) / (q[1] ** 2 - q[0] ** 2)
    assert rg2 == pytest.approx(jp.orz_rg2(kind, p), rel=1e-6)


def test_frc_mean_square_distance_from_bond_correlations():
    g, n = 0.55, 12
    C = g ** np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    assert jp.frc_r2(n, g) == pytest.approx(C.sum(), rel=1e-13)


@pytest.mark.parametrize("N", [1, 7, 8])
def test_alternating_copolymer_forward_scattering(N):
    na, nb, ba, bb = 10, 15, 1.3, -0.6
    Na, Nb = (N + 1) // 2, N // 2
    y = I("ff_js_alternating_copolymer", [0.0], [N, na, nb, ba, bb, 0.3, 0.4, 0.55, 0.45])[0]
    assert y == pytest.approx((Na * na * ba + Nb * nb * bb) ** 2, rel=1e-13)


def test_correlation_length_m2_is_ornstein_zernike():
    q = np.logspace(-3, 1, 40)
    assert rel(I("ff_js_polymer_cor_length", q, [4.0, 2.0, 1.3]), I("ff_ornstein_zernike", q, [1.3, 4.0])) < 1e-14


@pytest.mark.parametrize("nu", [0.35, 0.5, 0.6])
def test_chain_amplitudes_against_quadrature(nu):
    from scipy.integrate import quad

    for x in (1e-5, 3e-4, 0.5, 5.0, 80.0):
        P = quad(lambda t, x=x: 2 * (1 - t) * math.exp(-x * t ** (2 * nu)), 0, 1, epsabs=0, epsrel=1e-12, limit=200)[0]
        psi = quad(lambda t, x=x: math.exp(-x * t ** (2 * nu)), 0, 1, epsabs=0, epsrel=1e-12, limit=200)[0]
        ring = quad(lambda t, x=x: math.exp(-x * (t * (1 - t)) ** (2 * nu)), 0, 1, epsabs=0, epsrel=1e-12, limit=200)[0]
        assert float(jp.chain_P(x, nu)) == pytest.approx(P, rel=1e-10)
        assert float(jp.chain_psi(x, nu)) == pytest.approx(psi, rel=1e-10)
        assert float(jp.ring_P(np.array([x]), nu)[0]) == pytest.approx(ring, rel=1e-9)


def test_corona_is_sasfit_sphere_with_gaussian_chains():
    q = np.logspace(-2, 0.7, 80)
    Rc, Nagg, Nm, Vm, a = 5.0, 30, 60, 0.1, 0.5
    p = [Rc, Rc, Nagg, Nm, Vm, a, 0.5, 1.0, 1.0, 0.5, 0.0, 1.0, 0]
    pr = [Rc, Nagg / (4 * math.pi * Rc**2), Nm * Vm, 1.0, 0.5, 0.0, 0.0, a * math.sqrt(Nm / 6), 1.0, 0]
    assert rel(I("ff_js_core_shell_gaussian_corona", q, p), I("ff_sphere_chains_rw_", q, pr)) < 1e-12


def test_flower_with_one_loop_is_casassa_ring():
    q = np.logspace(-2, 1, 60)
    N, a = 80, 0.5
    Fr = N * 0.1 * (0.8 - 0.1)
    x = I("ff_js_flowerlike_micelle", q, [5, 1, N, 0.1, a, 0.5, 0.1, 0.8, 0.1, 1.0, 0])
    assert rel(x, I("ff_ringpolymerCasassa", q, [math.sqrt(N * a * a / 12), 0, 0, Fr**2])) < 1e-12


def test_weak_polyelectrolyte_peak_position():
    p = [0.1, 0.38, 0.2, 0.0, 0.0, 80.0, 293.15, 0.0, 0.0]
    _lb, k2, r02 = jp.weak_polyelectrolyte_terms(p)
    assert math.sqrt(k2) < 1.0 / math.sqrt(r02)
    q = np.linspace(0.05, 3.0, 20001)
    qmax = q[np.argmax(I("ff_js_weak_polyelectrolyte", q, p))]
    assert qmax == pytest.approx(math.sqrt(1.0 / r02 - k2), abs=2e-4)


# ------------------------------------------------------------------------------------------- multi-shell bodies
def test_multishell_bodies_reduce_to_sasfit_functions():
    q = np.logspace(-2, 0.7, 80)
    assert rel(I("ff_js_multishell_sphere", q, [1, 7.0, 0, 0, 0, 0, 0, 1.3, 0, 0, 0, 0, 0, 0.3]),
               I("ff_sphere", q, [7.0, 0, 0, 1.0])) < 1e-13  # fmt: skip
    assert rel(I("ff_js_multishell_ellipsoid", q, [2, 10, 1, 0, 0, 5, 1, 0, 0, 1.0, 0.5, 0, 0, 0.0]),
               I("ff_ellipsoidal_shell_0", q, [10, 5, 0, 1, 0, 1.0, 0.5, 0.0, 0, 0])) < 1e-12  # fmt: skip
    assert rel(I("ff_js_multishell_cylinder", q, [1, 40.0, 5, 0, 0, 0, 1.0, 0, 0, 0, 0, 0, 0]),
               I("ff_cylinder", q, [5, 0, 40, 1.0])) < 1e-10  # fmt: skip
    for h in (-2.0, 0.0, 3.0):
        assert rel(I("ff_js_multishell_cylinder", q, [1, 40.0, 5, 0, 0, 0, 1.0, 0, 0, 0, 0, 1, h]),
                   I("ff_capped_cylinder", q, [5, 0, h, 0, 40, 0, 1.0])) < 1e-10  # fmt: skip
    assert rel(I("ff_js_multishell_cylinder", q, [2, 40.0, 5, 1, 0, 0, 1.0, 0.5, 0, 0, 0, 0, 0]),
               I("ff_cylshell1", q, [5, 1, 1.0, 40, 1.0, 0.5, 0.0])) < 1e-10  # fmt: skip
    assert rel(I("ff_js_multishell_disc", q, [1, 20, 0, 0, 0, 1.0, 0, 0, 0, 1.0, 0, 0, 0, 0]),
               I("ff_cylinder", q, [20, 0, 2.0, 1.0])) < 1e-9  # fmt: skip


@pytest.mark.parametrize("h", [-1.5, 0.0, 2.0])
def test_cap_and_rim_volumes(h):
    name = "ff_js_multishell_cylinder"
    p = np.array([1, 20.0, 3, 0, 0, 0, 1.0, 0, 0, 0, 0.0, 1, h])
    v = ports.get(name).volume(np.array([3.0]), p, 2)[0]
    assert v == pytest.approx(math.pi * 9 * 20 + 2 * jsh.cap_volume(3.0, h), rel=1e-14)
    assert F(name, [1e-7], p)[0] == pytest.approx(v, rel=1e-9)
    for prim in (0.7, 1.0, 2.5):
        pb = np.array([1, 10.0, 1.0, 0, 0, 0, 1.5, 0, 0, 0, prim, 1, 0, 0, 0, 1, 0, 0, 0, 0])
        vb = ports.get("ff_js_multishell_bicelle").volume(np.array([10.0]), pb, 1)[0]
        assert F("ff_js_multishell_bicelle", [1e-7], pb)[0] == pytest.approx(vb, rel=1e-8)


def test_multilayer_fluctuation_average():
    p = np.array([3, 1, 3, 1, 0, 1.0, -0.5, 1.0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.3, 0.1, 1], float)
    q = np.logspace(-1, 1, 30)
    x = np.linspace(-8 * 0.3, 8 * 0.3, 4001)
    w = np.exp(-0.5 * (x / 0.3) ** 2)
    w /= w.sum()
    ref = 0.0
    for xi, wi in zip(x, w, strict=True):
        pp = p.copy()
        pp[19] = 0.0
        pp[2] = 3.0 + xi  # central layer thicker by xi, both outer layers move by xi/2 (centred)
        ref = ref + wi * I("ff_js_multilayer", q, pp)
    assert rel(I("ff_js_multilayer", q, p), ref) < 1e-6


# --------------------------------------------------------------------------------------- decorated particles
def _lens(R, r, d):
    """Volume of the intersection of spheres R and r with centres d apart."""
    return math.pi * (R + r - d) ** 2 * (d * d + 2 * d * r - 3 * r * r + 2 * d * R + 6 * r * R - 3 * R * R) / (12 * d)


def test_drop_decorations_forward_scattering_and_centred_drop():
    q = np.array([1e-5, 0.3, 1.0])
    p = np.array([5.0, 1, 1.5, 0, 0, 1.0, 0.3, 0, 0, 0.1, 2.5, 1, -0.5, 2.0, 0])  # R_out 6.5, drop at 6.0
    _A0, _N, mean, ff = jsh._drop_parts(q, p)
    Vd = 4 / 3 * math.pi * 2.5**3
    Vin6, Vin5 = _lens(6.5, 2.5, 6.0), _lens(5.0, 2.5, 6.0)
    exp = (2.0 - 1.0) * Vin5 + (2.0 - 0.3) * (Vin6 - Vin5) + (2.0 - 0.1) * (Vd - Vin6)
    assert mean[0] == pytest.approx(exp, rel=1e-6)
    assert ff[0] == pytest.approx(exp**2, rel=1e-6)
    p = np.array([5.0, 2, 1.0, 1.5, 0, 1.0, 0.3, 1.2, 0, 0.1, 6.0, 1, -7.5, 2.0, 0])  # drop centred: symmetric
    _A0, _N, mean, ff = jsh._drop_parts(q, p)
    exp = (2 - 1.0) * 4 / 3 * math.pi * 5**3 * jsh.sph(q * 5) + (2 - 0.3) * 4 / 3 * math.pi * (
        6**3 * jsh.sph(q * 6) - 5**3 * jsh.sph(q * 5))
    assert rel(mean, exp) < 1e-6 and rel(ff, mean**2) < 1e-6


def test_raft_forward_scattering():
    p = np.array([10.0, 2, 1.0, 1.0, 0, 0.2, 1.0, 0.5, 0, 0.0, 3.0, 1, 1.5, 0.8, 0])
    q = np.array([1e-5])
    _A0, _N, mean, ff = jsh._raft_parts(q, p)

    def col(R, a=3.0):  # volume of {rho < a, z > 0, r < R}
        return 2 * math.pi / 3 * (R**3 - (R * R - a * a) ** 1.5)

    exp = (1.5 - 1.0) * (col(11) - col(10)) + (0.8 - 0.5) * (col(12) - col(11))
    assert mean[0] == pytest.approx(exp, rel=1e-6)
    assert ff[0] == pytest.approx(exp**2, rel=1e-6)


def test_inhomogeneous_particles_limits():
    q = np.logspace(-2, 0.7, 50)
    # drops of the host SLD: plain (core-shell) bodies
    assert rel(I("ff_js_inhomogeneous_sphere", q, [20, 3, 1.5, 6, 1.0, 0.5, 1.0, 0.1, 0]),
               I("ff_js_multishell_sphere", q, [2, 20, 3, 0, 0, 0, 0, 1.0, 0.5, 0, 0, 0, 0, 0.1])) < 1e-12  # fmt: skip
    assert rel(I("ff_js_inhomogeneous_cylinder", q, [15, 0, 100.0, 0, 0, 1.0, 5, 1.0, 0, 1.0, 0.2, 0]),
               I("ff_js_multishell_cylinder", q, [1, 100.0, 15, 0, 0, 0, 1.0, 0, 0, 0, 0.2, 0, 0])) < 1e-12  # fmt: skip
    # forward scattering = (host + drops)^2 (core and shell populations)
    p = [10, 2, 50.0, 1, 0, 1.0, 4.0, 1.0, 0.5, 2.0, 0.1, 2]
    r = jsh._inh_cyl_parts(np.array(p, float))
    Vc, Vo, vd = r[-2], r[-1], 4 / 3 * math.pi
    A0 = 0.5 * Vc + 0.4 * Vo + Vc / 64 * 1.0 * vd + (Vo - Vc) / 64 * 1.5 * vd
    assert I("ff_js_inhomogeneous_cylinder", [1e-6], p)[0] == pytest.approx(A0**2, rel=1e-8)
    c = I("ff_js_multishell_cylinder", q, [1, 100.0, 15, 0, 0, 0, 1.0, 0, 0, 0, 0.2, 0, 0])
    assert rel(I("ff_js_ellipsoid_filled_cylinder", q, [15, 100, 2, 3, 0.0, 1.0, 1.8, 0.2, 1.0]), c) < 1e-12
    assert rel(I("ff_js_ellipsoid_filled_cylinder", q, [15, 100, 2, 3, 0.2, 1.0, 1.0, 0.2, 1.0]), c) < 1e-12


def test_bead_models_against_explicit_debye_sums():
    q = np.logspace(-1, 1.3, 40)

    def debye(x, Rb):
        d = np.sqrt(((x[:, None, :] - x[None, :, :]) ** 2).sum(-1))
        return np.array([np.sum(np.sinc(qq * d / np.pi)) for qq in q]) * jsh.sph(q * Rb) ** 2

    L, R, P, n = 6.0, 0.3, 0.54, 3.6
    N, dphi, dh = jsh.helix_beads(L, R, P, n)
    j = np.arange(N)
    x = np.c_[R * np.cos(j * dphi), R * np.sin(j * dphi), j * dh]
    assert rel(I("ff_js_ideal_helix", q, [L, R, P, n, 0.1, 1.3]), 1.69 * debye(x, 0.1)) < 1e-12
    assert I("ff_js_ideal_helix", [0.0], [L, R, P, n, 0.1, 1.3])[0] == pytest.approx((N * 1.3) ** 2)
    pts = jsh.polygon_points(5.0, 10, 6)
    assert len(pts) == 60 and len(np.unique(np.round(pts, 9), axis=0)) == 60
    x3 = np.c_[pts, np.zeros(len(pts))]
    assert rel(I("ff_js_polygon_beads", q, [5.0, 10, 6, 0.2, 1.0]), debye(x3, 0.2)) < 1e-12


# ------------------------------------------------------------------------------------------- against Jscatter
@pytest.fixture(scope="module")
def js():
    import warnings

    jscatter = pytest.importorskip("jscatter")
    warnings.filterwarnings("ignore", module="jscatter")
    return jscatter


Q = np.logspace(-2, 0.6, 60)


def test_orz_models_are_jscatters_at_q_sqrt6(js):
    assert rel(I("ff_js_linear_chain_orz", Q, [50, 0.7, 0, 1]) * 2500,
               js.ff.linearChainORZ(Q / S6, N=50, l=0.7, costheta=0.0).Y) < 1e-12  # fmt: skip
    # Jscatter drops bond correlations below 1e-3
    assert rel(I("ff_js_linear_chain_orz", Q, [60, 1.0, 0.5, 1]) * 3600,
               js.ff.linearChainORZ(Q / S6, N=60, l=1.0, costheta=0.5).Y) < 1e-3  # fmt: skip
    assert rel(I("ff_js_star_orz", Q, [5, 12, 0.7, 0, 1]) * 61**2,
               js.ff.multiArmStarORZ(Q / S6, f_arm=5, n_arm=12, l=0.7, costheta=0.0).Y) < 1e-12  # fmt: skip
    assert rel(I("ff_js_ring_orz", Q, [40, 0.7, 1]) * 1600, js.ff.ringORZ(Q / S6, N=40, l=0.7).Y) < 1e-12
    assert math.sqrt(jp.orz_rg2("lin", [50, 0.7, 0.0])) == pytest.approx(
        js.ff.linearChainORZ(Q, N=50, l=0.7, costheta=0.0).Rg, rel=1e-12)


def test_polymer_models_are_jscatters(js):
    for N, na, nb in [(7, 10, 15), (8, 10, 15), (1, 12, 5)]:
        J = js.ff.alternatingCoPolymer(Q, N, na, ba=1.3, nua=0.55, la=0.3, nb=nb, lb=0.4, bb=-0.6, nub=0.45)
        assert rel(I("ff_js_alternating_copolymer", Q, [N, na, nb, 1.3, -0.6, 0.3, 0.4, 0.55, 0.45]), J.Y) < 1e-12
    assert rel(I("ff_js_polymer_cor_length", Q, [3, 1.7, 2]), js.ff.polymerCorLength(Q, 3.0, 1.7, I0=2).Y) < 1e-14
    for pp in [{"cp": 0.1, "l": 0.38, "f": 0.2, "cs": 0.001, "ioc": 0.0, "eps": 78.0, "Temp": 293.0},
               {"cp": 0.05, "l": 0.5, "f": 0.4, "cs": 0.01, "ioc": 0.02, "eps": 80.0, "Temp": 300.0}]:  # fmt: skip
        J = js.sf.weakPolyelectrolyte(Q, contrast=0.7, molarVolume=0.1, **pp)
        p = [pp["cp"], pp["l"], pp["f"], pp["cs"], pp["ioc"], pp["eps"], pp["Temp"], 0.7, 0.1]
        assert rel(I("ff_js_weak_polyelectrolyte", Q, p), J.Y) < 1e-12


def test_micelles_mode1_are_jscatters(js):
    Rc, Rs, Nc, Nm, Vm, a = 4.0, 6.0, 30, 80, 0.1, 0.4
    for nu in (0.5, 0.6):  # Jscatter's chain volume is N_agg V_mon: pass V_mon N_mon/N_agg
        J = js.ff.sphereCoreShellGaussianCorona(Q, Rc, Rs, Nc, Nm, Vm * Nm / Nc, a, coilSLD=1.0, coreSLD=2.0,
                                                shellSLD=0.5, nu=nu, solventSLD=0.2, d=1.2)  # fmt: skip
        p = [Rc, Rs, Nc, Nm, Vm, a, nu, 2.0, 0.5, 1.0, 0.2, 1.2, 1]
        assert rel(I("ff_js_core_shell_gaussian_corona", Q, p), J.Y) < 1e-8
    J = js.ff.flowerlikeMicelle(Q, 5.0, 25, 60, 0.12, 0.4, nu=0.5, ringSLD=1.0, sphereSLD=2.5, solventSLD=0.3, d=0.8)
    assert rel(I("ff_js_flowerlike_micelle", Q, [5.0, 25, 60, 0.12, 0.4, 0.5, 2.5, 1.0, 0.3, 0.8, 1]), J.Y) < 1e-9


def test_multishell_bodies_are_jscatters(js):
    J = js.ff.multiShellSphere(Q, [3, 1, 2], [2.0, 0.5, 1.2], solventSLD=0.3)
    assert rel(I("ff_js_multishell_sphere", Q, [3, 3, 1, 2, 0, 0, 0, 2.0, 0.5, 1.2, 0, 0, 0, 0.3]), J.Y) < 1e-12
    J = js.ff.multiShellEllipsoid(Q, [4, 1], [2, 1.5], [2.0, 0.7], solventSLD=0.3, tol=1e-10)
    assert rel(I("ff_js_multishell_ellipsoid", Q, [2, 4, 1, 0, 0, 2, 1.5, 0, 0, 2.0, 0.7, 0, 0, 0.3]), J.Y) < 1e-9
    # Jscatter interpolates its orientation weights (~3e-5)
    J = js.ff.multiShellCylinder(Q, 20.0, [3, 1], [2.0, 0.6], solventSLD=0.3, nalpha=200)
    assert rel(I("ff_js_multishell_cylinder", Q, [2, 20.0, 3, 1, 0, 0, 2.0, 0.6, 0, 0, 0.3, 0, 0]), J.Y) < 1e-4
    J = js.ff.multiShellCylinder(Q, 20.0, [3, 1], [2.0, 0.6], solventSLD=0.3, h=0, nalpha=200, ncap=61)
    assert rel(I("ff_js_multishell_cylinder", Q, [2, 20.0, 3, 1, 0, 0, 2.0, 0.6, 0, 0, 0.3, 1, 0]), J.Y) < 1e-4
    J = js.ff.multiShellDisc(Q, [6, 1], [1, 0.5], [2.0, 0.6], solventSLD=0.3, nalpha=200)
    assert rel(I("ff_js_multishell_disc", Q, [2, 6, 1, 0, 0, 1, 0.5, 0, 0, 2.0, 0.6, 0, 0, 0.3]), J.Y) < 1e-4
    q = Q[Q <= 1.0]  # Jscatter integrates the rim with 17 fixed Gauss points
    J = js.ff.multiShellBicelle(q, 10.0, [1.0], [2.0], dR=0, p=1, rimthickness=[1.5], rimSLD=[1.5], solventSLD=0.3)
    p = [1, 10, 1.0, 0, 0, 0, 1.5, 0, 0, 0, 1, 2.0, 0, 0, 0, 1.5, 0, 0, 0, 0.3]
    assert rel(I("ff_js_multishell_bicelle", q, p), J.Y) < 1e-3
    J = js.ff.multilayer(Q, layerd=[1, 3, 1], layerSLD=[1.0, -0.5, 1.0], gausspos=[4.0, -1], gaussw=[0.5, 0.3],
                         gaussSLD=[0.8, 0.4], ds=0, solventSLD=0.1)  # fmt: skip
    p = [3, 1, 3, 1, 0, 1.0, -0.5, 1.0, 0, 2, 4.0, -1, 0, 0.5, 0.3, 0, 0.8, 0.4, 0, 0.0, 0.1, 0]
    assert rel(I("ff_js_multilayer", Q, p), J.Y) < 1e-10


def test_bead_and_inhomogeneous_models_are_jscatters(js):
    J = js.ff.idealHelix(Q, L=6.0, R=0.3, P=0.54, n=10.8)  # numerical orientation average, normalised at Q[0]
    y = I("ff_js_ideal_helix", Q, [6.0, 0.3, 0.54, 10.8, 0.0, 1.0])
    assert rel(y / y[0], J.Y) < 1e-3
    q = np.logspace(-2, -0.95, 12)  # random lattice of drops: agreement below the first minimum (0.2 %)
    J = js.ff.inhomogeneousSphere(q, Rcore=20, Rdrop=1.5, Ddrops=6, coreSLD=1.0, dropSLD=0.3, solventSLD=0.1,
                                  typ="drop", distribution="random")  # fmt: skip
    assert rel(I("ff_js_inhomogeneous_sphere", q, [20, 0, 1.5, 6, 1.0, 0, 0.3, 0.1, 0]), J.Y) < 1e-2
