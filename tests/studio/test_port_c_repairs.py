"""Regression tests for the port changes that came with the C repairs of 2026-12-23 (fixes of the Python ports carried
over to the SASfit plugins; see docs/studio_manual/sasfit_bugs.md and sasfit_numerics.md)."""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy import integrate

from pysasfit.studio import ports
from pysasfit.studio.ports import check, fractals, guwelop, sqother

GUW = [1.0, 0.0, 60.0, 0.0, 1.5, 2.0, 1.0, 1.2, 5.0]


def _with_n(p, n):
    p = list(p)
    p[0] = n
    return p


@pytest.mark.parametrize("fun", [guwelop.sphere_f, guwelop.cyl_f, guwelop.planar_f])
def test_guwelop_amplitude_is_linear_in_n(fun):
    # C gave N (1 - N F) from 2026-11-24 to 2026-12-23; the profile is N (1 - F)
    q = np.geomspace(1e-3, 1.0, 12)
    np.testing.assert_allclose(fun(q, _with_n(GUW, 2.5)), 2.5 * fun(q, GUW), rtol=1e-13)


def test_guwelop_profile_is_n_times_survival():
    x = np.linspace(0.0, 30.0, 31)
    prof = guwelop.profile(x, _with_n(GUW, 2.0))
    np.testing.assert_allclose(
        prof, 2.0 * (1.0 - guwelop.cdf(x, GUW)), rtol=1e-14, atol=0
    )
    assert np.all(prof >= 0)


def test_vesicle_peg_laplace_refuses_v_tail_zero():
    p = np.array(
        [
            300.0,
            0.1,
            4.0,
            0.05,
            0.3,
            0.4,
            2.0,
            0.05,
            0.05,
            3.0,
            0.6,
            0.32,
            4.0,
            0.0,
            -0.3,
            6.3,
        ]
    )
    with pytest.raises(ValueError):
        ports.get("ff_vesicle_peg_laplace")(np.array([0.01, 0.1]), p)
    p[13] = 0.8
    assert np.all(
        np.isfinite(ports.get("ff_vesicle_peg_laplace")(np.array([0.01, 0.1]), p))
    )


def _sq_exp_quadpack(q, p):
    r0, xi, d, al = p
    pre = d / r0**d
    xmax = xi * 40.0 ** (1.0 / al)

    def f(x):
        return pre * x ** (d - 2.0) * math.exp(-((x / xi) ** al)) / q

    return (
        1.0
        + integrate.quad(
            f, 0.0, xmax, weight="sin", wvar=q, limit=2000, epsabs=0, epsrel=1e-12
        )[0]
    )


@pytest.mark.parametrize("qxi", [5.0, 80.0, 150.0, 400.0])
def test_mass_fractal_exp_cutoff_integrates_beyond_q_xi_100(qxi):
    # C (and the port) extrapolated (q xi)^-D beyond q xi = 100 until 2026-12-23
    p = [2.0, 50.0, 2.3, 1.3]
    q = qxi / p[1]
    got = float(sqother.sq_mass_fractal__exp__x_a__cut_off_(np.array([q]), p)[0])
    assert got - 1.0 == pytest.approx(_sq_exp_quadpack(q, p) - 1.0, rel=1e-8)


def test_mass_fractal_overlap_sphere_integrates_beyond_q_xi_50():
    r0, xi, d = 2.0, 40.0, 2.2
    pre = d / r0**d
    for qxi in (10.0, 120.0):
        q = qxi / xi

        def f(x, q=q):
            return (
                pre * (1 + x / (4 * xi)) * (1 - x / (2 * xi)) ** 2 * x ** (d - 2.0) / q
            )

        ref = integrate.quad(
            f, 0.0, 2 * xi, weight="sin", wvar=q, limit=2000, epsabs=0, epsrel=1e-12
        )[0]
        got = (
            float(
                sqother.sq_mass_fractal__overapsph_cut_off_(np.array([q]), [r0, xi, d])[
                    0
                ]
            )
            - 1.0
        )
        assert got == pytest.approx(ref, rel=1e-8)


def test_aggregate_specs_compare_with_c_at_all_q():
    for name in (
        "ff_aggregate__exp__x_a__cut_off_",
        "ff_aggregate__overlapsph_cut_off_",
        "sq_mass_fractal__exp__x_a__cut_off_",
        "sq_mass_fractal__overapsph_cut_off_",
    ):
        assert ports.get(name).c_valid is None
    q = np.array([1.0, 10.0, 30.0])
    v = fractals.aggregate_exp_cutoff(q, [20.0, 2.0, 1.0, 1.0])  # q xi up to 600
    assert np.all(np.isfinite(v)) and np.all(v > 0)


@pytest.mark.parametrize(
    "base",
    [
        "exponentiated_generalized_pareto",
        "generalized_extreme_value",
        "generalized_hyperbolic",
        "generalized_inverse_gaussian",
        "generalized_normal",
    ],
)
def test_generalized_ampl_has_height_a_and_a_c_reference(base):
    spec = ports.get(f"ff_{base}__ampl_")
    assert spec.c_reference
    p = np.asarray(check.sample_parameters(spec, 1, seed=1)[0], float)
    p[0] = 2.5
    iy0 = {"generalized_hyperbolic": 6}.get(base, 5)
    p[iy0] = 0.0
    x = np.linspace(-30.0, 30.0, 20001)
    if base == "generalized_inverse_gaussian":
        x = np.linspace(1e-6, 60.0, 20001)
    y = np.asarray(spec(x, p), float)
    assert (
        2.5 * (1 - 1e-3) <= np.nanmax(y) <= 2.5 * (1 + 1e-12)
    )  # the grid may miss the exact maximum


@pytest.mark.parametrize(
    "base", ["exponentiated_generalized_pareto", "generalized_extreme_value"]
)
def test_generalized_ampl_refuses_xi_below_minus_one(base):
    spec = ports.get(f"ff_{base}__ampl_")
    p = np.asarray(check.sample_parameters(spec, 1, seed=2)[0], float)
    p[2] = -1.5
    with pytest.raises(ValueError):
        spec(np.array([0.1, 0.2]), p)


def test_frielinghaus_compared_without_float_rounding():
    spec = ports.get("ff_mlv_frielinghaus")
    assert not spec.c_compat and spec.rtol <= 1e-10
