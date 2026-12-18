"""Polymer form factor ports cross-checked against pySEBpolymers (pysasfit.seb, Svaneborg-Pedersen formalism):
structures that both can build must agree; where the models differ on purpose the size of the difference is pinned
(documented on the function sheets)."""

from __future__ import annotations

import numpy as np
import pytest

from pysasfit.seb import Structure, builders
from pysasfit.studio import ports

Q = np.logspace(-3, 1, 150)


def _single(kind, prm):
    s = Structure("c")
    s.add(kind, "c", tag="c")
    return s.form_factor(Q, prm)


def _star(f, kind, prm):
    return builders.star(f, kind=kind, tag="arm").form_factor(Q, prm)


def test_gaussian_chain():
    np.testing.assert_allclose(ports.get("ff_gauss")(Q, [10.0, 0, 1.0]),
                               _single("GaussianPolymer", {"beta_c": 1, "Rg_c": 10.0}), rtol=1e-11)


@pytest.mark.parametrize("nu", [0.4, 0.5, 0.588])
def test_generalized_gaussian_coil_is_flory_polymer(nu):
    np.testing.assert_allclose(ports.get("ff_generalized_gaussian_coil")(Q, [10.0, nu, 1.0]),
                               _single("FloryPolymer", {"beta_c": 1, "Rg_c": 10.0, "nu_c": nu}), rtol=1e-12)


@pytest.mark.parametrize("f", [1, 2, 3, 6, 12])
def test_benoit_star(f):
    rga = 10.0
    rgs = rga * np.sqrt((3 * f - 2) / f)
    np.testing.assert_allclose(ports.get("ff_benoitstar")(Q, [1.0, rgs, 0, 0, f]),
                               _star(f, "GaussianPolymer", {"beta_arm": 1, "Rg_arm": rga}), rtol=1e-11)


@pytest.mark.parametrize("f", [1, 2, 6, 12])
def test_star_of_rods(f):
    np.testing.assert_allclose(ports.get("ff_broken_rods_star")(Q, [1.0, 50.0, 0, 0, f]),
                               _star(f, "ThinRod", {"beta_arm": 1, "L_arm": 50.0}), rtol=1e-12)


@pytest.mark.parametrize("f", [2, 6, 12])
def test_excluded_volume_star(f):
    """nu = 1/2: identical (Benoit). nu = 0.588: the joint-chain inter-arm term 2 P(2^nu Rg) - P(Rg) of SASfit and the
    independent-arm term A_end^2 of the combinatorial star differ by a few per cent; exactly a chain of 2N for f = 2."""
    port = ports.get("ff_gauss_exvol_star")
    np.testing.assert_allclose(port(Q, [1.0, 10.0, 0.5, 0, f]),
                               _star(f, "FloryPolymer", {"beta_arm": 1, "Rg_arm": 10.0, "nu_arm": 0.5}), rtol=1e-12)
    a = port(Q, [1.0, 10.0, 0.588, 0, f])
    b = _star(f, "FloryPolymer", {"beta_arm": 1, "Rg_arm": 10.0, "nu_arm": 0.588})
    dev = np.max(np.abs(a / b - 1))
    assert 0.01 < dev < 0.12
    if f == 2:
        np.testing.assert_allclose(a, ports.get("ff_generalized_gaussian_coil")(Q, [10.0 * 2**0.588, 0.588, 1.0]),
                                   rtol=1e-12)


def test_worm_star_arm_models():
    """Koyama arms (SASfit) vs Kholodenko arms (pySEB): same limits, up to ~25 % apart around q lb = 4 (Monte Carlo
    of 2026-12-13: Koyama 13 % low there, Kholodenko within 5 %)."""
    q0 = np.array([1e-3])
    port = ports.get("ff_broken_worms_star")
    for f in (1, 6):
        a = port(Q, [1.0, 100.0, 20.0, 0, f])
        b = _star(f, "WormLikeChain", {"beta_arm": 1, "L_arm": 100.0, "b_arm": 20.0})
        assert abs(port(q0, [1.0, 100.0, 20.0, 0, f])[0] - 1.0) < 1e-3
        np.testing.assert_allclose(a[Q < 0.01], b[Q < 0.01], rtol=2e-3)  # same Rg
        np.testing.assert_allclose(a[Q > 3], b[Q > 3], rtol=0.03)          # same rod limit
        assert np.max(np.abs(a / b - 1)) < 0.25


# ------------------------------------------------------------------------------------------------------- rings
def test_casassa_ring_is_gaussian_loop():
    np.testing.assert_allclose(ports.get("ff_ringpolymerCasassa")(Q, [10.0, 0, 0, 1.0]),
                               _single("GaussianLoop", {"beta_c": 1, "Rg_c": 10.0}), rtol=1e-12)


@pytest.mark.parametrize("nu", [0.4, 0.5, 0.588, 0.7])
def test_bmb_ring_is_flory_loop(nu):
    s = _single("FloryLoop", {"beta_c": 1, "Rg_c": 10.0, "nu_c": nu})
    np.testing.assert_allclose(ports.get("ff_ringpolymerBMB")(Q, [10.0, 0, nu, 1.0]), s, rtol=1e-11)
    bz = ports.get("ff_ringpolymerBZ")(Q, [10.0, 0, nu, 1.0])
    if nu == 0.5:  # both are the Casassa ring
        np.testing.assert_allclose(bz, s, rtol=1e-11)
    else:          # Bloomfield-Zimm distances: a different model, 5 ... 20 % apart around q Rg ~ 3
        assert 0.05 < np.max(np.abs(bz / s - 1)) < 0.2


@pytest.mark.parametrize("m", [1, 2, 3, 6])
def test_daisy_ring_is_star_of_loops(m):
    s = Structure("daisy")
    s.add("GaussianLoop", "r0", tag="r")
    for i in range(1, m):
        s.link("GaussianLoop", f"r{i}.contour", "r0.contour#a", tag="r")
    np.testing.assert_allclose(ports.get("ff_daisylikering")(Q, [10.0, m, 0, 1.0]),
                               s.form_factor(Q, {"beta_r": 1, "Rg_r": 10.0}), rtol=1e-12)


# ------------------------------------------------------------------------------------------------ worm-like chains
@pytest.mark.parametrize("nk", [0.5, 1.0, 5.0, 20.0])
def test_kholodenko_worm_is_seb_worm_like_chain(nk):
    """Both are Kholodenko's worm (SEB integrates the two-point function independently). Before 2026-12-13 SASfit used
    pi/(qL) beyond q = 10 pi/lb (or 10 pi/L): up to 2 % off for L ~ lb."""
    b, L = 20.0, 20.0 * nk
    s = Structure("w")
    s.add("WormLikeChain", "w", tag="w")
    ref = s.form_factor(Q, {"beta_w": 1, "L_w": L, "b_w": b})
    np.testing.assert_allclose(ports.get("ff_kholodenko_worm")(Q, [b, L, 0, 1.0]), ref, rtol=1e-3)


def test_ps3_excluded_volume_vs_sasmodels_rg():
    """Since 2026-12-13 (patch 15z7) method 3 with excluded volume uses Rg^2 = alpha^2 L b/6 for L > 4b, as PS 1996 and
    sasmodels/pySEB (before: alpha^2 Rg0^2, 22 % off at L = 5b). The remaining difference comes from the exponent of
    alpha^2: eps = 0.170 (Pedersen & Schurtenberger 1996/2004, SASfit) vs 0.176 (Chen et al. 2006, sasmodels)."""
    from pysasfit.seb import ps_worm
    from pysasfit.studio.ports import worms

    q = np.logspace(-3, 1, 81)
    for L, tol in ((100.0, 0.006), (400.0, 0.01), (2000.0, 0.02)):
        dev = np.max(np.abs(worms.worm_ps3(q, 20.0, L, 1) / ps_worm.sk_wr(q, L, 20.0) - 1))
        assert dev < tol


def _seb_dendrimer(shells, a):
    n = 3 * (2**shells - 1)
    prm = {}
    for g in range(shells):
        prm[f"beta_g{g}"] = 1.0
        prm[f"Rg_g{g}"] = a / np.sqrt(n)
    return builders.dendrimer(shells, functionality=3).form_factor(Q, prm)


@pytest.mark.parametrize("shells", [1, 2, 3, 4, 5])
def test_ideal_dendrimer_is_seb_dendrimer(shells):
    """Tri-functional dendrimer of equal Gaussian segments (a = R_g of the linear chain of all segments)."""
    a = 4.0
    np.testing.assert_allclose(ports.get("ff_ideal_dendrimer")(Q, [a, 0, shells, 1.0]), _seb_dendrimer(shells, a),
                               rtol=1e-11)


def _seb_regular_comb(f, lam, rg):
    """Casassa-Berry regular comb: backbone in f + 1 equal sections, a side chain at each of the f junctions."""
    s = Structure("comb")
    s.add("GaussianPolymer", "bb0", tag="bb")
    for i in range(1, f + 1):
        s.link("GaussianPolymer", f"bb{i}.end1", f"bb{i-1}.end2", tag="bb")
    for i in range(f):
        s.link("GaussianPolymer", f"sc{i}.end1", f"bb{i}.end2", tag="sc")
    prm = {"beta_bb": lam / (f + 1), "Rg_bb": rg * np.sqrt(lam / (f + 1)),
           "beta_sc": (1 - lam) / f, "Rg_sc": rg * np.sqrt((1 - lam) / f)}
    return s.form_factor(Q, prm)


@pytest.mark.parametrize("f, lam", [(2, 0.5), (3, 0.2), (10, 0.5), (20, 0.8)])
def test_regular_comb_is_seb_comb(f, lam):
    rg = 8.0
    np.testing.assert_allclose(ports.get("ff_comb_regular")(Q, [rg, f, lam, 1.0]), _seb_regular_comb(f, lam, rg),
                               rtol=1e-11)
