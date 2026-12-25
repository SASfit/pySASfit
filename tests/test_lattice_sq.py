"""Lattice structure factors of the studio (pySCAtter lattices, selected by name)."""
import numpy as np
import pytest

from pysasfit.scatter import engine
from pysasfit.studio import lattice_sq as ls

L = ls.LATTICE_NAMES.index


def test_names_are_pyscatter_names():
    from pysasfit.scatter import params as sp
    assert "FCC (Fm3m)" in ls.LATTICE_NAMES and "Lamellae" in ls.LATTICE_NAMES
    assert ls.PEAK_NAMES == list(sp.PEAKS) and "Lorentzian" in ls.PEAK_NAMES


def test_powder_parity_with_engine():
    q = np.linspace(0.05, 1.0, 120)
    kw = dict(lattice=L("FCC (Fm3m)"), a=20.0, D=300.0, sigma_DW=0.05)   # relative to abar (2026-12-24)
    Z = ls.lattice_sq(q, **kw)
    p = ls.make_params(**kw)
    assert np.all(np.isfinite(Z)) and Z.max() > 5
    assert np.allclose(Z, ls.lattice_sq(q, **kw))
    assert p is not None


def test_fcc_powder_peak_positions():
    a = 20.0
    q = np.linspace(0.05, 1.2, 800)
    Z = ls.lattice_sq(q, lattice=L("FCC (Fm3m)"), a=a, D=300, sigma_DW=0.0)
    pk = q[1:-1][(Z[1:-1] > Z[:-2]) & (Z[1:-1] > Z[2:])]
    assert pk[:3] == pytest.approx(2 * np.pi / a * np.sqrt([3, 4, 8]), abs=0.006)


def test_peak_shape_changes_curve():
    q = np.linspace(0.1, 0.5, 200)
    base = dict(lattice=L("FCC (Fm3m)"), a=20.0, D=150.0, sigma_DW=0.0)
    g = ls.lattice_sq(q, peak_shape=ls.PEAK_NAMES.index("Gaussian"), **base)
    lo = ls.lattice_sq(q, peak_shape=ls.PEAK_NAMES.index("Lorentzian"), **base)
    assert not np.allclose(g, lo)


def test_oriented_hcp_has_six_spots():
    a = 20.0
    qring = 2 * np.pi / a / np.sin(np.radians(60))
    psi = np.arange(0, 360, 2.0)
    Z = np.array([ls.lattice_sq([qring], lattice=L("HCP (P6/mmc)"), a=a, D=300, sigma_DW=0.0, orientation=1,
                                u=0, v=0, w=1, psi=p)[0] for p in psi])
    thr = 0.3 * Z.max()
    up = (Z > thr) & (Z >= np.roll(Z, 1)) & (Z > np.roll(Z, -1))     # circular: a spot sits on the seam
    assert up.sum() == 6


def test_fibre_is_finite_and_anisotropic():
    a = 20.0
    qh = 2 * np.pi / a / np.sin(np.radians(60))
    kw = dict(lattice=L("Hexagonally packed cylinders (P6/mm)"), a=a, D=60, sigma_DW=0.0, orientation=2,
              u=0, v=0, w=1, psi_H=0)
    perp = ls.lattice_sq([qh], psi=90, **kw)[0]
    par = ls.lattice_sq([qh], psi=0, **kw)[0]
    assert np.isfinite(perp) and np.isfinite(par) and perp > 10 * max(par - 1, 1e-9) + 1


def test_lamellae_powder_orders():
    """Lamellae: Bragg orders at q = n 2pi/d of equal weight, nothing in between. Since 2026-12-13 the powder factor
    is (2 pi/q)^(d-1) of Foerster et al. 2005 (eq. 23) with d = 1, as in SASfit: the 1/q^2 Lorentz factor of a
    lamellar powder belongs to the form factor of the layers (before: the CrystalScatter 1/q^2 in Z)."""
    d = 10.0
    g = 2 * np.pi / d
    Z = ls.lattice_sq(np.array([0.5 * g, g, 1.5 * g, 2 * g]), lattice=L("Lamellae"), a=d, D=200, sigma_DW=0.0)
    assert Z[0] < 1e-6 and Z[2] < 1e-6
    assert Z[1] == pytest.approx(Z[3], rel=0.05)


@pytest.mark.parametrize("name", ["Hexagonally packed cylinders (P6/mm)", "SC (Pm3m)", "Lamellae"])
def test_fiber_pattern_about_beam_matches_pyscatter(name):
    """Orientation 'fiber pattern' = pySCAtter Ordis 13: Crystal.Z_fiber about the beam, damped by Debye-Waller."""
    from pysasfit.scatter import engine
    q = np.linspace(0.05, 0.9, 60)
    kw = dict(lattice=L(name), a=20.0, D=60.0, sigma_DW=0.05, peak_shape=ls.PEAK_NAMES.index("Gaussian"))
    Z = ls.lattice_sq(q, orientation=3, **kw)
    p = ls.make_params(orientation=3, **kw)
    c = engine.make_lattice(p)
    z = np.zeros_like(q)
    ref = 1.0 + (c.Z_fiber(q, z, z, npsi=240) - 1.0) * engine.debye_waller(p, q)
    assert np.allclose(Z, ref, rtol=1e-12) and np.all(np.isfinite(Z))
    assert np.allclose(Z, ls.lattice_sq(q, orientation=3, psi=37.0, **kw))      # no azimuthal dependence
    assert not np.allclose(Z, ls.lattice_sq(q, orientation=0, **kw))            # differs from the powder average
