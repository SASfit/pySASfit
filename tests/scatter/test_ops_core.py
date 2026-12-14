"""Shared lattice-factor core (pysasfit.scatter.ops_core): closed-form azimuthal normalisation K, peak areas,
normalisation on the sphere, Debye-Waller factor and the powder prefactor."""

import numpy as np
import pytest
from scipy import integrate

from pysasfit.scatter import ops_core as oc

mp = pytest.importorskip("mpmath")
mp.mp.dps = 40


def _kref(a, f):
    a = mp.mpf(a)
    w = 1 / mp.sqrt(a)
    pts = [mp.mpf(0)] + [x for x in (w / 4, w, 4 * w, 16 * w, 64 * w) if x < mp.pi] + [mp.pi]
    return float(mp.quad(lambda t: mp.sin(t) * f(a, t), pts))


A_GRID = [1e-10, 1e-6, 1e-3, 0.05, 0.1, 0.3, 1.0, 3.0, 30.0, 1e3, 1e5, 1e7, 1e9]


@pytest.mark.parametrize("a", A_GRID)
def test_k_gauss_exact(a):
    assert oc.k_gauss(a) == pytest.approx(_kref(a, lambda a, t: mp.e ** (-a * t * t)), rel=1e-13)


@pytest.mark.parametrize("b", [1.0, 1.01, 1.5, 2.0, 2.5, 3.0, 7.3, 20.0, 50.0, 100.0])
def test_k_power_exact(b):
    for a in A_GRID:
        ref = _kref(a, lambda a, t: (1 + a * t * t) ** (-b))
        assert oc.k_power(a, b) == pytest.approx(ref, rel=5e-13), (a, b)


def test_k_limits():
    assert oc.k_gauss(0.0) == 2.0 and oc.k_power(0.0, 3.0) == 2.0
    assert oc.k_gauss(1e-12) == pytest.approx(2.0, rel=1e-10)
    # narrow peaks: K -> 1/(2a) (Gaussian), 1/(2a(b-1)) (b > 1)
    assert oc.k_gauss(1e8) == pytest.approx(0.5e-8, rel=1e-7)
    assert oc.k_power(1e8, 3.0) == pytest.approx(1 / (4e8), rel=1e-6)


def test_quadrature_of_crystalscatter_fails_for_narrow_peaks():
    """The 200-point Gauss-Legendre norm used before 2026-12-13: exact to 1e-12 up to a = 1e4, 2e-5 at 3e5,
    0.2 % at 1e6, 19 % at 1e7, 83 % at 1e8 (Gaussian)."""
    x, w = np.polynomial.legendre.leggauss(200)
    psi, w = 0.5 * np.pi * (x + 1), 0.5 * np.pi * w
    gl = float(np.sum(w * np.exp(-1e8 * psi ** 2) * np.sin(psi)))
    assert abs(gl / oc.k_gauss(1e8) - 1) > 0.5


@pytest.mark.parametrize("shape,nu,eta", [("gaussian", None, None), ("lorentzian", None, None), ("pearson", 1.0, None),
                                          ("pearson", 1.5, None), ("pearson", 7.0, None), ("voigt", None, 0.3)])
def test_radial_peaks_unit_area(shape, nu, eta):
    f = lambda x: float(oc.radial_peak(shape, x, 0.02, nu, eta))  # noqa: E731
    area = integrate.quad(f, -np.inf, np.inf, points=None, limit=400, epsabs=0, epsrel=1e-11)[0]
    assert area == pytest.approx(1.0, rel=1e-8)


def test_pearson_limits():
    x = np.linspace(-0.1, 0.1, 41)
    lor = oc.radial_peak("lorentzian", x, 2 * 0.03 / np.pi)
    np.testing.assert_allclose(oc.radial_peak("pearson", x, 0.03, 1.0), lor, rtol=1e-12)
    # nu -> inf: Gaussian of integral breadth delta, exp(-pi x^2/delta^2)/delta (SASfit's Gaussian shape has the
    # integral breadth pi delta/2)
    np.testing.assert_allclose(oc.radial_peak("pearson", x, 0.03, 1e6), np.exp(-np.pi * x * x / 0.03 ** 2) / 0.03,
                               rtol=2e-4, atol=1e-9)


@pytest.mark.parametrize("shape,nu,eta", [("gaussian", None, None), ("lorentzian", None, None), ("pearson", 2.5, None),
                                          ("voigt", None, 0.6)])
@pytest.mark.parametrize("g,dpsi", [(0.3, 0.05), (0.3, 0.003), (1.5, 0.4)])
def test_azimuthal_peak_normalised_on_sphere(shape, nu, eta, g, dpsi):
    f = lambda psi: float(oc.azimuthal_peak(shape, g * psi, g, dpsi, nu, eta)) * 2 * np.pi * g * g * np.sin(psi)  # noqa: E731
    s = g * min(1.0, 3 * dpsi / g)
    pts = [p for p in (s / 10 / g, s / g, 10 * s / g) if p < np.pi]
    tot = integrate.quad(f, 0, np.pi, points=pts, limit=500, epsabs=0, epsrel=1e-11)[0]
    assert tot == pytest.approx(1.0, rel=1e-9)


def test_debye_waller_and_abar():
    assert oc.nearest_neighbour("fcc", 20.0) == pytest.approx(20 / np.sqrt(2))
    assert oc.nearest_neighbour("bcc", 20.0) == pytest.approx(10 * np.sqrt(3))
    assert oc.nearest_neighbour("crec", 20.0, 12.0) == 12.0
    assert oc.debye_waller(0.5, 0.1, 10.0) == pytest.approx(np.exp(-0.25))


@pytest.mark.parametrize("dim", [1, 2, 3])
def test_powder_prefactor_normalises_lattice_factor(dim):
    """With c_L = 2 pi, the powder Z0 of a lattice of unit-area peaks averages to 1 over large q (d-dim. q-space
    volume of the shells)."""
    a = 10.0
    q = np.linspace(np.pi / a * 7, np.pi / a * 31, 6001)          # between peaks of the 1D lattice
    r = np.arange(-18, 19)
    if dim == 3:
        H = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1)
    elif dim == 2:
        H = np.array(np.meshgrid(r, r, indexing="ij")).reshape(2, -1)
    else:
        H = r[None, :]
    g = 2 * np.pi / a * np.sqrt((H ** 2).sum(0))
    g, m = np.unique(np.round(g[(g > 1.0) & (g < 11.0)], 9), return_counts=True)
    Z = oc.powder_prefactor(q, dim, 1, a ** dim) * (oc.radial_peak("gaussian", q[:, None] - g[None, :], 0.05) @ m)
    assert np.trapezoid(Z, q) / (q[-1] - q[0]) == pytest.approx(1.0, rel={1: 1e-6, 2: 1e-2, 3: 1e-2}[dim])
