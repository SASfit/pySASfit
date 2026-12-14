"""Lattice factor of pySCAtter in the SASfit / Förster 2005 form (pysasfit.scatter.ops_core, since 2026-12-13):
peak-width modes, Debye-Waller factor exp(-(sigma_a abar q)^2), peak widths, normalisation of the oriented and the
powder lattice factor."""
import numpy as np
import pytest

from pysasfit.scatter import engine, ops_core, params


def _p(**kw):
    p = params.defaults()
    p.update(LType=7, ComboBoxParticle=0, EditRadius=3, ComboBoxPeak=1, Ordis=7, uca=20.0, EditAzi=0.0,
             EditDebyeWaller=0.0, EditDomainSize=200.0, RadButDebyeScherrer=True, RadioButtonPara=False)
    p.update(kw)
    p.update(ucb=p["uca"], ucc=p["uca"])
    return p


def _fwhm(p, a):
    """FWHM of the first sc reflection (g = 2 pi / a) of the powder lattice factor."""
    c = engine.make_lattice(p)
    g = 2 * np.pi / a
    keep = np.abs(np.linalg.norm(c.G, axis=0) - g) < 1e-9      # the first shell only (no tails of the others)
    c.G, c.weights = c.G[:, keep], c.weights[keep]
    q = np.linspace(g * 0.85, g * 1.15, 40001)
    Z = engine.cpp_lattice_factor(p, c, q, 0 * q, 0 * q) * q * q     # without the 1/q^2 of the powder average
    m = Z >= Z.max() / 2
    return q[m][-1] - q[m][0]


def test_width_modes():
    assert engine.peak_delta(_p(EditDomainSize=100))[0] == pytest.approx(0.04)
    d, c = engine.peak_delta(_p(LType=5, RadioButtonPara=True, EditDebyeWaller=0.1, EditDomainSize=100), "fcc")
    assert d == pytest.approx(0.04) and c == pytest.approx(0.01 * 20 / np.sqrt(2))        # sigma_a^2 abar
    assert engine.peak_delta(_p(RadButDebyeScherrer=False, EditDomainSize=100))[0] == 1.0     # fixed width
    d, _ = engine.peak_delta(_p(ComboBoxPeak=7, SigX=40, SigY=40, SigZ=40))
    assert d == pytest.approx(np.sqrt(3) * 0.1 / 3)


def test_debye_waller_sasfit_convention():
    assert engine.debye_waller(_p(EditDebyeWaller=0.05), 1.0) == pytest.approx(np.exp(-1.0))       # sc: abar = a
    assert engine.debye_waller(_p(LType=4, EditDebyeWaller=0.05), 1.0) == pytest.approx(np.exp(-0.75))   # bcc
    assert engine.debye_waller(_p(), 5.0) == 1.0


@pytest.mark.parametrize("a", [10.0, 25.0])
@pytest.mark.parametrize("D", [150.0, 400.0])
def test_gaussian_fwhm_is_4_over_D_and_lattice_independent(a, D):
    p = _p(uca=a, EditDomainSize=D, ComboBoxPeak=1)            # Gaussian: FWHM = sqrt(pi ln 2) * 4/D
    assert _fwhm(p, a) == pytest.approx(np.sqrt(np.pi * np.log(2)) * 4 / D, rel=2e-3)


def test_lorentzian_fwhm():
    p = _p(EditDomainSize=200.0, ComboBoxPeak=0)
    assert _fwhm(p, 20.0) == pytest.approx(4 / 200.0, rel=1e-2)


@pytest.mark.parametrize("shape,nu", [(2, 2.0), (3, 1.5), (5, 4.0)])
def test_pearson_integral_breadth_is_delta(shape, nu):
    """Pearson VII shapes (incl. the modified Lorentzians nu = 2, 3/2): delta = integral breadth (SASfit)."""
    p = _p(EditDomainSize=200.0, ComboBoxPeak=shape, EditPeakPar=nu)
    c = engine.make_lattice(p)
    g = 2 * np.pi / 20.0
    keep = np.abs(np.linalg.norm(c.G, axis=0) - g) < 1e-9                  # the six {100} reflections only
    c.G, c.weights = c.G[:, keep], c.weights[keep]
    q = np.array([g])
    peak = engine.cpp_lattice_factor(p, c, q, 0 * q, 0 * q)[0] * 4 * np.pi * g * g * c.v0 / (2 * np.pi) ** 3 / 6
    assert peak == pytest.approx(1 / 0.02, rel=1e-3)       # height 1/delta per reflection, multiplicity 6


def test_paracrystal_broadens_with_q():
    p = _p(RadioButtonPara=True, EditDebyeWaller=0.025, EditDomainSize=1000.0, ComboBoxPeak=1)
    d, c = engine.peak_delta(p, "sc")
    assert c == pytest.approx(0.025 ** 2 * 20)
    for h in (1, 3):
        g = 2 * np.pi * h / 20.0
        q = np.linspace(g - 0.02, g + 0.02, 20001)
        Z = engine.cpp_lattice_factor(p, engine.make_lattice(p), q, 0 * q, 0 * q) * q * q
        m = Z >= Z.max() / 2
        assert q[m][-1] - q[m][0] == pytest.approx(np.sqrt(np.pi * np.log(2)) * (d + c * g * g), rel=3e-2)


@pytest.mark.parametrize("peak", [0, 1, 2, 3, 4, 5])
@pytest.mark.parametrize("azi", [60.0, 1e4])
def test_oriented_reflection_normalised_on_sphere(peak, azi):
    """Integral of one oriented reflection over the sphere |q| = g = (2 pi)^3/V w L(0): the closed-form K is exact
    also for narrow azimuthal peaks (EditAzi = 1e4 nm: a = 4 g^2/(pi dpsi^2) ~ 2e6)."""
    p = _p(EditDomainSize=200.0, ComboBoxPeak=peak, EditPeakPar=50.0 if peak == 4 else 3.0, Ordis=6, EditAzi=azi,
           HKLmax=1, uca=5.0)
    c = engine.make_lattice(p)
    sel = int(np.flatnonzero((c.hkl.T == (1, 0, 0)).all(1))[0])  # reflection (100) along x
    c.G, c.weights = c.G[:, sel:sel + 1], c.weights[sel:sel + 1]
    g = float(np.linalg.norm(c.G[:, 0]))
    dpsi = 4 / azi
    from scipy import integrate

    def f(th):
        return float(engine.cpp_lattice_factor(p, c, np.array([g * np.cos(th)]), np.array([g * np.sin(th)]),
                                               np.array([0.0]))[0]) * 2 * np.pi * g * g * np.sin(th)

    s = dpsi / g
    pts = [v for v in (0.1 * s, s, 3 * s, 10 * s, 30 * s) if v < np.pi]
    tot = integrate.quad(f, 0, np.pi, points=pts, limit=1000, epsabs=0, epsrel=1e-10)[0]
    name, nu, eta = engine.core_shape(peak, p["EditPeakPar"])
    ref = (2 * np.pi) ** 3 / c.v0 * float(c.weights[0]) * float(ops_core.radial_peak(name, 0.0, 0.02, nu, eta))
    assert tot == pytest.approx(ref, rel=1e-5)


def test_powder_is_sasfit_iso_with_cL_2pi():
    """pySCAtter powder Z = SASfit sq_fcc_iso_* with c_L = 2 pi (studio port), same peak width."""
    L = pytest.importorskip("pysasfit.studio.ports.lattice")
    q = np.linspace(0.2, 1.2, 300)
    for peak, shape in ((1, "gaussian"), (0, "lorentzian")):
        p = _p(LType=5, ComboBoxPeak=peak, EditDomainSize=250.0, HKLmax=4)
        Z = engine.cpp_lattice_factor(p, engine.make_lattice(p), q, 0 * q, 0 * q)
        ps = [20.0, 0, 0, 0.0, 4 / 250.0, 0, 2 * np.pi, 0, 0, 0, 0, 0, 4]
        ref = L.ops_iso("fcc", shape, q, ps)
        m = ref > 1e-6 * ref.max()     # far Gaussian tails: not evaluated below 1e-20, sensitive to the 1e-9 offset
        np.testing.assert_allclose(Z[m], ref[m], rtol=1e-6)   # |q| + 1e-9 in pySCAtter
