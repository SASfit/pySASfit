"""Cross-checks of pySASfit against other scattering tools (2026-12-24).

Independent implementations of the same physics in mixscatter, Jscatter, sasmodels, the pySASfit tools pyOZsolver
(``pysasfit.oz``), pySCAtter (``pysasfit.scatter``) and pyCADsas (``pysasfit.cad``), compared with the SASfit
functions (Python ports). The SASfit <-> sasmodels/SasView, SEB and BornAgain relations are in
test_model_crosschecks.py and test_polymer_seb_crosscheck.py; the Jscatter models ported into pySASstudio are in
test_jscatter_models.py. Every test is skipped when the other package is not installed. The tolerances are the
agreement found (2026-12-24), with the reason where it is not at rounding level. The results, including the
deviations found in the other packages, are summarised in docs/studio_manual/tool_crosschecks.md.

Units: Jscatter and mixscatter lengths in nm, sasmodels in Å; the SASfit ports take any length unit.
"""

from __future__ import annotations

import itertools
import warnings

import numpy as np
import pytest

from pysasfit.studio import ports


def port(name, **kw):
    spec = ports.get(name)
    p = np.array(spec.defaults(), float)
    names = list(spec.parameters)
    for k, v in kw.items():
        p[names.index(k)] = v
    return lambda q: np.asarray(spec.intensity(np.asarray(q, float), p), float)


def dev(a, b):
    """Largest relative deviation of a from b."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.max(np.abs(a - b) / np.abs(b)))


def shape_dev(a, b):
    """Largest relative deviation after scaling a by the median ratio b/a (for differently normalised curves)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return dev(a * np.median(b / a), b)


@pytest.fixture(scope="module")
def js():
    jscatter = pytest.importorskip("jscatter")
    warnings.filterwarnings("ignore", module="jscatter")
    return jscatter


@pytest.fixture(scope="module")
def mx():
    return pytest.importorskip("mixscatter")


def Y(r):
    return np.asarray(r.Y, float)


Q = np.geomspace(1e-2, 3.0, 120)  # nm^-1


# ----------------------------------------------------------------------------------------------------------------------
# Liquid structure
@pytest.mark.parametrize("R, phi", [(10.0, 0.05), (10.0, 0.3), (5.0, 0.45)])
def test_percus_yevick_mixscatter(mx, R, phi):
    q = np.geomspace(1e-3, 2.0, 150)
    s = np.asarray(mx.PercusYevick(q, mx.SingleComponent(R), phi).average_structure_factor, float).ravel()
    assert dev(s, port("sq_hard_sphere__py_", R=R, eta=phi)(q)) < 3e-6


@pytest.mark.parametrize("R, phi", [(10.0, 0.05), (10.0, 0.3), (5.0, 0.45)])
def test_percus_yevick_jscatter(js, R, phi):
    """Jscatter loses digits at small q (relative 1e-4 here, worse below q sigma ~ 3e-3)."""
    q = np.geomspace(2e-2, 2.0, 150)
    assert dev(Y(js.sf.PercusYevick(q, R, eta=phi)), port("sq_hard_sphere__py_", R=R, eta=phi)(q)) < 5e-4


@pytest.mark.parametrize("R, phi", [(10.0, 0.2), (5.0, 0.45)])
def test_verlet_weis_is_py_of_the_effective_spheres(mx, R, phi):
    """mixscatter's VerletWeis is PY at phi(1 - phi/16) with R(1 - phi/16)^(1/3): the PY part of
    sq_hard_sphere__gh_ (which adds the Henderson-Grundke tail, up to 5 % at phi = 0.45)."""
    q = np.geomspace(1e-3, 2.0, 150)
    s = np.asarray(mx.VerletWeis(q, mx.SingleComponent(R), phi).average_structure_factor, float).ravel()
    pe = phi * (1 - phi / 16)
    assert dev(s, port("sq_hard_sphere__py_", R=R * (pe / phi) ** (1 / 3), eta=pe)(q)) < 1e-6


@pytest.mark.parametrize("phi, sig, n", [(0.1, 0.1, 10), (0.3, 0.2, 15), (0.45, 0.05, 8)])
def test_polydisperse_py_mixscatter_vs_gazzillo(mx, phi, sig, n):
    """Measurable S_M(q) of a Schulz mixture: mixscatter (Vrij PY) and pysasfit.oz.gazzillo_msa without charges."""
    from pysasfit.oz import gazzillo_msa

    q = np.geomspace(1e-3, 2.0, 120)
    mix = mx.FlorySchulzMixture(n, 5.0, 1 / sig**2 - 1)
    R, x = np.asarray(mix.radius, float), np.asarray(mix.number_fraction, float)
    sm = mx.measurable_structure_factor(mx.PercusYevick(q, mix, phi), mx.SimpleSphere(q, mix, 1.0))
    rho = x * phi / np.sum(x * 4 / 3 * np.pi * R**3)
    sg = gazzillo_msa.measurableStructureFactor(q, 2 * R, np.zeros(n), rho, None, 0.0)
    assert dev(np.asarray(sm, float).ravel(), sg) < 3e-6


@pytest.mark.parametrize("phi", [0.2, 0.5, 0.7])
def test_hard_rods_and_disks_jscatter(js, phi):
    """Jscatter PercusYevick1D / PercusYevick2D (Rosenfeld) = the aligned SASfit functions with q in the plane."""
    q = np.geomspace(1e-2, 3.0, 100)
    assert dev(Y(js.sf.PercusYevick1D(q, 5.0, phi)), port("sq_one_d_hard_spheres_aligned", R=5.0, eta=phi)(q)) < 1e-12
    s2 = port("sq__d_hard_disks__rosenfeld_aligned", R=5.0, eta=phi)(q)
    assert dev(Y(js.sf.PercusYevick2D(q, 5.0, phi)), s2) < 1e-12


@pytest.mark.parametrize("tau, phi", [(0.2, 0.1), (1.0, 0.3)])
def test_adhesive_hard_spheres_tend_to_baxter(js, tau, phi):
    """Jscatter adhesiveHardSphere (Regnaut-Ravey, well width delta) -> Baxter's sq_sticky_hard_sphere for delta -> 0;
    the difference is ~ delta."""
    q = np.geomspace(1e-2, 2.0, 100)
    b = port("sq_sticky_hard_sphere", RHS=5.0, fp=phi, tau=tau)(q)
    assert dev(Y(js.sf.adhesiveHardSphere(q, 5.0, tau, 1e-4, eta=phi)), b) < 5e-4


def test_mass_fractal_and_ornstein_zernike_jscatter(js):
    q = np.geomspace(1e-3, 3.0, 120)
    s = port("sq_mass_fractal__exp_cut_off_", r0=2.0, xi=50.0, D=2.3)(q)
    assert dev(Y(js.sf.fractal(q, 50.0, 2.0, 2.3)), s) < 1e-12
    assert dev(Y(js.ff.ornsteinZernike(q, 8.0, 1.0)), port("ff_ornstein_zernike", I0=1.0, xi=8.0)(q)) < 1e-12


@pytest.mark.parametrize("K, lam, phi", [(-2.0, 0.3, 0.1), (-5.0, 0.2, 0.2), (-1.0, 0.5, 0.3), (1.0, 0.5, 0.1)])
def test_one_yukawa_is_jscatter_msa(js, K, lam, phi):
    """Jscatter RMSA(rescale='no') with gamma = -K exp(1/lambda), screening length lambda * 2R."""
    q = np.linspace(5e-3, 1.0, 120)
    j = Y(js.sf.RMSA(q, 5.0, scl=lam * 10.0, gamma=-K * np.exp(1 / lam), eta=phi, rescale="no"))
    assert dev(j, port("sq_one_yukawa", R=5.0, K=K, **{"lambda": lam}, phi=phi)(q)) < 1e-6


# ---- Ornstein-Zernike solvers (q in 1/sigma, sigma = 1) --------------------------------------------------------------
def _oz(potential, phi, args, closure, solver="MDIIS"):
    oz = pytest.importorskip("pysasfit.oz.ozLib")
    res = oz.solve(potential, phi, args, closure=closure, solver=solver, verify=False)
    q, s = np.asarray(res.q, float), np.asarray(res.Sq, float)
    m = (q > 0.1) & (q < 20)
    return q[m], s[m]


def test_pyozsolver_hard_spheres_py():
    q, s = _oz("HardSphere", 0.3, (), "Percus-Yevick")
    assert dev(s, port("sq_hard_sphere__py_", R=0.5, eta=0.3)(q)) < 5e-4


@pytest.mark.parametrize("K, lam, phi", [(-2.0, 0.3, 0.2), (1.0, 0.5, 0.2)])
def test_pyozsolver_yukawa_msa(K, lam, phi):
    """Analytic one-Yukawa MSA. (The attractive state does not converge with the cloud default 'scipy Anderson';
    MDIIS, Picard and Biggs-Andrews do.)"""
    q, s = _oz("Yukawa", phi, (lam, K, True), "MSA")
    assert dev(s, port("sq_one_yukawa", R=0.5, K=K, **{"lambda": lam}, phi=phi)(q)) < 2e-3


@pytest.mark.parametrize("K1, l1, K2, l2, phi", [(2.0, 0.2, -0.5, 1.0, 0.15), (3.0, 0.1, -1.0, 0.5, 0.1)])
def test_pyozsolver_two_yukawa_msa(K1, l1, K2, l2, phi):
    """Analytic two-Yukawa MSA (C/port root after the TY_A22 fix of 2026-12-23) against the numerical MSA solution.
    For the first set Jscatter's twoYukawa (same NCNR code, still with the old A22) is 2.5e-3 off."""
    q, s = _oz("HardSphereDoubleYukawa", phi, (K1, 1 / l1, K2, 1 / l2), "MSA")
    a = port("sq_two_yukawa", R=0.5, K1=K1, lambda1=l1, K2=K2, lambda2=l2, phi=phi)(q)
    assert dev(s, a) < 5e-4


@pytest.mark.parametrize("eps, delta", [(0.5, 0.5), (1.0, 0.2)])
def test_square_well_hnc_pyozsolver_vs_jscatter(js, eps, delta):
    q, s = _oz("SquareWell", 0.2, (eps, delta), "Hypernetted-Chain")

    def u(r):
        return np.where(r < 1.0, np.inf, np.where(r < 1 + delta, -eps, 0.0))

    oz = js.sf.OrnsteinZernikeSolver(u, closure="HNC", dr=0.005, n_grid=8192, tol=1e-10, max_iter=5000)
    assert dev(Y(oz.Sq(q, 6 * 0.2 / np.pi)), s) < 5e-4


# ----------------------------------------------------------------------------------------------------------------------
# Form factors: layered spheres (mixscatter profiles)
def _mx_sphere(mx, q, layers, R):
    b = mx.ParticleBuilder()
    for layer in layers:
        b.add_layer(layer)
    return np.asarray(
        mx.ScatteringModel(q, mx.SingleComponent(R), [b.get_particle()]).average_square_amplitude, float
    ).ravel()


def test_layered_spheres_mixscatter(mx):
    q = np.geomspace(1e-3, 1.5, 120)
    a = _mx_sphere(
        mx, q, [mx.ConstantProfile(0, 10, 1.0), mx.ConstantProfile(10, 13, 0.4), mx.ConstantProfile(13, 15, -0.3)], 15.0
    )
    s3 = port(
        "ff_sphere_with_3_shells",
        R_core=10.0,
        t_sh1=3.0,
        t_sh2=2.0,
        t_sh3=0.0,
        eta_core=1.0,
        eta_sh1=0.4,
        eta_sh2=-0.3,
        eta_sh3=0.0,
        eta_sol=0.0,
    )(q)
    assert dev(a, s3) < 1e-9
    # linear shell (contrasts relative to the solvent)
    ein, eout = 0.9 * 0.8 + 0.1 * 0.2, 0.1 * 0.8 + 0.9 * 0.2
    a = _mx_sphere(mx, q, [mx.ConstantProfile(0, 20, 0.8), mx.LinearProfile(20, 30, ein - 0.2, eout - 0.2)], 30.0)
    lin = port(
        "ff_linshell", R_core=20.0, dR=10.0, eta_core=1.0, eta_sh=0.8, x_in_solv=0.1, x_out_solv=0.9, eta_solv=0.2
    )(q)
    assert dev(a, lin) < 1e-7
    a = _mx_sphere(mx, q, [mx.EmptyProfile(0, 10.0), mx.ConstantProfile(10.0, 12.0, 1.0)], 12.0)
    assert dev(a, port("ff_hollow_sphere", R=10.0, dR=2.0, eta=1.0)(q)) < 1e-9


def test_layered_sphere_jscatter(js):
    q = np.geomspace(1e-3, 1.5, 120)
    s3 = port(
        "ff_sphere_with_3_shells",
        R_core=10.0,
        t_sh1=3.0,
        t_sh2=2.0,
        t_sh3=0.0,
        eta_core=1.0,
        eta_sh1=0.4,
        eta_sh2=-0.3,
        eta_sh3=0.0,
        eta_sol=0.0,
    )(q)
    assert dev(Y(js.ff.multiShellSphere(q, [10.0, 3.0, 2.0], [1.0, 0.4, -0.3])), s3) < 1e-9


# ---- Schulz size averages --------------------------------------------------------------------------------------------
def _schulz_reference(q, Rm, z):
    """Number-weighted <F^2> and <V^2> of homogeneous spheres by composite Gauss-Legendre quadrature."""
    from scipy import stats

    dist = stats.gamma(z + 1, scale=Rm / (z + 1))
    x, w = np.polynomial.legendre.leggauss(200)
    edges = np.linspace(dist.ppf(1e-14), dist.ppf(1 - 1e-14), 41)
    R = np.concatenate([(b - a) / 2 * x + (a + b) / 2 for a, b in itertools.pairwise(edges)])
    W = np.concatenate([(b - a) / 2 * w for a, b in itertools.pairwise(edges)]) * dist.pdf(R)
    X = np.outer(q, R)
    V = 4 / 3 * np.pi * R**3
    F2 = (V * 3 * (np.sin(X) - X * np.cos(X)) / X**3) ** 2
    return F2 @ W, V**2 @ W


@pytest.mark.parametrize("sig", [0.1, 0.3])
def test_schulz_sphere_mixscatter_and_pyscatter(mx, sig):
    """mixscatter FlorySchulzMixture (Gauss-Laguerre; n = 200 components needed at sigma = 0.3, q R = 20) and the
    pySCAtter Sphere ('volume' weighting = <V^2 f^2>/<V^2>)."""
    from pysasfit.scatter import shapes

    q = np.geomspace(1e-3, 1.0, 100)
    z = 1 / sig**2 - 1
    f2, v2 = _schulz_reference(q, 20.0, z)
    m = mx.SimpleSphere(q, mx.FlorySchulzMixture(200, 20.0, z), 1.0).average_square_amplitude
    assert dev(np.asarray(m, float).ravel(), f2) < 1e-9
    sp = shapes.Sphere(20.0, sig)
    sp.weighting = "volume"
    assert dev(sp.P(q), f2 / v2) < 1e-9


@pytest.mark.parametrize("sig", [0.1, 0.3])
def test_schulz_sphere_jscatter_is_truncated(js, sig):
    """Jscatter parDistributedAverage integrates the distribution over the probabilities 0.001 ... 0.999 only: with
    the R^6 weight this loses 1 % (sigma = 0.1) to 5 % (sigma = 0.3) of I(0); it equals the truncated average."""
    from scipy import stats

    q = np.geomspace(1e-3, 1.0, 60)
    z = 1 / sig**2 - 1
    j = Y(
        js.formel.parDistributedAverage(
            js.ff.sphere, sig * 20.0, "radius", type="schulz", nGauss=80, ncpu=1, q=q, radius=20.0, contrast=1
        )
    )
    dist = stats.gamma(z + 1, scale=20.0 / (z + 1))
    x, w = np.polynomial.legendre.leggauss(400)
    lo, hi = dist.ppf(1e-3), dist.ppf(1 - 1e-3)
    R = (hi - lo) / 2 * x + (hi + lo) / 2
    W = (hi - lo) / 2 * w * dist.pdf(R)
    F2 = np.column_stack([port("ff_sphere", R=r, eta=1.0)(q) for r in R]) @ W / W.sum()
    assert dev(j, F2) < 2e-5
    assert dev(j, _schulz_reference(q, 20.0, z)[0]) > 5e-3


# ---- bodies ----------------------------------------------------------------------------------------------------------
def test_bodies_jscatter(js):
    q = Q
    assert dev(Y(js.ff.sphere(q, 5.0, contrast=1)), port("ff_sphere", R=5.0, eta=1.0)(q)) < 1e-12
    for rp, re in [(8.0, 4.0), (3.0, 9.0)]:
        e = port("ff_spheroid_R", R_polar=rp, R_equatorial=re, eta_core=1.0, eta_solv=0.0)(q)
        assert dev(Y(js.ff.ellipsoid(q, rp, re)), e) < 1e-10
    t = port("ff_triax_ellip_shell_1", a=10.0, b=5.0, c=3.0, t=0.0, eta_c=1.0, eta_sh=1.0, eta_sol=0.0)(q)
    assert dev(Y(js.ff.triaxialEllipsoid(q, 10.0, 5.0, 3.0, n=60)), t) < 1e-9
    b = port("ff_parallelepiped_abc", A=4.0, B=8.0, C=12.0, eta=1.0)(q)
    assert dev(Y(js.ff.cuboid(q, 4.0, 8.0, 12.0, N=60)), b) < 1e-10
    f = port("ff_fuzzysphere", R=10.0, sigma=1.0, eta_sph=1.0, eta_sol=0.0)(q)
    assert dev(Y(js.ff.sphereFuzzySurface(q, 10.0, 1.0, 1.0)), f) < 1e-12
    # Jscatter's orientation average (nalpha points) is good to ~3e-5 here
    for R, L in [(3.0, 30.0), (10.0, 4.0)]:
        c = port("ff_cylinder", R=R, L=L, eta=1.0)(q)
        assert dev(Y(js.ff.cylinder(q, L, R, SLD=1, nalpha=200)), c) < 1e-4


def test_jscatter_fuzzy_cylinder_damps_with_twice_the_fuzzy_sphere_exponent(js):
    """Jscatter fuzzyCylinder multiplies the amplitude by exp(-sigma^2 q^2), sphereFuzzySurface by
    exp(-sigma^2 q^2 / 2): the same interface width is sigma_cyl = sigma_sphere / sqrt(2)."""
    s = 0.5
    c = port("ff_cylinder", R=4.0, L=40.0, eta=1.0)(Q)
    j = Y(js.ff.fuzzyCylinder(Q, 40.0, 4.0, s / np.sqrt(2), SLD=1, nalpha=200))
    assert dev(j, c * np.exp(-((s * Q) ** 2))) < 1e-4


# ---- polymers --------------------------------------------------------------------------------------------------------
def test_polymers_jscatter(js):
    q = np.geomspace(5e-3, 3.0, 150)
    assert dev(Y(js.ff.gaussianChain(q, 8.0)), port("ff_gauss", Rg=8.0, I0=1.0)(q)) < 1e-9
    for nu in (0.4, 0.588):
        g = port("ff_generalized_gaussian_coil", Rg=8.0, nu=nu, I0=1.0)(q)
        assert dev(Y(js.ff.gaussianChain(q, 8.0, nu=nu)), g) < 1e-12
    r = port("ff_ringpolymerCasassa", Rg=6.0, I0=1.0)(q)
    assert dev(Y(js.ff.ringPolymer(q, Rg=6.0)), r) < 1e-12
    assert dev(Y(js.ff.ringPolymer(q, Rg=6.0, nu=0.5)), port("ff_ringpolymerBMB", Rg=6.0, nu=0.5, I0=1.0)(q)) < 1e-12
    # Kholodenko worm: Jscatter's N is the contour length, a the persistence length (Kuhn length 2a)
    for a, L in [(2.0, 100.0), (1.0, 300.0), (10.0, 50.0)]:
        w = port("ff_kholodenko_worm", lb=2 * a, L=L, I0=1.0)(q)
        assert dev(Y(js.ff.wormlikeChain(q, L, a, rtol=1e-4)), w) < 3e-4


def test_excluded_volume_rings_differ(js):
    """For nu != 1/2 the models differ: Jscatter follows Hammouda (2016), <r^2(s)> ~ s^(2nu) (1 - s^(2nu)), SASfit's
    ff_ringpolymerBMB Bensafi-Maschke-Benoit, <r^2(s)> ~ [s (1 - s)]^(2nu) (symmetric in s <-> 1 - s); 20 % at
    nu = 0.6, q Rg ~ 10."""
    q = np.geomspace(5e-3, 3.0, 150)
    j = Y(js.ff.ringPolymer(q, Rg=6.0, nu=0.6))
    assert dev(j[q < 0.05], port("ff_ringpolymerBMB", Rg=6.0, nu=0.6, I0=1.0)(q[q < 0.05])) < 1e-3
    assert dev(j, port("ff_ringpolymerBMB", Rg=6.0, nu=0.6, I0=1.0)(q)) > 0.1


def test_flower_micelle_differs_from_jscatter_only_by_its_ring(js):
    """ff_js_flowerlike_micelle uses the symmetric ring [s (1 - s)]^(2nu); Jscatter's flowerlikeMicelle its ringPolymer
    (Hammouda). Equal for nu = 1/2; for nu = 0.6 the port's formula with Jscatter's ring P(q) and R_g is Jscatter's."""
    from pysasfit.studio.ports import jscatter_polymers as jp

    q = np.geomspace(0.01, 5.0, 120)

    def flower(nu):
        return port("ff_js_flowerlike_micelle", R=5.0, N_ring=25, N_mon=60, V_mon=0.12, a=0.4, nu=nu, eta_sphere=2.5,
                    eta_ring=1.0, eta_solv=0.3, d=0.8, mode=1)(q)  # fmt: skip

    def jflower(nu):
        return Y(js.ff.flowerlikeMicelle(q, 5.0, 25, 60, 0.12, 0.4, nu=nu, ringSLD=1.0, sphereSLD=2.5, solventSLD=0.3,
                                         d=0.8))  # fmt: skip

    assert dev(flower(0.5), jflower(0.5)) < 1e-9
    assert dev(flower(0.6), jflower(0.6)) > 0.1
    ring = js.ff.ringPolymer(q, N=60, a=0.4, nu=0.6)
    P = Y(ring)
    A0 = 4 / 3 * np.pi * 5.0**3 * (2.5 - 0.3) * jp._sphere_amp(q, 5.0)
    h = jp._corona_terms(q, A0, 60 * 0.12 * (1.0 - 0.3), P, np.sqrt(P), 25, 5.0 + 0.8 * ring.Rg)
    assert dev(h, jflower(0.6)) < 1e-9


def test_linear_pearls_jscatter(js):
    """Jscatter linearPearls smooths I(q) by default (moving average over smooth = 7 points) and needs a fine
    orientation grid (relError = 1500) at q L >> 1."""
    q = np.geomspace(5e-3, 1.0, 120)
    b = port("ff_linear_pearls", R=3.0, edge_sep=2.0, num_pearls=5, eta=1.0, eta_sol=0.0)(q)
    assert shape_dev(Y(js.ff.linearPearls(q, 5, 3.0, 2.0, 1.0, 0.0, smooth=0, relError=1500, ncpu=1)), b) < 1e-4


# ---- shape-independent -----------------------------------------------------------------------------------------------
def test_shape_independent_jscatter(js):
    from scipy.special import gamma

    q = np.geomspace(5e-3, 3.0, 150)
    assert shape_dev(Y(js.ff.DAB(q, 5.0)), port("ff_debye_anderson_brumberger", xi=5.0, eta=1.0)(q)) < 1e-12
    assert dev(Y(js.ff.teubnerStrey(q, 10.0, 20.0)), port("ff_teubner_strey", eta=1.0, xi=10.0, d=20.0)(q)) < 1e-12
    for Rg, d in [(10.0, 4.0), (5.0, 2.0), (8.0, 5 / 3)]:
        B = d / Rg**d * (6 * d * d / ((2 + d) * (2 + 2 * d))) ** (d / 2) * gamma(d / 2)
        b = port("ff_beaucage_exppowlaw", G=1.0, B=B, Gs=0.0, Bs=0.0, Rg=Rg, Rsub=0.0, Rs=0.0, P=d)(q)
        assert dev(Y(js.ff.beaucage(q, Rg, 1.0, d)), b) < 1e-12
    for alpha in (0, 1, 2):
        g = port("ff_extended_guinier_law", I0=1.0, a=float(alpha), Ra=5.0)(q)
        assert dev(Y(js.ff.genGuinier(q, 5.0, 1.0, alpha)), g) < 1e-12


# ---- lamellar stacks -------------------------------------------------------------------------------------------------
def test_lamellar_stacks_jscatter(js):
    """diffuseLamellarStack (dN = 0): 'caille' = sq_modifiedcaille, 'diffuse' = sq_thermaldisorder (Delta = dc d).
    Jscatter's 'para' damps the k-th neighbour with exp(-k^2 q^2 Delta^2 / 2) (correlated spacings), SASfit's
    sq_paracrystalline with exp(-k q^2 Delta^2 / 2) (paracrystal of the 2nd kind)."""
    q = np.geomspace(0.01, 5.0, 400)
    d, N, dc = 5.0, 10, 0.1
    c = port("sq_modifiedcaille", N=N, d=d, eta=dc, Nu=0.0)(q)
    assert shape_dev(Y(js.sf.diffuseLamellarStack(q, d, N, 0, kind="caille", dc=dc)), c) < 1e-10
    t = port("sq_thermaldisorder", N=N, d=d, Delta=dc * d, Nu=0.0)(q)
    assert shape_dev(Y(js.sf.diffuseLamellarStack(q, d, N, 0, kind="diffuse", dc=dc)), t) < 1e-10
    k = np.arange(1, N)[:, None]
    for power, s in (
        (2, Y(js.sf.diffuseLamellarStack(q, d, N, 0, kind="para", dc=dc))),
        (1, port("sq_paracrystalline", N=N, d=d, Delta=dc * d, Nu=0.0)(q)),
    ):
        ref = N + 2 * np.sum((N - k) * np.cos(k * q * d) * np.exp(-(k**power) * (q * dc * d) ** 2 / 2), axis=0)
        assert shape_dev(s, ref) < 1e-10


# ----------------------------------------------------------------------------------------------------------------------
# pyCADsas: triangle meshes against analytic polyhedra
def _mesh(V):
    from scipy.spatial import ConvexHull

    from pysasfit.cad.polyhedron import Polyhedron

    V = np.asarray(V, float)
    T = ConvexHull(V).simplices.copy()
    c = V.mean(0)
    for i, t in enumerate(T):
        if np.dot(np.cross(V[t[1]] - V[t[0]], V[t[2]] - V[t[0]]), V[t].mean(0) - c) < 0:
            T[i] = t[[0, 2, 1]]
    return Polyhedron.from_mesh(V, T)


def _polyhedra():
    g = (1 + 5**0.5) / 2
    sg = [(s1, s2) for s1 in (-1, 1) for s2 in (-1, 1)]
    corners = [np.array((x, y, z), float) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]
    return {
        "cube": ([v * 2.5 for v in corners], "ff_ba_plat_cube"),
        "tetrahedron": (
            [np.array(v) * 5 / (2 * 2**0.5) for v in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]],
            "ff_ba_plat_tetrahedron",
        ),
        "octahedron": ([np.array(v) * 5 / 2**0.5 for v in np.vstack([np.eye(3), -np.eye(3)])], "ff_ba_plat_octahedron"),
        "icosahedron": (
            [np.array(v) * 2.5 for a, b in sg for v in [(0, a, b * g), (a, b * g, 0), (b * g, 0, a)]],
            "ff_ba_plat_icosahedron",
        ),
        "dodecahedron": (
            [v * 2.5 * g for v in corners]
            + [np.array(v) * 2.5 * g for a, b in sg for v in [(0, a / g, b * g), (a / g, b * g, 0), (b * g, 0, a / g)]],
            "ff_ba_plat_dodecahedron",
        ),
    }


@pytest.mark.parametrize("name", list(_polyhedra()))
def test_pycadsas_polyhedra(name):
    pytest.importorskip("trimesh")
    pytest.importorskip("pysasfit.cad")
    from pysasfit.cad import formfactor

    V, ref = _polyhedra()[name]
    q = np.geomspace(0.02, 3.0, 40)
    assert dev(formfactor.powder_average(_mesh(V), q, oversampling=1.5), port(ref, a=5.0, eta=1.0)(q)) < 1e-10


def test_pycadsas_box_prism_and_sphere(js):
    pytest.importorskip("trimesh")
    pytest.importorskip("pysasfit.cad")
    import trimesh

    from pysasfit.cad import formfactor
    from pysasfit.cad.polyhedron import Polyhedron

    q = np.geomspace(0.02, 3.0, 40)
    box = _mesh([(x, y, z) for x in (-6, 6) for y in (-3, 3) for z in (-4, 4)])
    P = formfactor.powder_average(box, q, oversampling=1.5)
    assert dev(P, Y(js.ff.cuboid(q, 12.0, 6.0, 8.0, N=80))) < 1e-10
    assert dev(P, port("ff_parallelepiped_abc", A=12.0, B=6.0, C=8.0, eta=1.0)(q)) < 1e-10
    n = np.array([0.6, 0.48, 0.64])
    F = formfactor.amplitude(box, np.outer(q, n))
    ana = 576 * np.sinc(q * n[0] * 6 / np.pi) * np.sinc(q * n[1] * 3 / np.pi) * np.sinc(q * n[2] * 4 / np.pi)
    assert np.max(np.abs(F - ana)) < 1e-9 * 576
    tri = [(5 / np.sqrt(3) * np.cos(t), 5 / np.sqrt(3) * np.sin(t)) for t in np.pi / 2 + np.arange(3) * 2 * np.pi / 3]
    prism = _mesh([(x, y, z) for x, y in tri for z in (-4, 4)])
    assert (
        dev(formfactor.powder_average(prism, q, oversampling=1.5), port("ff_ba_prism3", a=5.0, H=8.0, eta=1.0)(q))
        < 1e-10
    )
    # sphere: icosphere with 5120 triangles against the sphere of the same volume (error ~ h^2)
    m = trimesh.creation.icosphere(subdivisions=4, radius=5.0)
    S = Polyhedron.from_mesh(np.asarray(m.vertices), np.asarray(m.faces))
    qs = np.geomspace(0.02, 1.0, 30)
    R = (3 * S.volume / (4 * np.pi)) ** (1 / 3)
    assert dev(formfactor.powder_average(S, qs, oversampling=1.5), port("ff_sphere", R=R, eta=1.0)(qs)) < 3e-6
