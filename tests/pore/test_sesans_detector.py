"""SESANS in time of flight on a detector of limited size: missing neutrons, several files in one curve, comparison of the wavelengths.
The independent check counts simulated neutrons one by one (random walk through the sample, no transform)."""
import os
from dataclasses import replace

import numpy as np
import pytest

from pysasfit.core import ms2d
from pysasfit.core.sesans_io import save_sesans
from pysasfit.morph.sesans import dab_sesans
from pysasfit.pore import Options, Sesans, analyse, load_series, save_series, simulated_time_of_flight
from pysasfit.pore.projection import Projection
from pysasfit.pore.series import _db

SIZE, PHI, RHO_S = 100.0, 0.30, 3.47
ACC = (4.8e-3, 6.3e-3)                                         # largest angles along and across the spin-echo length
LAM = np.linspace(0.25, 1.0, 25)


def amplitude(rho):
    return 0.1 * PHI * (1 - PHI) * (rho - RHO_S) ** 2


def neutrons(rng, n, lam, delta, A, t, a=SIZE):
    """(P, error) of the neutrons that reach the detector."""
    N = rng.poisson(lam**2 * t * 2 * A * a, n)
    q = np.zeros((n, 2))
    for j in range(1, N.max() + 1):
        i = np.flatnonzero(N >= j)
        u, p = rng.random(i.size), 2 * np.pi * rng.random(i.size)
        r = np.sqrt(1 / (1 - u) - 1) / a
        q[i] += np.column_stack([r * np.cos(p), r * np.sin(p)])
    top = 2 * np.pi / lam * np.sin(ACC)
    hit = np.all(np.abs(q + ms2d.EDGE * top * rng.uniform(-1, 1, q.shape)) < top, axis=1)
    c = np.cos(q[hit, 0] * delta)
    return c.mean(), max(c.std(), 0.02) / np.sqrt(hit.sum())


@pytest.fixture(scope="module")
def measured(tmp_path_factory):
    """Files of a time-of-flight measurement, three settings, for pores in air."""
    rng, d, t, A = np.random.default_rng(5), tmp_path_factory.mktemp("tof"), 0.03, amplitude(0.0)
    out = []
    for top in (8000.0, 2000.0, 500.0):
        delta = top * (LAM / LAM[-1]) ** 2
        P, e = np.array([neutrons(rng, 40000, w, x, A, t) for w, x in zip(LAM, delta)]).T
        f = LAM**2 * t
        out.append(save_sesans(os.path.join(d, f"setting_{top:g}.ses"), delta, np.log(P) / f, e / P / f, LAM, t, *ACC))
    return out


def test_missing_neutrons_are_added_back(measured):
    s = Sesans.join([Sesans.load(p) for p in measured])
    assert len(s.parts) == 3 and s.detector and s.detector_text() == "±4.8 × ±6.3 mrad"
    A, k = amplitude(0.0), ms2d.log_grid(1e-5, 1.0)
    true = dab_sesans(s.delta, SIZE, A)
    new = s.with_detector(k, A * _db(k, SIZE)[:, None])

    def chi2(c):
        return np.mean((c.G - true) ** 2 / c.dG**2)

    assert chi2(new) < 1.5 < 8 < chi2(s) and 0.05 < new.missed < 0.2
    assert new.plateau()[0] == pytest.approx(2 * A * SIZE, rel=0.015)
    assert s.plateau()[0] < 0.95 * 2 * A * SIZE
    # G at equal spin-echo length depends on the wavelength until the neutrons are added
    (b0, e0), (b1, e1) = s.wavelength_check(), new.wavelength_check()
    assert b0 < -6 * e0 and abs(b1) < 3 * e1 and e1 < 0.02


def test_porosity_from_the_files(measured):
    q = np.geomspace(0.01, 1, 80)
    curves, options = simulated_time_of_flight(thickness=0.03)
    c = curves[0]
    c.sesans = Sesans.join([Sesans.load(p) for p in measured])
    o = replace(options, model="open", scan=False)
    r = analyse(curves, o)
    assert r.phi_open == pytest.approx(PHI, abs=0.012) and r.curves[0].sesans.missed > 0.05
    assert "missed it, added back" in r.report() and "longest against shortest wavelength" in r.report()
    assert not any("wavelength" in w for w in r.warnings)
    off = analyse(curves, replace(o, detector=False))
    assert off.curves[0].sesans.missed == 0 and "not taken into account" in off.report()
    assert any("wavelength" in w for w in off.warnings)
    assert abs(off.sesans[0]["tau"][0] / r.sesans[0]["tau"][0] - 1) > 0.05 and q.size


def test_joined_curve():
    lam = np.linspace(0.3, 0.9, 10)
    a, b = (Sesans(f * lam**2, -lam, 0 * lam + 0.01, n, wavelength=lam, thickness=t, acceptance=acc)
            for f, n, t, acc in ((100.0, "a", 0.1, (3e-3, np.nan)), (150.0, "b", 0.2, None)))
    s = Sesans.join([a, b])
    o = np.argsort(np.r_[a.delta, b.delta], kind="stable")
    assert np.array_equal(s.wavelength, np.r_[lam, lam][o]) and np.array_equal(s.thickness, np.r_[0 * lam + 0.1, 0 * lam + 0.2][o])
    assert np.isfinite(s.acceptance[:, 0]).sum() == 10 and np.isnan(s.acceptance[:, 1]).sum() == 10         # round, and no limit
    assert np.isinf(s.acceptance).sum() == 20
    assert Sesans.join([a]) is a and [p.name for p in Sesans.join([s, a]).parts] == ["a", "b", "a"]
    with pytest.raises(ValueError, match="different directions"):
        Sesans.join([a, replace(b, angle=30.0)])
    assert replace(a, acceptance=(np.pi / 2, np.pi / 2)).detector_text() == "no limit"
    with pytest.raises(ValueError, match="two angles"):
        replace(a, acceptance=(1e-3, 1e-3, 1e-3))


def test_series_file_and_script(tmp_path):
    curves, o = simulated_time_of_flight(points=15)
    r = analyse(curves, replace(o, scan=False))
    c2, o2 = load_series(save_series(tmp_path / "x.pores", curves, o))
    s = c2[0].sesans
    assert len(s.parts) == 3 and np.allclose(s.acceptance, ACC) and np.allclose(s.wavelength, curves[0].sesans.wavelength)
    assert o2 == o and analyse(c2, replace(o2, scan=False)).phi_open == pytest.approx(r.phi_open, rel=1e-9)
    curves[0].sesans.parts[0].acceptance = np.array([4.8e-3, np.nan])         # one direction without limit
    curves[0].sesans = Sesans.join(curves[0].sesans.parts)
    s = load_series(save_series(tmp_path / "y.pores", curves, o))[0][0].sesans
    assert np.isnan(s.parts[0].acceptance[1]) and s.parts[0].acceptance[0] == 4.8e-3 and s.parts[0].detector_text() == "±4.8 mrad, round"


def test_joint_fit_of_sesans_and_scattering_curve():
    """Without the first points of the curve the intensity at q delta_min > 1 is not known; with them the invariant is right."""
    A, a = amplitude(0.0), SIZE
    d = np.geomspace(30, 8000, 45)
    G = dab_sesans(d, a, A)
    dG = np.full(d.size, 0.01 * A * a)
    G = G + np.random.default_rng(1).normal(0, dG)
    q0 = 0.02
    q = np.geomspace(q0, 6 * q0, 25)
    I = 1.1 * A * _db(q, a)                                    # absolute scale of the curve 10 % higher
    p = Projection([(d, G, dG, 0.0)], (0,), q, I, 0.01 * I, 0.1)
    low = np.geomspace(1e-3, q0, 60)
    v = p.intensity(low)[:, 0]
    assert 1 / p.u == pytest.approx(1.1, abs=0.03)
    assert np.trapezoid(low**2 * v, low) == pytest.approx(1.1 * np.trapezoid(low**2 * A * _db(low, a), low), rel=0.02)
    assert p.plateau()[0] == pytest.approx(2 * A * a, rel=0.015) and p.chi2 < 1.6


def test_options_of_older_files():
    assert Options().detector and Options(detector=False) != Options()


def test_round_detector_is_the_truncated_hankel_transform():
    """Weak scattering, time of flight: SASfit's transform that ends at q_max(wavelength) (Kohlbrecher & Studer 2017)."""
    from pysasfit.core.hankel import SESANSTransform

    delta = np.concatenate([top * (LAM / LAM[-1]) ** 2 for top in (8000.0, 2000.0, 500.0)])
    lam, t, k = np.tile(LAM, 3), 0.03, ms2d.log_grid(1e-5, 3.0, 2048)
    A = 1e-3 * amplitude(0.0)
    P = ms2d.sesans_polarisation(k, A * _db(k, SIZE)[:, None], delta, 0.0, lam, t, (ACC[0], np.nan), edge=1e-3)
    T = SESANSTransform("G", theta_max=ACC[0], wavelength=lam, wavelength_delta=delta, method="fftlog", n_points=8192)
    q, W = T.weights(delta)
    assert np.allclose(np.log(P) / (lam**2 * t), W @ (A * _db(q, SIZE)), rtol=2e-3)
    assert T.q_max(delta) == pytest.approx(4 * np.pi / lam * np.sin(ACC[0] / 2), rel=1e-12)


@pytest.mark.parametrize("acc", [(5e-3, np.nan), (5e-3, 8e-3)])
def test_transform_with_multiple_scattering_on_the_detector(acc):
    """The option of the common transform against neutrons counted one by one, 1.5 scatterings per neutron."""
    from pysasfit.core.hankel import SESANSTransform, make_transform

    lam, t, tau = 0.8, 0.1, 1.5
    A, delta = tau / (lam**2 * t * 2 * SIZE), np.array([30.0, 100.0, 300.0, 3000.0])
    rng = np.random.default_rng(4)
    N = rng.poisson(tau, 400000)
    q = np.zeros((N.size, 2))
    for j in range(1, N.max() + 1):
        i = np.flatnonzero(N >= j)
        r, p = np.sqrt(1 / (1 - rng.random(i.size)) - 1) / SIZE, 2 * np.pi * rng.random(i.size)
        q[i] += np.column_stack([r * np.cos(p), r * np.sin(p)])
    top, blur = 2 * np.pi / lam * np.array(acc), ms2d.EDGE * rng.uniform(-1, 1, q.shape)
    hit = np.hypot(*q.T) / top[0] + blur[:, 0] < 1 if np.isnan(acc[1]) else np.all(np.abs(q) / top + blur < 1, axis=1)
    c = np.cos(q[hit, 0] * delta[:, None])
    P, e = c.mean(1), c.std(1) / np.sqrt(hit.sum())
    kw = {"thickness": t, "wavelength": lam, "theta_max": acc[0], "theta_max_y": None if np.isnan(acc[1]) else acc[1]}
    T = make_transform("sesans_p", multiple=True, **kw)
    G = T.g_from(delta, lambda k: A * _db(k, SIZE))
    assert np.all(np.abs(T.finish(delta, G) - P) < 4 * e + 1e-4)
    assert T.settings()["multiple"] and not SESANSTransform("G", multiple=True, **kw).linear and SESANSTransform("G", **kw).linear
    single = SESANSTransform("P", **kw)                        # the same transform of the single scattering is off
    assert np.max(np.abs(single.finish(delta, single.g_from(delta, lambda k: A * _db(k, SIZE))) - P) / e) > 20
