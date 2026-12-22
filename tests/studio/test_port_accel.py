"""Faster slow ports (2026-12-22): compiled kernels against the NumPy code, fixed quadrature against refined rules."""
import math

import numpy as np
import pytest

from pysasfit.studio.ports import _ports_numba as pn
from pysasfit.studio.ports import magnetic_b10 as mb
from pysasfit.studio.ports import opo, triax_ellip_shell as tes

needs_numba = pytest.mark.skipif(not pn.AVAILABLE, reason="Numba not installed")


@needs_numba
def test_sph_jn_all_matches_scipy():
    from scipy import special

    for x in (1e-6, 0.3, math.pi, 7.5, 60.0, 250.0):
        for L in (0, 1, 7, 40, 150):
            ref = special.spherical_jn(np.arange(L + 1), x)
            assert np.allclose(pn.sph_jn_all(x, L), ref, rtol=0, atol=1e-14)


@needs_numba
@pytest.mark.parametrize("amplitude", [False, True])
def test_carved_compiled_equals_numpy(amplitude, monkeypatch):
    q = np.array([0.05, 0.3, 0.9])
    p = [6.0, 4.0, 9.0, 0.4, 1.0, 0.0, 1.5, 0.1]
    fast = tes.carved(q, p, amplitude)
    monkeypatch.setattr(pn, "AVAILABLE", False)
    slow = tes.carved(q, p, amplitude)
    assert np.allclose(fast, slow, rtol=1e-12)


@needs_numba
@pytest.mark.parametrize("amplitude", [False, True])
def test_spheroid_dbl_sz_compiled_equals_numpy(amplitude, monkeypatch):
    q = np.array([0.01, 0.1, 0.3])
    p = [20.0, 12.0, 15.0, 9.0, 1.0]
    fast = opo.ff_spheroid_w_dbl_sz_distr(q, p, amplitude=amplitude)
    monkeypatch.setattr(pn, "AVAILABLE", False)
    slow = opo.ff_spheroid_w_dbl_sz_distr(q, p, amplitude=amplitude)
    assert np.allclose(fast, slow, rtol=1e-12)


def _langevin_spec(name):
    return {s["name"]: s for s in mb._lp_specs()}[name]


@pytest.mark.parametrize("name", ["ff_langevin", "ff_tisane", "ff_langevin_up_down"])
def test_langevin_gl_panels_converged(name, monkeypatch):
    spec = _langevin_spec(name)
    rng = np.random.default_rng(3)
    p = np.zeros(20)
    for i, (a, b, kind) in spec["sample"].items():
        p[i] = a + (b - a) * rng.random() if kind == "lin" else a * (b / a) ** rng.random()
    t = np.linspace(0, 1e-3 if "tisane" in name else 2e-3, 9)
    I = spec["intensity"](t, p)
    orig = mb._gl_panels
    monkeypatch.setattr(mb, "_gl_panels", lambda a, b, ph, max_phase=1.0: orig(a, b, 8 * ph + 8, max_phase))
    ref = spec["intensity"](t, p)
    assert np.allclose(I, ref, rtol=5e-6)


def _hankel_per_q(f_r, q, rmax, scale):
    """The former per-q rule (reference)."""
    t, w = mb._GL20
    out = []
    from scipy import special

    for qq in q:
        h = min(scale / 2.0, math.pi / (2.0 * qq))
        xs, ws = mb._hankel_nodes(rmax, h)
        out.append(np.sum(ws * f_r(xs) * xs * special.j0(qq * xs)))
    return np.array(out)


def test_hankel_octaves_match_per_q():
    f = lambda r: np.exp(-r / 300.0) * (1 + 0.1 * np.cos(r / 50.0))
    q = np.logspace(-4, -1, 25)
    assert np.allclose(mb._hankel_compact(f, q, 6000.0, scale=300.0), _hankel_per_q(f, q, 6000.0, 300.0),
                       rtol=1e-9, atol=1e-12 * 300.0**2)


def test_msas_gdab_range_is_finite():
    # the cut-off |G/G0| < 1e-15 is reached (was 1e-17, below rounding: the range ran to 1e4 xi)
    q = np.logspace(-2, 0, 20)
    p = np.array([300, 0.6, 0, 1e-2, 1, 0.6] + [0] * 10, float)
    I = mb._msas_gdab(q, p)
    assert np.isfinite(I).all()
