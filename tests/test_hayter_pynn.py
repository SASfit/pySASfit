"""Hayter-Pynn S(q) of a magnetically saturated ferrofluid (PRL 49, 1103 (1982))."""
import os

import numpy as np
import pytest

from pysasfit.studio import hayter_pynn as hp

PLUGINS = os.path.join(os.path.dirname(hp.__file__), "plugins")


def test_percus_yevick_limit():
    eta = 0.3
    assert hp.py_sq([1e-6], eta)[0] == pytest.approx((1 - eta) ** 4 / (1 + 2 * eta) ** 2, rel=1e-10)
    x = np.linspace(0.1, 20, 50)
    for c in (0.0, 0.5, 1.0):                         # mu2 = 0: no direction dependence, S = PY
        assert hp.hayter_pynn_sq(x, 1.0, eta, 0.0, c) == pytest.approx(hp.py_sq(x, eta), rel=1e-10)


def test_h2_vanishes_at_q0():
    """gamma = 1/(q1 q2) of the paper is exactly what makes h2(0) = 0: consistency of the whole algebra."""
    for eta, mu2 in ((0.1, 1.0), (0.3, 3.0), (0.2, 5.0)):
        _, h2, _, _ = hp.components(np.array([1e-7]), eta, mu2)
        assert abs(h2[0]) < 1e-9


def test_paper_figure_1a():
    """eta = 0.3, mu*^2 = 3: peaks, minimum and S(0) read from the published figure (about +-0.05)."""
    x = np.linspace(0.02, 24, 2400)
    par, perp = (hp.hayter_pynn_sq(x, 1.0, 0.3, 3.0, c) for c in (1.0, 0.0))
    assert par.max() == pytest.approx(2.16, abs=0.08) and x[par.argmax()] == pytest.approx(6.7, abs=0.25)
    assert perp.max() == pytest.approx(1.32, abs=0.08) and x[perp.argmax()] == pytest.approx(6.0, abs=0.3)
    assert par[0] == pytest.approx(0.10, abs=0.01) and perp[0] == pytest.approx(0.10, abs=0.01)
    low = x < 5
    assert par[low].min() == pytest.approx(0.05, abs=0.02) and 3.0 < x[low][par[low].argmin()] < 3.7


def test_no_solution_for_huge_moment():
    with pytest.raises(ValueError):
        hp.hayter_pynn_sq([1.0], 1.0, 0.1, 10.0, 1.0)      # no physical solution for eta = 0.1 above mu*^2 = 5.7


def test_plugin_in_studio_and_2d_map(monkeypatch):
    monkeypatch.setenv("PYSASFIT_STUDIO_PLUGINS", PLUGINS)
    from pysasfit import studio
    from pysasfit.studio import ModelFunction, ScatteringContribution, map2d, register_python_function

    f = studio.function("sq_hayter_pynn")
    q = np.linspace(0.05, 2.0, 7)
    par = f(q, R=0.5, eta=0.3, mu2=3.0, psi=30, psi_H=30)
    perp = f(q, R=0.5, eta=0.3, mu2=3.0, psi=120, psi_H=30)
    assert np.allclose(par, hp.hayter_pynn_sq(q, 1.0, 0.3, 3.0, 1.0))
    assert np.allclose(perp, hp.hayter_pynn_sq(q, 1.0, 0.3, 3.0, 0.0))

    register_python_function("ff_testsphere_hp", lambda x, p: np.ones_like(x), amplitude=lambda x, p: np.ones_like(x),
                             volume=lambda x, p, d: 1.0, parameters=["a"], defaults=[1.0])
    c = ScatteringContribution("ff_testsphere_hp", [1.0], structure_factor="sq_hayter_pynn",
                               sq_params=[0.5, 0.3, 3.0, 0, 30, 0, 1])
    model = ModelFunction([c])
    assert len(map2d.anisotropic_parameters(model)) == 1          # the panel finds the 'psi' of the plugin
    polar = map2d.evaluate_polar(model, q, [30.0, 120.0])
    assert np.allclose(polar[0], par) and np.allclose(polar[1], perp)
