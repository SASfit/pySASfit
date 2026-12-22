"""Super-ellipsoid orientation average from the unit-size table (2026-12-22) against the direct quadrature, and the
vectorised Kholodenko chain against a per-q reference."""
import numpy as np
import pytest

from pysasfit.scatter.models_ext import KratkyPorodChain, _kholodenko_mono
from pysasfit.scatter.shapes_ext import SuperEllipsoid


@pytest.mark.parametrize("args", [
    dict(R=1.0, b=1.0, nu=1.0, k=2.0, alpha=0.0, sigma=0.07),
    dict(R=3.0, b=0.7, nu=1.0, k=2.0, alpha=0.4, sigma=0.0),
])
def test_superellipsoid_table_matches_direct(args):
    s = SuperEllipsoid(**args)
    q = np.linspace(0.05, 12.0 / s.R, 6)
    for kind in "PF":
        a = s._iso(q, kind)
        d = s._iso_direct(q, kind)
        assert np.allclose(a, d, rtol=2e-5, atol=1e-9)


def test_superellipsoid_table_grows():
    s = SuperEllipsoid(1.0, b=1.0, nu=1.5, k=3.0, alpha=0.2, sigma=0.0)
    p1 = s.P(np.array([0.5, 2.0]))
    p2 = s.P(np.array([0.5, 2.0, 40.0]))          # forces a larger table
    assert np.allclose(p1, p2[:2], rtol=1e-6)
    assert np.isfinite(p2).all()


def _kholodenko_ref(q, L, b, nz=400):
    x = 3.0 * L / b
    t, w = np.polynomial.legendre.leggauss(nz)
    z, wz = 0.5 * x * (t + 1.0), 0.5 * x * w
    out = []
    for ak in q * b / 3.0:
        if ak < 1:
            E = np.sqrt(1 - ak * ak)
            f = (np.exp((E - 1) * z) - np.exp(-(E + 1) * z)) / (E * (1 - np.exp(-2 * z)))
        elif ak > 1:
            F = np.sqrt(ak * ak - 1)
            f = np.sin(F * z) / (F * np.sinh(np.minimum(z, 700.0)))
        else:
            f = z / np.sinh(z)
        out.append(2.0 / x * (np.sum(wz * f) - np.sum(wz * z * f) / x))
    return np.array(out)


def test_kholodenko_vectorised():
    q = np.concatenate([np.logspace(-3, 1.3, 120), [1.5]])     # includes a = 1 exactly for b = 2
    assert np.allclose(_kholodenko_mono(q, 100.0, 2.0), _kholodenko_ref(q, 100.0, 2.0), rtol=1e-12)
    P = KratkyPorodChain(50.0, 2.0, sigma=0.2).P(q)
    assert np.isfinite(P).all() and abs(P[0] - 1) < 1e-3
