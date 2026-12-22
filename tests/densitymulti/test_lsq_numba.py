"""Compiled per-voxel bounded least squares of pyDENSSmulti (2026-12-22) against the NumPy algorithm."""
import numpy as np
import pytest

from pysasfit.densitymulti import core as dm


@pytest.mark.skipif(not dm.HAVE_NUMBA, reason="Numba not installed")
@pytest.mark.parametrize("M,K", [(1, 2), (2, 4), (3, 5), (4, 6)])
def test_bounded_lsq_numba_equals_numpy(M, K, monkeypatch):
    rng = np.random.default_rng(M)
    D = rng.normal(size=(K, 3000))
    C = rng.normal(size=(K, M))
    w = rng.random(K) + 0.5
    x0 = dm.project_capped_simplex(rng.random((M, 3000)))
    fast = dm.bounded_lsq(D, C, w, iters=30, x0=x0)
    monkeypatch.setattr(dm, "HAVE_NUMBA", False)
    slow = dm.bounded_lsq(D, C, w, iters=30, x0=x0)
    assert np.allclose(fast, slow, rtol=0, atol=1e-12)
    assert fast.min() >= 0 and fast.sum(axis=0).max() <= 1 + 1e-12
