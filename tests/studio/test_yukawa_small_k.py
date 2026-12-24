"""One- and two-Yukawa MSA for small coupling K (C plugin twoyukawa and port, 2026-12-23).

* |K| < 1e-4 is set to +-1e-4 (was 1e-3): two Yukawa with K2 -> 0 now differs from one Yukawa by ~1e-3 (was 1e-2).
* Root selection: the smallest g(r) criterion inside the core decides, but candidates whose criterion is within the
  transform noise of the hard-sphere S(q) are decided by the smallest |d| (|d1| + |d2|), the branch that ends in the
  hard-sphere solution for K -> 0. For small K the plain minimum picked a spurious root with a large d about as
  often as not; checked against a numerical OZ/MSA solution (Picard iteration on a grid of 2^15 points): e.g.
  phi = 0.3, lambda = 0.1, K = 1e-3 gives max |S_K/S_HS - 1| = 2.40e-4 numerically, 2.37e-4 for the small-d root
  and 4.0e-2 for the large-d root (d = 9331).
"""

import numpy as np
import pytest

from pysasfit.studio import ports
from pysasfit.studio.ports import sqliquid as sl

Q = np.geomspace(0.002, 0.5, 40)
R = 5.0


def _hs(phi):
    return ports.get("sq_hard_sphere__py_").intensity(Q, np.array([R, phi]))


def _one(K, lam, phi):
    return ports.get("sq_one_yukawa").intensity(Q, np.array([R, K, lam, 0.0, 0.0, phi, 0.0]))


@pytest.mark.parametrize(("phi", "lam"), [(0.3, 0.1), (0.15, 0.1), (0.3, 3.0), (0.2, 0.5)])
def test_one_yukawa_is_linear_in_small_k(phi, lam):
    """S(q) - S_HS(q) is proportional to K for small K, the same branch for every K (the spurious root gave a 100x
    larger slope for some K: phi = 0.3, lambda = 0.1, K = 1e-4 was 4.5e-3 off hard spheres, K = 1e-3 only 2.4e-4)."""
    hs = _hs(phi)
    slopes = [(_one(K, lam, phi) / hs - 1) / K for K in (1e-3, 3e-4, 1e-4)]  # |K| >= 1e-4 (clamp)
    for s in slopes[:-1]:
        assert np.max(np.abs(s - slopes[-1])) < 0.02 * np.max(np.abs(slopes[-1])) + 1e-3
    neg = (_one(-1e-4, lam, phi) / hs - 1) / -1e-4
    assert np.max(np.abs(neg - slopes[-1])) < 0.02 * np.max(np.abs(slopes[-1])) + 1e-3


def test_one_yukawa_selects_the_small_d_root():
    """phi = 0.3, lambda = 0.1, K = 1e-4: the quartic has the roots d = 0.172 (physical) and d = 8951; the g(r)
    criterion of the spurious one is lower (0.21 vs 0.39, the hard-sphere noise level 0.39)."""
    *_abc, d = sl.one_yukawa_solve(10.0, 1e-4, 0.3)
    assert d == pytest.approx(0.17229, rel=1e-3)


def test_select_root_rule():
    assert sl._select_root([0.2, 0.39], 0.39, [8951.0, 0.17]) == 1  # both within the noise: smallest size
    assert sl._select_root([1.47, 0.39], 0.39, [9331.0, 1.72]) == 1
    assert sl._select_root([0.9, 0.5], 0.3, [0.1, 2.0]) == 1  # none within the noise: smallest criterion
    assert sl._select_root([0.29, 0.9], 0.3, [5.0, 0.1]) == 0  # only one within the noise


def test_hard_sphere_reference_is_percus_yevick():
    x = np.array([0.0, 1e-4, 0.06, 1.0, 5.0, 20.0])
    ref = ports.get("sq_hard_sphere__py_").intensity(x / (2 * R), np.array([R, 0.3]))
    assert np.allclose(sl._sq_hs_py_reduced(x, 0.3), ref, rtol=1e-12)


@pytest.mark.parametrize(("K1", "lam1", "lam2", "phi"), [
    (1.0, 0.3, 1.0, 0.2), (-1.5, 0.5, 0.2, 0.1), (2.0, 0.15, 0.6, 0.15), (0.5, 1.0, 0.3, 0.3),
])  # fmt: skip
def test_two_yukawa_k2_to_zero_is_one_yukawa(K1, lam1, lam2, phi):
    """K2 -> 0 (set to 1e-4): ~1e-3 from one Yukawa (1e-2 with the old clamp 1e-3)."""
    one = _one(K1, lam1, phi)
    for K2 in (1e-7, -1e-7):
        two = ports.get("sq_two_yukawa").intensity(Q, np.array([R, K1, lam1, K2, lam2, phi, 0.0]))
        assert np.max(np.abs(two / one - 1)) < 2e-3


@pytest.mark.parametrize(("phi", "lam1", "lam2"), [(0.314, 1 / 6.15, 1 / 4.70), (0.266, 1 / 5.40, 1 / 1.37),
                                                    (0.286, 1 / 12.19, 1 / 11.80)])  # fmt: skip
def test_two_yukawa_is_linear_in_small_k(phi, lam1, lam2):
    """Both K small: S - S_HS proportional to the K (the spurious roots with d1 ~ 1e3...1e6 were off by 1e-3...1e-2,
    e.g. phi = 0.314, Z = 6.15, 4.70, K = 3.6e-4, 4.7e-4: 5e-3 off the numerical OZ/MSA S(q), now 3e-6)."""
    hs = _hs(phi)
    f = ports.get("sq_two_yukawa").intensity
    slopes = [(f(Q, np.array([R, 0.8 * k, lam1, k, lam2, phi, 0.0])) / hs - 1) / k for k in (1e-3, 3e-4, 1.5e-4)]
    for s in slopes[:-1]:
        assert np.max(np.abs(s - slopes[-1])) < 0.02 * np.max(np.abs(slopes[-1])) + 1e-2
