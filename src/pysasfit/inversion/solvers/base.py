from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class SolverResult:
    x: np.ndarray                    # recovered solution vector
    fitted_b: np.ndarray              # A @ x, for comparison against the
                                       # background-subtracted input data
    n_iterations: int
    chi2_r_history: list[float] = field(default_factory=list)
    roughness_history: list[float] = field(default_factory=list)
    converged: bool = False
    diagnostics: dict = field(default_factory=dict)


def chi2_r(b: np.ndarray, fitted_b: np.ndarray, db: np.ndarray) -> float:
    """Weighted sum of squared residuals, eq. 38 of the JAC 2022 paper."""
    return float(np.mean(((fitted_b - b) / db) ** 2))


def g_test(b: np.ndarray, fitted_b: np.ndarray) -> float:
    """G-test goodness-of-fit, eq. 40 of the JAC 2022 paper: 2 sum p ln(p/p_fit) of the normalized data
    p = b/sum(b) and fit p_fit = fitted_b/sum(fitted_b); points with p <= 0 are left out.

    It needs positive sums and a positive fit wherever p > 0. Without them it is not defined and nan is
    returned (without a NumPy warning since 2026-12-25): a fit with a signed kernel such as sin(qr)/(qr)
    can be negative, and a trial solution x = 0 in a regularization search gives an all-zero fit."""
    b, fitted_b = np.asarray(b, dtype=float), np.asarray(fitted_b, dtype=float)
    b_sum, fitted_sum = b.sum(), fitted_b.sum()
    if not (b_sum > 0 and fitted_sum > 0 and np.isfinite(b_sum) and np.isfinite(fitted_sum)):
        return float("nan")
    b_norm, fitted_norm = b / b_sum, fitted_b / fitted_sum
    # guard against zeros in b_norm (would make ln(.) blow up); the C code
    # presumably has an equivalent guard -- flagged for cross-checking.
    mask = b_norm > 0
    if not np.all(fitted_norm[mask] > 0):
        return float("nan")
    return float(2 * np.sum(b_norm[mask] * np.log(b_norm[mask] / fitted_norm[mask])))
