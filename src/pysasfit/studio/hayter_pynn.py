"""Structure factor S(q) of a magnetically saturated ferrofluid (Hayter & Pynn, Phys. Rev. Lett. 49, 1103 (1982)).

Hard spheres of diameter sigma with a point dipole mu at the centre, all dipoles parallel to the field H (fully
aligned). Mean spherical approximation, correlation functions expanded in Legendre polynomials and truncated at l = 2:

    S(q) = 1 + rho [ h0(q) + h2(q) P2(cos phi) ],     phi = angle between q and H          (paper eq. 5)

For hard spheres without further attraction the recipe of the paper is purely algebraic (V0 = 0 in its eq. 12):

* diagonalising factors  a1 = 0.3266193, a2 = -1/(5 a1)                                     (eq. 11)
* rescaled volume fractions  eta_k = eta H_k,  H_k = 1 - 3 a_k X                               (eq. 13)
* rho h_k(q) = S_PY(q; eta_k) - 1   with the Percus-Yevick hard-sphere S(q) at eta_k          (eq. 11, 12)
* q_k = 1/S_PY(0; eta_k) = (1+2 eta_k)^2 / (1-eta_k)^4;  X follows from  q2 - q1 = 16 eta mu*^2 (a1 - a2)   (eq. 14, 15)
* gamma = 1/(q1 q2);   h2(q) = [h2_bar(q) - gamma c2(q)] / (1 - gamma)                       (eq. 10)
* c2(q) = -8 pi beta mu^2 j1(q sigma)/(q sigma)  (Hankel transform of the l = 2 tail 2 beta mu^2 / r^3, r > sigma)

``mu2`` is the reduced dipole moment mu*^2 = beta mu^2 / sigma^3 (the paper's mu^{*2}); with mu2 = 0 the result is the
Percus-Yevick hard-sphere S(q) for every direction. At low volume fractions the algebra has no physical solution
for strong coupling (eta = 0.1: mu*^2 > 5.7; the rescaled eta_1 would become <= 0): :class:`ValueError`. The MSA
itself is known to overestimate the effects of strong dipolar coupling (the paper's footnote 13: without
attraction it fails for very strong magnetic coupling); treat results for mu*^2 well above ~5 with caution. Only the limit of the paper's hard-sphere case is implemented (no central
attraction, no 'stickiness').

    S = hayter_pynn_sq(q, sigma=2*R, eta=0.3, mu2=3.0, cos_phi=...)
"""

from __future__ import annotations

import numpy as np
from scipy import optimize, special

__all__ = ["py_sq", "hayter_pynn_sq", "solve", "A1", "A2"]

A1 = 0.3266193
A2 = -1.0 / (5.0 * A1)

_GX, _GW = np.polynomial.legendre.leggauss(160)
_GX = 0.5 * (_GX + 1.0)  # nodes on [0, 1]
_GW = 0.5 * _GW


def py_sq(x, eta):
    """Percus-Yevick hard-sphere S(x), x = q sigma, via the Baxter factor Q(x) (stable down to x = 0)."""
    x = np.atleast_1d(np.asarray(x, float))
    a = (1 + 2 * eta) / (1 - eta) ** 2
    b = -1.5 * eta / (1 - eta) ** 2
    r = _GX
    qr = 0.5 * a * (r * r - 1.0) + b * (r - 1.0)  # Baxter q(r), sigma = 1
    rho = 6.0 * eta / np.pi                         # rho sigma^3
    ph = np.exp(1j * np.outer(x, r))
    Q = 1.0 - 2.0 * np.pi * rho * (ph @ (qr * _GW))
    return 1.0 / np.abs(Q) ** 2


def _qk(eta_k):
    return (1 + 2 * eta_k) ** 2 / (1 - eta_k) ** 4


def solve(eta, mu2):
    """X, H1, H2, q1, q2, gamma of the paper for volume fraction ``eta`` and reduced dipole moment ``mu2``."""
    if not 0 < eta < 0.5:
        raise ValueError("eta must be in (0, 0.5)")
    if mu2 < 0:
        raise ValueError("mu2 must be >= 0")
    if mu2 == 0:
        return 0.0, 1.0, 1.0, _qk(eta), _qk(eta), 1.0 / _qk(eta) ** 2
    rhs = 16.0 * eta * mu2 * (A1 - A2)

    def f(X):
        return _qk(eta * (1 - 3 * A2 * X)) - _qk(eta * (1 - 3 * A1 * X)) - rhs

    # eta_2 = eta (1 - 3 a2 X) < 1 and eta_1 = eta (1 - 3 a1 X) > 0 (a negative volume fraction is unphysical):
    # 0 <= X < X_max; f(0) = -rhs < 0 and f increases towards X_max
    xmax = min((1.0 / eta - 1.0) / (-3.0 * A2), 1.0 / (3.0 * A1)) * (1 - 1e-9)
    if f(xmax) <= 0:
        raise ValueError(f"no physical MSA solution for eta = {eta:g}, mu*^2 = {mu2:g} (dipolar coupling too strong; "
                         "the theory predicts a rescaled volume fraction eta_1 <= 0 or eta_2 >= 1)")
    X = optimize.brentq(f, 0.0, xmax, xtol=1e-14, rtol=1e-13)
    H1, H2 = 1 - 3 * A1 * X, 1 - 3 * A2 * X
    q1, q2 = _qk(eta * H1), _qk(eta * H2)
    return X, H1, H2, q1, q2, 1.0 / (q1 * q2)


def components(x, eta, mu2):
    """rho h0(q), rho h2(q) (the true h2 of eq. 10) at x = q sigma, and the pieces used: rho h2_bar, rho c2."""
    x = np.atleast_1d(np.asarray(x, float))
    X, H1, H2, q1, q2, gam = solve(eta, mu2)
    A_1 = py_sq(x, eta * H1) - 1.0          # rho (h0 - a1 h2_bar)
    A_2 = py_sq(x, eta * H2) - 1.0          # rho (h0 - a2 h2_bar)
    h2b = (A_1 - A_2) / (A2 - A1)
    h0 = A_1 + A1 * h2b
    xs = np.where(x < 1e-8, 1e-8, x)
    rc2 = -48.0 * eta * mu2 * special.spherical_jn(1, xs) / xs      # rho c2(q), rho sigma^3 = 6 eta / pi
    h2 = (h2b - gam * rc2) / (1.0 - gam)
    return h0, h2, h2b, rc2


def hayter_pynn_sq(q, sigma, eta, mu2, cos_phi=0.0):
    """S(q) for q at angle phi to the field (cos_phi = cos phi, scalar or array like q); q and sigma in inverse units."""
    x = np.atleast_1d(np.asarray(q, float)) * sigma
    h0, h2, _, _ = components(x, eta, mu2)
    p2 = 0.5 * (3.0 * np.asarray(cos_phi, float) ** 2 - 1.0)
    return 1.0 + h0 + h2 * p2
