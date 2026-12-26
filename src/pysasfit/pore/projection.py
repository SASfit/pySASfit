"""The projected correlation function of a sample from SESANS data, with or without the first points of its scattering curve.

SESANS measures g(delta) - g(0) with the projected correlation function g, and the scattering curve is the Hankel transform of the
same function,

    I(q) = 2 pi int_0^inf g(delta) J0(q delta) delta ddelta.

SESANS alone hardly fixes the intensity at q > 1/delta_min, because it depends on g at distances shorter than the shortest spin-echo
length; the curve knows this part, but not the large structures. So one smooth g is fitted to both: cubic splines on nodes that
follow the spin-echo lengths and go on below them down to the distances seen by the curve. The transforms are those of
:mod:`pysasfit.core.hankel`, with the strategy of the settings.

For an oriented sample with the symmetry axis perpendicular to the beam the same holds for the angular harmonics (chi, psi: angles of
delta and q to the axis, n even):

    g(delta, chi) = sum_n g_n(delta) cos(n chi),  I(q, psi) = sum_n I_n(q) cos(n psi),
    I_n(q) = 2 pi (-1)^(n/2) int g_n(delta) J_n(q delta) delta ddelta,

and the average of I over all directions in space is sum_n I_n/(1 - n^2).

The scale 1/u of the curve against the SESANS data is fitted, with the expected value 1 +- ``prior``: with a good overlap the data
decide, without overlap both absolute scales are taken as they are. Smoothness: second differences of g_n over the nodes, times
distance^POWER (the curve needs the exact shape at short distances, noise at long ones would dominate I(q -> 0)); their strength is the
one with the largest evidence (probability of the data after integration over g and u). If the SESANS data scatter more than their
errors say, the errors are taken larger. In simulations (exponential, spherical and peaked correlations of 40 to 1000 nm, first point
of the curve at 0.004 to 0.03 1/nm, noise 0.5 % and 2 %) the invariant is right within 1.2 % (rms), 4 % at worst, 1.3 times
the stated error.

Lengths in nm, g in nm^-2 cm^-1, I in 1/cm.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicSpline

from ..core import hankel

__all__ = ["Projection", "average"]

FLOOR = 0.02                                                   # the curve is not trusted better than this (relative)
POWER = 0.75
LIMIT = 3.0                                                    # the two absolute scales never differ by more than this factor


def average(I, orders):
    """Average over all directions in space of a pattern with the harmonics ``I`` (last axis) of ``orders``."""
    n = np.asarray(orders, float)
    return np.asarray(I) @ (1 / (1 - n**2))


def _nodes(delta, q_top, n=45):
    from ..morph.sesans import _nodes as follow

    r = follow(np.unique(delta), n, 1.2)                       # 0, delta_min/3 ... 1.2 delta_max, as dense as the data
    a = min(0.5 / q_top, r[1]) if q_top else r[1]
    below = np.geomspace(a, r[1], 1 + int(np.ceil(10 * np.log10(r[1] / a)))) if a < 0.95 * r[1] else r[1:2]
    r = np.concatenate([[0.0], below, r[2:]])
    keep = [0]                                                 # never closer than 4 %
    for i in range(1, r.size - 1):
        if r[i] > 1.04 * r[keep[-1]] and r[i] < 0.98 * r[-1]:
            keep.append(i)
    return r[keep + [r.size - 1]]


class Projection:
    """See the module docstring. ``curves``: list of (delta, G, dG, angle of the spin-echo length to the axis [deg]); ``orders``: 0
    and, for oriented samples, 2, 4, ...; ``q``, ``I``, ``dI``: first points of the scattering curve, I and dI with one column for
    every order. The noisy copies for the errors are the same in every call."""

    def __init__(self, curves, orders=(0,), q=(), I=None, dI=None, prior=0.07, n_draws=20, seed=0, method=None):
        self.orders, self.q, self.method = np.asarray(orders, int), np.asarray(q, float), method
        self.prior = float(prior)
        nq, nn = self.q.size, self.orders.size
        delta, G, dG, chi = (np.concatenate(v) for v in zip(*((d, g, e, np.full(np.size(d), float(a))) for d, g, e, a in curves)))
        self._cuts = np.cumsum([np.size(c[0]) for c in curves])[:-1]
        self.nodes = r = _nodes(delta, self.q[-1] if nq else None)
        n, zero = r.size, np.zeros(r.size)
        self._B = CubicSpline(r, np.eye(n), axis=0, bc_type=((1, zero), (1, zero)))      # level at 0 and at the end
        S, As = self._B(delta), np.zeros((delta.size, nn * n))
        for a, m in enumerate(self.orders):
            As[:, a * n:(a + 1) * n] = np.cos(m * np.radians(chi))[:, None] * S
            if m == 0:
                As[:, a * n] -= 1.0                            # g(delta) - g(0)
        As /= dG[:, None]
        if nq:
            I, dI = (np.asarray(v, float).reshape(nq, nn) for v in (I, dI))
            self.sig = np.hypot(dI, FLOOR * np.abs(I[:, :1])).T.ravel()                  # order after order
            Aq = self._rows(self.q) / self.sig[:, None]
        else:
            self.sig, Aq = np.empty(0), np.zeros((0, nn * n))
        D = np.diff(np.eye(n), 2, axis=0) * (r[1:-1, None] / r[-1]) ** POWER
        P, F = np.zeros((nn * n,) * 2), np.zeros((nn * n,) * 2)
        N = As.T @ As + Aq.T @ Aq
        big = 1e8 * np.trace(N) / N.shape[0]
        for a, m in enumerate(self.orders):
            c = slice(a * n, (a + 1) * n)
            P[c, c] = (1 + 0.3 * m) ** 2 * D.T @ D + (0.03 * m) ** 2 * np.eye(n)
            F[c.stop - 1, c.stop - 1] = big                    # g = 0 at the last node, g_n(0) = 0 for n > 0
            if m:
                F[c.start, c.start] = big
        self._P, self._F, self._scale = P, F, np.trace(N) / np.trace(P)
        self._Aq, self._As, self._dG, self._y = Aq, As, dG, G / dG
        rng = np.random.default_rng(seed)
        self._eG = np.column_stack([np.zeros(delta.size), rng.standard_normal((delta.size, n_draws))])
        self._eI = np.column_stack([np.zeros(self.sig.size), rng.standard_normal((self.sig.size, n_draws))])
        self._u0 = np.concatenate([[1.0], 1 + self.prior * rng.standard_normal(n_draws)])
        self._T, self.u, self._best = {}, 1.0, None
        self._choose(I.T.ravel() if nq else np.empty(0))

    def _choose(self, I):
        """Strength of the smoothing for the intensities ``I`` at the first points (order after order), and the fit."""
        self._chosen = self._last = I
        As, y, n = self._As, self._y, self._y.size
        yI, NG, Nq, bG = I / np.where(self.sig > 0, self.sig, 1), As.T @ As, self._Aq.T @ self._Aq, As.T @ y
        rank, w = (self.nodes.size - 2) * self.orders.size, 1.0

        def fit(a):
            K = w * NG + Nq + self._F + 10.0**a * self._scale * self._P
            self._M = np.linalg.inv(K)
            x, u = self._solve(w * bG[:, None], yI[:, None], 1.0)
            x, u = x[:, 0], u[0]
            L = rank * a * np.log(10) - np.linalg.slogdet(K)[1] + n * np.log(w)
            L -= w * np.sum((As @ x - y) ** 2) + 10.0**a * self._scale * x @ self._P @ x
            if yI.size:
                p, bI = 1 / self.prior**2, self._Aq.T @ yI
                L -= np.sum((self._Aq @ x - u * yI) ** 2) + p * (u - 1) ** 2 + np.log(p + yI @ yI - bI @ self._M @ bI)
            return L, x

        for _ in range(4):
            evidence = lru_cache(None)(lambda a: fit(a)[0])
            best = self._best                                  # decades of the strength; all of them only the first time
            if best is None:
                best = float(max(np.arange(-10.0, 4.5), key=evidence))
            for step in (1.0, 0.5, 0.25):
                while (new := max((best, best - step, best + step), key=evidence)) != best and -10 <= new <= 4:
                    best = new
            self._best = best
            x = fit(best)[1]
            G = As @ x
            self.chi2 = float(np.mean((G - y) ** 2))
            s2 = w * n * self.chi2 / max(n - w * np.sum(self._M * NG), 0.2 * n)      # scatter for the free parameters that are left
            if s2 < 1.3:
                break
            w /= s2
        self.noise = float(w**-0.5)                            # errors of G are taken larger by this factor
        self._w = w
        self.fit = G * self._dG                                # G(delta) - G(0) at the points
        self._draws = As.T @ (w * np.where(np.arange(self._eG.shape[1]) == 0, y[:, None], G[:, None]) + np.sqrt(w) * self._eG)

    def _rows(self, q):
        """Matrix of the harmonics I_n(q), order after order, from the values at the nodes."""
        r, n = self.nodes, self.nodes.size
        out = np.zeros((self.orders.size * q.size, self.orders.size * n))
        for a, m in enumerate(self.orders):
            k, W = hankel.rule(q, 0.02 * r[1], r[-1], int(m), self.method)
            f = np.where((k <= r[-1])[:, None], self._B(np.minimum(k, r[-1])), 0.0)
            out[a * q.size:(a + 1) * q.size, a * n:(a + 1) * n] = 2 * np.pi * (-1) ** (m // 2) * (W @ f)
        return out

    def _solve(self, bG, yI, u0):
        """(values at the nodes, u) for the data in the columns of bG = w As^T G/dG and yI = I/sigma."""
        if not self.q.size:
            return self._M @ bG, np.ones(bG.shape[1])
        bI = self._Aq.T @ yI
        MI = self._M @ bI
        p = 1 / self.prior**2
        u = np.clip((u0 * p + np.sum(bG * MI, 0)) / (p + np.sum(yI**2, 0) - np.sum(bI * MI, 0)), 1 / LIMIT, LIMIT)
        return self._M @ bG + u * MI, u

    def fits(self):
        """:attr:`fit` split into the curves."""
        return np.split(self.fit, self._cuts)

    def plateau(self):
        """g(0) of the average over chi and its error, from the SESANS data alone."""
        z = (self._M @ self._draws)[0]
        return float(z[0]), float(np.std(z[1:]))

    def smooth(self, y):
        """What the fit makes of other values ``y`` at the points of the SESANS curves, with the same strength."""
        return self._As @ (self._M @ (self._As.T @ (self._w * y / self._dG))) * self._dG

    def intensity(self, q, I=None, draws=False):
        """Harmonics I_n at ``q``, shape (q, orders), in the scale of the curve; with ``draws`` also for the noisy copies, shape
        (1 + copies, q, orders). ``I``: intensities at the first points of the curve (one column for every order), if they were
        given; the last ones when missing. Sets :attr:`u`."""
        q, n = np.atleast_1d(np.asarray(q, float)), self._draws.shape[1] if draws else 1
        key = q.tobytes()
        if key not in self._T:
            if len(self._T) > 4:
                self._T.clear()
            self._T[key] = self._rows(q)
        yI = np.zeros((0, n))
        if self.q.size:
            if I is not None:
                self._last = np.asarray(I, float).reshape(self.q.size, self.orders.size).T.ravel()
                if np.max(np.abs(self._last - self._chosen) / self.sig) > 2:   # e.g. while multiple scattering is removed
                    self._choose(self._last)
            yI = self._last[:, None] / self.sig[:, None] + self._eI[:, :n]
        x, u = self._solve(self._draws[:, :n], yI, self._u0[:n])
        self.u = float(u[0])
        out = self._T[key] @ (x / u)
        out = np.moveaxis(out.T.reshape(n, self.orders.size, q.size), 1, 2)
        return out if draws else out[0]
