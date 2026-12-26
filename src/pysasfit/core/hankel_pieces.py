r"""Integrals ∫_0^∞ f(k) K(k x) k dk with K = J0 - 1, J0 or J_n for a function f that can be evaluated at any k.

The k axis is divided into cells [a, b] with five nodes each, a (b/a)^(j/4), j = 0 ... 4. On every cell f(k) k is the polynomial of
degree 4 through its values at the nodes, and this polynomial is integrated *exactly* against the Bessel function (:func:`moments`).
The oscillation of K therefore needs no nodes, whatever x is; only f has to be resolved. Below the first node f is constant, above the
last one it follows a power law. The result is a plain pair of arrays: nodes k and weights W with W @ f(k) = the integrals for all x
(:func:`weights`). They depend neither on f nor on Python objects, so they can be used in code compiled with Numba or copied to a GPU.

Small x (SESANS with spin-echo lengths much smaller than the structure, the quasi-static limit): J0 - 1 is one kernel here, taken from
its power series for small arguments. The transform with J0 minus the same integral with 1 would lose its digits, because both are
larger than their difference by a factor of about (size/x)^2.

Nodes for a given function (:func:`choose`): an adaptive integration routine would choose its points for every x again and one after the
other. Here the cells are halved until the integrals for *all* x are accurate at the same time, with one call of f for all new nodes of a
round, and then kept. Error estimate per cell: the difference to the polynomial of degree 2 through every other node, reduced as in
QUADPACK where the two agree well. Errors of many cells are added with their signs plus the root of the sum of their squares, because
those of unresolved oscillations cancel like noise. When the estimate is small enough, f is evaluated once more in every cell, at a
place that is no multiple of the spacing: an oscillation whose period equals the spacing would look smooth otherwise.
"""

from __future__ import annotations

import math

import numpy as np
from numpy.polynomial import legendre
from scipy import special

__all__ = ["j0m1", "moments", "grid", "nodes", "weights", "choose", "Estimate"]

DEGREE = 4
_U = np.linspace(0.0, 1.0, DEGREE + 1)                         # nodes of a cell, in ln k
_CHECK = 0.3090169944                                          # place of the check, in ln k
_GAUSS = ((1.5, legendre.leggauss(8)), (12.0, legendre.leggauss(20)))      # (largest change of the phase k x in the cell, rule)
_WAVE = legendre.leggauss(14)                                  # nodes of the slowly varying factor of J_n
_BLOCK = 60000                                                 # pairs (x, cell) at a time


def j0m1(x):
    """J0(x) - 1 with full relative accuracy also for small x."""
    x = np.asarray(x, float)
    y = np.asarray(special.j0(x) - 1.0)
    small = np.abs(x) < 1.0
    if small.any():
        z = -0.25 * x[small] ** 2
        s = np.zeros(z.shape)
        for j in range(12, 0, -1):
            s = z / (j * j) * (1.0 + s)
        y[small] = s
    return y


def _order(kernel):
    return 0 if kernel in ("j0", "j0m1") else int(kernel)


def _bessel(kernel, z):
    if kernel == "j0m1":
        return j0m1(z)
    return special.j0(z) if kernel == "j0" or kernel == 0 else special.jv(int(kernel), z)


def _envelope(n, z):
    """H_n^(1)(z) exp(-iz): J_n(z) = Re[envelope exp(iz)]; varies as slowly as z itself."""
    if n or z.size == 0 or z.min() < 30:
        return special.hankel1e(n, z)
    v, term, s = 1j / z, 1.0, 0.0                              # asymptotic series: faster, below 1e-12 for z > 30
    coef = []
    for k in range(1, 11):
        term *= -((2 * k - 1) ** 2) / (8.0 * k)
        coef.append(term)
    for c in reversed(coef):
        s = (s + c) * v
    return np.sqrt(2 / (np.pi * z)) * np.exp(-0.25j * np.pi) * (1.0 + s)


def _spherical(w, n):
    """Spherical Bessel functions j_0 ... j_(n-1) at w >= n/2 (upward recurrence), last axis the order."""
    out = np.empty(w.shape + (n,))
    s, c = np.sin(w), np.cos(w)
    out[..., 0], out[..., 1] = s / w, s / w**2 - c / w
    for j in range(1, n - 1):
        out[..., j + 1] = (2 * j + 1) / w * out[..., j] - out[..., j - 1]
    return out


def moments(x, lo, hi, a, b, kernel="j0", degree=DEGREE):
    """∫_lo^hi P_l(t) K(k x) dk, t = (2k - a - b)/(b - a), l = 0 ... ``degree`` (last axis), for arrays of cells [a, b] and x.

    Where k x changes little in the interval: Gauss-Legendre rule. Elsewhere J_n(k x) = Re[E(k) exp(i k x)] with a smooth E: E P_l is
    expanded in Legendre polynomials, whose integrals with exp(i k x) are spherical Bessel functions. Accurate to about 1e-11 for b/a up to 2.2."""
    x, lo, hi, a, b = (np.ravel(v).astype(float) for v in np.broadcast_arrays(x, lo, hi, a, b))
    out = np.zeros((x.size, degree + 1))
    n, minus = _order(kernel), kernel == "j0m1"
    d = hi - lo
    phase, whole = d * x, (lo == a) & (hi == b)
    wave = phase >= _GAUSS[-1][0]
    turning = wave & (lo * x < 2 * n + 5) if n else np.zeros(x.size, bool)   # J_n does not oscillate yet: more Gauss points
    wave &= ~turning

    def legendre_values(k, i):
        return legendre.legvander((2 * k - (a[i] + b[i])[:, None]) / (b[i] - a[i])[:, None], degree)

    def by_gauss(i, rule):
        t, w = rule
        half = 0.5 * d[i][:, None]
        k = lo[i][:, None] + half * (1 + t)
        F = _bessel(kernel, k * x[i][:, None]) * (w * half)
        full = whole[i].all()
        out[i] = F @ legendre.legvander(t, degree) if full else np.einsum("ng,ngl->nl", F, legendre_values(k, i))

    low = 0.0
    for top, rule in _GAUSS:
        for sel in (whole, ~whole):
            i = np.nonzero(sel & (phase >= low) & (phase < top) & (d > 0))[0]
            for j in range(0, i.size, _BLOCK):
                by_gauss(i[j:j + _BLOCK], rule)
        low = top
    i = np.nonzero(turning)[0]
    if i.size:
        by_gauss(i, legendre.leggauss(int(0.6 * phase[i].max()) + 24))
    t, wt = _WAVE
    m = t.size
    project = (np.arange(m) + 0.5) * wt[:, None] * legendre.legvander(t, m - 1)  # Legendre coefficients from values at t
    P = legendre.legvander(t, degree)
    i_all = np.nonzero(wave)[0]
    for j in range(0, i_all.size, _BLOCK):
        i = i_all[j:j + _BLOCK]
        half, mid = 0.5 * d[i], 0.5 * (lo[i] + hi[i])
        k = mid[:, None] + half[:, None] * t
        g = (_spherical(half * x[i], m) * (2 * 1j ** np.arange(m))) @ project.T      # ∫ exp(i w t') dt' as a rule on t
        g = g * _envelope(n, k * x[i][:, None]) * (half * np.exp(1j * mid * x[i]))[:, None]
        f = whole[i]
        r = np.empty((i.size, degree + 1))
        r[f] = (g[f] @ P).real
        L = legendre_values(k[~f], i[~f])
        r[~f] = np.einsum("ng,ngl->nl", g[~f], L).real
        if minus:
            r[f, 0] -= d[i][f]                                 # ∫ P_l = 0 for l > 0
            r[~f] -= half[~f][:, None] * np.einsum("g,ngl->nl", wt, L)
        out[i] = r
    return out


def grid(lo, hi, per_decade):
    """Edges of cells between ``lo`` and ``hi`` with about ``per_decade`` nodes per decade (at least three cells per decade)."""
    n = math.ceil(math.log10(hi / lo) * max(per_decade / DEGREE, 3.0) - 1e-9)
    return np.geomspace(lo, hi, max(n, 2) + 1)


def nodes(edges):
    """The nodes of all cells in increasing order (neighbouring cells share one)."""
    a, b = edges[:-1], edges[1:]
    return np.append((a[:, None] * (b / a)[:, None] ** _U[:-1]).ravel(), edges[-1])


_LOCAL = {}


def _local(ln_ratio):
    """For a cell with b/a = exp(ln_ratio): (values at the nodes -> Legendre coefficients, the same minus degree 2 on every other
    node, -> value at the check place, -> deviation of the inner nodes from degree 2)."""
    found = _LOCAL.get(ln_ratio)
    if found is None:
        r = math.exp(ln_ratio)

        def t(u):
            return 2 * np.expm1(np.asarray(u) * ln_ratio) / (r - 1) - 1

        V = np.linalg.inv(legendre.legvander(t(_U), DEGREE))
        low = np.zeros_like(V)
        low[:3, ::2] = np.linalg.inv(legendre.legvander(t(_U[::2]), 2))
        inner = legendre.legvander(t(_U[1::2]), DEGREE) @ (V - low)
        if len(_LOCAL) > 4000:
            _LOCAL.clear()
        found = _LOCAL[ln_ratio] = (V, V - low, legendre.legvander(t([_CHECK]), DEGREE)[0] @ V, inner)
    return found


def _by_ratio(a, b):
    """Groups of cells with the same b/a."""
    q = np.round(np.log(b / a), 12)
    for v in np.unique(q):
        yield np.nonzero(q == v)[0], _local(float(v))


def _cells(x, a, b, kernel, upper, difference=True):
    """Weights (cell, x, node) of f at the nodes of the cells, and those of the difference to degree 2; ∫|k K| of the cells."""
    nc, nx = a.size, x.size
    A, B, X = np.repeat(a, nx), np.repeat(b, nx), np.tile(x, nc)
    top = B if upper is None else np.clip(np.tile(upper, nc), A, B)
    M = moments(X, A, top, A, B, kernel).reshape(nc, nx, DEGREE + 1)
    W, D = np.empty_like(M), np.empty_like(M) if difference else None
    for i, (V, dV, _c, _i) in _by_ratio(a, b):
        W[i] = M[i] @ V
        if difference:
            D[i] = M[i] @ dV
    k = (a[:, None] * (b / a)[:, None] ** _U)[:, None, :]
    return W * k, D * k if difference else None, np.abs(M[:, :, 0])


_TAILS = {}


def _tail_j0(u, p, n=0):
    """∫_1^∞ s^(1-p) J_n(s u) ds for p > 2 (power-law tail of the integrand, in units of k_N): a table for every p and n, made once."""
    u = np.asarray(u, float)
    key = (float(p), int(n))
    if key not in _TAILS:
        from scipy.interpolate import CubicSpline

        t = np.geomspace(1e-3, 200.0, 1200)
        e = np.geomspace(1.0, 10 ** min(8 / (p - 2), 8.0), int(12 * min(8 / (p - 2), 8.0)) + 2)
        _TAILS[key] = CubicSpline(np.log(t), weights(t, e, int(n), False) @ nodes(e) ** -p)
    with np.errstate(divide="ignore", invalid="ignore"):
        v = np.where(u > 200.0, -special.jv(n + 1, u) / u, _TAILS[key](np.log(np.clip(u, 1e-3, 200.0))))
    if n:
        return np.where(u < 1e-3, v * (u / 1e-3) ** min(n, p - 2), v)
    return np.where(u < 0.5, 1 / (p - 2) - _small_tail(u, p), v)


def _below(x, k0, kernel):
    """∫_0^k0 (k/k0)^n K(k x) k dk."""
    n, u = _order(kernel), k0 * x
    if kernel != "j0m1":
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(u > 1e-8, k0 * special.jv(n + 1, u) / np.where(x > 0, x, 1.0), 0.0 if n else 0.5 * k0**2)
    z, term, s = -0.25 * u * u, 1.0, 0.0
    for j in range(1, 14):
        term = term * z / (j * j)
        s = s + term / (2 * j + 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(u < 1, s * k0**2, k0 * special.j1(u) / np.where(x > 0, x, 1.0) - 0.5 * k0**2)


def _above(x, kN, kernel, p):
    """∫_kN^∞ (k/kN)^-p K(k x) k dk."""
    if p <= 2:
        raise ValueError("tail_power must be > 2")
    v = kN**2 * _tail_j0(kN * x, p, _order(kernel))
    if kernel != "j0m1":
        return v
    u = kN * x                                                 # small u: one integral, not the difference of two
    return np.where(u < 0.5, -(kN**2) * _small_tail(u, p), v - kN**2 / (p - 2))


def _small_tail(u, p):
    """∫_1^∞ s^(1-p) [1 - J0(s u)] ds for u < 0.5: u^(p-2) times the Mellin transform of 1 - J0, less the integral over s < 1 term by term."""
    z = np.where(u > 0, 0.25 * np.minimum(u, 0.5) ** 2, 1.0)
    v = np.zeros(z.shape)
    term = -1.0
    for j in range(1, 7):
        term = -term * z / (j * j)
        if abs(p - 2 - 2 * j) > 1e-6:
            v = v + term / (p - 2 - 2 * j)
        else:                                                  # the pole of the Mellin transform and that of this term: a logarithm
            v = v + term * (2 * special.digamma(j + 1) - np.log(z)) / 2
    n = 0.5 * p - 1
    if abs(n - round(n)) > 1e-6:
        v = v - 2.0 ** (1 - p) * math.pi / (math.sin(0.5 * math.pi * p) * special.gamma(0.5 * p) ** 2) * (4 * z) ** n
    return np.where(u > 0, v, 0.0)


def weights(x, edges, kernel="j0", tail_low=True, tail_power=None, upper=None):
    """``W`` with ``W @ f(nodes(edges))`` = ∫_0^∞ f(k) K(k x) k dk for all ``x``.

    ``tail_low``: f = f(k_0) (k/k_0)^n below the first node (n: order of the kernel). ``tail_power`` p > 2: f ~ k^-p above the last node.
    ``upper``: the integral of row i ends at upper[i], also inside a cell; such a row has no part above the last node."""
    x = np.atleast_1d(np.asarray(x, float))
    a, b = edges[:-1], edges[1:]
    up = None if upper is None else np.broadcast_to(np.asarray(upper, float), x.shape)
    W = np.zeros((x.size, DEGREE * a.size + 1))
    step = max(1, 4 * _BLOCK // max(x.size, 1))
    for j in range(0, a.size, step):
        w, _d, _m = _cells(x, a[j:j + step], b[j:j + step], kernel, up, False)
        n = w.shape[0]
        for m in range(DEGREE + 1):
            W[:, DEGREE * j + m:DEGREE * (j + n) + m:DEGREE][:, :n] += w[:, :, m].T
    if tail_low:
        W[:, 0] += _below(x, edges[0], kernel)
    if tail_power is not None:
        t = _above(x, edges[-1], kernel, float(tail_power))
        W[:, -1] += t if up is None else np.where(up < edges[-1] * (1 - 1e-9), 0.0, t)
    return W


# --------------------------------------------------------------------------- choice of the nodes
def _reduced(e, size):
    """Error of degree 4 from the difference ``e`` to degree 2 on a cell that contributes ``size``."""
    return e * np.minimum(1.0, 2.0 * np.sqrt(np.abs(e) / np.maximum(size, 1e-300)))


def _total(s):
    """Sum of the errors ``s`` (cell, target), the largest over the targets."""
    return float((np.abs(s.sum(0)) + np.sqrt((s * s).sum(0))).max()) if s.size else 0.0


def _local_error(a, b, g, local, miss=0.0):
    """Largest error of the polynomials in every cell of the range ``local``, relative to the largest value in the cell (or 1e-9 of that in
    the range), from the values ``g`` of f k (cell, function, node); ``miss``: what the check has found. 0 outside the range."""
    out = np.zeros(a.size)
    use = np.nonzero((b > local[0]) & (a < local[1]))[0]
    if use.size:
        top = np.abs(g).max(2)
        top = np.maximum(top, 1e-9 * (top[use] / b[use, None]).max(0) * b[:, None] + 1e-300)
        for i, (_V, _d, _c, inner) in _by_ratio(a[use], b[use]):
            i = use[i]
            d = np.abs(np.einsum("nj,cmj->cmn", inner, g[i])).max(2) / top[i]
            out[i] = np.maximum(d * np.minimum(1.0, 2.0 * np.sqrt(d)), (np.abs(miss) / top)[i]).max(1)
    return out


def _lower_rest(f0, f1, below):
    """Error of a constant f below the first node: what this part contributes times the change of f over the first cell."""
    return np.abs(f0 - f1) / np.maximum(np.abs(f0), 1e-300) * np.abs(f0 * below)


def _upper_rest(law, there, km, kN):
    """Error of the power law above the last node kN: how far the law from km < kN on is from what is there, smaller by the usual (km/kN)^2."""
    return np.abs(law - there) * (km / kN) ** 2


class Estimate:
    """Error of ``weights(...) @ f`` for the same cells and other parameters of f, without further evaluations of f."""

    def __init__(self, x, edges, kernel="j0", tail_power=None, upper=None, local=None):
        x = np.atleast_1d(np.asarray(x, float))
        a, b = edges[:-1], edges[1:]
        self.a, self.b, self.local = a, b, local
        self.W, self.D, _m = _cells(x, a, b, kernel, upper)
        self.aW = np.abs(self.W)
        self.below = _below(x, edges[0], kernel)
        self.above, self.p = np.zeros(x.size), None
        if tail_power is not None and upper is None:
            self.p, self.above = tail_power, _above(x, edges[-1], kernel, tail_power)
            self.top = np.nonzero((a >= edges[-1] / 2.2) | (b == edges[-1]))[0]
            self.law = _above(x, a[self.top[0]], kernel, tail_power)

    def __call__(self, f, share=None):
        """The largest relative error over all x for the values ``f`` at the nodes. With ``share``: this error divided by ``share``, and the
        largest relative error of the polynomials in the range ``local``."""
        f = np.asarray(f, float)
        I = np.column_stack([f[j:f.size - DEGREE + j:DEGREE] for j in range(DEGREE + 1)])
        part = np.einsum("cxj,cj->cx", self.W, I)
        absolute = np.einsum("cxj,cj->cx", self.aW, np.abs(I))
        F = np.maximum(np.abs(part.sum(0) + f[0] * self.below + f[-1] * self.above), 0.01 * absolute.sum(0) + 1e-300)
        e = _reduced(np.einsum("cxj,cj->cx", self.D, I), absolute)
        rest = _lower_rest(f[0], f[DEGREE], self.below)
        if self.p is not None:
            i, km = self.top, self.a[self.top[0]]
            amp = (I[i] * (self.a[i, None] * (self.b[i] / self.a[i])[:, None] ** _U) ** self.p).mean() * km**-self.p
            rest = rest + _upper_rest(amp * self.law, part[i].sum(0) + f[-1] * self.above, km, self.b[-1])
        e = _total(e / F) + float((rest / F).max())
        if share is None:
            return e
        g = I * (self.a[:, None] * (self.b / self.a)[:, None] ** _U)
        return e / share, float(_local_error(self.a, self.b, g[:, None], self.local).max())


def choose(f, lo, hi, x=(0.0,), kernel="j0", per_decade=16, tolerance=1e-3, max_points=2000, upper=None, tail_power=4.0, extend=True,
           local=None):
    """``(edges, info)``: cells whose nodes suffice for the function ``f`` (vectorised; may return several functions as rows).

    Every integral at every ``x`` gets a relative error below ``tolerance`` as estimated, for each of the functions by itself. The first
    cells have ``per_decade`` nodes per decade between ``lo`` and ``hi``. ``extend``: the range grows below ``lo`` until f is constant
    there, and above ``hi`` (without ``upper``) until f follows the power law ``tail_power``, at most three decades beyond ``hi`` or beyond
    the plateau of f. ``local`` = (k1, k2, eps): in this range the polynomials also have to follow f itself, with the relative error eps
    in every cell. ``max_points``: largest number of nodes.
    ``info``: points, evaluations (of f), rounds, error (estimate), complete (False: f falls more slowly than the power law at the upper
    end), values (of f at the nodes)."""
    x = np.atleast_1d(np.asarray(x, float))
    up = None if upper is None else np.broadcast_to(np.asarray(upper, float), x.shape)
    count = [0]

    def values(k):
        """f k at k (..., ) -> (cells or points, functions, ...)."""
        count[0] += k.size
        v = np.atleast_2d(np.asarray(f(k.ravel()), float))
        return (v * k.ravel()).reshape((v.shape[0],) + k.shape).swapaxes(0, 1)

    def make(a, b, g=None):
        W, D, m0 = _cells(x, a, b, kernel, up)
        k = a[:, None] * (b / a)[:, None] ** _U
        c = {"a": a, "b": b, "k": k, "W": W / k[:, None, :], "D": D / k[:, None, :], "m0": m0,        # these act on f k
             "new": np.ones(a.size, bool)}
        c["g"] = values(k) if g is None else g(k)
        c["miss"] = np.zeros(c["g"].shape[:2])
        return c

    def join(*cs):
        return {q: np.concatenate([c[q] for c in cs]) for q in cs[0]}

    e = grid(lo, hi, per_decade)
    c = make(e[:-1], e[1:])
    info = {"complete": True}
    lowest, highest = lo * 1e-6, hi * 1e3
    base = (lo, hi)
    probed = up is not None or tail_power is None or not extend
    nf = c["g"].shape[1]
    for rounds in range(1, 100):
        if not np.all(np.isfinite(c["g"])):                    # the caller sees the values that are no numbers
            e = grid(*base, 4 * per_decade)
            return e, {"points": DEGREE * (e.size - 1) + 1, "evaluations": count[0], "rounds": rounds, "error": math.nan, "complete": True,
                       "values": np.asarray(f(nodes(e)), float)}
        nc = c["a"].size
        part = np.einsum("cxj,cmj->cmx", c["W"], c["g"])
        absolute = np.einsum("cxj,cmj->cmx", np.abs(c["W"]), np.abs(c["g"]))
        err = _reduced(np.einsum("cxj,cmj->cmx", c["D"], c["g"]), absolute)
        miss = c["miss"][:, :, None] * c["m0"][:, None, :]     # what the check has found
        err = np.where(np.abs(err) >= np.abs(miss), err, miss)
        i0, i1 = int(np.argmin(c["a"])), int(np.argmax(c["b"]))
        k0, kN = c["a"][i0], c["b"][i1]
        f0, fN = c["g"][i0, :, 0] / k0, c["g"][i1, :, -1] / kN
        below = _below(x, k0, kernel)
        above = np.zeros(x.size) if tail_power is None or up is not None else _above(x, kN, kernel, tail_power)
        F = part.sum(0) + f0[:, None] * below + fN[:, None] * above
        size = np.maximum(np.abs(F), 0.01 * absolute.sum(0))   # (f of both signs: the integral may vanish at some x)
        size = np.where(size > 0, size, np.inf)
        s = (err / size).reshape(nc, -1)
        total = _total(s)
        more, ends = [], 0.0
        if extend:                                             # lower end: constant?
            f1 = c["g"][i0, :, -1] / c["b"][i0]
            rest = float((_lower_rest(f0[:, None], f1[:, None], below) / size).max())
            if rest > 0.2 * tolerance and k0 > lowest:
                more.append(np.geomspace(k0 / 10, k0, max(round(per_decade / DEGREE), 3) + 1))
            else:
                ends += rest
        if extend and up is None and tail_power is not None:   # upper end: is the power law from half-way what is there?
            i = (c["a"] >= kN / 2.2) | (c["b"] == kN)
            km = c["a"][i].min()
            amp = (c["g"][i] * c["k"][i][:, None, :] ** (tail_power - 1)).mean(axis=(0, 2))
            law = (amp * km**-tail_power)[:, None] * _above(x, km, kernel, tail_power)
            rest = float((_upper_rest(law, part[i].sum(0) + fN[:, None] * above, km, kN) / size).max())
            if rest > 0.2 * tolerance:
                last = np.abs(c["g"][i] / c["k"][i][:, None, :]).mean(axis=(0, 2))
                if np.all(last > 0.3 * np.abs(f0)):            # still the plateau: the structure is much smaller
                    highest = min(kN * 1e3, hi * 1e8)
                if kN < highest:
                    more.append(np.geomspace(kN, kN * 10**0.5, max(round(per_decade / DEGREE / 2), 2) + 1))
                else:
                    info["complete"] = False
            else:
                ends += rest
        if info["complete"] is False:                          # the range as given at this end; the caller is told
            extend, info["complete"], probed = False, None, True
            e = grid(k0, base[1], per_decade)
            c = make(e[:-1], e[1:])
            continue
        points = DEGREE * nc + 1
        bad = np.zeros(nc, bool)
        if total > tolerance:                                  # halve the worst cells until the others may stay
            worst = np.abs(s).max(1)
            o = np.argsort(worst)
            v = s[o]
            rest = np.maximum.accumulate((np.abs(np.cumsum(v, 0)) + np.sqrt(np.cumsum(v * v, 0))).max(1))
            bad[o[min(int(np.searchsorted(rest, 0.5 * tolerance, side="right")), nc - 1):]] = True
        off = np.zeros(nc)
        if local is not None:
            off = _local_error(c["a"], c["b"], c["g"], local, c["miss"]) / local[2]
            bad |= off > 1
        room = (max_points - points) // DEGREE
        if bad.any() and room > 0:
            rank = np.maximum(np.abs(s).max(1) / tolerance, off)
            o = np.nonzero(bad)[0]
            o = o[np.argsort(-rank[o])][:room]
            a, b = c["a"][o], c["b"][o]
            mid = np.sqrt(a * b)
            old = c["g"][o]
            keep = np.ones(nc, bool)
            keep[o] = False

            def halves(k, old=old, n=o.size):                  # three of five values are known
                g = np.empty((2 * n, nf, DEGREE + 1))
                g[:n, :, ::2], g[n:, :, ::2] = old[:, :, :3], old[:, :, 2:]
                g[:, :, 1::2] = values(k[:, 1::2])
                return g

            c = join({q: v[keep] for q, v in c.items()}, make(np.concatenate([a, mid]), np.concatenate([mid, b]), halves))
        elif not more:
            i = np.nonzero(c["new"])[0]
            if i.size:                                         # one more value in every new cell
                g = np.empty((i.size, nf))
                k = c["a"][i] * (c["b"][i] / c["a"][i]) ** _CHECK
                for j, (_V, _d, check, _i) in _by_ratio(c["a"][i], c["b"][i]):
                    g[j] = c["g"][i[j]] @ check
                c["miss"][i] = 0.5 * (values(k[:, None])[:, :, 0] - g)
                c["new"][i] = False
                continue
            if not probed:                                     # another, much smaller structure beyond the range?
                probed = True
                k = kN * 10 ** (0.25 * np.arange(1, 9))
                g = values(k[:, None])[:, :, 0] * k[:, None]   # f k²
                law = np.abs(fN) * kN**tail_power * k[:, None] ** (2 - tail_power)
                over = np.where(np.abs(g) > 3 * law, np.abs(g), 0.0) * math.log(10) / 4
                found = (np.cumsum(over[::-1], 0)[::-1, :, None] / size).max((1, 2)) > 0.2 * tolerance
                if found.any():
                    end = k[np.nonzero(found)[0][-1]]
                    e = np.geomspace(kN, end, max(math.ceil(math.log10(end / kN) * per_decade / DEGREE), 2) + 1)
                    c = join(c, make(e[:-1], e[1:]))
                    continue
            break
        for e in more:
            c = join(c, make(e[:-1], e[1:]))
    o = np.argsort(c["a"])
    edges = np.append(c["a"][o], c["b"][o[-1]])
    if info["complete"] is None:
        info["complete"] = False
    error = max(total + ends, tolerance * float(off.max()))
    g = c["g"][o].swapaxes(0, 1)
    f = np.concatenate([g[:, :, :-1].reshape(nf, -1), g[:, -1, -1:]], axis=1) / nodes(edges)
    info.update(points=DEGREE * (edges.size - 1) + 1, evaluations=count[0], rounds=rounds, error=error, values=f[0] if nf == 1 else f)
    return edges, info
