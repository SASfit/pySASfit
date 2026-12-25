r"""Instrumental smearing.

Because the model intensity is quadratic in rho, smearing cannot be applied
to the amplitude.  A resolution object instead provides a fine q-grid q' and
a matrix R such that

    I_smeared(q_i) = sum_m R_im I(q'_m).

Then C_i = sum_m R_im c(q'_m) a(q'_m) a(q'_m)^T in Hansen's notation.
"""

from __future__ import annotations

import copy

import numpy as np

__all__ = ["NoResolution", "Resolution", "RicianResolution", "GaussianResolution", "PointResolution", "SlitResolution",
           "MatrixResolution", "smearing_matrix", "for_size", "dq_problem", "resolution_text"]


class NoResolution:
    """Point-like resolution (R = identity)."""

    def setup(self, q):
        q = np.asarray(q, float)
        return q, None


FWHM = 2.3548200450309493  # full width at half maximum of a Gaussian / its sigma

#: (largest 2 size sigma, Gauss-Hermite nodes): relative error below about 1e-3 in the minima of a sphere
_OWN_NODES = ((0.5, 3), (1.1, 5), (1.7, 7), (2.4, 9), (3.1, 11), (4.5, 15), (6.5, 21))
#: oscillations are resolved up to this q x size (at 600, a spread of the sizes of 1 % has washed them out long before);
#: it limits the number of nodes for data over many decades in q
_RESOLVED = 600.0


def smearing_matrix(q, sigma, kernel: str = "rician", size: float | None = None, nSigma: float = 4.0,
                    per_sigma: float = 2.5, min_nodes: int = 0):
    r"""(x, W) of a pinhole resolution with the standard deviation ``sigma`` at every ``q``: I(q) = W @ I_model(x).

    The nodes follow the width of the resolution. Points whose kernels overlap share them: ``per_sigma`` nodes per
    sigma of the narrowest kernel at each place and at most 1/size apart, because the form factor of a particle of
    the radius ``size`` oscillates with the period pi/size in q (up to q x size = 600). Points with a narrow kernel
    (SAXS, or points far apart) get nodes of their own instead, 3 to 21 Gauss-Hermite nodes, if that takes fewer in
    total. ``min_nodes`` sets a lower limit to the total number.

    ``nSigma`` is the range beyond the first and the last point in which the model is evaluated. Every row of ``W`` is
    normalised to 1. Points whose ``sigma`` is 0 (or no number) are not smeared.
    """
    Q, s = np.asarray(q, float), np.asarray(sigma, float)
    on = np.flatnonzero(np.isfinite(s) & (s > 1e-9 * Q))
    off = np.setdiff1d(np.arange(Q.size), on)
    blocks = [(Q[off], np.arange(off.size), off, np.ones(off.size))]  # nodes, and the entries of W: column, row, value
    dense = None
    if on.size:
        R = None if size is None else np.minimum(float(size), _RESOLVED / Q[on])
        m = _own_number(Q[on], s[on], R)
        shared = _share(Q[on], s[on], m, R, nSigma, per_sigma)
        i, j = on[shared], on[~shared]
        if j.size:
            m = m[~shared]
            if not i.size:
                m = np.maximum(m, int(np.ceil(min_nodes / j.size)))
            blocks.append(_own_nodes(Q[j], s[j], m, kernel, None if R is None else R[~shared], j,
                                     _range(Q[on], s[on], nSigma)))  # fmt: skip
        if i.size:
            x, dx = _shared_nodes(*(v[shared] for v in _spans(Q[on], s[on], R, nSigma, per_sigma)),
                                  min_nodes - sum(b[0].size for b in blocks))
            dense = i, x, _kernel(kernel, x[None, :], Q[i][:, None], s[i][:, None]) * dx[None, :]
    n = sum(b[0].size for b in blocks)
    W = np.zeros((Q.size, n + (dense[1].size if dense else 0)))
    k = 0
    for x, col, row, value in blocks:
        W[row, k + col] = value
        k += x.size
    if dense:
        W[dense[0], n:] = dense[2]
    x = np.concatenate([b[0] for b in blocks] + ([dense[1]] if dense else []))
    o = np.argsort(x, kind="stable")
    x, W = x[o], W[:, o]
    W /= W.sum(axis=1, keepdims=True)
    return x, W


def _kernel(kernel, x, q, s):
    """Kernel at the nodes ``x`` for the nominal ``q`` (not normalised)."""
    g = np.exp(-0.5 * ((x - q) / s) ** 2)
    if kernel == "gaussian":
        return np.where(x > 0, g, 0.0)
    from scipy.special import i0e

    return np.where(x > 0, x / s**2 * i0e(np.abs(x) * q / s**2) * g, 0.0)


def _own_number(Q, s, size):
    """Number of nodes that every point needs for a quadrature of its own (``size``: one value per point, or None)."""
    u = np.zeros(Q.size) if size is None else 2.0 * size * s  # phase of the form factor per sigma
    m = np.array([next((n for lim, n in _OWN_NODES if v <= lim), int(4.5 * v) + 1) for v in u])
    # a wide kernel is no Gaussian any more (Rician, cut at 0): more nodes
    return np.maximum(m, np.where(s > 0.15 * Q, 21, np.where(s > 0.05 * Q, 9, 5 if size is None else 3)))


def _range(Q, s, nSigma):
    """Range of q in which the model is evaluated."""
    return max(float(np.min(Q - nSigma * s)), 1e-3 * float(Q.min())), float(np.max(Q + nSigma * s))


def _own_nodes(Q, s, m, kernel, size, row, limits):
    """Block of nodes for :func:`smearing_matrix`: ``m`` nodes for every point."""
    fast = np.zeros(Q.size, bool) if size is None else 2.0 * size * s > _OWN_NODES[-1][0]
    xs, ws, rows = [], [], []
    for n, f in sorted(set(zip(m.tolist(), fast.tolist()))):
        if f:  # many oscillations within the kernel: equidistant nodes, exact for a Gaussian up to a phase of pi per node
            t = np.linspace(-4.5, 4.5, n)
            w = np.exp(-0.5 * t**2)
        else:
            t, w = np.polynomial.hermite_e.hermegauss(n)
        t, w = t[w > 1e-10 * w.max()], w[w > 1e-10 * w.max()]  # the outermost of many nodes have no weight
        i = np.flatnonzero((m == n) & (fast == f))
        x = Q[i, None] + s[i, None] * t[None, :]
        r = np.exp(0.5 * t[None, :] ** 2) * _kernel(kernel, x, Q[i, None], s[i, None])  # kernel / Gaussian
        keep = (x >= limits[0]) & (x <= limits[1])
        xs.append(x[keep])
        ws.append((w[None, :] * r)[keep])
        rows.append(np.repeat(row[i], t.size).reshape(keep.shape)[keep])
    x = np.concatenate(xs)
    return x, np.arange(x.size), np.concatenate(rows), np.concatenate(ws)


def _spans(Q, s, size, nSigma, per_sigma):
    """(lower end, upper end, largest distance of the nodes) of every kernel."""
    (lo, hi), n, h = _range(Q, s, nSigma), max(nSigma, 4.0), s / per_sigma
    return np.maximum(Q - n * s, lo), np.minimum(Q + n * s, hi), (h if size is None else np.minimum(h, 1.0 / size))


def _share(Q, s, m, size, nSigma, per_sigma):
    """Which points share their nodes, so that the total number is smallest; the others get ``m`` nodes of their own.

    The points join the shared grid one after the other, the widest kernel first."""
    lo, hi, h = _spans(Q, s, size, nSigma, per_sigma)
    e = np.unique(np.concatenate([lo, hi]))
    a, b, width = np.searchsorted(e, lo), np.searchsorted(e, hi), np.diff(e)
    d, total = np.zeros(width.size), np.empty(Q.size)  # density of the shared nodes
    order = np.argsort(-h, kind="stable")
    n, left = 1.0, float(m.sum())
    for k, i in enumerate(order):
        c = slice(a[i], b[i])
        n += float(np.dot(1.0 / h[i] - d[c], width[c]))
        d[c] = 1.0 / h[i]
        left -= m[i]
        total[k] = n + left
    shared = np.zeros(Q.size, bool)
    if total.min() < m.sum():
        shared[order[: int(np.argmin(total)) + 1]] = True
    return shared


def _shared_nodes(lo, hi, h, min_nodes):
    """(nodes, their weights in q) for points that share them; no nodes in the gaps between the kernels."""
    a = np.unique(np.concatenate([lo, hi, np.geomspace(lo.min(), hi.max(), 1000)]))
    d = np.empty(a.size)  # density of the nodes: that of the narrowest kernel at every place
    for k in range(0, a.size, 512):
        v = a[k : k + 512, None]
        d[k : k + 512] = np.where((v >= lo) & (v <= hi), 1.0 / h, 0.0).max(axis=1)
    o = np.argsort(lo)
    top = np.maximum.accumulate(hi[o])
    cut = np.flatnonzero(lo[o][1:] > top[:-1])  # gaps between the kernels
    parts = []
    for left, right in zip(np.concatenate([[lo.min()], lo[o][1:][cut]]), np.concatenate([top[:-1][cut], [top[-1]]])):
        i, j = np.searchsorted(a, left), np.searchsorted(a, right) + 1
        parts.append((a[i:j], np.concatenate([[0.0], np.cumsum(0.5 * (d[i + 1 : j] + d[i : j - 1]) * np.diff(a[i:j]))])))
    f = max(1.0, min_nodes / sum(F[-1] for _, F in parts))
    x = [_smooth_steps(np.interp(np.linspace(0.0, F[-1], max(int(np.ceil(f * F[-1])) + 1, 2)), F, v)) for v, F in parts]
    return np.concatenate(x), np.concatenate([np.gradient(v) for v in x])


def _smooth_steps(x, width=15):
    """The nodes ``x`` with a distance that changes gradually: the trapezoid rule is exact only then."""
    if x.size < 3 * width:
        return x
    u = np.log(np.diff(x))
    for _ in range(2):
        u = np.convolve(np.pad(u, width // 2, mode="edge"), np.full(width, 1.0 / width), mode="valid")
    y = np.concatenate([[0.0], np.cumsum(np.exp(u))])
    return x[0] + (x[-1] - x[0]) * y / y[-1]


def dq_problem(q, dq):
    """Why the values ``dq`` of a data file cannot be the resolution of its points ``q``, or "" if they can."""
    if dq is None:
        return "the data have no 4th column"
    q, d = np.asarray(q, float), np.asarray(dq, float)
    if not np.all(np.isfinite(d)) or np.any(d < 0):
        return "the 4th column has negative or missing values"
    if not np.any(d > 0):
        return "the 4th column is 0 (resolution not determined)"
    if np.mean(d > q) > 0.1:  # e.g. the fitted curve in a file with the columns q, I, sigma, I_fit
        return "the 4th column is larger than q at many points, so it is no resolution"
    return ""


def resolution_text(resolution, q=None):
    """Short description of a resolution object for the points ``q``, e.g. ``"sigma_q/q = 4 ... 55 %, median 6.3 %"``."""
    if resolution is None:
        return "none"
    if getattr(resolution, "q", None) is not None:
        q = resolution.q
    dq = getattr(resolution, "dq", None)
    if dq is None or (np.ndim(dq) and q is None):
        return repr(resolution) if type(resolution).__repr__ is not object.__repr__ else type(resolution).__name__
    if isinstance(resolution, PointResolution) and resolution.q is None:
        return f"sigma_q/q = {100.0 * float(resolution.sigma(1.0)):.3g} % (constant)"
    q = np.asarray(q, float)
    s = resolution.sigma(q) if hasattr(resolution, "sigma") else np.broadcast_to(dq, q.shape) / (FWHM if resolution.fwhm else 1.0)
    r = 100.0 * s / q
    return f"sigma_q/q = {r.min():.3g} ... {r.max():.3g} %, median {np.median(r):.3g} %"


def for_size(resolution, size):
    """``resolution`` for particles of the radius ``size``: a copy that knows it.

    The object itself comes back if it has no ``size`` (slit, matrix, None) or if one was given.
    """
    if resolution is None or getattr(resolution, "size", 0) is not None or not size:
        return resolution
    r = copy.copy(resolution)
    r.size = float(size)
    return r


class _Matrices:
    """The last smearing matrices of a resolution object: a fit and the drawing of a curve ask for the same points
    again and again."""

    _LIMIT = 64e6  # bytes; the last two are always kept
    _kept = ()
    size = None

    def _matrix(self, q, sigma, size, **options):
        """:func:`smearing_matrix` of the points ``q``, ``sigma`` for particles of the radius ``size`` (or None).

        Without a ``size`` of the object, the grid is made for particles 1.5 times as large as asked and serves until
        they are larger than that or 6 times smaller. So it does not change with every step of a fit."""
        fixed = self.size is not None or not size
        size = self.size if fixed else float(size)
        for e in self._kept:
            how, sz, known, sig, x, W = e
            if how == options and (sz == size if fixed else sz is not None and size <= sz <= 6.0 * size) and (
                np.array_equal(known, q) and np.array_equal(sig, sigma)
            ):
                if e is not self._kept[0]:
                    self._kept = (e, *(k for k in self._kept if k is not e))
                return x, W
        size = size if fixed else 1.5 * size
        x, W = smearing_matrix(q, sigma, size=size, **options)
        kept, total = [(options, size, q.copy(), np.array(sigma), x, W)], W.nbytes
        for e in self._kept:
            total += e[-1].nbytes
            if len(kept) < 2 or (total <= self._LIMIT and len(kept) < 12):
                kept.append(e)
        self._kept = tuple(kept)
        return x, W

    def __getstate__(self):  # without the matrices (copies, worker processes)
        return {k: v for k, v in self.__dict__.items() if k != "_kept"}


class Resolution(_Matrices):
    r"""Pinhole Q-resolution as a fixed linear operator (also used by pyOZsolver, so all tools smear identically).

    ``kernel="rician"`` (default) or ``"gaussian"``.

    Rician is the physically correct kernel: the instrument broadens Q
    isotropically in the two-dimensional detector plane and the data are then
    radially averaged, so the distribution of the magnitude ``|Q|`` about the
    nominal Q0 is

        P(Q|Q0) = (Q/s^2) exp(-(Q^2 + Q0^2)/2s^2) I0(Q Q0/s^2),

    evaluated as (Q/s^2) exp(-(Q-Q0)^2/2s^2) i0e(Q Q0/s^2) to avoid overflow.
    A Gaussian in Q is its Q0/s >> 1 limit; it is adequate for small dQ/Q but
    puts weight at Q < 0 for large dQ/Q (lowest-Q points). The factor Q makes
    the Rician weight vanish at the origin.

    Conventions:

    * ``dq`` is the kernel's SIGMA; ``fwhm=True`` converts a FWHM (/2.3548). A
      scalar (the same sigma at all points) or one value per data point.
    * The model is evaluated on a q grid that follows the width of the
      resolution (:func:`smearing_matrix`), from max(min(Q - nSigma dQ),
      1e-3 Q_min) to max(Q + nSigma dQ), or on nodes of its own for every point
      where that takes fewer. ``oversample``: about so many nodes per point at least.
    * ``size``: radius of the particles (or an upper limit), whose oscillations the
      grid must resolve as well. It matters where the resolution washes them
      out, size x dQ > 5; ``None`` = not known. The tools fill it in, a
      ``pysasfit.studio.ModelFunction`` takes it from its parameters (``setup(q, size)``).
    * dQ -> 0 reproduces the unsmeared curve; every row of the matrix sums to 1.
    * The background is NOT smeared (it is added after smearing, in the model).

    Until 2026-12-25 the grid was linear with ``oversample`` nodes per point (as in
    pyOZgui). For log-spaced data that is too coarse at low Q: spheres of R = 300
    with dq/q = 3 % came out up to 14 % wrong in the minima.
    """

    def __init__(self, dq, kernel: str = "rician", fwhm: bool = False, nSigma: float = 3.0, oversample: int = 3,
                 size: float | None = None):
        if kernel not in ("rician", "gaussian"):
            raise ValueError(f"kernel must be 'rician' or 'gaussian', got {kernel!r}")
        self.dq = dq
        self.kernel = kernel
        self.fwhm = bool(fwhm)
        self.nSigma = float(nSigma)
        self.oversample = int(oversample)
        self.size = None if size is None else float(size)

    def setup(self, q, size=None):
        """``(x, W)`` for the points ``q``; ``size``: radius of the particles, if the object does not know it."""
        Q = np.asarray(q, float)
        dQ = np.broadcast_to(np.asarray(self.dq, float), Q.shape).astype(float)
        if self.fwhm:
            dQ = dQ / FWHM
        self.Q = Q
        self.Qext, self.W = self._matrix(Q, dQ, size, kernel=self.kernel, nSigma=self.nSigma,
                                         min_nodes=self.oversample * Q.size)
        return self.Qext, self.W

    def __repr__(self):
        return (f"Resolution(kernel={self.kernel!r}, fwhm={self.fwhm}, nSigma={self.nSigma}, "
                f"oversample={self.oversample}, size={self.size})")


class RicianResolution(Resolution):
    """Rician pinhole resolution (default kernel); ``dq`` = sigma (or FWHM with ``fwhm=True``)."""

    def __init__(self, dq, fwhm: bool = False, nSigma: float = 3.0, oversample: int = 3, size: float | None = None):
        super().__init__(dq, "rician", fwhm, nSigma, oversample, size)


class GaussianResolution(Resolution):
    """Gaussian pinhole resolution (large-Q/dQ limit of the Rician), same operator otherwise."""

    def __init__(self, dq, fwhm: bool = False, nSigma: float = 3.0, oversample: int = 3, n_nodes=None,
                 size: float | None = None):
        super().__init__(dq, "gaussian", fwhm, nSigma, oversample, size)


class PointResolution(_Matrices):
    r"""Pinhole resolution of measured points, usable at any other q values as well.

    The same kernel and grid as :class:`Resolution` (:func:`smearing_matrix`). ``dq`` are the values at the points
    ``q`` (SIGMA; ``fwhm=True`` converts a FWHM); a scalar is the relative width dq/q. :meth:`setup` interpolates dq
    for other q values, so a model can also be drawn on a finer grid. ``size`` is a typical radius of the particles
    (see :class:`Resolution`). Points with dq = 0 are not smeared.
    """

    def __init__(self, dq, q=None, kernel: str = "rician", fwhm: bool = False, size: float | None = None,
                 per_sigma: float = 2.5, nSigma: float = 4.0):
        if kernel not in ("rician", "gaussian"):
            raise ValueError(f"kernel must be 'rician' or 'gaussian', got {kernel!r}")
        d = np.asarray(dq, float)
        if d.ndim == 0:
            if q is not None:
                raise ValueError("a scalar dq is the relative width dq/q: do not give q")
        elif q is None or np.shape(q) != d.shape:
            raise ValueError("an array dq needs the q values it belongs to (same length)")
        if not np.all(np.isfinite(d)) or np.any(d < 0):
            raise ValueError("dq must be finite and not negative")
        self.dq, self.kernel, self.fwhm = (float(d) if d.ndim == 0 else d), kernel, bool(fwhm)
        self.q = None if q is None else np.asarray(q, float)
        self.size = None if size is None else float(size)
        self.per_sigma, self.nSigma = float(per_sigma), float(nSigma)

    def sigma(self, q):
        """Standard deviation of the resolution at ``q``: the measured value at a measured point (the same q within
        1e-5, so that values from a text file match), otherwise interpolated. In the overlap of two detector settings
        neighbouring points have different dq; between the points their mean counts, so that a curve drawn there is
        smooth."""
        q = np.asarray(q, float)
        if self.q is None:
            s = self.dq * q
        elif np.array_equal(q, self.q):
            s = np.array(self.dq, float)
        else:
            o = np.argsort(self.q, kind="stable")
            qs, ds = self.q[o], self.dq[o]
            m = ds
            for _ in range(2):
                m = np.convolve(np.pad(m, 1, mode="edge"), [0.25, 0.5, 0.25], mode="valid")
            x = q.ravel()
            s = np.interp(x, qs, m)
            lo, n = np.searchsorted(qs, x * (1 - 1e-5), "left"), np.searchsorted(qs, x * (1 + 1e-5), "right")
            hit = np.flatnonzero(n > lo)
            if hit.size:  # measured points; the same q measured twice: the first one here is the first one there
                h = hit[np.argsort(x[hit], kind="stable")]
                nth = np.arange(h.size) - np.searchsorted(x[h], x[h] * (1 - 1e-5), "left")
                s[h] = ds[lo[h] + np.minimum(nth, n[h] - lo[h] - 1)]
            s = s.reshape(q.shape)
        return s / FWHM if self.fwhm else s

    def setup(self, q, size=None):
        """``(x, W)`` for the points ``q``; ``size``: radius of the particles, if the object does not know it."""
        Q = np.asarray(q, float)
        return self._matrix(Q, self.sigma(Q), size, kernel=self.kernel, nSigma=self.nSigma, per_sigma=self.per_sigma)

    def as_dict(self):
        """Everything needed to make it again (:meth:`from_dict`), as numbers and lists."""
        return {"dq": np.asarray(self.dq).tolist(), "q": None if self.q is None else self.q.tolist(), "kernel": self.kernel,
                "fwhm": self.fwhm, "size": self.size, "per_sigma": self.per_sigma, "nSigma": self.nSigma}  # fmt: skip

    @classmethod
    def from_dict(cls, d):
        return cls(**d)

    def __repr__(self):
        what = f"{self.dq:g} q" if self.q is None else f"{self.q.size} points"
        return f"PointResolution({what}, kernel={self.kernel!r}, fwhm={self.fwhm}, size={self.size})"


class SlitResolution:
    r"""Slit smearing with a Gaussian beam-length profile (Glatter 1977; Hansen 2016, sect. 3.1).

        I_m(q) = 2 \int_0^\infty P(t) I(sqrt(q^2 + t^2)) dt,
        P(t)   = exp(-t^2 / c^2) / (c sqrt(pi))      (2 \int_0^\infty P = 1)

    ``c`` is the profile width in q units.  The t-integral is done with
    Gauss-Hermite (half-range) quadrature.
    """

    def __init__(self, c: float, n_nodes: int = 16):
        self.c = float(c)
        self.n_nodes = int(n_nodes)

    def setup(self, q):
        q = np.asarray(q, float)
        x, w = np.polynomial.hermite.hermgauss(2 * self.n_nodes)
        sel = x > 0
        t = self.c * x[sel]
        wt = 2 * w[sel] / np.sqrt(np.pi)  # 2 * int_0^inf exp(-x^2)/sqrt(pi) f = sum wt f
        wt = wt / wt.sum()
        qf = np.sqrt(q[:, None] ** 2 + t[None, :] ** 2).ravel()
        R = np.zeros((q.size, qf.size))
        k = t.size
        for i in range(q.size):
            R[i, i * k : (i + 1) * k] = wt
        return qf, R


class MatrixResolution:
    """User supplied fine grid ``q_fine`` and smearing matrix ``R`` (len(q) x len(q_fine))."""

    def __init__(self, q_fine, R):
        self.q_fine = np.asarray(q_fine, float)
        self.R = np.asarray(R, float)

    def setup(self, q):
        if self.R.shape != (len(q), self.q_fine.size):
            raise ValueError("R has wrong shape")
        return self.q_fine, self.R
