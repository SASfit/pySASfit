r"""Hankel transforms of all pySASfit tools: strategies, settings, SESANS and multiple small-angle scattering (MSAS).

One set of strategies (:data:`METHODS`) with one set of settings (:func:`defaults`; pySASstudio, Settings → Integration… → Hankel
transform) serves every tool. For ∫_0^∞ f(k) J_n(k x) k dk with any integer order n use

* :func:`rule`: nodes and weights for a function that can be evaluated anywhere (models, splines),
* :func:`weights`: weights for a function that is known on given nodes (measured curves),
* :func:`on_grid`: several orders at once between a logarithmic grid and its reciprocal (two-dimensional patterns,
  :mod:`pysasfit.core.ms2d`).

``pysasfit.studio.hankel`` is the same module under its old name.

:class:`SESANSTransform` and :class:`MSASTransform` are the Python counterpart of the ``transform`` menu of SASfit
(``sasfit_old/sasfit.c``: ``Gztransform``, ``imMSAStransform``, ``integral_IQ_incl_Gztransform``):

===================  =========================================================================================
SASfit               here (:func:`make_transform`)
===================  =========================================================================================
``1``                ``None`` -- the scattering intensity I(Q)
``H{...}/2pi``       ``"sesans"`` -- G(δ) - G(0) = 1/(2π) ∫ I(Q) [J0(Qδ) - 1] Q dQ
``Exp(H{...}/2pi)``  ``"sesans_p"`` -- P/P0 = exp(λ² t [G(δ) - G(0)])  (λ = t = 1 gives SASfit's exp(G(δ) - G(0)))
``MSAS``             ``"msas"`` -- intensity with multiple small-angle scattering
===================  =========================================================================================

Units. SASfit functions carry none, so the user keeps them consistent (as in SASfit): with I(Q) in cm⁻¹ the sample
thickness ``thickness`` is in cm and the wavelength ``wavelength`` is in the reciprocal unit of Q (nm for Q in nm⁻¹,
Å for Q in Å⁻¹). G(δ) - G(0) then has the unit cm⁻¹ · [Q]² (Å⁻²cm⁻¹ for Q in Å⁻¹, the SasView / ``.ses`` convention)
and λ² t G is dimensionless.

SESANS (Rekveldt 1996; Andersson et al., J. Appl. Cryst. 41, 868 (2008)): the measured polarisation is
P(δ)/P0 = exp(λ² t [G(δ) - G(0)]), and G(0) λ² t = Σ t is the total small-angle scattering probability. A detector of
limited size ends both integrals at Q_max = 4π/λ sin(θ_max/2) (Kohlbrecher & Studer, J. Appl. Cryst. 50, 1395 (2017)); with
more than about 0.2 scatterings per neutron the multiply scattered intensity has to be cut instead (``multiple``).

MSAS (Schelten & Schmatz, J. Appl. Cryst. 13, 385 (1980); SASfit ``imMSAStransform``). With
φ(r) = λ² t G(r), τ = φ(0) = Σ t and k0 = 2π/λ, the scattered intensity of a slab of thickness t is

    I_MSAS(Q) = c · k0² / (2π t) ∫ [exp(φ(r)) - 1] J0(Q r) r dr,

c = exp(-τ) when the data are normalised to the incident beam (SASfit's MSAS) and c = 1 when they are normalised to
the measured transmission, which already contains the loss exp(-τ) by small-angle scattering (``norm``). The single-
scattering term is split off and evaluated directly,

    exp(φ) - 1 = φ + ψ,   ψ = exp(φ) - 1 - φ,   I_MSAS = c [ I(Q) + k0²/(2π t) ∫ ψ(r) J0(Q r) r dr ],

so that only the (smooth, fast decaying) multiple-scattering part goes through the numerical transforms.

Numerics of the default method ("filon"). I(Q) Q (or ψ(r) r) is a polynomial of degree 4 on every piece of a grid, and every piece
is integrated *exactly* against the Bessel function (:mod:`pysasfit.core.hankel_pieces`). This is a Filon-type rule: the oscillation of J0 needs
no sampling, only I(Q) itself must be resolved. SESANS uses J0 - 1 as one kernel, so that G(δ) - G(0) keeps its relative accuracy for
spin-echo lengths far below the size of the structure (the quasi-static limit), where the difference of two transforms loses it. Where I(Q)
needs points is decided by an adaptive search for the function itself, once for all output points; the result is a plain pair of
arrays (Q points, weights), so that every evaluation during a fit is one call of the model and one matrix product, which also runs in code
compiled with Numba or on a GPU. Below the first point I is constant (Guinier plateau); above the last one a power law I ∝ Q^-p
(default p = 4, Porod) completes G(0).

Functions known on given nodes only (measured curves, :func:`hankel_weights`) are taken as linear between the nodes, with the same exact
integrals: ∫J0 by Struve functions, ∫k J0 = k J1 / x; the orders n > 0 (angular harmonics of patterns) use the recurrences
∫J_(n+1) = ∫J_(n-1) - 2 J_n and ∫t J_n = 2 (n-1) ∫J_(n-1) - ∫t J_(n-2), and power series for small arguments.
"""

from __future__ import annotations

import math
from collections import OrderedDict

import numpy as np
from scipy import special

from . import hankel_pieces as pieces
from .hankel_pieces import _tail_j0, j0m1

__all__ = [
    "rule", "weights", "on_grid", "reciprocal", "near_zero", "hankel_weights", "log_grid", "fftlog_grid", "FFTLogPlan",
    "fast_lengths", "is_fast_length", "fftlog_matrix",
    "fftlog_weights", "qdht_weights", "METHODS", "SESANSTransform", "MSASTransform", "make_transform", "TRANSFORM_KINDS",
    "transform_label", "sphere_sesans", "DEFAULTS", "defaults", "set_defaults", "load_settings", "save_settings",
]  # fmt: skip

TRANSFORM_KINDS = ("none", "sesans", "sesans_p", "msas")
_LABELS = {
    "none": "1   I(Q)",
    "sesans": "H{…}/2π   SESANS  G(δ)−G(0)",
    "sesans_p": "Exp(λ²t·H{…}/2π)   SESANS  P/P0",
    "msas": "MSAS   multiple small-angle scattering",
}


def transform_label(kind):
    return _LABELS.get(kind or "none", str(kind))


# --------------------------------------------------------------------------- quadrature
def _int_j0(u):
    """∫_0^u J0(t) dt (u >= 0)."""
    return special.itj0y0(np.asarray(u, float))[0]


def _order(kernel):
    """Order n of a kernel: 0 for "j0" and "j0m1", otherwise the integer itself."""
    if kernel in ("j0", "j0m1"):
        return 0
    n = int(kernel)
    if n != kernel or n < 0:
        raise ValueError("kernel must be 'j0', 'j0m1' or an order n >= 0")
    return n


def _int_jn(u, n):
    """(∫_0^u J_n(t) dt, ∫_0^u t J_n(t) dt) for u >= 0."""
    u = np.asarray(u, float)
    J0, J1 = special.j0(u), special.j1(u)
    a, b = {0: _int_j0(u), 1: 1.0 - J0}, {0: u * J1}           # integrals of J and of t J
    b[1] = a[0] - u * J0
    if n < 2:
        return a[n], b[n]
    J = {0: J0, 1: J1}
    for m in range(1, n):
        J[m] = special.jv(m, u) if m > 1 else J1
        a[m + 1] = a[m - 1] - 2 * J[m]
        b[m + 1] = 2 * m * a[m] - b[m - 1]
    small = u < max(2.0, 0.5 * n)                              # power series: no cancellation
    if small.any():
        h = 0.5 * u[small]
        with np.errstate(divide="ignore"):
            t = np.where(h > 0, np.exp(n * np.log(np.where(h > 0, h, 1.0)) - special.gammaln(n + 1)), 0.0)
        p, q = np.zeros(h.shape), np.zeros(h.shape)
        for k in range(40):
            p += t * h * 2 / (2 * k + n + 1)
            q += t * h * h * 4 / (2 * k + n + 2)
            t = -t * h * h / ((k + 1) * (n + k + 1))
        a[n], b[n] = a[n].copy(), b[n].copy()
        a[n][small], b[n][small] = p, q
    return a[n], b[n]


def log_grid(lo, hi, per_decade):
    """Logarithmic grid from ``lo`` to ``hi`` with ``per_decade`` points per decade (at least 8 points)."""
    n = max(int(math.ceil(math.log10(hi / lo) * per_decade)) + 1, 8)
    return np.geomspace(lo, hi, n)


def hankel_weights(x, k, kernel="j0", tail_low=True, tail_power=None, k_upper=None):
    """Weights ``W`` with ``W @ f(k) ≈ ∫_0^∞ f(k) K(k x) k dk`` for all ``x`` (a matrix len(x) × len(k)), for f known on given nodes.

    ``kernel``: ``"j0"`` (K = J0), ``"j0m1"`` (K = J0 - 1, the SESANS kernel; finite also for f ∝ k^-p, 2 < p) or an
    integer order n (K = J_n). ``f(k) k`` is taken as linear between the nodes ``k`` (increasing, > 0) and each interval is
    integrated exactly. ``tail_low``: f(k) = f(k_0) (k/k_0)^n on [0, k_0]. ``tail_power`` = p > 2: f(k) = f(k_N) (k/k_N)^-p above the last node.
    ``k_upper`` (a number or one per x): the integral of that row ends there (instrument resolution / acceptance of
    SESANS). The limits should be nodes of ``k``: intervals above the limit are dropped, a row with a limit below the
    last node gets no power-law tail.
    """
    x = np.atleast_1d(np.asarray(x, float))
    k = np.asarray(k, float)
    X = x[:, None]
    a, b = k[:-1], k[1:]
    h = b - a
    with np.errstate(divide="ignore", invalid="ignore"):
        # A0 = ∫_a^b J0(kx) dk, A1 = ∫_a^b k J0(kx) dk
        n = _order(kernel)
        if n:
            IJ, TJ = _int_jn(k[None, :] * X, n)
            A0 = np.where(X > 0, (IJ[:, 1:] - IJ[:, :-1]) / X, 0.0)
            A1 = np.where(X > 0, (TJ[:, 1:] - TJ[:, :-1]) / X**2, 0.0)
        else:
            IJ = _int_j0(k[None, :] * X)
            KJ1 = k[None, :] * special.j1(k[None, :] * X)
            A0 = np.where(X > 0, (IJ[:, 1:] - IJ[:, :-1]) / X, h[None, :])
            A1 = np.where(X > 0, (KJ1[:, 1:] - KJ1[:, :-1]) / X, 0.5 * (b**2 - a**2)[None, :])
    # g(k) = f(k) k linear: ∫ g J0 = g_a (b A0 - A1)/h + g_b (A1 - a A0)/h
    wa = (b[None, :] * A0 - A1) / h[None, :]
    wb = (A1 - a[None, :] * A0) / h[None, :]
    if kernel == "j0m1":  # subtract ∫ g dk = h (g_a + g_b) / 2
        wa = wa - 0.5 * h[None, :]
        wb = wb - 0.5 * h[None, :]
        i, j = np.nonzero(X * b[None, :] < 5)                  # J0 - 1 is small here: from its power series
        M = pieces.moments(x[i], a[j], b[j], a[j], b[j], "j0m1", 1)
        wa[i, j], wb[i, j] = 0.5 * (M[:, 0] - M[:, 1]), 0.5 * (M[:, 0] + M[:, 1])
    clipped = np.zeros(x.size, bool)
    if k_upper is not None:
        up = np.broadcast_to(np.asarray(k_upper, float), x.shape)
        keep = b[None, :] <= up[:, None] * (1 + 1e-9)
        wa, wb = wa * keep, wb * keep
        clipped = up < k[-1] * (1 - 1e-9)
    W = np.zeros((x.size, k.size))
    W[:, :-1] += wa * a[None, :]  # the weights act on f, g = f k
    W[:, 1:] += wb * b[None, :]
    if tail_low:
        W[:, 0] += pieces._below(x, k[0], kernel)
    if tail_power is not None:
        W[:, -1] += np.where(clipped, 0.0, pieces._above(x, k[-1], kernel, float(tail_power)))
    return W


# --------------------------------------------------------------------------- FFTLog and QDHT (as in SASfit)
METHODS = ("filon", "fftlog", "qdht", "sasfit")
METHOD_LABELS = {
    "filon": "exact on polynomial pieces (default)",
    "fftlog": "FFTLog (Hamilton 2000)",
    "qdht": "QDHT (Guizar-Sicairos 2004)",
    "sasfit": "SASfit sasfit_hankel (strategy of the SASfit library tab)",
}


# Numerical settings of the transforms: defaults for every transform that does not set them itself. The explorer
# edits them in Settings → Integration… (tab "Hankel transform") and remembers them (paths setting "hankel");
# set_defaults() changes them for this session, load_settings()/save_settings() read and write the saved ones.
DEFAULTS = {
    "method": "filon",  # filon | fftlog | qdht | sasfit
    "tolerance": 1e-3, "max_points": 2000,  # filon: Q points chosen for the model (0: fixed logarithmic grid)
    "sesans_per_decade": 64, "sesans_q_min_factor": 1e-2, "sesans_q_max_factor": 60.0,
    "msas_per_decade": 48, "msas_r_per_decade": 192, "msas_q_min_factor": 1e-2, "msas_q_max_factor": 30.0,
    "msas_r_min_factor": 0.3, "msas_r_max_factor": 30.0,
    "tail_power": 4.0,  # Porod tail above the Q grid (0: none)
    "n_points": 2048,  # FFTLog / QDHT
    "fft_low": 1e-8, "sesans_fft_high": 1e3, "msas_fft_high": 1e5,  # wide: FFTLog rings at the ends of its grid
    "qdht_margin": 2.0, "qdht_r_factor": 10.0,
    "sasfit_source": "spline",  # sasfit_hankel: I(Q) from a cubic spline on the Q grid, or "direct" (model per point)
    "sasfit_r_per_decade": 32,  # sasfit_hankel MSAS: r points per decade (one adaptive transform each)
}  # fmt: skip
# former defaults, which were saved together with every other change: (version of the settings since when, values before)
_FORMER = ((2, {"fft_low": 1e-5, "msas_fft_high": 1e3}), (3, {"msas_r_per_decade": 384}))
_current = dict(DEFAULTS)
_loaded = False


def defaults():
    """The settings in use (saved ones on first use, then those of :func:`set_defaults`)."""
    global _loaded
    if not _loaded:
        _loaded = True
        try:
            _current.update(load_settings())
        except Exception:  # noqa: BLE001 -- no settings file: the built-in defaults
            pass
    return dict(_current)


def set_defaults(**settings):
    """Change the defaults for transforms made from now on (keys of :data:`DEFAULTS`); ``reset=True`` first
    restores the built-in values. Returns the settings in use."""
    defaults()
    if settings.pop("reset", False):
        _current.clear()
        _current.update(DEFAULTS)
    for k, v in settings.items():
        if k not in DEFAULTS:
            raise KeyError(f"unknown Hankel setting '{k}' (one of {', '.join(DEFAULTS)})")
        _current[k] = _check_value(k, v)
    return dict(_current)


def load_settings():
    """The saved settings (``paths.get_setting("hankel")``), built-in defaults for missing or bad entries. A default that has been changed
    since the settings were saved counts as missing."""
    from ..studio import paths

    out = dict(DEFAULTS)
    saved = paths.get_setting("hankel")
    if isinstance(saved, dict):
        old = {k: v for version, values in _FORMER if saved.get("version", 1) < version for k, v in values.items()}
        for k in DEFAULTS:
            if k in saved and not (k in old and saved[k] == old[k]):
                try:
                    out[k] = _check_value(k, saved[k])
                except (TypeError, ValueError):
                    pass
    return out


def save_settings(settings):
    """Remember the settings for later sessions and scripts."""
    from ..studio import paths

    paths.set_setting("hankel", {"version": _FORMER[-1][0], **{k: settings.get(k, DEFAULTS[k]) for k in DEFAULTS}})


def _check_value(key, v):
    if key == "method":
        return _check_method(v)
    if key == "sasfit_source":
        if v not in ("spline", "direct"):
            raise ValueError("sasfit_source must be 'spline' or 'direct'")
        return v
    return type(DEFAULTS[key])(v)


def _d(value, key):
    """``value`` or, if None, the current default ``key``."""
    if value is not None:
        return value
    v = defaults()[key]
    return None if key == "tail_power" and not v else v


def _check_method(method):
    method = (method or "filon").lower().replace("hankel_", "")
    if method not in METHODS:
        raise ValueError(f"method must be one of {', '.join(METHODS)}")
    return method


def fftlog_grid(klo, khi, n, mu=0.0, bias=0.0):
    """FFTLog grids: ``(k, r, dln, offset)`` -- n log-spaced k from klo to khi and the reciprocal r grid
    (k_c r_c = exp(offset), the low-ringing offset of :func:`scipy.fft.fhtoffset` for the order ``mu`` and the ``bias``)."""
    from scipy import fft

    n = int(n)
    dln = math.log(khi / klo) / (n - 1)
    jc = (n - 1) / 2
    kc = math.sqrt(klo * khi)
    j = np.arange(n) - jc
    offset = float(fft.fhtoffset(dln, mu=mu, bias=bias))
    return kc * np.exp(j * dln), math.exp(offset) / kc * np.exp(j * dln), dln, offset


def fast_lengths(n):
    """``(previous, next)`` FFT lengths around n that factor into 2, 3 and 5 only (n itself if it is one).
    FFTLog does a real FFT of length n, so these are much faster than e.g. 2047 = 23·89 (OZ solvers prefer 2^m - 1
    because their sine transform needs an FFT of length 2(n+1); FFTLog does not)."""
    from scipy import fft

    n = int(n)
    nxt = fft.next_fast_len(n, real=True)
    prev = n
    while prev > 1 and fft.next_fast_len(prev, real=True) != prev:
        prev -= 1
    return prev, nxt


def is_fast_length(n):
    return fast_lengths(n)[1] == int(n)


_PLANS = OrderedDict()
FFTLOG_J0M1 = -2.0                                             # bias that turns the kernel J0 into J0 - 1


class FFTLogPlan:
    """The FFTLog transform of one grid and order, precomputed once: ``(T @ a)[j] = ∫ a(k) J_mu(k x_j) x_j dk``.

    FFTLog is a circular convolution in ln k: T[j, i] = c[(i + j) mod n], so the n numbers c (the transform of a unit
    vector) define it completely. The plan keeps their spectrum; :meth:`apply` is then two real FFTs of length n
    (no matrix), and :meth:`matrix` builds T from c by indexing (no FFTs). Plans are shared between transforms with
    the same grid. A length n that is not a fast FFT length is used as given; a warning names the nearest fast ones.

    ``bias`` q: power law (k x)^q taken out before the convolution, T[j, i] = c[(i + j) mod n] (k_i x_j)^-q. With q = -2 and mu = 0 the
    kernel is J0 - 1 instead of J0 (the Mellin transforms of both are one analytic function), with full relative accuracy for small x."""

    def __init__(self, n, dln, offset, mu=0.0, bias=0.0):
        from scipy import fft

        self.n, self.dln, self.offset, self.mu, self.bias = int(n), float(dln), float(offset), float(mu), float(bias)
        if not is_fast_length(self.n):
            import warnings

            prev, nxt = fast_lengths(self.n)
            warnings.warn(f"FFTLog: N = {self.n} is a slow FFT length; nearest fast lengths {prev} and {nxt}",
                          stacklevel=3)
        e0 = np.zeros(self.n)
        e0[0] = 1.0
        self.c = fft.fht(e0, self.dln, mu=self.mu, offset=self.offset, bias=self.bias)  # T[j, 0] = c[j] (k_0 x_j)^-bias
        if bias:
            self.c = self.c * np.exp(self.bias * (self.offset + (np.arange(self.n) - (self.n - 1)) * self.dln))
        self.C = fft.rfft(self.c)

    @classmethod
    def get(cls, n, dln, offset, mu=0.0, bias=0.0):
        key = (int(n), round(float(dln), 15), round(float(offset), 15), float(mu), float(bias))
        if key in _PLANS:
            _PLANS.move_to_end(key)
            return _PLANS[key]
        plan = _PLANS[key] = cls(n, dln, offset, mu, bias)
        while len(_PLANS) > 80:                                # two kB per 100 points; a pattern needs one for every order
            _PLANS.popitem(last=False)
        return plan

    def apply(self, a):
        """T @ a (a: one vector, or several in the last axis) by FFT; with a bias: the convolution alone."""
        from scipy import fft

        a = np.asarray(a, float)
        ar = np.roll(a[..., ::-1], 1, axis=-1)  # a[-i mod n]
        return fft.irfft(self.C * fft.rfft(ar, axis=-1), self.n, axis=-1)

    def matrix(self):
        i = np.arange(self.n)
        return self.c[(i[None, :] + i[:, None]) % self.n]


def fftlog_matrix(n, dln, offset, mu=0.0):
    """T with ``(T @ a)[i] = ∫ a(k) J_mu(k x_i) x_i dk`` for a on an FFTLog grid, built from the precomputed plan."""
    return FFTLogPlan.get(n, dln, offset, mu).matrix()


def fftlog_weights(x, k, r, dln, offset, kernel="j0", T=None):
    """``W @ f(k) ≈ ∫ f(k) K(k x) k dk`` by FFTLog onto the grid r, then cubic interpolation in ln r to x. ``kernel="j0m1"`` needs the
    grids of ``fftlog_grid(..., bias=FFTLOG_J0M1)``. Only the rows of the FFTLog matrix next to each x are formed (from the plan's
    kernel, T[j, i] = c[(i + j) mod n] (k_i r_j)^-bias)."""
    x = np.asarray(x, float)
    n = k.size
    bias = FFTLOG_J0M1 if kernel == "j0m1" else 0.0
    c = FFTLogPlan.get(n, dln, offset, _order(kernel), bias).c
    M = _interp_matrix(r, x, "FFTLog", cubic=True)  # four neighbours per row
    W = np.zeros((x.size, n))
    i = np.arange(n)
    for row in range(x.size):
        for j in np.nonzero(M[row])[0]:
            W[row] += M[row, j] * c[(i + j) % n] * r[j] ** (-bias - 1)  # F(r_j) = (T @ (f k))_j / r_j
    W *= k ** (1 - bias)
    if np.any(x == 0) and kernel == "j0":
        W[x == 0] = _trapz_ln(k) * k**2  # ∫ f k dk = ∫ f k² d ln k
    return W


def _trapz_ln(k):
    lk = np.log(k)
    w = np.zeros(k.size)
    w[:-1] += 0.5 * np.diff(lk)
    w[1:] += 0.5 * np.diff(lk)
    return w


def _interp_matrix(nodes, x, what, cubic=False):
    """Interpolation in ln(node) from increasing ``nodes`` to ``x`` (x = 0 rows are left zero): linear, or with ``cubic`` a
    polynomial through the four nodes around x (for the smooth results on the grids of FFTLog)."""
    x = np.asarray(x, float)
    M = np.zeros((x.size, nodes.size))
    ln = np.log(nodes)
    for i, xi in enumerate(x):
        if xi == 0:
            continue
        if xi < nodes[0] * (1 - 1e-9) or xi > nodes[-1] * (1 + 1e-9):
            raise ValueError(f"{what}: {xi:.4g} is outside the transform grid {nodes[0]:.4g} … {nodes[-1]:.4g}")
        j = int(np.clip(np.searchsorted(ln, math.log(xi)) - 1, 0, nodes.size - 2))
        if cubic:
            j = min(max(j - 1, 0), nodes.size - 4)
            u, v = math.log(xi), ln[j:j + 4]
            M[i, j:j + 4] = [math.prod((u - v[b]) / (v[a] - v[b]) for b in range(4) if b != a) for a in range(4)]
            continue
        t = (math.log(xi) - ln[j]) / (ln[j + 1] - ln[j])
        M[i, j], M[i, j + 1] = 1 - t, t
    return M


def _cell_fraction(k, upper, log=False):
    """Part of the cell of every node k (edges halfway between the nodes, in ln k for ``log``) below ``upper``
    (one row per limit): cutting a node sum at a limit between the nodes."""
    u = np.log(k) if log else k
    e = np.empty(k.size + 1)
    e[1:-1] = 0.5 * (u[1:] + u[:-1])
    e[0], e[-1] = u[0] - 0.5 * (u[1] - u[0]), u[-1] + 0.5 * (u[-1] - u[-2])
    lim = np.log(upper) if log else np.asarray(upper, float)
    return np.clip((lim[:, None] - e[None, :-1]) / (e[None, 1:] - e[None, :-1]), 0.0, 1.0)


def _interpolant(x, y, tail_power=None, zero_above=False):
    """f(t) for the adaptive SASfit strategies: cubic spline of y in ln x, constant below the first node, above the
    last node a power law t^-p (``tail_power``), zero (``zero_above``) or constant."""
    from scipy.interpolate import CubicSpline

    lx = np.log(x)
    cs = CubicSpline(lx, np.asarray(y, float))
    x0, xn, y0, yn = float(x[0]), float(x[-1]), float(y[0]), float(y[-1])
    c = cs.c
    brk = lx

    def f(t):
        if t <= x0:
            return y0
        if t >= xn:
            if zero_above:
                return 0.0
            return yn * (xn / t) ** tail_power if tail_power else yn
        u = math.log(t)
        i = min(max(int(np.searchsorted(brk, u)) - 1, 0), brk.size - 2)
        d = u - brk[i]
        return ((c[0, i] * d + c[1, i]) * d + c[2, i]) * d + c[3, i]

    return f


def _sasfit_library():
    from ..studio.library import get_library

    lib = get_library()
    if getattr(lib.core, "sasfit_hankel", None) is None:
        raise RuntimeError("this libsasfit has no sasfit_hankel")
    return lib


_ZEROS = {}


def bessel_zeros(n, order=0):
    """The first n + 1 zeros of J0 or J_order (cached)."""
    key = (n, order) if order else n
    if key not in _ZEROS:
        _ZEROS[key] = special.jn_zeros(order, n + 1)
    return _ZEROS[key]


def qdht_weights(x, X, n, kernel="j0"):
    """Quasi-discrete Hankel transform (Fourier-Bessel series): F(x) = ∫_0^K f(k) J0(kx) k dk for F supported on
    [0, X]. Nodes k_m = j_m / X (m = 1..n, K = j_(n+1) / X); returns ``(k, W)`` with ``W @ f(k) = F(x)``.
    The series is evaluated at x itself, no interpolation: W[i, m] = 2 J0(k_m x_i) / (X² J1(j_m)²). For an integer
    ``kernel`` the same with J_n, its zeros and J_(n+1)."""
    order = _order(kernel)
    j = bessel_zeros(int(n), order)
    jm = j[:-1]
    k = jm / X
    x = np.atleast_1d(np.asarray(x, float))
    if np.any(x > X * (1 + 1e-9)):
        raise ValueError(f"QDHT: {x.max():.4g} lies beyond the support X = {X:.4g} (increase the margin)")
    c = 2.0 / (X**2 * (special.jv(order + 1, jm) if order else special.j1(jm)) ** 2)
    u = np.outer(x, k)
    K = special.jv(order, u) if order else j0m1(u) if kernel == "j0m1" else special.j0(u)
    return k, K * c[None, :]


# --------------------------------------------------------------------------- one entry for every strategy
def _matrix_method(method):
    """Strategy for a weight matrix; the adaptive ones of libsasfit have none, the default method takes their place."""
    method = _check_method(_d(method, "method"))
    return "filon" if method == "sasfit" else method


def rule(x, lo, hi, kernel="j0", method=None, per_decade=None, n_points=None, tail_low=True, tail_power=None):
    """``(k, W)`` with ``W @ f(k) ≈ ∫_0^∞ f(k) K(k x) k dk`` for a function that can be evaluated at any k and matters between
    ``lo`` and ``hi``. The nodes k belong to the strategy ``method`` (None: the one of the settings; "sasfit" has no weights,
    "filon" is used then: :mod:`pysasfit.core.hankel_pieces` with ``per_decade`` nodes per decade). ``kernel`` as in :func:`hankel_weights`.

    f must go on outside lo ... hi (FFTLog has nodes there); for "filon" ``tail_low`` and ``tail_power`` complete it. QDHT takes the
    transform as zero beyond ``qdht_margin`` times the largest x."""
    x = np.atleast_1d(np.asarray(x, float))
    method = _matrix_method(method)
    if method == "filon":
        e = pieces.grid(lo, hi, _d(per_decade, "msas_r_per_decade"))
        return pieces.nodes(e), pieces.weights(x, e, kernel, tail_low, tail_power)
    n, pos = int(_d(n_points, "n_points")), x[x > 0]
    if method == "fftlog":
        k, r, dln, off = fftlog_grid(1e-3 * min(lo, 1 / pos.max()), 1e3 * max(hi, 1 / pos.min()), n, _order(kernel),
                                     FFTLOG_J0M1 if kernel == "j0m1" else 0.0)
        return k, fftlog_weights(x, k, r, dln, off, kernel)
    X = _d(None, "qdht_margin") * pos.max()
    if bessel_zeros(n, _order(kernel))[-1] / X < hi:
        import warnings

        warnings.warn(f"QDHT: {n} points reach only {bessel_zeros(n, _order(kernel))[-1] / X:.3g} of {hi:.3g}; more are needed",
                      stacklevel=2)
    return qdht_weights(x, X, n, kernel)


def weights(x, k, kernel="j0", tail_low=True, tail_power=None, method=None, n_points=None):
    """``W`` with ``W @ f(k) ≈ ∫_0^∞ f(k) K(k x) k dk`` for a function that is known on the nodes ``k`` only (a measured curve).

    "filon" (and "sasfit") use these nodes, :func:`hankel_weights`; FFTLog and QDHT interpolate f linearly in ln k to their own nodes."""
    k = np.asarray(k, float)
    method = _matrix_method(method)
    if method == "filon":
        return hankel_weights(x, k, kernel, tail_low, tail_power)
    kk, W = rule(x, k[0], (30.0 if tail_power else 1.0) * k[-1], kernel, method, None, n_points)
    n = _order(kernel)
    R = np.zeros((kk.size, k.size))
    lo, hi = kk < k[0], kk > k[-1]
    if tail_low:
        R[lo, 0] = (kk[lo] / k[0]) ** n
    if tail_power is not None:
        R[hi, -1] = (kk[hi] / k[-1]) ** -float(tail_power)
    mid = ~(lo | hi)
    R[mid] = _interp_matrix(k, kk[mid], "Hankel transform")
    return W @ R


_GRIDS = OrderedDict()


def reciprocal(k):
    """Grid r of :func:`on_grid` for the logarithmic grid ``k``: about 1/k in increasing order, with the low-ringing offset of FFTLog
    for order 0, which is close to that of the other even orders. The reciprocal of r is k again."""
    from scipy import fft

    k = np.asarray(k, float)
    return math.exp(float(fft.fhtoffset(math.log(k[-1] / k[0]) / (k.size - 1), mu=0.0))) / k[::-1]


def near_zero(r, F, F0, r_near):
    """``F(r)`` (r along the first axis) of an FFTLog transform with the values below ``r_near`` replaced by F(0) - const r^2. There, far
    below 1/(largest k of interest), F differs from ``F0`` by less than the error that FFTLog makes because it is periodic; this
    error would come back at large k in the inverse transform."""
    j = int(np.searchsorted(r, r_near))
    if 0 < j < r.size:
        F[:j] = F0 - (F0 - F[j]) * (r[:j] / r[j]).reshape((-1,) + (1,) * (F.ndim - 1)) ** 2
    return F


def on_grid(k, f, orders, method="fftlog"):
    """``(r, F)`` with ``F[i, j] = ∫_0^∞ f[i](k) J_n(k r_j) k dk``, n = orders[i], between the logarithmic grid ``k`` and its
    :func:`reciprocal` r; ``f`` real or complex, shape (len(orders), k.size).

    "fftlog" needs two FFTs per order and keeps its relative accuracy over many orders of magnitude of F; it is periodic in ln k, so
    f must be small at both ends of a grid that is much wider than the data. "filon" (weights per order, kept for the last two
    grids) is slower and meant for checks."""
    k, f = np.asarray(k, float), np.asarray(f)
    orders = [int(n) for n in orders]
    r = reciprocal(k)
    parts = (f.real, f.imag) if np.iscomplexobj(f) else (f,)
    if method == "fftlog":
        dln = math.log(k[-1] / k[0]) / (k.size - 1)
        plans = [FFTLogPlan.get(k.size, dln, math.log(k[0] * r[-1]), n) for n in orders]
        out = [np.array([p.apply(a) for p, a in zip(plans, g * k)]) / r for g in parts]
    elif method == "filon":
        key = (k[0], k[-1], k.size)
        table = _GRIDS.setdefault(key, {})
        _GRIDS.move_to_end(key)
        while len(_GRIDS) > 2:
            _GRIDS.popitem(last=False)
        for n in orders:
            if n not in table:
                table[n] = hankel_weights(r, k, n)
        out = [np.array([table[n] @ a for n, a in zip(orders, g)]) for g in parts]
    else:
        raise ValueError("on_grid: method must be 'fftlog' or 'filon'")
    return r, (out[0] + 1j * out[1] if len(out) == 2 else out[0])


class _Cache:
    """A few weight matrices, keyed by the output points and the grid settings."""

    def __init__(self, size=8):
        self.size = size
        self.d = OrderedDict()

    def put(self, key, v):
        self.d.pop(key, None)
        return self.get(key, lambda: v)

    def get(self, key, make):
        if key in self.d:
            self.d.move_to_end(key)
            return self.d[key]
        v = make()
        self.d[key] = v
        while len(self.d) > self.size:
            self.d.popitem(last=False)
        return v


def _particles(model, q):
    """Scattering of the particles of a ModelFunction (no background, no resolution)."""
    return np.asarray(model.particles(q), dtype=float)


def _continued(k, i0, i1, I, tail_power):
    """I on the whole grid ``k`` from its values on k[i0:i1]: constant below, a power law (None: 0) above. The wide grids of FFTLog reach
    values of Q at which many form factors are slow or not accurate."""
    out = np.empty(k.size)
    out[i0:i1], out[:i0] = I, I[0]
    out[i1:] = I[-1] * (k[i1 - 1] / k[i1:]) ** tail_power if tail_power else 0.0
    return out


class _Chosen:
    """Q points in use for one set of output points: edges of the cells, nodes ``k``, weights, and the error estimate for other functions."""

    def __init__(self, edges, weights, estimate=None, info=None):
        self.edges, self.k, self.weights, self.estimate = edges, pieces.nodes(edges), weights, estimate
        self.info = info or {"points": self.k.size, "error": math.nan, "complete": True}
        self.first = self.info["error"]                        # estimate for the function for which they were chosen

    def fits(self, I, tolerance):
        """False if the function with the values ``I`` at the nodes needs other points."""
        if self.estimate is None:
            return True
        self.info["error"] = e = self.estimate(I)
        return e <= 3 * max(tolerance, self.first) or not np.isfinite(e)

    def check(self, what):
        import warnings

        if self.info["error"] > 0.01:
            warnings.warn(f"{what}: {self.info['points']} Q points do not resolve I(Q), estimated error {100 * self.info['error']:.2g} %; "
                          "more points: Settings → Integration… → Hankel transform", stacklevel=4)
        if not self.info["complete"]:
            warnings.warn(f"{what}: I(Q) falls more slowly than the power law assumed above the Q range, so the total scattering "
                          "G(0) depends on where the range ends (SESANS: set Q_max or θ_max of the detector)", stacklevel=4)


# --------------------------------------------------------------------------- SESANS
class SESANSTransform:
    """SESANS: G(δ) - G(0) (``observable="G"``, SASfit ``H{...}/2pi``) or P/P0 = exp(λ² t [G(δ) - G(0)])
    (``observable="P"``, SASfit ``Exp(H{...}/2pi)``) at the spin-echo lengths δ given instead of q.

    ``thickness`` t (cm for I in cm⁻¹) and ``wavelength`` λ (unit of δ) are needed for P/P0 only; ``wavelength`` may be
    an array with one value per spin-echo length ``wavelength_delta`` (time-of-flight SESANS), interpolated in log δ.
    Resolution: SESANS measures only neutrons scattered up to the acceptance of the instrument, so both Q integrals
    (of J0 and of the 1 in J0 - 1) end at Q_max (Kohlbrecher & Studer, J. Appl. Cryst. 50 (2017) 1395) -- SASfit takes
    the resolution column for it. ``q_accept`` is Q_max: a number, or one value per spin-echo length ``accept_delta``
    (default ``wavelength_delta``), interpolated in log δ. ``theta_max`` (rad, e.g. Theta_zmax of a ``.ses`` file) gives
    Q_max = 4π/λ(δ) sin(θ_max/2) instead, which varies with δ in time-of-flight SESANS. The cut is exact, also between two nodes.
    ``multiple``: the truncated transform in the exponent holds for weak scattering; with this option the multiply
    scattered intensity is truncated, together with the direct beam (Kusmin et al., Nucl. Instrum. Methods A 856 (2017)
    119, eq. C.24; :func:`pysasfit.core.ms2d.sesans_missed`). It needs ``thickness`` and ``wavelength`` also for G, and
    G is no longer linear in I. ``theta_max_y``: largest angle across the spin-echo length for a rectangular detector
    (only with ``multiple``; without it the detector is round).
    Q points of the default method: :func:`g_from` chooses them for the function I(Q), once for all spin-echo lengths, so that G(δ) - G(0) has
    a relative error below ``tolerance`` at every δ, also where δ is much smaller than the structure (:func:`pysasfit.core.hankel_pieces.choose`;
    at most ``max_points``). They are kept and chosen again only if the error estimate for another I(Q) exceeds three times the
    tolerance; never while ``hold`` is set (fits: a change of the points between two evaluations would spoil the derivatives).
    ``info``: number of points and estimated error. The search starts between ``q_min_factor`` / δ_max and ``q_max_factor`` / δ_min (or
    stays in ``q_range``) with a quarter of ``per_decade`` points per decade. ``tolerance`` = 0, or :func:`weights` without a function: a fixed
    logarithmic grid with ``per_decade`` points per decade. Above the grid a Porod tail (``tail_power``, None = off) completes G(0).
    The model background is an offset added to G(δ) - G(0) (zero in an ideal measurement); the power-law term of the
    background is not used.
    """

    def __init__(self, observable="G", thickness=1.0, wavelength=1.0, wavelength_delta=None, q_accept=None,
                 per_decade=None, q_min_factor=None, q_max_factor=None, q_range=None, tail_power=None, theta_max=None,
                 accept_delta=None, method=None, n_points=None, fft_range=None, qdht_margin=None,
                 sasfit_source=None, multiple=False, theta_max_y=None, tolerance=None, max_points=None):  # fmt: skip
        # None: the defaults of Settings → Integration… → Hankel transform (see DEFAULTS, set_defaults)
        self.sasfit_source = _check_value("sasfit_source", _d(sasfit_source, "sasfit_source"))
        per_decade, q_min_factor = _d(per_decade, "sesans_per_decade"), _d(q_min_factor, "sesans_q_min_factor")
        q_max_factor, method, n_points = _d(q_max_factor, "sesans_q_max_factor"), _d(method, "method"), _d(n_points, "n_points")
        tail_power = _d(tail_power, "tail_power") if tail_power is not False else None
        fft_range = fft_range or (_d(None, "fft_low"), _d(None, "sesans_fft_high"))
        qdht_margin = _d(qdht_margin, "qdht_margin")
        if observable not in ("G", "P"):
            raise ValueError("observable must be 'G' (G(δ)-G(0)) or 'P' (P/P0)")
        self.observable = observable
        self.thickness = float(thickness)
        self.wavelength = wavelength if np.ndim(wavelength) else float(wavelength)
        self.wavelength_delta = None if wavelength_delta is None else np.asarray(wavelength_delta, float)
        if q_accept is None or (np.ndim(q_accept) == 0 and not q_accept):
            self.q_accept = None
        else:
            self.q_accept = np.asarray(q_accept, float) if np.ndim(q_accept) else float(q_accept)
        self.accept_delta = None if accept_delta is None else np.asarray(accept_delta, float)
        self.theta_max = None if not theta_max else float(theta_max)
        self.theta_max_y = None if not theta_max_y else float(theta_max_y)
        self.multiple = bool(multiple)
        self.method = _check_method(method)
        self.n_points = int(n_points)
        self.fft_range = tuple(map(float, fft_range))
        self.qdht_margin = float(qdht_margin)
        self.per_decade = int(per_decade)
        self.q_min_factor = float(q_min_factor)
        self.q_max_factor = float(q_max_factor)
        self.q_range = None if q_range is None else tuple(map(float, q_range))
        self.tail_power = None if tail_power is None else float(tail_power)
        self.tolerance, self.max_points = float(_d(tolerance, "tolerance")), int(_d(max_points, "max_points"))
        self.hold, self.info = False, {}
        self._cache = _Cache(32)                               # one entry for every set of spin-echo lengths

    @property
    def kind(self):  # "sesans" or "sesans_p"
        return "sesans" if self.observable == "G" else "sesans_p"

    @property
    def linear(self):
        """G(δ) - G(0) is linear in I(Q) (variable projection works); P/P0 is not, nor is G with multiple scattering on a
        limited detector. With sasfit_hankel there is no weight matrix, so the model is treated as non-linear."""
        return self.observable == "G" and self.method != "sasfit" and not (self.multiple and self.limited)

    @property
    def limited(self):
        """The detector limits the scattering angles."""
        return self.theta_max is not None or self.q_accept is not None

    @property
    def adaptive(self):
        """The Q points are chosen for the function I(Q)."""
        return self.method == "filon" and self.tolerance > 0 and not (self.multiple and self.limited)

    def g_from(self, delta, intensity):
        """G(δ) - G(0) for the function ``intensity(k)`` (vectorised): weights @ I on the nodes, or libsasfit's
        adaptive ``sasfit_hankel`` (method "sasfit")."""
        delta = np.asarray(delta, float)
        if self.multiple and self.limited:
            return self._detected(delta, intensity)
        if self.method != "sasfit":
            k, W = self.weights(delta, intensity)
            I = np.asarray(intensity(k), float)
            if not self.accurate(delta, I):
                self.adapt(delta, intensity)
                k, W = self.weights(delta)
                I = np.asarray(intensity(k), float)
            G = W @ I
            if self.method == "qdht" and not self.hold and self.q_max(delta) is None:
                import warnings

                low = np.asarray(intensity(k[0] * 10.0 ** -np.arange(1, 7)), float)
                if np.any(np.abs(low - I[0]) > 0.05 * abs(I[0])):
                    warnings.warn(f"SESANS QDHT: the structure is larger than the support {self.qdht_margin:g} δ_max; use a larger support or "
                                  "the default method", stacklevel=2)
                if abs(I[-1]) * k[-1] ** 2 > 0.01 * 4 * np.pi * np.abs(G).max():
                    warnings.warn(f"SESANS QDHT: I(Q) goes on above the band limit {k[-1]:.3g}; use more points or the default method",
                                  stacklevel=2)
            return G
        lib = _sasfit_library()
        if self.sasfit_source == "direct":  # the model at every point the strategy asks for (as SASfit does)
            def f(t):
                return float(np.asarray(intensity(np.array([t])), float)[0])
        else:
            k, tail = self.grid(delta)
            f = _interpolant(k, intensity(k), tail, zero_above=tail is None)
        qmax = self.q_max(delta)
        if qmax is None:
            H = lib.hankel(f, np.abs(delta))
            H0 = lib.integrate(lambda t: t * f(t), 0.0, math.inf)
            G = (H - H0) / (2 * np.pi)
            if H0 > 0 and np.any((np.abs(G) < 1e-4 * H0 / (2 * np.pi)) | (G > 0)):
                import warnings

                warnings.warn("sasfit_hankel: G(δ) − G(0) is the small difference of two integrals for spin-echo lengths far below the size "
                              "of the structure; most strategies of SASfit are not accurate enough there", stacklevel=2)
            return G
        out = np.empty(delta.size)  # resolution: ∫_0^Q_max I (J0 - 1) Q dQ (SASfit's branch with Qres > 0)
        for i, (d, qm) in enumerate(zip(np.abs(delta), qmax)):
            out[i] = lib.integrate(lambda t, d=d: f(t) * t * float(j0m1(t * d)), 0.0, float(qm))
        return out / (2 * np.pi)

    def _detected(self, delta, intensity):
        """ln P/(λ² t) of the neutrons on the detector, however often they were scattered."""
        from . import ms2d

        d, lam, qm = np.abs(delta), self.lam(delta), self.q_max(delta)
        lo, hi = 0.01 / d.max(), max(1 / d[d > 0].min(), 3 * qm.max())
        k = ms2d.log_grid(lo, hi, self.n_points)
        i1 = int(np.searchsorted(k, self.q_max_factor * hi)) + 1
        I = _continued(k, 0, i1, np.asarray(intensity(k[:i1]), float), self.tail_power)
        theta = 2 * np.arcsin(np.minimum(lam * qm / (4 * np.pi), 1.0))
        across = np.full(d.size, np.nan if self.theta_max_y is None or self.theta_max is None else self.theta_max_y)
        P = ms2d.sesans_polarisation(k, I[:, None], d, 0.0, lam, self.thickness, np.column_stack([theta, across]))
        return np.log(np.maximum(P, 1e-300)) / (lam**2 * self.thickness)

    domain = "delta"

    @staticmethod
    def _per_point(values, ref, delta, what):
        values = np.asarray(values, float)
        if ref is not None and values.size == ref.size and np.array_equal(ref, delta):
            return values  # several settings can have the same spin-echo length at different wavelengths
        if ref is None or ref.size != values.size:
            if values.size == np.size(delta):
                return values
            raise ValueError(f"SESANS: {what} per point needs the spin-echo lengths it belongs to")
        o = np.argsort(ref)
        return np.interp(np.log(np.asarray(delta, float)), np.log(ref[o]), values[o])

    def q_max(self, delta):
        """Q_max (acceptance) at each spin-echo length, or None (no limit)."""
        delta = np.asarray(delta, float)
        if self.theta_max:
            return 4 * np.pi * math.sin(self.theta_max / 2) / self.lam(delta)
        if self.q_accept is None:
            return None
        if np.ndim(self.q_accept) == 0:
            return np.full(delta.shape, float(self.q_accept))
        ref = self.accept_delta if self.accept_delta is not None else self.wavelength_delta
        return self._per_point(self.q_accept, ref, delta, "q_accept")

    def _range(self, delta, qmax):
        """(lowest Q, highest Q, exponent of the tail) of the first grid."""
        d = np.abs(np.asarray(delta, float))
        d = d[np.isfinite(d) & (d > 0)]
        if d.size == 0 and (self.q_range is None or qmax is not None):
            raise ValueError("SESANS: no spin-echo length > 0")
        lo, hi = self.q_range if self.q_range is not None else (self.q_min_factor / d.max(), self.q_max_factor / d.min())
        if qmax is None:
            return lo, hi, self.tail_power
        hi = float(np.nanmax(qmax))                            # nothing is measured beyond the largest acceptance
        return min(lo, float(np.nanmin(qmax)) / 10), hi, None

    def _fixed(self, delta, qmax):
        """Edges of the fixed grid: ``per_decade`` points per decade, fewer in three more decades at small Q (the plateau of I(Q) of
        structures much larger than the spin-echo lengths)."""
        lo, hi, tail = self._range(delta, qmax)
        e = pieces.grid(lo, hi, self.per_decade)
        if self.q_range is None:
            e = np.concatenate([pieces.grid(1e-3 * lo, lo, min(self.per_decade, 16))[:-1], e])
        return e, tail

    def grid(self, delta, qmax=None):
        """(Q points, exponent of the tail) of the fixed grid."""
        e, tail = self._fixed(delta, self.q_max(delta) if qmax is None else qmax)
        return pieces.nodes(e), tail

    def _key(self, delta, qmax):
        return delta.tobytes(), None if qmax is None else np.asarray(qmax).tobytes()

    def adapt(self, delta, intensity):
        """Choose the Q points for the function I(Q) (vectorised; several functions as rows: G(δ) - G(0) of each gets the wanted
        accuracy). :func:`weights` returns them from now on."""
        delta = np.asarray(delta, float)
        if not self.adaptive:
            return
        qmax = self.q_max(delta)
        lo, hi, tail = self._range(delta, qmax)
        d = np.abs(delta)
        o = np.nonzero(np.isfinite(d) & (d > 0))[0]
        o = o[np.argsort(d[o], kind="stable")]                 # up to 60 of the spin-echo lengths represent all of them
        if o.size > 60:
            pick = o[np.unique(np.linspace(0, o.size - 1, 60).astype(int))]
            o = pick if qmax is None else np.unique(np.append(pick, o[[np.argmin(qmax[o]), np.argmax(qmax[o])]]))
        up = None if qmax is None else np.asarray(qmax)[o]
        edges, info = pieces.choose(intensity, lo, hi, d[o], "j0m1", max(self.per_decade / 4, 12), self.tolerance, self.max_points, up,
                                    tail, self.q_range is None)
        W = pieces.weights(d, edges, "j0m1", True, tail, qmax) / (2 * np.pi)
        info.pop("values")
        c = _Chosen(edges, W, pieces.Estimate(d[o], edges, "j0m1", tail, up), info)
        self._cache.put(self._key(delta, qmax), c)
        self.info = c.info
        c.check("SESANS")

    def accurate(self, delta, I):
        """False if the Q points in use are not good enough for the function with the values ``I`` there (never with ``hold``)."""
        if self.hold or not self.adaptive:
            return True
        c = self._cache.d.get(self._key(np.asarray(delta, float), self.q_max(delta)))
        return c is None or c.fits(np.asarray(I, float), self.tolerance)

    def weights(self, delta, intensity=None):
        """``(k, W)``: the Q points where I is needed and G(δ) - G(0) = W @ I(k) (cached). The default method uses the points that
        :func:`adapt` has chosen; it is called here if there are none yet and the function ``intensity(k)`` is given."""
        delta = np.asarray(delta, float)
        if self.method == "sasfit":
            raise ValueError("sasfit_hankel has no weight matrix (use g_from)")
        qmax = self.q_max(delta)
        key = self._key(delta, qmax)
        if self.method == "filon":
            if intensity is not None and self.adaptive and not self.hold and getattr(self._cache.d.get(key), "estimate", None) is None:
                self.adapt(delta, intensity)

            def fixed():
                e, tail = self._fixed(delta, qmax)
                return _Chosen(e, pieces.weights(np.abs(delta), e, "j0m1", True, tail, qmax) / (2 * np.pi))

            c = self._cache.get(key, fixed)
            self.info = c.info
            return c.k, c.weights
        k, W = self._cache.get(key, lambda: self._grid_weights(delta, np.abs(delta), "j0m1", qmax))
        self.info = {"points": k.size, "error": math.nan, "complete": True}
        return k, W

    def _grid_weights(self, delta, x, kernel, qmax):
        """FFTLog / QDHT weights (grid from the spin-echo lengths ``delta``, evaluated at ``x``)."""
        d = delta[np.isfinite(delta) & (delta > 0)]
        if d.size == 0:
            raise ValueError("SESANS: no spin-echo length > 0")
        if self.method == "fftlog":
            lo, hi = self.fft_range
            k, r, dln, off = fftlog_grid(lo / d.max(), hi / d.min(), self.n_points, bias=FFTLOG_J0M1 if kernel == "j0m1" else 0.0)
            W = fftlog_weights(x, k, r, dln, off, kernel) / (2 * np.pi)
        else:
            X = self.qdht_margin * d.max()
            k, W = qdht_weights(x, X, self.n_points, kernel)
            W = W / (2 * np.pi)
            if k[-1] * d.min() < 10:
                import warnings

                warnings.warn(f"SESANS QDHT: the Q grid ends at {k[-1]:.3g} = {k[-1] * d.min():.3g}/δ_min; more points "
                              "are needed for the smallest spin-echo lengths", stacklevel=2)
        if qmax is not None:  # resolution: I(Q) = 0 above Q_max of each row
            qm = np.asarray(qmax, float)
            qm = np.full(W.shape[0], float(qm)) if qm.ndim == 0 else qm
            W = W * _cell_fraction(k, qm, log=self.method == "fftlog")
        return k, W

    def lam(self, delta):
        """λ at the spin-echo lengths ``delta``."""
        if np.ndim(self.wavelength) == 0:
            return np.full(np.shape(delta), float(self.wavelength))
        return self._per_point(self.wavelength, self.wavelength_delta, delta, "wavelength")

    def g_of(self, delta, Ik):
        """G(δ) - G(0) from I on the grid of :meth:`weights`."""
        _k, W = self.weights(delta)
        return W @ Ik

    def finish(self, delta, G):
        """G(δ) - G(0) (+ offset) -> the observable."""
        if self.observable == "G":
            return G
        return np.exp(self.lam(delta) ** 2 * self.thickness * G)

    def evaluate(self, model, delta):
        delta = np.asarray(delta, dtype=float)
        bg = getattr(model, "background", 0.0)
        G = self.g_from(delta, lambda k: _particles(model, k)) + (float(bg) if np.isscalar(bg) and bg is not None else 0.0)
        return self.finish(delta, G)

    def parts(self, model, delta, intensities):
        """Linear transform of contribution intensities given on the grid (``observable="G"`` only)."""
        _k, W = self.weights(delta)
        return [W @ np.asarray(v, float) for v in intensities]

    def total_scattering(self, model, delta):
        """Σ t = λ² t G(0) (the scattering probability; λ at the largest δ)."""
        qm = self.q_max(np.atleast_1d(np.max(delta)))
        if self.method == "filon":
            delta = np.asarray(delta, float)
            k, _W = self.weights(delta, lambda k: _particles(model, k))
            edges = self._cache.d[self._key(delta, self.q_max(delta))].edges
            W0 = pieces.weights([0.0], edges, "j0", True, self._range(delta, qm)[2], None if qm is None else qm[:1]) / (2 * np.pi)
        else:
            k, W0 = self._grid_weights(np.asarray(delta, float), np.array([0.0]), "j0", None if qm is None else qm[:1])
        G0 = float(W0 @ _particles(model, k))
        lam = float(np.max(self.lam(np.atleast_1d(np.max(delta)))))
        return lam**2 * self.thickness * G0

    def settings(self):
        d = {"kind": self.kind, "thickness": self.thickness, "per_decade": self.per_decade,
             "q_min_factor": self.q_min_factor, "q_max_factor": self.q_max_factor, "tail_power": self.tail_power if self.tail_power is not None else False}  # fmt: skip
        d["wavelength"] = np.asarray(self.wavelength, float).tolist() if np.ndim(self.wavelength) else self.wavelength
        if self.wavelength_delta is not None:
            d["wavelength_delta"] = self.wavelength_delta.tolist()
        if self.q_accept is not None:
            d["q_accept"] = np.asarray(self.q_accept).tolist() if np.ndim(self.q_accept) else self.q_accept
        if self.accept_delta is not None:
            d["accept_delta"] = self.accept_delta.tolist()
        if self.theta_max:
            d["theta_max"] = self.theta_max
        if self.theta_max_y:
            d["theta_max_y"] = self.theta_max_y
        if self.multiple:
            d["multiple"] = True
        d.update(method=self.method, n_points=self.n_points, fft_range=list(self.fft_range), tolerance=self.tolerance,
                 max_points=self.max_points, qdht_margin=self.qdht_margin, sasfit_source=self.sasfit_source)  # fmt: skip
        if self.q_range:
            d["q_range"] = list(self.q_range)
        return d

    def __repr__(self):
        lam = "per point" if np.ndim(self.wavelength) else f"{self.wavelength:g}"
        return f"SESANSTransform(observable={self.observable!r}, thickness={self.thickness:g}, wavelength={lam})"


# --------------------------------------------------------------------------- MSAS
class MSASTransform:
    """Multiple small-angle scattering of a slab: the intensity I_MSAS(Q) (see the module docstring).

    ``thickness`` t (cm for I in cm⁻¹), ``wavelength`` λ (reciprocal unit of Q). ``norm``: ``"incident"`` (the data are
    normalised to the incident beam, factor exp(-Σt), as SASfit's MSAS) or ``"transmission"`` (normalised to the
    measured transmission, which contains exp(-Σt)). Q range: ``q_min_factor`` · Q_min ... ``q_max_factor`` · Q_max (or ``q_range``).
    The default method chooses the Q points for the function I(Q) given to :func:`weights` or :func:`adapt`: I(Q) itself is followed with the
    relative error ``tolerance`` between half the smallest and twice the largest q of the data, and Σt is ten times more accurate; at most
    ``max_points``. It starts with a quarter of ``per_decade`` points per decade; without a function, or with ``tolerance`` = 0, the grid is fixed with
    ``per_decade`` points per decade. ``hold`` and ``info`` as in :class:`SESANSTransform`. r grid: ``r_min_factor`` / k_max ... ``r_max_factor`` /
    k_min with ``r_per_decade`` points per decade (only exp(φ) is evaluated there).
    The background is added after the multiple-scattering transform.
    """

    kind = "msas"
    domain = "q"
    linear = False

    def __init__(self, thickness=0.1, wavelength=0.6, norm="incident", per_decade=None, r_per_decade=None,
                 q_min_factor=None, q_max_factor=None, q_range=None, r_min_factor=None, r_max_factor=None,
                 tail_power=None, method=None, n_points=None, fft_range=None, qdht_r_factor=None,
                 sasfit_r_per_decade=None, tolerance=None, max_points=None):  # fmt: skip
        # None: the defaults of Settings → Integration… → Hankel transform (see DEFAULTS, set_defaults)
        self.sasfit_r_per_decade = int(_d(sasfit_r_per_decade, "sasfit_r_per_decade"))
        per_decade, r_per_decade = _d(per_decade, "msas_per_decade"), _d(r_per_decade, "msas_r_per_decade")
        q_min_factor, q_max_factor = _d(q_min_factor, "msas_q_min_factor"), _d(q_max_factor, "msas_q_max_factor")
        r_min_factor, r_max_factor = _d(r_min_factor, "msas_r_min_factor"), _d(r_max_factor, "msas_r_max_factor")
        tail_power = _d(tail_power, "tail_power") if tail_power is not False else None
        method, n_points = _d(method, "method"), _d(n_points, "n_points")
        fft_range = fft_range or (_d(None, "fft_low"), _d(None, "msas_fft_high"))
        qdht_r_factor = _d(qdht_r_factor, "qdht_r_factor")
        if norm not in ("incident", "transmission"):
            raise ValueError("norm must be 'incident' (SASfit) or 'transmission'")
        self.thickness = float(thickness)
        self.wavelength = float(wavelength)
        self.norm = norm
        self.per_decade = int(per_decade)
        self.r_per_decade = int(r_per_decade)
        self.q_min_factor = float(q_min_factor)
        self.q_max_factor = float(q_max_factor)
        self.q_range = None if q_range is None else tuple(map(float, q_range))
        self.r_min_factor = float(r_min_factor)
        self.r_max_factor = float(r_max_factor)
        self.tail_power = None if tail_power is None else float(tail_power)
        self.method = _check_method(method)
        self.n_points = int(n_points)
        self.fft_range = tuple(map(float, fft_range))
        self.qdht_r_factor = float(qdht_r_factor)
        self.tolerance, self.max_points = float(_d(tolerance, "tolerance")), int(_d(max_points, "max_points"))
        self.hold, self.info = False, {}
        self._cache = _Cache(16)
        self.last_tau = None  # Σ t of the last evaluation

    def _range(self, q):
        q = np.asarray(q, float)
        qq = q[np.isfinite(q) & (q > 0)]
        if self.q_range is not None:
            return self.q_range
        if qq.size == 0:
            raise ValueError("MSAS: no q > 0")
        return self.q_min_factor * qq.min(), self.q_max_factor * qq.max()

    def grids(self, q):
        """(Q points, r points) of the fixed grids."""
        klo, khi = self._range(q)
        r = pieces.grid(self.r_min_factor / khi, self.r_max_factor / klo, self.r_per_decade)
        return pieces.nodes(pieces.grid(klo, khi, self.per_decade)), pieces.nodes(r)

    @property
    def adaptive(self):
        """The Q points are chosen for the function I(Q)."""
        return self.method == "filon" and self.tolerance > 0

    def _set(self, q, edges, estimate=None, info=None):
        """Weights for the cells ``edges`` of Q."""
        k0, kN = edges[0], edges[-1]
        e = pieces.grid(self.r_min_factor / kN, self.r_max_factor / k0, self.r_per_decade)
        r = pieces.nodes(e)
        Wkr = pieces.weights(np.concatenate([[0.0], r]), edges, "j0", True, self.tail_power) / (2 * np.pi)  # I(k) -> G(0), G(r)
        Wrq = pieces.weights(np.abs(q), e, "j0")  # ψ(r) -> ∫ ψ J0(Q r) r dr
        return self._cache.put(q.tobytes(), _Chosen(edges, (r, (Wkr, Wrq)), estimate, info))

    def adapt(self, q, intensity):
        """Choose the Q points for the function I(Q) (vectorised); :func:`weights` returns them from now on."""
        q = np.asarray(q, float)
        if not self.adaptive:
            return
        lo, hi = self._range(q)
        qq = q[np.isfinite(q) & (q > 0)]
        local = (0.5 * qq.min(), 2 * qq.max(), self.tolerance)
        share = 0.1                                            # of the tolerance for Σt
        for _ in range(2):
            edges, info = pieces.choose(intensity, lo, hi, (0.0,), "j0", max(self.per_decade / 4, 12), share * self.tolerance,
                                        self.max_points, None, self.tail_power, self.q_range is None, local)
            G0 = pieces.weights([0.0], edges, "j0", True, self.tail_power) @ info.pop("values") / (2 * np.pi)
            tau = self.wavelength**2 * self.thickness * float(np.abs(G0).max())
            if not 2 < tau < 100:                              # the error of Σt is multiplied by Σt in exp(Σt)
                break
            share = 0.1 / tau
        info["error"] /= share                                 # as a relative error of I(Q)
        error = pieces.Estimate([0.0], edges, "j0", self.tail_power, None, local)
        c = self._set(q, edges, lambda I: max(*error(I, share)), info)
        self.info = c.info
        c.check("MSAS")

    def accurate(self, q, I):
        """False if the Q points in use are not good enough for the function with the values ``I`` there (never with ``hold``)."""
        if self.hold or not self.adaptive:
            return True
        c = self._cache.d.get(np.asarray(q, float).tobytes())
        return c is None or c.fits(np.asarray(I, float), self.tolerance)

    def weights(self, q, intensity=None):
        """``(k, r, (Wkr, Wrq))``: I is needed at k; [G(0), G(r)] = Wkr @ I(k); ∫ψ J0(Qr) r dr = Wrq @ ψ(r). The default method
        uses the points that :func:`adapt` has chosen; it is called here if there are none yet and the function ``intensity(k)`` is given."""
        q = np.asarray(q, float)
        if self.method == "sasfit":  # I on the exact method's Q grid (spline), a coarser r grid
            k, r = self.grids(q)
            r = log_grid(r[0], r[-1], self.sasfit_r_per_decade)
            return k, r, ("sasfit",)
        if self.method != "filon":
            key = (self.method, q.tobytes(), self.n_points, self.fft_range, self.qdht_r_factor)
            k, r, w = self._cache.get(key, lambda: self._grid_weights(q))
            self.info = {"points": k.size, "error": math.nan, "complete": True}
            return k, r, w
        key = q.tobytes()
        if intensity is not None and self.adaptive and not self.hold and getattr(self._cache.d.get(key), "estimate", None) is None:
            self.adapt(q, intensity)
        if key not in self._cache.d:
            self._set(q, pieces.grid(*self._range(q), self.per_decade))
        c = self._cache.get(key, None)
        self.info = c.info
        return c.k, *c.weights

    def _grid_weights(self, q):
        qq = q[np.isfinite(q) & (q > 0)]
        if qq.size == 0:
            raise ValueError("MSAS: no q > 0")
        n = self.n_points
        if self.method == "fftlog":  # no matrices: the plan (kernel spectrum) and a sparse interpolation
            lo, hi = self.fft_range
            k, r, dln, off = fftlog_grid(lo * qq.min(), hi * qq.max(), n)
            plan = FFTLogPlan.get(n, dln, off)
            w0 = _trapz_ln(k) * k**2 / (2 * np.pi)  # G(0)
            interp = _interp_matrix(k, np.abs(q), "MSAS FFTLog", cubic=True)
            i0 = int(np.searchsorted(k, 1e-5 * qq.min()))  # the model is evaluated between these points only
            i1 = max(int(np.searchsorted(k, self.q_max_factor * qq.max())), i0 + 2)
            return k[i0:i1], r, ("fftlog", plan, w0, interp, 0.1 / qq.max(), k, i0, i1)
        X = self.qdht_r_factor / qq.min()  # support of G(r)
        K = bessel_zeros(n)[-1] / X  # band limit in Q
        if qq.max() > K:
            raise ValueError(f"MSAS QDHT: Q_max of the data {qq.max():.4g} is beyond the band limit {K:.4g}; "
                             "increase the number of points")
        if qq.max() > K / 3:
            import warnings

            warnings.warn(f"MSAS QDHT: the band limit {K:.3g} is less than 3 × Q_max of the data; more points are "
                          "needed for the largest q", stacklevel=2)
        rn = bessel_zeros(n)[:-1] / K
        k, Wf = qdht_weights(np.concatenate([[0.0], rn]), X, n, "j0")
        r, Wrq = qdht_weights(np.abs(q), K, n, "j0")
        return k, r, (Wf / (2 * np.pi), Wrq)

    def multiple(self, q, Ik, I_single):
        """I_MSAS at ``q`` from I on the k grid and the single scattering I(q) at ``q`` (no background)."""
        k, r, w = self.weights(q)
        lib = None
        if isinstance(w[0], str) and w[0] == "sasfit":  # libsasfit's adaptive strategy on a spline of I(Q)
            lib = _sasfit_library()
            fI = _interpolant(k, Ik, self.tail_power, zero_above=self.tail_power is None)
            G0 = lib.integrate(lambda t: t * fI(t), 0.0, math.inf)
            G = np.concatenate([[G0], lib.hankel(fI, r)]) / (2 * np.pi)
            Wrq = None
        elif isinstance(w[0], str):  # FFTLog: two FFTs of length n with the precomputed plan
            _tag, plan, w0, interp, r_near, k, i0, i1 = w
            Ik = _continued(k, i0, i1, np.asarray(Ik, float), self.tail_power)
            G0 = w0 @ Ik
            G = np.concatenate([[G0], near_zero(r, plan.apply(Ik * k) / r / (2 * np.pi), G0, r_near)])
            Wrq = None
        else:
            Wkr, Wrq = w
            G = Wkr @ Ik
        lt = self.wavelength**2 * self.thickness
        tau = lt * G[0]
        self.last_tau = float(tau)
        if not np.isfinite(tau) or tau > 100:
            raise ValueError(f"MSAS: Σt = λ²t·G(0) = {tau:.4g} is too large (check thickness, wavelength and the absolute "
                             "scale of I(Q))")
        if np.max(np.abs(I_single[-max(3, I_single.size // 10):])) < (1e-15 if Wrq is None else 1e-17) * np.max(np.abs(Ik)):
            import warnings

            warnings.warn("MSAS: the intensity at the largest q is so much smaller than at small q that rounding errors dominate the multiple "
                          "scattering there", stacklevel=2)
        phi = lt * G[1:]
        psi = np.expm1(phi) - phi
        if lib is not None:
            back = lib.hankel(_interpolant(r, psi, zero_above=True), np.abs(q))  # ∫ ψ J0(Qr) r dr
        elif Wrq is None:
            back = interp @ (plan.apply(psi * r) / k)  # ∫ ψ J0(Qr) r dr on the k grid, then to the q of the data
        else:
            back = Wrq @ psi
        Iq = I_single + 2 * np.pi / lt * back
        if self.norm == "incident":
            Iq = Iq * math.exp(-tau)
        return Iq

    def intensity_from(self, q, intensity):
        """I_MSAS at ``q`` for the single scattering ``intensity(q)`` (vectorised)."""
        q = np.asarray(q, float)
        k, _r, _w = self.weights(q, intensity)
        Ik = np.asarray(intensity(k), float)
        if not self.accurate(q, Ik):
            self.adapt(q, intensity)
            k, _r, _w = self.weights(q)
            Ik = np.asarray(intensity(k), float)
        return self.multiple(q, Ik, np.asarray(intensity(q), float))

    def evaluate_particles(self, model, q):
        return self.intensity_from(q, lambda k: _particles(model, k))

    def settings(self):
        d = {"kind": "msas", "thickness": self.thickness, "wavelength": self.wavelength, "norm": self.norm,
             "per_decade": self.per_decade, "r_per_decade": self.r_per_decade, "q_min_factor": self.q_min_factor,
             "q_max_factor": self.q_max_factor, "r_min_factor": self.r_min_factor, "r_max_factor": self.r_max_factor, "tail_power": self.tail_power if self.tail_power is not None else False}  # fmt: skip
        d.update(method=self.method, n_points=self.n_points, fft_range=list(self.fft_range), tolerance=self.tolerance,
                 max_points=self.max_points, qdht_r_factor=self.qdht_r_factor, sasfit_r_per_decade=self.sasfit_r_per_decade)  # fmt: skip
        if self.q_range:
            d["q_range"] = list(self.q_range)
        return d

    def __repr__(self):
        return f"MSASTransform(thickness={self.thickness:g}, wavelength={self.wavelength:g}, norm={self.norm!r})"


def make_transform(kind=None, **settings):
    """A transform from its kind (:data:`TRANSFORM_KINDS`, also the SASfit names) and settings; ``None`` for I(Q)."""
    if isinstance(kind, dict):
        settings, kind = {**kind, **settings}, kind.get("kind")
    settings = {k: v for k, v in settings.items() if k != "kind"}
    kind = {"1": "none", "H{...}/2pi": "sesans", "Exp(H{...}/2pi)": "sesans_p", "MSAS": "msas", None: "none",
            "": "none"}.get(kind, kind)  # fmt: skip
    if kind == "none":
        return None
    if kind in ("sesans", "sesans_p"):
        keep = ("thickness", "wavelength", "wavelength_delta", "q_accept", "per_decade", "q_min_factor", "q_max_factor",
                "q_range", "tail_power", "theta_max", "accept_delta", "method", "n_points", "fft_range", "qdht_margin",
                "sasfit_source", "multiple", "theta_max_y", "tolerance", "max_points")
        return SESANSTransform("G" if kind == "sesans" else "P", **{k: v for k, v in settings.items() if k in keep})
    if kind == "msas":
        keep = ("thickness", "wavelength", "norm", "per_decade", "r_per_decade", "q_min_factor", "q_max_factor", "q_range",
                "method", "n_points", "fft_range", "qdht_r_factor", "sasfit_r_per_decade",
                "r_min_factor", "r_max_factor", "tail_power", "tolerance", "max_points")  # fmt: skip
        return MSASTransform(**{k: v for k, v in settings.items() if k in keep})
    raise ValueError(f"unknown transform '{kind}' (one of {', '.join(TRANSFORM_KINDS)})")


# --------------------------------------------------------------------------- reference
def sphere_sesans(delta, R):
    """Normalised projected correlation function G(δ)/G(0) of a homogeneous sphere (Andersson et al. 2008)."""
    xi = np.asarray(delta, float) / (2 * R)
    out = np.zeros_like(xi)
    m = xi < 1
    x = xi[m]
    s = np.sqrt(1 - x**2)
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = np.where(x > 0, np.log(x / (1 + s)), 0.0)
    out[m] = s * (1 + x**2 / 2) + 2 * x**2 * (1 - x**2 / 4) * lg
    return out
