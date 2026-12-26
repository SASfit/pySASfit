"""Correction for multiple small-angle scattering (MSAS): single scattering from a measured curve.

With S(r) = lambda^2 t / (2 pi) int I_meas(q) J0(q r) q dq the Hankel transform of the measured scattering and
phi(r) that of the single scattering (tau = phi(0): mean number of scattering events), Schelten & Schmatz, J. Appl.
Cryst. 13 (1980) 385, give S = c [exp(phi) - 1]. The factor c depends on how the data were normalised:

* ``transmission``: divided by the measured transmission of the direct beam, which already contains the loss
  exp(-tau) by small-angle scattering: c = 1
* ``incident``: normalised to all neutrons that are not absorbed: c = exp(-tau) = 1 - S(0)

This can be inverted in closed form, phi = ln(1 + S/c). As in :class:`pysasfit.core.hankel.MSASTransform` the single scattering is
split off, so that only a smooth term passes the back transform:

    I = I_meas/c - 2 pi/(lambda^2 t) int psi(r) J0(q r) r dr,   psi = S/c - ln(1 + S/c)

Both transforms are FFTLog on the wide logarithmic grid of :mod:`pysasfit.core.ms2d`, whatever strategy the settings name: the
intensity of coarse pores falls by ten orders of magnitude and more, and only FFTLog keeps the smooth term right over such a range.

q in 1/nm, I in 1/cm (background subtracted), wavelength in nm, thickness in cm. Isotropic scattering only.
"""

from __future__ import annotations

import numpy as np

from ..core import ms2d

__all__ = ["single_scattering", "multiple_scattering_curve", "tau_from_measured", "NORMS"]

NORMS = {"transmission": "divided by the transmission of the direct beam",
         "incident": "per neutron that is not absorbed"}

N = 2048                                                       # points of the logarithmic grid


def tau_from_measured(S0, norm="transmission"):
    """tau from S(0) = lambda^2 t/(2 pi) int q I_meas dq; inf if S(0) >= 1 with ``incident`` (impossible)."""
    if norm not in NORMS:
        raise ValueError(f"normalisation must be one of {', '.join(NORMS)}")
    if norm == "transmission":
        return float(np.log1p(max(S0, 0)))
    return float(-np.log1p(-S0)) if S0 < 1 else np.inf


def _grid(q, y, porod_row, low, jacobian=False):
    """Logarithmic grid k, values and, with ``jacobian``, d(values)/d(y): log-log interpolation between the points, K/q^4 above them,
    below them the curve ``low`` = (q, I), a constant (None) or nothing ("unscattered")."""
    known = isinstance(low, tuple)
    k = ms2d.log_grid(low[0][0] if known else q[0], q[-1], N)
    below, above = k < q[0], k > q[-1]
    mid = ~(below | above)
    x = np.log(q)
    i = np.clip(np.searchsorted(q, k[mid], "right") - 1, 0, q.size - 2)
    w = (np.log(k[mid]) - x[i]) / (x[i + 1] - x[i])
    a, b = y[i], y[i + 1]
    pos = (a > 0) & (b > 0)
    m = (1 - w) * a + w * b
    m[pos] = np.exp((1 - w[pos]) * np.log(a[pos]) + w[pos] * np.log(b[pos]))
    v = np.zeros(k.size)
    v[mid], v[above] = m, porod_row @ y / k[above] ** 4
    if known:
        v[below] = ms2d.steep(k[below], low[0], low[1][:, None])[:, 0]
    elif low != "unscattered":
        v[below] = y[0]
    if not jacobian:
        return k, v, None
    E = np.zeros((k.size, q.size))
    n = np.flatnonzero(mid)
    E[n, i] += np.where(pos, (1 - w) * m / np.where(pos, a, 1), 1 - w)
    E[n, i + 1] += np.where(pos, w * m / np.where(pos, b, 1), w)
    E[above] = porod_row / k[above, None] ** 4
    if not known and low != "unscattered":
        E[below, 0] = 1.0
    return k, v, E


def _at(q, k, D):
    """Smooth functions D(k) (columns), which fall as q^-4 at large q, at the points ``q``."""
    x, y = np.log(k), D * k[:, None] ** 4
    i = np.clip(np.searchsorted(k, q) - 1, 0, k.size - 2)
    w = ((np.log(q) - x[i]) / (x[i + 1] - x[i]))[:, None]
    return ((1 - w) * y[i] + w * y[i + 1]) / q[:, None] ** 4


def _invert(q, y, k, v, lt, norm, E=None):
    _r, S, S0 = ms2d.isotropic(k, v[:, None])
    S, S0 = lt * S[:, 0], float(lt * S0[0])
    if norm == "incident":
        if S0 >= 0.98:
            raise ValueError(f"multiple scattering: {100 * S0:.0f} % of the neutrons would be scattered; with this "
                             "normalisation it must be well below 100 %: check thickness, wavelength and scale")
        c = 1 - S0
    else:
        c = 1.0
    u = S / c
    bad = float(np.mean(u < -0.5))
    u = np.maximum(u, -0.5)
    I = y / c - _at(q, k, ms2d.isotropic(k, (u - np.log1p(u))[:, None], True) / lt)[:, 0]
    J = None
    if E is not None:                                          # dS, dc = -dS(0) (incident), dpsi = u/(1 + u) du
        _r, dS, dS0 = ms2d.isotropic(k, E)
        dc = -lt * dS0 if norm == "incident" else np.zeros(q.size)
        du = lt * dS / c - np.outer(S / c**2, dc)
        J = np.eye(q.size) / c - np.outer(y / c**2, dc) - _at(q, k, ms2d.isotropic(k, (u / (1 + u))[:, None] * du, True) / lt)
    return I, float(np.log1p(S0 / c)), J, bad


def multiple_scattering_curve(q, k, I, wavelength, thickness, norm="transmission"):
    """I_meas(q) of a slab from its single scattering ``I`` on the nodes ``k`` (I ~ q^-4 above them, constant below);
    returns (I_meas, tau)."""
    q, k, I = (np.asarray(v, float) for v in (q, k, I))
    lt = wavelength**2 * thickness
    g = ms2d.log_grid(k[0], max(k[-1], q.max()), N)
    if np.all(I > 0):
        v = np.exp(np.interp(np.log(g), np.log(k), np.log(I)))
    else:
        v = np.interp(np.log(g), np.log(k), I)
    v = np.where(g > k[-1], I[-1] * (k[-1] / g) ** 4, v)
    _r, F, F0 = ms2d.isotropic(g, v[:, None])
    phi, tau = lt * F, float(lt * F0[0])
    y = np.interp(np.log(q), np.log(g), v) + _at(q, g, ms2d.isotropic(g, np.expm1(phi) - phi, True) / lt)[:, 0]
    return (y * np.exp(-tau) if norm == "incident" else y), tau


def single_scattering(q, y, wavelength, thickness, norm="transmission", porod_row=None, low=None, max_iter=60):
    """Single scattering at the measured points: (I, tau, J, info) with J = dI/dy for the error propagation.

    ``y``: measured curve without background. ``porod_row``: weights with K = porod_row @ y of the Porod law above the
    last point (None: K from the last point). ``low`` = (q_low, I_low): known *single* scattering below the first point,
    e.g. from SESANS, where a function of the current solution may be given for I_low; what the instrument would have
    measured there is found iteratively. None: the measured curve is constant below the first point. "unscattered": neutrons
    scattered to smaller q were counted with the direct beam, as they are in every measured transmission; tau is then the
    part that the curve shows."""
    q, y = np.asarray(q, float), np.asarray(y, float)
    if norm not in NORMS:
        raise ValueError(f"normalisation must be one of {', '.join(NORMS)}")
    lt = float(wavelength) ** 2 * float(thickness)
    if not lt > 0:
        raise ValueError("multiple scattering needs a wavelength and a thickness > 0")
    if porod_row is None:
        porod_row = np.zeros(q.size)
        porod_row[-1] = q[-1] ** 4
    if not isinstance(low, tuple):
        k, v, E = _grid(q, y, porod_row, low, True)
        I, tau, J, bad = _invert(q, y, k, v, lt, norm, E)
        return I, tau, J, {"iterations": 1, "clipped": bad, "low": None}
    ql = np.asarray(low[0], float)
    fun = low[1] if callable(low[1]) else (lambda _I: np.asarray(low[1], float))

    def composite(rho):
        k, v, _E = _grid(q, rho * y, porod_row, (ql, fun(rho * y)))
        return k, v[:, None]

    rho, factor = ms2d.start(composite, norm, lt)
    meas, change = fun(rho * y) * factor, np.inf
    for n in range(1, max_iter + 1):
        k, v, _E = _grid(q, y, porod_row, (ql, meas))
        while norm == "incident" and lt * ms2d.total(k, v[:, None]) > 0.95 and n < max_iter:      # impossible: on the way only
            meas = 0.8 * meas
            k, v, _E = _grid(q, y, porod_row, (ql, meas))
            if meas.max() < y[0]:
                break
        new, tau, _J, bad = _invert(q, y, k, v, lt, norm)
        single_low = fun(new)
        k1, v1, _E = _grid(q, new, porod_row, (ql, single_low))
        back, _t = multiple_scattering_curve(ql, k1, v1, wavelength, thickness, norm)
        change = float(np.max(np.abs(back - meas)) / np.max(np.abs(back)))
        meas = 0.5 * (meas + back)
        if change < 1e-6:
            break
    k, v, E = _grid(q, y, porod_row, (ql, meas), True)
    I, tau, J, bad = _invert(q, y, k, v, lt, norm, E)
    single_low = fun(I)
    return I, tau, J, {"iterations": n, "clipped": bad, "low": (ql, single_low), "change": change}
