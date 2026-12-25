"""Correction for multiple small-angle scattering (MSAS): single scattering from a measured curve.

With S(r) = lambda^2 t / (2 pi) int I_meas(q) J0(q r) q dq the Hankel transform of the measured scattering and
phi(r) that of the single scattering (tau = phi(0): mean number of scattering events), Schelten & Schmatz, J. Appl.
Cryst. 13 (1980) 385, give S = c [exp(phi) - 1]. The factor c depends on how the data were normalised:

* ``transmission``: divided by the measured transmission of the direct beam, which already contains the loss
  exp(-tau) by small-angle scattering: c = 1
* ``incident``: normalised to all neutrons that are not absorbed: c = exp(-tau) = 1 - S(0)

This can be inverted in closed form, phi = ln(1 + S/c). As in :mod:`pysasfit.studio.hankel` the single scattering is
split off, so that only a smooth term passes the back transform:

    I = I_meas/c - 2 pi/(lambda^2 t) int psi(r) J0(q r) r dr,   psi = S/c - ln(1 + S/c)

q in 1/nm, I in 1/cm (background subtracted), wavelength in nm, thickness in cm. Isotropic scattering only.
"""

from __future__ import annotations

from collections import OrderedDict

import numpy as np

__all__ = ["single_scattering", "multiple_scattering_curve", "tau_from_measured", "NORMS"]

NORMS = {"transmission": "divided by the transmission of the direct beam",
         "incident": "per neutron that is not absorbed"}

_CACHE = OrderedDict()


def tau_from_measured(S0, norm="transmission"):
    """tau from S(0) = lambda^2 t/(2 pi) int q I_meas dq; inf if S(0) >= 1 with ``incident`` (impossible)."""
    if norm not in NORMS:
        raise ValueError(f"normalisation must be one of {', '.join(NORMS)}")
    if norm == "transmission":
        return float(np.log1p(max(S0, 0)))
    return float(-np.log1p(-S0)) if S0 < 1 else np.inf


def _weights(k, q):
    """(r, W_kr for r = 0 and r, W_rq) with the exact weights of pySASstudio; cached."""
    from ..studio.hankel import hankel_weights, log_grid

    key = (k.tobytes(), q.tobytes())
    if key not in _CACHE:
        r = log_grid(0.3 / k[-1], 30.0 / k[0], 192)
        _CACHE[key] = (r, hankel_weights(np.concatenate([[0.0], r]), k, "j0", True, 4.0) / (2 * np.pi),
                       hankel_weights(q, r, "j0", True, None))
        while len(_CACHE) > 24:
            _CACHE.popitem(last=False)
    _CACHE.move_to_end(key)
    return _CACHE[key]


def _grid(q, y, porod_row, low):
    """Nodes, values and d(values)/d(y): log-log interpolation between the points, K/q^4 above them, below them the
    curve ``low`` = (q, I), a constant (None) or nothing ("unscattered")."""
    lo, hi = q[0], q[-1]
    mid = np.geomspace(lo, hi, max(8, int(48 * np.log10(hi / lo)) + 1))
    mid[0], mid[-1] = lo, hi
    i = np.clip(np.searchsorted(q, mid, "right") - 1, 0, q.size - 2)
    w = np.log(mid / q[i]) / np.log(q[i + 1] / q[i])
    a, b = y[i], y[i + 1]
    E = np.zeros((mid.size, q.size))
    n = np.arange(mid.size)
    pos = (a > 0) & (b > 0)
    v = (1 - w) * a + w * b
    v[pos] = np.exp((1 - w[pos]) * np.log(a[pos]) + w[pos] * np.log(b[pos]))
    E[n, i] += np.where(pos, (1 - w) * v / np.where(pos, a, 1), 1 - w)
    E[n, i + 1] += np.where(pos, w * v / np.where(pos, b, 1), w)
    top = np.geomspace(hi, 30 * hi, 60)[1:]
    k = np.concatenate([mid, top])
    v = np.concatenate([v, porod_row @ y / top**4])
    E = np.vstack([E, porod_row[None, :] / top[:, None] ** 4])
    if isinstance(low, tuple):
        b = low[0] < lo * (1 - 1e-6)
        k, v = np.concatenate([low[0][b], k]), np.concatenate([low[1][b], v])
        E = np.vstack([np.zeros((int(b.sum()), q.size)), E])
    else:                                                      # constant, but the r grid must reach the plateau of S(r)
        ext = np.geomspace(lo / 30, lo, 40)[:-1]
        const = low != "unscattered"
        ext[-1] = lo * (1 - 1e-6) if not const else ext[-1]
        k, v = np.concatenate([ext, k]), np.concatenate([np.full(39, y[0] * const), v])
        E = np.vstack([np.tile(np.eye(1, q.size) * const, (39, 1)), E])
    return k, v, E


def _invert(q, y, k, v, E, lt, norm):
    r, Wk, Wr = _weights(k, q)
    S = lt * (Wk @ v)
    if norm == "incident":
        if S[0] >= 0.98:
            raise ValueError(f"multiple scattering: {100 * S[0]:.0f} % of the neutrons would be scattered; with this "
                             "normalisation it must be well below 100 %: check thickness, wavelength and scale")
        c = 1 - S[0]
    else:
        c = 1.0
    u = S / c
    bad = float(np.mean(u[1:] < -0.5))
    u = np.maximum(u, -0.5)
    psi = u[1:] - np.log1p(u[1:])
    f = 2 * np.pi / lt
    I = y / c - f * (Wr @ psi)
    # derivatives: dS = lt Wk E dy, dc = -dS(0) (incident), dpsi = u/(1 + u) du
    dS = lt * (Wk @ E)
    dc = -dS[0] if norm == "incident" else np.zeros(q.size)
    du = dS[1:] / c - np.outer(S[1:] / c**2, dc)
    J = np.eye(q.size) / c - np.outer(y / c**2, dc) - f * (Wr @ ((u[1:] / (1 + u[1:]))[:, None] * du))
    return I, float(np.log1p(u[0])), J, bad


def multiple_scattering_curve(q, k, I, wavelength, thickness, norm="transmission"):
    """I_meas(q) of a slab from its single scattering ``I`` on the nodes ``k`` (I ~ q^-4 above them, constant below);
    returns (I_meas, tau)."""
    q, k, I = (np.asarray(v, float) for v in (q, k, I))
    lt = wavelength**2 * thickness
    r, Wk, Wr = _weights(k, q)
    phi = lt * (Wk @ I)
    y = np.interp(np.log(q), np.log(k), I) + 2 * np.pi / lt * (Wr @ (np.expm1(phi[1:]) - phi[1:]))
    return (y * np.exp(-phi[0]) if norm == "incident" else y), float(phi[0])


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
        k, v, E = _grid(q, y, porod_row, low)
        I, tau, J, bad = _invert(q, y, k, v, E, lt, norm)
        return I, tau, J, {"iterations": 1, "clipped": bad, "low": None}
    ql = np.asarray(low[0], float)
    fun = low[1] if callable(low[1]) else (lambda _I: np.asarray(low[1], float))
    I, meas, change = y, fun(y), np.inf
    for n in range(1, max_iter + 1):
        k, v, E = _grid(q, y, porod_row, (ql, meas))
        new, tau, J, bad = _invert(q, y, k, v, E, lt, norm)
        single_low = fun(new)
        k1, v1, _E = _grid(q, new, porod_row, (ql, single_low))
        back, _t = multiple_scattering_curve(ql, k1, v1, wavelength, thickness, norm)
        change = float(np.max(np.abs(back - meas)) / np.max(np.abs(back)))
        meas, I = 0.5 * (meas + back), new
        if change < 1e-6:
            break
    return I, tau, J, {"iterations": n, "clipped": bad, "low": (ql, single_low), "change": change}
