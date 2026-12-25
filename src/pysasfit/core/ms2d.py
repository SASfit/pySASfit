"""Multiple small-angle scattering and SESANS of textured samples: the two-dimensional core.

The mean number of scattering events per neutron and its dependence on a shift r in the detector plane,

    phi(r) = lambda^2 t / (2 pi)^2  int I(q) cos(q.r) d^2q,      tau = phi(0),

link everything that is measured in the small-angle limit (small phase shifts; Schelten & Schmatz, J. Appl. Cryst. 13
(1980) 385; Rekveldt's formula for SESANS). None of it needs an isotropic sample:

* measured pattern: I_meas <-> S(r) = c [exp(phi) - 1], c = 1 (data divided by the transmission of the direct beam,
  "transmission") or exp(-tau) (per neutron that is not absorbed, "incident"); inverse phi = ln(1 + S/c)
* SESANS with the spin-echo length delta along the direction chi: ln P = phi(delta, chi) - phi(0)

Patterns are handled in polar coordinates, I(q, psi) with I(-q) = I(q): a Fourier series in psi (even orders n) and a
Hankel transform of order n for every coefficient (FFTLog, :func:`scipy.fft.fht`). A logarithmic q grid covers the many
decades that a square grid cannot.

Arrays ``I``: shape (k.size, n_psi) for the angles psi_j = 180 deg * j/n_psi from q_x towards q_y; ``k`` logarithmic.
q in 1/nm, I in 1/cm, wavelength in nm, thickness in cm, lengths in nm (or 1/Å, 1/cm, Å, cm, Å).
"""

from __future__ import annotations

import numpy as np
from scipy.fft import fht

__all__ = ["log_grid", "psi_grid", "transform", "multiple_pattern", "single_pattern", "extend", "sesans_log_p",
           "sesans_polarisation", "polar_map", "at", "angular_tail"]

NORMS = ("transmission", "incident")


#: the grid goes this far below and above the q range of the data; FFTLog is periodic, so its ends are not usable
BELOW, ABOVE = 1e4, 1e3


def log_grid(q_min, q_max, n=1024):
    """Logarithmic grid for the data range q_min ... q_max, much wider than this range (:data:`BELOW`, :data:`ABOVE`)."""
    return np.geomspace(q_min / BELOW, q_max * ABOVE, n)


def _forward(k, f):
    """(r, F, F(0)) as :func:`transform`; at r far below 1/q_max, where the periodic FFTLog fails, F = F(0) - const r^2."""
    r, F = transform(k, f)
    F0 = _zero(k, f)
    j = int(np.searchsorted(r, 0.1 * ABOVE / k[-1]))
    F[:j] = F0 - (F0 - F[j]) * (r[:j, None] / r[j]) ** 2
    return r, np.minimum(F, F0) if np.all(f >= 0) else F, F0


def _backward(k, g):
    """(2 pi)^2 times the transform of g(r) on the q grid ``k``; far above the data as q^-4 (cusp of g at r = 0)."""
    _k, D = transform(1.0 / k[::-1], g)
    j = int(np.searchsorted(k, 3 * k[-1] / ABOVE))
    D[j:] = D[j] * (k[j] / k[j:, None]) ** 4
    return (2 * np.pi) ** 2 * D


def psi_grid(n):
    """The angles [rad] of the second axis: 0 ... pi without the end point."""
    return np.pi * np.arange(n) / n


def _check(k, f):
    k, f = np.asarray(k, float), np.asarray(f, float)
    if f.ndim != 2 or f.shape[0] != k.size:
        raise ValueError("a pattern needs the shape (k.size, n_psi)")
    d = np.diff(np.log(k))
    if not np.allclose(d, d.mean(), rtol=1e-6):
        raise ValueError("the q grid must be logarithmic (log_grid)")
    return k, f, d.mean()


def transform(k, f):
    """(r, F) with F(r, chi) = 1/(2 pi)^2 int f(q, psi) cos(q.r) d^2q; r = 1/k in increasing order.

    The same function with r for q, times (2 pi)^2, is the inverse."""
    k, f, dln = _check(k, f)
    r = 1.0 / k[::-1]
    c = np.fft.rfft(f, axis=1)                                 # order n = 2 m
    out = np.empty_like(c)
    for m in range(c.shape[1]):
        a = (k * c[:, m])
        g = fht(a.real, dln, 2 * m, offset=0.0) + 1j * fht(a.imag, dln, 2 * m, offset=0.0)
        out[:, m] = (-1) ** m * g / r / (2 * np.pi)
    return r, np.fft.irfft(out, f.shape[1], axis=1)


def _zero(k, f):
    """phi(0)/(lambda^2 t): exact integral on the logarithmic grid."""
    return float(np.trapezoid(k**2 * f.mean(1), np.log(k)) / (2 * np.pi))


def angular_tail(f):
    """Largest share of the highest quarter of the angular orders: should stay below about 1e-2 (more angles otherwise)."""
    c = np.abs(np.fft.rfft(f, axis=1))
    m = c.shape[1]
    top = c.max(0)
    return float(top[3 * m // 4:].max() / top.max())


def multiple_pattern(k, I, wavelength, thickness, norm="transmission"):
    """(I_meas, tau): what is measured from the single scattering ``I(k, psi)`` (direct beam not included)."""
    k, I, _d = _check(k, I)
    lt = _lt(wavelength, thickness, norm)
    _r, F, F0 = _forward(k, I)
    phi, tau = lt * F, lt * F0
    y = I + _backward(k, np.expm1(phi) - phi) / lt
    return (y * np.exp(-tau) if norm == "incident" else y), tau


def _lt(wavelength, thickness, norm):
    if norm not in NORMS:
        raise ValueError(f"normalisation must be one of {', '.join(NORMS)}")
    lt = float(wavelength) ** 2 * float(thickness)
    if not lt > 0:
        raise ValueError("multiple scattering needs a wavelength and a thickness > 0")
    return lt


def single_pattern(k, y, wavelength, thickness, norm="transmission"):
    """Single scattering I = y/c - D from the measured pattern ``y(k, psi)`` without background.

    Returns (D, c, tau, clipped): D(k, psi) is smooth, so the measured points can keep their own q and noise: subtract
    :func:`at` (k, D, q, psi). ``clipped``: share of the r grid where noise made 1 + S/c too small."""
    k, y, _d = _check(k, y)
    lt = _lt(wavelength, thickness, norm)
    _r, F, F0 = _forward(k, y)
    S0 = lt * F0
    if norm == "incident":
        if S0 >= 0.98:
            raise ValueError(f"multiple scattering: {100 * S0:.0f} % of the neutrons would be scattered; with this "
                             "normalisation it must be well below 100 %: check thickness, wavelength and scale")
        c = 1.0 - S0
    else:
        c = 1.0
    u = lt * F / c
    clipped = float(np.mean(u < -0.5))
    u = np.maximum(u, -0.5)
    return _backward(k, u - np.log1p(u)) / lt, c, float(np.log1p(S0 / c)), clipped


def at(k, f, q, psi):
    """Values of the polar field ``f`` at the points (q, psi [rad]): linear in ln q, Fourier series in psi."""
    q, psi = np.broadcast_arrays(np.asarray(q, float), np.asarray(psi, float))
    x = (np.log(q.ravel()) - np.log(k[0])) / np.log(k[1] / k[0])
    i = np.clip(x.astype(int), 0, k.size - 2)
    w = np.clip(x - i, 0, 1)[:, None]
    n = f.shape[1]
    c = np.fft.rfft(f, axis=1) / n
    m = np.arange(c.shape[1])
    f2 = np.where((m == 0) | ((n % 2 == 0) & (m == n // 2)), 1.0, 2.0)
    out = np.empty(q.size)
    for a in range(0, q.size, 20000):
        s = slice(a, a + 20000)
        e = np.exp(2j * psi.ravel()[s, None] * m) * f2
        out[s] = np.sum(((1 - w[s]) * c[i[s]] + w[s] * c[i[s] + 1]) * e, axis=1).real
    return out.reshape(q.shape)


# ---------------------------------------------------------------------------------------------- measured patterns
def polar_map(qx, qy, I, n_q=60, n_psi=36, passes=3, max_gap=30.0):
    """(q, M): pattern on rings and sectors, M(q, psi) with psi over 180 deg (opposite pixels together).

    Every pixel is moved to the centre of its cell along the map itself (slope of its own direction), refined ``passes``
    times. Gaps are filled along the ring; rings with gaps of more than ``max_gap`` degrees are left out."""
    q, psi = np.hypot(qx, qy), np.arctan2(qy, qx) % np.pi
    e = np.geomspace(q.min(), q.max() * (1 + 1e-9), n_q + 1)
    b = np.clip(np.digitize(q, e) - 1, 0, n_q - 1)
    qc = np.sqrt(e[1:] * e[:-1])
    j = (psi / np.pi * n_psi + 0.5).astype(int) % n_psi        # sector j is centred at psi_j
    cnt = np.bincount(b * n_psi + j, minlength=n_q * n_psi).reshape(n_q, n_psi)
    def gap(c):
        x = np.flatnonzero(c) * 180.0 / n_psi
        return np.diff(np.append(x, x[0] + 180)).max() if x.size else 180.0

    rows = np.array([i for i in range(n_q) if gap(cnt[i]) <= max_gap], int)
    if rows.size < 6:
        raise ValueError("fewer than 6 rings with enough directions")
    pj, lq, lc = psi_grid(n_psi), np.log(q), np.log(qc[rows])
    fac = np.ones_like(q)
    for n in range(passes + 1):
        s = np.bincount(b * n_psi + j, I * fac, n_q * n_psi).reshape(n_q, n_psi)[rows]
        M = np.empty((rows.size, n_psi))
        for a, row in enumerate(rows):
            ok = cnt[row] > 0
            M[a] = np.interp(pj, pj[ok], s[a, ok] / cnt[row, ok], period=np.pi)
        if n == passes:
            break
        pos = M > 0
        L = np.log(np.where(pos, M, np.min(M[pos]) if pos.any() else 1.0))
        x = np.clip(np.interp(lq, lc, np.arange(rows.size)), 0, rows.size - 1 - 1e-9)
        ia, wa = x.astype(int), x - x.astype(int)
        # slopes continue beyond the first and last ring
        out_lo, out_hi = np.minimum(lq - lc[0], 0), np.maximum(lq - lc[-1], 0)
        z = psi / np.pi * n_psi
        ib = z.astype(int)
        wb = z - ib
        ib0, ib1 = ib % n_psi, (ib + 1) % n_psi
        v = ((1 - wa) * ((1 - wb) * L[ia, ib0] + wb * L[ia, ib1]) + wa * ((1 - wb) * L[ia + 1, ib0] + wb * L[ia + 1, ib1]))
        v += out_lo * ((L[1] - L[0]) / (lc[1] - lc[0]))[j] + out_hi * ((L[-1] - L[-2]) / (lc[-1] - lc[-2]))[j]
        where = np.full(n_q, -1)
        where[rows] = np.arange(rows.size)
        a = where[b]
        fac = np.where(a >= 0, np.exp(np.clip(L[np.maximum(a, 0), j] - v, -3, 3)), 1.0)
    return qc[rows], M


def extend(q, M, k, n_psi=64, low="constant", porod_from=None):
    """Map ``M(q, psi)`` (background subtracted) -> values on the grid ``k`` of :func:`log_grid`.

    Between the rings log-log interpolation for every direction; above them K(psi)/q^4 with K from the rings with
    q >= ``porod_from``. Below the first ring ``low``: "constant" ring average, with the angular orders n falling as q^n as
    for every smooth pattern; "unscattered" (0); or (q_low, I_low(q_low, psi_grid(n_psi))) of a known pattern."""
    c = np.fft.rfft(M, axis=1) / M.shape[1]
    if n_psi != M.shape[1]:                                    # band-limited interpolation in the angle
        h = n_psi // 2 + 1
        d = np.zeros((q.size, h), complex)
        m = min(h, c.shape[1])
        d[:, :m] = c[:, :m]
        if M.shape[1] % 2 == 0 and m == c.shape[1] and h > m:
            d[:, m - 1] *= 0.5
        M = np.fft.irfft(d * n_psi, n_psi, axis=1)
        c = d
    lk, lq = np.log(k), np.log(q)
    out = np.zeros((k.size, n_psi))
    mid, lo, hi = (k >= q[0]) & (k <= q[-1]), k < q[0], k > q[-1]
    i = np.clip(np.searchsorted(q, k[mid], "right") - 1, 0, q.size - 2)
    w = ((lk[mid] - lq[i]) / (lq[i + 1] - lq[i]))[:, None]
    a, b = M[i], M[i + 1]
    pos = (a > 0) & (b > 0)
    v = (1 - w) * a + w * b
    with np.errstate(divide="ignore", invalid="ignore"):
        out[mid] = np.where(pos, np.exp((1 - w) * np.log(np.where(pos, a, 1)) + w * np.log(np.where(pos, b, 1))), v)
    top = q >= (porod_from if porod_from else 0.7 * q[-1])
    if top.sum() < 2:
        top[-2:] = True
    out[hi] = np.mean(M[top] * q[top, None] ** 4, axis=0) / k[hi, None] ** 4
    if isinstance(low, tuple):
        ql, Il = np.asarray(low[0], float), np.asarray(low[1], float)
        for s in range(n_psi):
            out[lo, s] = np.interp(lk[lo], np.log(ql), Il[:, s])
    elif low == "constant":
        n = 2 * np.arange(c.shape[1])
        out[lo] = np.fft.irfft(c[0] * (k[lo, None] / q[0]) ** n * n_psi, n_psi, axis=1)
    elif low != "unscattered":
        raise ValueError("low must be constant, unscattered or (q, I)")
    return out


# ---------------------------------------------------------------------------------------------- SESANS
def sesans_log_p(k, I, delta, chi, wavelength=1.0, thickness=1.0):
    """ln P(delta) = phi(delta, chi) - phi(0) for the direction ``chi`` [deg from q_x] of the spin-echo length, all scattered
    neutrons detected. With wavelength = thickness = 1 this is G(delta) - G(0)."""
    k, I, _d = _check(k, I)
    r, F, F0 = _forward(k, I)
    lt = np.asarray(wavelength, float) ** 2 * thickness
    return lt * np.minimum(at(r, F, np.asarray(delta, float), np.radians(chi)) - F0, 0.0)


def sesans_polarisation(k, I, delta, chi, wavelength, thickness, acceptance, n=400):
    """P(delta) with a rectangular detector: ``acceptance`` = half angles (along chi, across chi) [rad] around the beam.

    Multiply scattered neutrons are counted where they arrive, so the acceptance acts on the *multiple* scattering
    pattern. ``delta`` and ``wavelength``: arrays of the same length (time of flight) or one wavelength."""
    k, I, _d = _check(k, I)
    delta, lam = np.broadcast_arrays(np.atleast_1d(np.asarray(delta, float)), np.asarray(wavelength, float))
    out = np.empty(delta.size)
    for L in np.unique(lam):
        m = lam == L
        y, tau = multiple_pattern(k, I, L, thickness, "incident")
        qa, qc = (2 * np.pi / L * np.sin(a) for a in acceptance)
        lt = L**2 * thickness
        # strip integral over the direction across chi
        x = np.concatenate([[0.0], np.geomspace(min(1e-3 / delta[m].max(), 1e-4 * qa), qa, n)])
        t = np.concatenate([[0.0], np.geomspace(1e-6 * qc, qc, n)])
        X, Y = np.meshgrid(x, t, indexing="ij")
        q = np.maximum(np.hypot(X, Y), k[0])
        s = np.zeros(X.shape)
        for sign in (1, -1):
            s += at(k, y, q, np.arctan2(sign * Y, X) + np.radians(chi))
        J = np.trapezoid(s, t, axis=1)                         # int over both halves
        d = delta[m][:, None]
        # int J cos(x d) dx, J linear in every interval
        b = np.diff(J) / np.diff(x)
        F = lambda xx, JJ: JJ * np.sin(xx * d) / d  # noqa: E731, B023
        c = np.sum(F(x[1:], J[1:]) - F(x[:-1], J[:-1]) + b * (np.cos(x[1:] * d) - np.cos(x[:-1] * d)) / d**2, axis=1)
        f = 2 * lt / (2 * np.pi) ** 2
        out[m] = (np.exp(-tau) + f * c) / (np.exp(-tau) + f * np.trapezoid(J, x))
    return out

