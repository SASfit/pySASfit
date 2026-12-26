"""Multiple small-angle scattering and SESANS of textured samples: the two-dimensional core.

The mean number of scattering events per neutron and its dependence on a shift r in the detector plane,

    phi(r) = lambda^2 t / (2 pi)^2  int I(q) cos(q.r) d^2q,      tau = phi(0),

link everything that is measured in the small-angle limit (small phase shifts; Schelten & Schmatz, J. Appl. Cryst. 13
(1980) 385; Rekveldt's formula for SESANS). None of it needs an isotropic sample:

* measured pattern: I_meas <-> S(r) = c [exp(phi) - 1], c = 1 (data divided by the transmission of the direct beam,
  "transmission") or exp(-tau) (per neutron that is not absorbed, "incident"); inverse phi = ln(1 + S/c)
* SESANS with the spin-echo length delta along the direction chi: ln P = phi(delta, chi) - phi(0). A detector of limited size
  truncates the Hankel transform at q_max = 4 pi/lambda sin(theta_max/2): Kohlbrecher & Studer, J. Appl. Cryst. 50 (2017) 1395, for
  weak scattering. In general the multiply scattered intensity, with the direct beam, is what is truncated: Kusmin, Bouwman,
  van Well & Pappas, Nucl. Instrum. Methods A 856 (2017) 119, eq. C.24; here also for rectangular detectors and textured samples

Patterns are handled in polar coordinates, I(q, psi) with I(-q) = I(q): a Fourier series in psi (even orders n) and a
Hankel transform of order n for every coefficient (:func:`pysasfit.core.hankel.on_grid`; FFTLog by default, :data:`METHOD`). A
logarithmic q grid covers the many decades that a square grid cannot.

Arrays ``I``: shape (k.size, n_psi) for the angles psi_j = 180 deg * j/n_psi from q_x towards q_y; ``k`` logarithmic.
q in 1/nm, I in 1/cm, wavelength in nm, thickness in cm, lengths in nm (or 1/Å, 1/cm, Å, cm, Å).
"""

from __future__ import annotations

import numpy as np

from .hankel import near_zero, on_grid, reciprocal

__all__ = ["log_grid", "psi_grid", "transform", "multiple_pattern", "single_pattern", "extend", "sesans_log_p", "sesans_missed",
           "sesans_polarisation", "polar_map", "at", "angular_tail", "isotropic", "steep", "start", "total", "EDGE"]

NORMS = ("transmission", "incident")
METHOD = "fftlog"                                              # strategy of the transforms ("filon": slower, for checks)


#: the grid goes this far below and above the q range of the data; FFTLog is periodic, so its ends are not usable. With these values
#: the error at r = 0.1/q_max is about 1e-7 of F(0) (1e3 instead of 1e5: 1e-2)
BELOW, ABOVE = 1e4, 1e5


def log_grid(q_min, q_max, n=1024):
    """Logarithmic grid for the data range q_min ... q_max, much wider than this range (:data:`BELOW`, :data:`ABOVE`)."""
    return np.geomspace(q_min / BELOW, q_max * ABOVE, n)


def _far(k, D):
    """D(q) continued as q^-4 far above the data (cusp of the transformed function at r = 0)."""
    j = int(np.searchsorted(k, 3 * k[-1] / ABOVE))
    D[j:] = D[j] * (k[j] / k[j:, None]) ** 4
    return D


def _forward(k, f):
    """(r, F, F(0)) as :func:`transform`, with :func:`pysasfit.core.hankel.near_zero`."""
    r, F = transform(k, f)
    F0 = total(k, f)
    F = near_zero(r, F, F0, 0.1 * ABOVE / k[-1])
    return r, np.minimum(F, F0) if np.all(f >= 0) else F, F0


def _backward(k, g):
    """(2 pi)^2 times the transform of g(r) on the q grid ``k``, with :func:`_far`."""
    _k, D = transform(reciprocal(k), g)
    return (2 * np.pi) ** 2 * _far(k, D)


def isotropic(k, f, back=False):
    """Transforms of isotropic functions, one in every column of ``f(k)``: (r, F, F(0)) with F = 1/(2 pi) int f J0(q r) q dq on the
    reciprocal grid r, or, with ``back``, D(k) = 2 pi int f(r) J0(q r) r dr for ``f`` on that grid."""
    if back:
        _k, D = on_grid(reciprocal(k), f.T, np.zeros(f.shape[1], int))
        return _far(k, 2 * np.pi * D.T)
    r, F = on_grid(k, f.T, np.zeros(f.shape[1], int))
    F0 = np.trapezoid(k[:, None] ** 2 * f, np.log(k), axis=0) / (2 * np.pi)
    return r, near_zero(r, F.T / (2 * np.pi), F0, 0.1 * ABOVE / k[-1]), F0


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
    """(r, F) with F(r, chi) = 1/(2 pi)^2 int f(q, psi) cos(q.r) d^2q; r = :func:`pysasfit.core.hankel.reciprocal` of k.

    The same function with r for q, times (2 pi)^2, is the inverse."""
    k, f, _dln = _check(k, f)
    c = np.fft.rfft(f, axis=1)
    m = np.arange(c.shape[1])                                  # order n = 2 m
    r, g = on_grid(k, c.T, 2 * m, METHOD)
    return r, np.fft.irfft(g.T * (-1.0) ** m / (2 * np.pi), f.shape[1], axis=1)


def total(k, f):
    """phi(0)/(lambda^2 t) of the pattern ``f``: exact integral on the logarithmic grid."""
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


def steep(k, q, I):
    """The columns of ``I(q)`` at the points ``k``: log-log interpolation where a column is positive, otherwise linear in ln q; constant
    outside the points."""
    x, y = np.log(k), np.log(q)
    return np.array([np.exp(np.interp(x, y, np.log(c))) if np.all(c > 0) else np.interp(x, y, c) for c in I.T]).T


def start(composite, norm, lt):
    """Start values for a pattern or curve whose *single* scattering is known below its first point, but not what the instrument would
    have measured there: (rho, factor). ``composite(rho)`` = (k, f) with the measured data times ``rho`` as single scattering above the
    first point and the known part below it. The single scattering at large q is exp(-tau) of data divided by the transmission of the
    direct beam, tau being the integral over everything; ``factor`` is measured/single scattering, averaged over q."""
    rho, tau = 1.0, 0.0
    for _ in range(12):
        tau = min(lt * total(*composite(rho)), 8.0)
        if norm != "transmission":
            break
        rho, old = np.sqrt(rho * np.exp(-tau)), rho
        if abs(rho / old - 1) < 0.01:
            break
    tau = max(tau, 1e-9)
    return float(rho), float(np.expm1(tau) / tau if norm == "transmission" else -np.expm1(-tau) / tau)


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
        out[lo] = steep(k[lo], np.asarray(low[0], float), np.asarray(low[1], float))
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


#: half width of the blurred edge of a SESANS detector, relative to its largest angle (:func:`sesans_missed`)
EDGE = 0.1


def _harmonics(f):
    """Complex c with f(q, chi + a) + f(q, chi - a) = 2 sum_m Re[c[:, m] exp(2 i m chi)] cos(2 m a)."""
    n = f.shape[1]
    c = np.fft.rfft(f, axis=1) / n
    m = np.arange(c.shape[1])
    return c * np.where((m == 0) | ((n % 2 == 0) & (m == n // 2)), 1.0, 2.0)


def _multiple_harmonics(k, I, F, F0, lts, k_min, n=10):
    """Function lt -> (k, c k^4) above ``k_min``: harmonics of the multiple scattering per neutron not absorbed, for lambda^2 t = lt.
    With many different ``lts`` (time of flight) interpolated between ``n`` Chebyshev points, because it depends smoothly on lt."""
    a = max(int(np.searchsorted(k, k_min)) - 2, 0)
    k4 = k[a:, None] ** 4

    def exact(lt):
        phi = lt * F
        y = I + _backward(k, np.expm1(phi) - phi) / lt
        return np.exp(-lt * F0) * _harmonics(y[a:]) * k4

    lts = np.unique(lts)
    if lts.size <= n:
        table = {lt: exact(lt) for lt in lts}
        return k[a:], table.__getitem__
    z = np.cos(np.pi * (np.arange(n) + 0.5) / n)
    x = 0.5 * (lts[0] + lts[-1]) + 0.5 * (lts[-1] - lts[0]) * z
    w = (-1.0) ** np.arange(n) * np.sin(np.pi * (np.arange(n) + 0.5) / n)      # barycentric weights
    table = np.array([exact(v) for v in x])

    def between(lt):
        d = lt - x
        if np.any(d == 0):
            return table[int(np.flatnonzero(d == 0)[0])]
        v = w / d
        return np.tensordot(v / v.sum(), table, axes=1)

    return k[a:], between


def _outside(sz, sy, edge, top, orders):
    """Quadrature over what a detector misses, in units of 2 pi/wavelength: nodes x along the spin-echo length, |q| and weights
    (x, u) of the integral across it, and cos(2 m angle). ``sz``, ``sy``: half sizes of a rectangle; sy = 0: circle of radius sz."""
    w = min(max(edge, 1e-4), 0.9)
    T = lambda v: np.clip((1 + w - v) / (2 * w), 0, 1)  # noqa: E731 -- share of the neutrons that hit the detector
    g, gw = np.polynomial.legendre.leggauss(6)
    # trapezoidal rule along x: fine just outside the detector, where most of the missing neutrons are
    end = max(top / sz, 300.0)
    far = np.concatenate([np.linspace(1 - w, 1 + w, 13)[1:], np.geomspace(1 + w, 4, 80)[1:],
                          np.geomspace(4, end, int(60 * np.log10(end / 4)))[1:]])
    if sy == 0:
        x = np.concatenate([(1 - w) * np.sin(np.linspace(0, np.pi / 2, 33)), far])
        inner, outer = (np.sqrt(np.maximum((1 + s) ** 2 - x**2, 0)) for s in (-w, w))      # the edge as seen across the direction
        e = outer[:, None] + np.append([0, 0.25, 0.5, 1, 2, 4, 10, 30, 100], x[-1])
        e = sz * np.column_stack([inner, e])
        a, b = e[:, :-1, None], e[:, 1:, None]
        h = np.log(b[:, 2:] / a[:, 2:]) / 2                    # the first two intervals may start at 0
        v = a[:, 2:] * np.exp(h * (g + 1))
        u = np.concatenate([(a + (b - a) * (g + 1) / 2)[:, :2], v], axis=1).reshape(x.size, -1)
        W = np.concatenate([(gw * (b - a) / 2)[:, :2], gw * h * v], axis=1).reshape(x.size, -1)
        x = sz * x
        q = np.hypot(x[:, None], u)
        return x, q, (1 - T(q / sz)) * W, np.cos(2 * np.arctan2(u, x[:, None])[..., None] * np.arange(orders))
    x = sz * np.concatenate([np.linspace(0, 1 - w, 25), far])
    e = np.concatenate([[0.0, (1 - w) * sy, (1 + w) * sy], sz * np.array([0.25, 0.5, 1, 2, 4, 10, 30, 100, 300])])
    e = np.unique(np.append(e[e < 0.99 * x[-1]], x[-1]))
    u, wu = [], []
    for a, b in zip(e[:-1], e[1:]):
        if a == 0:
            u.append(b * (g + 1) / 2)
            wu.append(gw * b / 2)
        else:
            h = np.log(b / a) / 2
            v = a * np.exp(h * (g + 1))
            u.append(v)
            wu.append(gw * h * v)
    u, wu = np.concatenate(u), np.concatenate(wu)
    W = (1 - T(x / sz)[:, None] * T(u / sy)[None, :]) * wu
    q = np.hypot(x[:, None], u[None, :])
    c = np.cos(2 * np.arctan2(u[None, :], x[:, None])[..., None] * np.arange(orders))
    return x, q, W, c


def sesans_missed(k, I, delta, chi, wavelength, thickness, acceptance, edge=EDGE):
    """(m0, m): share of the neutrons that miss the detector of a SESANS instrument, and the sum of their cos(q.delta).

    The polarisation P of the detected neutrons and that of all of them are connected by

        P_all(delta) = exp[phi(delta) - phi(0)] = (1 - m0) P(delta) + m(delta).

    For weak scattering P is the exponential of the truncated Hankel transform, as in SASfit: ln P = lambda^2 t/(2 pi) times the
    integral of I(q) [J0(q delta) - 1] q dq up to q_max.
    ``I(k, psi)`` is the single scattering; multiply scattered neutrons are counted where they arrive. ``chi``: direction of the
    spin-echo length [deg from q_x]. ``chi``, ``wavelength`` and ``thickness``: one value or one per point (time of flight).
    ``acceptance``: largest scattering angles [rad] on the detector along and across the spin-echo length (Theta_zmax and
    Theta_ymax of a .ses file), one pair or one per point; inf: no limit; nan across: round detector, q_max from the angle along
    (as in SASfit). ``edge``: the detector counts fewer and fewer neutrons
    from (1 - edge) to (1 + edge) times these angles, as with a beam that is ``edge`` times as wide as the detector; a sharp edge
    would add oscillations in delta that no real instrument shows."""
    k, I, dln = _check(k, I)
    delta = np.atleast_1d(np.asarray(delta, float))
    lam, t, chi = (np.broadcast_to(np.asarray(v, float), delta.shape) for v in (wavelength, thickness, chi))
    a = np.broadcast_to(np.asarray(acceptance, float), (delta.size, 2))
    s = np.sin(np.where(np.isfinite(a), np.clip(a, 1e-6, np.pi / 2), np.pi / 2))
    is_round = np.isnan(a[:, 1])
    s[is_round] = np.column_stack([2 * np.sin(np.clip(a[is_round, 0], 1e-6, np.pi / 2) / 2), np.zeros(is_round.sum())])
    if not (np.all(lam > 0) and np.all(t > 0)):
        raise ValueError("the size of the detector matters only with a wavelength and a thickness > 0")
    _r, F, F0 = _forward(k, I)
    m0, m = np.zeros(delta.size), np.zeros(delta.size)
    kk, harmonics = _multiple_harmonics(k, I, F, F0, lam**2 * t,
                                       0.5 * (2 * np.pi / lam * np.where(is_round, s[:, 0], s.min(1))).min())
    orders = np.arange(I.shape[1] // 2 + 1)
    top, geo = 3 * k[-1] / ABOVE * lam.max() / (2 * np.pi), {}
    _u, group = np.unique(np.column_stack([lam, t, s, chi]), axis=0, return_inverse=True)
    group = group.ravel()
    for g in range(group.max() + 1):
        j = np.flatnonzero(group == g)
        L, lt, (sz, sy) = lam[j[0]], lam[j[0]] ** 2 * t[j[0]], s[j[0]]
        b = (harmonics(lt) * np.exp(2j * np.radians(chi[j[0]]) * orders)).real      # nearly constant at large q
        if (sz, sy) not in geo:
            geo[sz, sy] = _outside(sz, sy, edge, top, orders.size)
        x, q, W, c = geo[sz, sy]
        x, q, W = (2 * np.pi / L * v for v in (x, q, W))
        p = (np.log(q) - np.log(kk[0])) / dln
        i = np.clip(p.astype(int), 0, kk.size - 2)
        p = np.clip(p - i, 0, 1)[..., None]
        J = 4 * lt / (2 * np.pi) ** 2 * np.sum(W / q**4 * np.sum(((1 - p) * b[i] + p * b[i + 1]) * c, axis=2), axis=1)
        m0[j] = np.trapezoid(J, x)
        # int J cos(x d) dx with J linear between the nodes
        d = np.maximum(delta[j], 1e-9 * L)[:, None]
        S = np.sin(x * d)
        m[j] = np.sum((J[1:] * S[:, 1:] - J[:-1] * S[:, :-1]) / d
                      + np.diff(J) / np.diff(x) * np.diff(np.cos(x * d), axis=1) / d**2, axis=1)
    return m0, m


def sesans_polarisation(k, I, delta, chi, wavelength, thickness, acceptance=None, edge=EDGE):
    """P(delta)/P0 of the neutrons on a detector of limited size; arguments as in :func:`sesans_missed`, ``acceptance`` None: all
    scattered neutrons are detected."""
    delta = np.atleast_1d(np.asarray(delta, float))
    P = np.exp(sesans_log_p(k, I, delta, chi, wavelength, thickness))
    if acceptance is None:
        return P
    m0, m = sesans_missed(k, I, delta, chi, wavelength, thickness, acceptance, edge)
    return (P - m) / (1 - m0)
