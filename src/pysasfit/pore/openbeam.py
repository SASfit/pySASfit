"""Single scattering from runs with the direct beam on the detector (no beam stop, attenuated).

When large structures or multiple scattering broaden the direct beam, scattered and unscattered neutrons cannot be
separated near q = 0, and the scattering loss exp(-tau) cannot be measured. The Hankel transforms of the complete
patterns avoid the separation. Layers in series multiply, so for sample + container (S) and container (C)

    S(r)/C(r) = T exp[x(r)],   x(r) = phi(r) - phi(0) = lambda^2 t [G(r) - G(0)]

with T the transmission for absorption and incoherent scattering and phi the transform of the single scattering. Beam
profile, container scattering and multiple scattering drop out together; x is what SESANS measures with r as spin-echo
length. x reaches r of a few times 1/(beam width in q).

The single scattering is the measured pattern plus a smooth term, with s = S/S(0), b = C/C(0) = profile of the container run:

    I(q) = 2 pi/(lambda^2 t) { H[s - b](q) + int [R(r) - R(r_max)] J0(qr) r dr },   R = x - b (exp(x) - 1)

H[s - b] is the difference of the two normalised patterns themselves; R is of second order at small r. x is smoothed (it
varies slowly with ln r, the noise of the counts does not) and continued beyond r_max with its slope and curvature, because a
sharp end would cause ripples at large q.
q in 1/nm, wavelength in nm, thickness in cm, I in 1/cm.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .sesans import Sesans

__all__ = ["OpenBeam", "open_beam", "merge_runs"]


@dataclass
class OpenBeam:
    """``q, I, dI``: single scattering; ``r, x, dx``: ln[S(r)/C(r)/T] and its error; ``T``: transmission without the loss by
    small-angle scattering; ``r_max``: largest r used; ``q_min``: about the smallest q that r_max resolves."""

    q: np.ndarray
    I: np.ndarray
    dI: np.ndarray
    r: np.ndarray
    x: np.ndarray
    dx: np.ndarray
    T: float
    dT: float
    r_max: float
    wavelength: float
    thickness: float

    @property
    def q_min(self):
        return 2.0 / self.r_max

    @property
    def tau_seen(self):
        """-x(r_max): scattering events by structures smaller than about r_max, a lower limit of tau."""
        return float(-self.x[-1])

    def curve(self, rho, name="open beam"):
        """The single scattering as a :class:`pysasfit.pore.core.Curve` (no background; do not correct it again)."""
        from .core import Curve

        return Curve(self.q, self.I, np.maximum(self.dI, 1e-3 * np.abs(self.I) + 1e-12), rho, name, 0.0)

    def sesans(self, name="open beam", n=40):
        """x(r) as SESANS data for :attr:`pysasfit.pore.core.Curve.sesans` (part of the invariant below the first point)."""
        i = np.unique(np.searchsorted(self.r, np.geomspace(self.r[self.r > 0][0], self.r[-1], n)).clip(0, self.r.size - 1))
        lt = self.wavelength**2 * self.thickness
        return Sesans(self.r[i], self.x[i] / lt, np.maximum(self.dx[i], 1e-4) / lt, name)


def merge_runs(q, open_run, stop_run, q_stop):
    """(rate, error) per pixel from an attenuated run without and a run with beam stop, each given as (counts, incident
    neutrons on the same scale, background counts per neutron and pixel). Above ``q_stop`` both are added, below it only the
    open run counts."""
    (a, na, ba), (b, nb, bb) = open_run, stop_run
    hi = np.asarray(q) >= q_stop
    n = na + np.where(hi, nb, 0.0)
    c = a + np.where(hi, b, 0.0)
    return c / n - (na * ba + np.where(hi, nb, 0.0) * bb) / n, np.sqrt(np.maximum(c, 1.0)) / n


def _transform(q, v, dv, area, r, q_max, total=None):
    """(sum v J0(qr) with a tail above q_max, variance). Tail: density K4/q^4 + K6/q^6 fitted to the outer rings; ``total``:
    known sum of the complete pattern, which then scales the tail."""
    from scipy.special import j0

    from ..studio.hankel import _tail_j0

    out = q >= 0.6 * q_max
    x = q[out] / q_max
    w = 1 / dv[out]
    A = np.column_stack([x**-4, x**-6]) * w[:, None]
    K = np.linalg.lstsq(A, v[out] / area * w, rcond=None)[0]
    if K[0] < 0 or 2 * K[0] + K[1] < 0:
        K = np.array([max(np.sum(v[out] / area * w**2 * x**-4) / np.sum(w**2 * x**-8), 0.0), 0.0])
    f, var = np.empty(r.size), np.empty(r.size)
    for i in range(0, r.size, 16):
        J = j0(np.outer(r[i:i + 16], q))
        f[i:i + 16] = J @ v
        var[i:i + 16] = J**2 @ dv**2
    tail = 2 * np.pi * q_max**2 * (K[0] * _tail_j0(q_max * r, 4.0) + K[1] * _tail_j0(q_max * r, 6.0))
    if total is not None and tail[0] > 0:
        tail *= max(total - f[0], 0.0) / tail[0]
    return f + tail, var


def _smooth(r, x, dx):
    """Weighted least-squares spline of x in ln r, 5 knots per decade."""
    from scipy.interpolate import LSQUnivariateSpline

    u = np.log(r)
    n = max(2, int(5 * (u[-1] - u[0]) / np.log(10)))
    return LSQUnivariateSpline(u, x, np.linspace(u[0], u[-1], n + 2)[1:-1], w=1 / np.maximum(dx, 1e-5), k=3)


def open_beam(q, sample, d_sample, container, d_container, pixel, wavelength, thickness, T=None, q_max=None, r_max=None,
              n_rings=60, dx_max=0.03):
    """Single scattering :class:`OpenBeam` of a sample.

    ``q``: q of the pixels (measured from the beam centre); ``sample``, ``container``: counts per incident neutron and pixel
    of the complete patterns, background subtracted (:func:`merge_runs`), with errors; ``pixel``: size of a pixel in q.
    ``q_max``: largest q with full rings. ``r_max`` None: where the error of x reaches ``dx_max`` or the profile of the container
    run has fallen to 3 %. ``T``: transmission of the sample measured over a wide area at a short distance; it fixes the part
    that is scattered beyond ``q_max`` (None: from the extrapolated tail)."""
    from ..studio.hankel import hankel_weights

    q, s, ds, c, dc = (np.asarray(v, float).ravel() for v in (q, sample, d_sample, container, d_container))
    q_max = float(q_max or 0.98 * q.max() / np.sqrt(2))
    m = q <= q_max
    q, s, ds, c, dc = (v[m] for v in (q, s, ds, c, dc))
    area = pixel**2
    top = r_max or 6.0 / np.sqrt(np.sum(c[q < 0.3 * q_max] * q[q < 0.3 * q_max] ** 2) / np.sum(c[q < 0.3 * q_max]) / 2)
    r = np.concatenate([[0.0], np.geomspace(0.05 / q_max, top, 260)])
    C, vC = _transform(q, c, dc, area, r, q_max)
    S, vS = _transform(q, s, ds, area, r, q_max, None if T is None else T * C[0])
    b = C / C[0]
    dx = np.sqrt(vS / S**2 + vC / C**2)
    if r_max is None:
        bad = (dx > dx_max) | (b < 0.03) | (S <= 0)
        n = int(np.argmax(bad)) if bad.any() else r.size
        if n < 40:
            raise ValueError("too few counts, or a direct beam that is too wide, for the transforms")
        r, S, C, b, dx = (v[:n] for v in (r, S, C, b, dx))
    x = np.log(S / C) - np.log(S[0] / C[0])
    sp = _smooth(r[1:], x[1:], dx[1:])
    x = np.concatenate([[0.0], sp(np.log(r[1:]))])
    # beyond r_max: value and slope are continued, the slope decays (faster if the curvature says so)
    end = r[-1]
    d1 = float(sp.derivative()(np.log(end)) / end)
    fit = np.polyfit(r[r > 0.6 * end] - end, x[r > 0.6 * end], 2)
    decay = np.clip(-2 * fit[0] / d1, 0.3 / end, 5.0 / end) if d1 < 0 else 1.0 / end
    more = np.geomspace(end, 40 * end, 160)[1:]
    rr = np.concatenate([r[1:], more])
    xx = np.concatenate([x[1:], x[-1] + min(d1, 0.0) / decay * -np.expm1(-decay * (more - end))])
    slope = -np.sum(r[1:][b[1:] > 0.05] ** 2 * np.log(b[1:][b[1:] > 0.05])) / np.sum(r[1:][b[1:] > 0.05] ** 4)
    bb = np.concatenate([b[1:], b[-1] * np.exp(-slope * (more**2 - end**2))])
    R = xx - bb * np.expm1(xx)
    lt = wavelength**2 * thickness
    qg = np.geomspace(0.3 * pixel, q_max, 200)
    corr = 2 * np.pi / lt * (hankel_weights(qg, rr, "j0", True, None) @ (R - R[-1]))
    k = 4 * np.pi**2 / lt / area                               # counts per neutron and pixel -> 1/cm
    # the smooth term at every pixel, then ring averages: the beam is steep inside a ring
    y = k * (s / S[0] - c / C[0]) + np.interp(q, qg, corr)
    v = k**2 * (ds**2 / S[0] ** 2 + dc**2 / C[0] ** 2)
    e = np.geomspace(max(1.0 * pixel, 2.0 / end), q_max, n_rings + 1)
    i = np.digitize(q, e) - 1
    ok = (i >= 0) & (i < e.size - 1)
    cnt = np.bincount(i[ok], minlength=e.size - 1)
    use = cnt > 0
    ring = lambda z: np.bincount(i[ok], z[ok], e.size - 1)[use] / cnt[use]  # noqa: E731
    qr, y, dy = ring(q), ring(y), np.sqrt(ring(v) / cnt[use])
    dT = S[0] / C[0] * np.sqrt(vS[0] / S[0] ** 2 + vC[0] / C[0] ** 2)
    return OpenBeam(qr, y, dy, r, x, dx, float(S[0] / C[0]), float(dT), float(r[-1]), float(wavelength),
                    float(thickness))
