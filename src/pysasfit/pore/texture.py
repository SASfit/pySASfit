"""Oriented pores: the correct invariant of a two-dimensional pattern.

A sample with a symmetry axis in the detector plane (perpendicular to the beam) shows every direction of q in one
pattern. With phi the angle between q and the axis, the average over all directions in space is

    I_0(q) = int_0^(pi/2) I(q, phi) sin(phi) dphi,

not the mean over the detector ring. I_0 replaces the isotropic curve in the invariant and all porosity equations. The
higher components I_l = (2l + 1) int I P_l(cos phi) sin(phi) dphi (even l) describe the texture and are needed for the
oriented 3D model. The axis is a choice: the pattern of long pores (streak across their axis) and that of flat pores
(streak along the axis) can look the same.

q in 1/nm; reading files, the axis angle and its estimate as in :mod:`pysasfit.morph.anisotropic`.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.special import eval_legendre

__all__ = ["Texture", "load_pattern", "components", "ring_average", "find_axis", "add_map", "correct", "harmonics", "TEXTURES"]

TEXTURES = {"fibre": "long pores: axis ⊥ streak", "layer": "flat pores: axis ∥ streak",
            "angle": "axis at the angle"}


@dataclass
class Texture:
    """Reduced pattern: ``Il`` (nq, nl) and errors ``dIl`` for the orders ``ls`` at the q of the curve, the ring average,
    the axis angle [deg, from q_x towards q_y] and ``asymmetry``: moment of the part that is not mirror-symmetric about
    the axis, relative to the mean (0 for a symmetry axis in the detector plane)."""

    ls: np.ndarray
    Il: np.ndarray
    dIl: np.ndarray
    ring: np.ndarray
    axis: float
    asymmetry: float
    dropped: int = 0
    other: float = field(default=np.nan)          # int q² I_0 with the axis turned by 90 deg / with this axis
    tail: float = 0.0                              # share of the highest angular orders in the correction
    map: tuple | None = field(default=None, repr=False)      # (q, I(q, psi), pattern) for the multiple-scattering correction


def load_pattern(path, q_scale=None):
    """Two-dimensional data (:func:`pysasfit.morph.anisotropic.load_2d`: NXcanSAS, npz, text q_x q_y I [dI]) with q in
    1/nm. ``q_scale`` None: from the units of an NXcanSAS file, 1 for the other formats."""
    from ..morph.anisotropic import Data2D, load_2d

    nx = str(path).lower().endswith((".h5", ".hdf5", ".hdf", ".nxs"))
    d = load_2d(path)
    f = q_scale if q_scale else ((10.0 if d.q_unit == "A" else 1.0) if nx else 1.0)
    return Data2D(d.qx * f, d.qy * f, d.I, d.sigma, d.name, d.path, d.shape, "nm")


def find_axis(patterns, texture="fibre", angle=0.0, q_min=None, q_max=None):
    """Common axis [deg] of several patterns of one sample (mean of the cos 2 phi moments)."""
    if texture not in TEXTURES:
        raise ValueError(f"texture must be one of {', '.join(TEXTURES)}")
    if texture == "angle":
        return float(angle) % 180.0
    from ..morph.anisotropic import estimate_axis

    z = 0
    for p in patterns:
        phi, a = estimate_axis(p, q_min, q_max)
        z = z + a * np.exp(2j * np.radians(phi))
    phi = np.degrees(np.angle(z)) / 2
    return float((phi + (90.0 if texture == "fibre" else 0.0)) % 180.0)


def _bins(q, n_bins):
    e = np.geomspace(q.min(), q.max() * (1 + 1e-9), n_bins + 1)
    return np.clip(np.digitize(q, e) - 1, 0, n_bins - 1)


def _flatten(q, I, idx, n):
    """Moves every pixel to the mean q of its bin along the ring average (in finer bins); without this the pixel grid
    looks like a texture where the curve is steep."""
    cnt = np.bincount(idx, minlength=n)
    qb = np.bincount(idx, q, n) / np.maximum(cnt, 1)
    f = _bins(q, 3 * n)
    c = np.bincount(f, minlength=3 * n)
    qf, If = np.bincount(f, q, 3 * n) / np.maximum(c, 1), np.bincount(f, I, 3 * n) / np.maximum(c, 1)
    ok = (c > 0) & (If > 0)
    if ok.sum() < 3:
        return qb, cnt, np.ones_like(q)
    ref = lambda x: np.exp(np.interp(np.log(x), np.log(qf[ok]), np.log(If[ok])))  # noqa: E731
    return qb, cnt, ref(np.where(cnt > 0, qb, 1.0))[idx] / ref(q)


def _flatten_map(q, fold, I, idx, qb, n, f, passes=3, sectors=18):
    """As :func:`_flatten`, but along the curve of every direction: the slope of a streak differs from that of the ring
    average. Starts from the factors ``f``; the map I(q, angle) is refined with every pass."""
    j = np.minimum((fold / 90 * sectors).astype(int), sectors - 1)
    k = idx * sectors + j
    c = np.bincount(k, minlength=n * sectors).reshape(n, sectors)
    rows = np.flatnonzero((c > 0).sum(1) >= sectors // 2)
    if rows.size < 4:
        return f
    x = (np.arange(sectors) + 0.5) * 90 / sectors
    lq = np.log(qb[rows])
    for _ in range(passes):
        M = np.bincount(k, I * f, n * sectors).reshape(n, sectors)[rows] / np.maximum(c[rows], 1)
        for i, r in enumerate(rows):
            ok = (c[r] > 0) & (M[i] > 0)
            if ok.sum() < 2:
                return f
            M[i] = np.interp(x, x[ok], np.log(M[i, ok]))
        interp = RegularGridInterpolator((lq, x), M, bounds_error=False, fill_value=None)
        a = np.clip(fold, x[0], x[-1])
        lo, hi = lq[0] - 0.1, lq[-1] + 0.1
        g = lambda v: interp(np.column_stack([np.clip(np.log(v), lo, hi), a]))  # noqa: E731, B023
        f = np.exp(np.clip(g(qb[idx]) - g(q), -3, 3))
    return f


def _sigma(p):
    if p.sigma is not None:
        return p.sigma
    return 0.03 * np.maximum(np.abs(p.I), 1e-3 * np.median(np.abs(p.I)))


def add_map(tx, p):
    """The pattern on rings and directions (:func:`pysasfit.core.ms2d.polar_map`), needed by :func:`correct`."""
    from ..core.ms2d import polar_map

    tx.map = (*polar_map(p.qx, p.qy, p.I, 60, 60), p)
    return tx


def harmonics(f, axis, orders):
    """I_n of polar fields ``f`` (last axis: the angles of :func:`pysasfit.core.ms2d.psi_grid`), f = sum_n I_n cos(n (psi - axis)) for a
    field that is symmetric about the ``axis`` [deg]; shape (..., orders)."""
    n = f.shape[-1]
    c = np.fft.rfft(f, axis=-1) / n
    m = np.asarray(orders, int) // 2
    return (c[..., m] * np.exp(2j * m * np.radians(axis))).real * np.where(m > 0, 2.0, 1.0)


def correct(tx, q, wavelength, thickness, norm, background=0.0, scale=1.0, q_porod=None, low="constant", sesans=None,
            grid=768, n_psi=64, max_iter=40):
    """Multiple-scattering correction of a pattern that has a :attr:`Texture.map`.

    Returns (:class:`Texture`, tau, info): components and ring average of the *single* scattering, without background, on the
    rings ``q`` of :func:`components`. D in I = I_meas/c - D is smooth and calculated from the map; every pixel is corrected
    before the averages are taken, because at large q the single scattering is a small difference.
    ``scale`` multiplies the measured intensities, ``background`` is subtracted after that. ``low``: "constant" or
    "unscattered" below the first point. ``sesans`` = function(k, I(k, psi)) -> (q_low, I(q_low, psi)) of the single scattering: from
    the field above the first point to the one below it, with SESANS data; what the instrument would have measured there is then found
    iteratively. info["field"] = (k, I(k, psi)) of the single scattering."""
    from ..core import ms2d
    from ..morph.anisotropic import Data2D

    qm, M, p = tx.map
    M = scale * M - background
    k = ms2d.log_grid(min(qm[0], q[0]), max(qm[-1], q[-1]), grid)

    def step(low):
        K = ms2d.extend(qm, M, k, n_psi, low, q_porod)
        D, c, tau, bad = ms2d.single_pattern(k, K, wavelength, thickness, norm)
        return K, D, c, tau, bad

    if sesans is None:
        K, D, c, tau, bad = step(low)
        n = 1
    else:
        above = ms2d.extend(qm, M, k, n_psi, "constant", q_porod)

        def composite(rho):
            return k, ms2d.extend(qm, rho * M, k, n_psi, sesans(k, rho * above), q_porod)

        rho, factor = ms2d.start(composite, norm, wavelength**2 * thickness)
        ql, y = sesans(k, rho * above)
        y = factor * y
        inside = k < qm[0]
        for n in range(1, max_iter + 1):
            K, D, c, tau, bad = step((ql, y))
            single = K / c - D
            ql, first = sesans(k, single)
            single[inside] = ms2d.steep(k[inside], ql, first)
            back, _t = ms2d.multiple_pattern(k, single, wavelength, thickness, norm)
            new = ms2d.steep(ql, k, back)
            change = np.max(np.abs(new - y)) / np.max(np.abs(new))
            y = 0.5 * (y + new)
            if change < 1e-4:
                break
    I = (scale * p.I - background) / c - ms2d.at(k, D, p.q, np.arctan2(p.qy, p.qx))
    new = Data2D(p.qx, p.qy, I, scale * _sigma(p) / c, p.name, None, None, p.q_unit)
    q1, t = components(new, tx.axis, tx.ls[-1])
    if q1.size != q.size or not np.allclose(q1, q):
        raise ValueError(f"{p.name}: the rings changed in the multiple-scattering correction")
    t.other, t.tail = tx.other, ms2d.angular_tail(K)
    return t, tau, {"clipped": bad, "iterations": n, "field": (k, K / c - D if sesans is None else single)}


def ring_average(p, n_bins=60):
    """(q, I, dI): mean over the detector rings, right for isotropic samples only."""
    q = p.q
    idx = _bins(q, n_bins)
    qb, cnt, f = _flatten(q, p.I, idx, n_bins)
    ok = cnt > 0
    n = np.maximum(cnt, 1)
    return (qb[ok], (np.bincount(idx, p.I * f, n_bins) / n)[ok],
            (np.sqrt(np.bincount(idx, (_sigma(p) * f) ** 2, n_bins)) / n)[ok])


def components(p, axis, lmax=10, n_bins=60, sectors=45):
    """(q, :class:`Texture`) of a pattern (:class:`pysasfit.morph.anisotropic.Data2D`).

    Every ring is divided into sectors of the angle to the axis (folded to 0 … 90 deg; fewer sectors where a ring has
    few pixels) and integrated over them. Rings with gaps wider than 20 deg in the folded angle are left out."""
    q, I, s = p.q, p.I, _sigma(p)
    idx = _bins(q, n_bins)
    qb, cnt, f = _flatten(q, I, idx, n_bins)
    a = np.degrees(np.arctan2(p.qy, p.qx)) - axis
    a = (a + 90.0) % 180.0 - 90.0                             # -90 … 90: the sign is the side of the axis
    fold = np.abs(a)
    f = _flatten_map(q, fold, I, idx, qb, n_bins, f)
    y, dy = I * f, s * f
    ls = np.arange(0, int(lmax) + 1, 2)
    out, dropped = [], 0
    mir, mir0 = 0.0, 0.0
    for b in range(n_bins):
        m = idx == b
        k = int(m.sum())
        if k < 12:
            dropped += k > 0
            continue
        ns = int(np.clip(k // 4, 5, sectors))
        e = np.linspace(0, 90, ns + 1)
        j = np.minimum((fold[m] / 90 * ns).astype(int), ns - 1)
        c = np.bincount(j, minlength=ns)
        ok = c > 0
        x = 0.5 * (e[1:] + e[:-1])
        gap = np.diff(np.concatenate([[-x[ok][0]], x[ok], [180 - x[ok][-1]]])).max()
        if gap > 20 + 90 / ns:
            dropped += 1
            continue
        mean = np.bincount(j, y[m], ns)[ok] / c[ok]
        var = np.bincount(j, dy[m] ** 2, ns)[ok] / c[ok] ** 2
        # empty sectors by linear interpolation: matrix T
        T = np.array([np.interp(x, x[ok], np.eye(ok.sum())[i]) for i in range(ok.sum())]).T
        mu_e = np.cos(np.radians(e))
        W = np.empty((ls.size, ns))
        for i, l in enumerate(ls):                             # exact int P_l dmu over the sector
            pr = mu_e if l == 0 else (eval_legendre(l + 1, mu_e) - eval_legendre(l - 1, mu_e)) / (2 * l + 1)
            W[i] = (2 * l + 1) * (pr[:-1] - pr[1:])
        M = W @ T
        ring = float(y[m].mean())
        out.append((qb[b], M @ mean, np.sqrt((M**2) @ var), ring))
        # mirror symmetry about the axis: sin 2a and sin 4a moments of 2 ns sectors of the unfolded angle
        ju = np.minimum(((a[m] + 90) / 180 * 2 * ns).astype(int), 2 * ns - 1)
        cu = np.bincount(ju, minlength=2 * ns)
        if np.all(cu > 0):
            z = np.radians((np.arange(2 * ns) + 0.5) * 90 / ns - 90)
            u, vu = np.bincount(ju, y[m]) / cu, np.bincount(ju, dy[m] ** 2) / cu**2
            for h in (2, 4):
                mir += (np.sum(u * np.sin(h * z)) ** 2 - np.sum(vu * np.sin(h * z) ** 2)) / np.sum(u) ** 2
            mir0 += 1
    if len(out) < 8:
        raise ValueError(f"{p.name}: fewer than 8 rings with full azimuthal coverage")
    qq, Il, dIl, ring = (np.array(v) for v in zip(*out))
    return qq, Texture(ls, Il, dIl, ring, float(axis), float(np.sqrt(max(mir / max(mir0, 1), 0))), int(dropped))
