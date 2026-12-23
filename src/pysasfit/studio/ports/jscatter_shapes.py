"""Models of Jscatter (R. Biehl, https://jscatter.de) that SASfit has no counterpart for: multi-shell bodies,
decorated and inhomogeneous particles and bead models (2026-12-23).

Python-only ports (no SASfit C plugin, ``c_reference=False``), written from the literature; Jscatter 1.9 serves as
regression reference in ``tests/studio/test_jscatter_models.py``. All are randomly oriented (orientation average by
Gauss-Legendre in mu = cos(angle between q and the particle axis), node count growing with q * size).

Multi-shell bodies (shell i has contrast eta_i - eta_solv; nested bodies, amplitude Σ (eta_i - eta_i+1) V_i f_i):

* ``ff_js_multishell_sphere``: p = [n, t1..t6, eta1..eta6, eta_solv];
* ``ff_js_multishell_ellipsoid``: p = [n, tp1..tp4, te1..te4, eta1..eta4, eta_solv], polar / equatorial thicknesses;
* ``ff_js_multishell_cylinder``: p = [n, L, t1..t4, eta1..eta4, eta_solv, caps, h], radial shells of length L,
  optional spherical caps (Kaya & Souza 2004) of radius sqrt(r_i^2 + h^2) whose centres lie h beyond the flat ends;
* ``ff_js_multishell_disc``: p = [n, r1..r4, t1..t4, eta1..eta4, eta_solv], shells around the disc in radius and
  thickness (R_i = Σ r, D_i = 2 Σ t);
* ``ff_js_multishell_bicelle``: p = [n, R, t1..t4, r1..r4, p_rim, eta1..eta4, etar1..etar4, eta_solv], disc of radius
  R with layers along the axis and a rim of superellipse cross section, (x/r_i)^(2p) + (z/(D_i/2))^(2p) = 1;
* ``ff_js_multilayer``: p = [n_box, d1..d4, eta1..eta4, n_gauss, z1..z3, s1..s3, etag1..etag3, ds, eta_solv,
  centred], |F(q)|^2 of a one-dimensional profile of boxes and Gaussians (planar cross section, no Lorentz factor),
  optional Gaussian fluctuation (width ds) of the thickness of the central layer.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
from scipy import special

from .common import make_spec
from .quadrature import gauss_legendre, tanh_sinh_ab

__all__ = ["SPECS"]

SPECS = []
_JS = "Jscatter"
_MENU = "menu:Jscatter models/"


def _add(name, f, pars, sample, *, sub, label, notes="", amplitude=None, volume=None, rtol=1e-9, reduced=None,
         reduced_label="q R"):  # fmt: skip
    d = make_spec(name, f, pars, sample, amplitude=amplitude, volume=volume, rtol=rtol, source="", notes=notes,
                  label=label, group=_MENU + sub, c_reference=False, reduced=reduced, reduced_label=reduced_label)  # fmt: skip
    d["origin"] = _JS
    SPECS.append(d)


def _count(x, name, lo=1, hi=None):
    n = round(float(x))
    if n < lo or (hi is not None and n > hi):
        raise ValueError(f"{name} must be in [{lo}, {hi}]" if hi is not None else f"{name} must be >= {lo}")
    return n


# --------------------------------------------------------------------------------------------------- amplitudes
def sph(x):
    """3 (sin x - x cos x)/x^3 (normalised sphere amplitude)."""
    x = np.asarray(x, float)
    small = np.abs(x) < 1e-2
    xs = np.where(small, 1.0, x)
    x2 = x * x
    return np.where(small, 1.0 - x2 / 10.0 + x2 * x2 / 280.0, 3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3)


def lam(x):
    """2 J1(x)/x (normalised disc amplitude)."""
    x = np.asarray(x, float)
    small = np.abs(x) < 1e-3
    xs = np.where(small, 1.0, x)
    return np.where(small, 1.0 - x * x / 8.0, 2.0 * special.j1(xs) / xs)


def sinc(x):
    x = np.asarray(x, float)
    small = np.abs(x) < 1e-4
    xs = np.where(small, 1.0, x)
    return np.where(small, 1.0 - x * x / 6.0, np.sin(xs) / xs)


def annulus(k, rho):
    """∫_0^rho 2π r J0(k r) dr = 2π rho J1(k rho)/k (π rho^2 for k -> 0)."""
    return math.pi * rho * rho * lam(k * rho)


def orient_average(q, size, amp, nmin=48, nmax=3000, chunk=64):
    """(<A^2>, <A>) over random orientations of an axially symmetric particle with real amplitude amp(q, mu).

    ``amp(q[:, None], mu[None, :])`` -> array (nq, nmu); mu = cos(angle between q and the axis) on [0, 1] by
    Gauss-Legendre with nmin + 0.8 q size nodes (per chunk of q values).
    """
    q = np.asarray(q, float)
    qf = q.ravel()
    order = np.argsort(np.abs(qf))
    I = np.empty(qf.size)
    F = np.empty(qf.size)
    for s in range(0, qf.size, chunk):
        idx = order[s : s + chunk]
        qc = qf[idx]
        n = int(min(nmax, nmin + 0.8 * np.max(np.abs(qc)) * size))
        mu, w = gauss_legendre(n, 0.0, 1.0)
        A = np.asarray(amp(qc[:, None], mu[None, :]), float)
        I[idx] = (A * A) @ w
        F[idx] = A @ w
    return I.reshape(q.shape), F.reshape(q.shape)


def _volume_from(fn):
    """volume(x, p, dist): fn(P) with P[..., i] = p[i] and x in place of p[dist] (vectorised)."""

    def volume(x, p, dist=0):
        x = np.asarray(x, float)
        p = np.asarray(p, float)
        P = np.broadcast_to(p, x.shape + p.shape).copy()
        if 0 <= dist < p.size:
            P[..., dist] = x
        return np.asarray(fn(P), float)

    volume.vectorized = True
    return volume


def _layers(p, i0, n, nmax):
    """p[i0 : i0 + n] of a block of nmax values."""
    return np.asarray(p[i0 : i0 + nmax], float)[:n]


def _contrasts(eta, esol):
    """eta_i - eta_i+1 (eta_n+1 = eta_solv) of nested bodies."""
    nxt = np.append(eta[1:], esol)
    return eta - nxt


# ------------------------------------------------------------------------------------------- multi-shell sphere
_NS = 6


def _ms_sphere_parts(p):
    n = _count(p[0], "n", 1, _NS)
    t = np.abs(_layers(p, 1, n, _NS))
    eta = _layers(p, 1 + _NS, n, _NS)
    R = np.cumsum(t)
    return R, _contrasts(eta, float(p[1 + 2 * _NS]))


def _ms_sphere_f(q, p):
    R, de = _ms_sphere_parts(p)
    q = np.asarray(q, float)
    return sum(d * 4.0 / 3.0 * math.pi * r**3 * sph(q * r) for r, d in zip(R, de, strict=True))


def _ms_sphere(q, p):
    return _ms_sphere_f(q, p) ** 2


_MS_SPH = ["n"] + [f"t{i}" for i in range(1, _NS + 1)] + [f"eta{i}" for i in range(1, _NS + 1)] + ["eta_solv"]
_add("ff_js_multishell_sphere", _ms_sphere, _MS_SPH,
     {0: (1, 6, "lin"), **{i: (0.5, 5.0, "lin") for i in range(1, 7)}, **{i: (-1.0, 2.0, "lin") for i in range(7, 13)},
      13: (0.0, 0.5, "lin")}, amplitude=_ms_sphere_f, sub="Multi-shell bodies", label="Multi-shell sphere",
     volume=_volume_from(lambda P: 4.0 / 3.0 * math.pi * _sum_first(P, 1, _NS) ** 3),
     notes="Up to 6 concentric shells (t_i thickness, eta_i SLD); identical to Jscatter multiShellSphere.",
     reduced=lambda q, p: q * float(np.sum(np.abs(p[1 : 1 + round(p[0])]))))  # fmt: skip


def _sum_first(P, i0, nmax):
    """Σ |P[..., i0 : i0 + n]| with n = P[..., 0] (vectorised over leading axes)."""
    n = np.rint(P[..., 0]).astype(int)
    blk = np.abs(P[..., i0 : i0 + nmax])
    mask = np.arange(nmax) < n[..., None]
    return np.sum(blk * mask, axis=-1)


# ---------------------------------------------------------------------------------------- multi-shell ellipsoid
_NE = 4


def _ms_ell_parts(p):
    n = _count(p[0], "n", 1, _NE)
    Rp = np.cumsum(np.abs(_layers(p, 1, n, _NE)))
    Re = np.cumsum(np.abs(_layers(p, 1 + _NE, n, _NE)))
    de = _contrasts(_layers(p, 1 + 2 * _NE, n, _NE), float(p[1 + 3 * _NE]))
    return Rp, Re, de


def _ms_ell_amp(Rp, Re, de):
    def amp(q, mu):
        return sum(d * 4.0 / 3.0 * math.pi * re * re * rp * sph(q * np.sqrt(re * re * (1.0 - mu * mu) + rp * rp * mu * mu))
                   for rp, re, d in zip(Rp, Re, de, strict=True))  # fmt: skip

    return amp


def _ms_ell_avg(q, p):
    Rp, Re, de = _ms_ell_parts(p)
    return orient_average(q, 2.0 * max(Rp[-1], Re[-1]), _ms_ell_amp(Rp, Re, de))


def _ms_ell(q, p):
    return _ms_ell_avg(q, p)[0]


def _ms_ell_f(q, p):
    return _ms_ell_avg(q, p)[1]


_MS_ELL = (["n"] + [f"tp{i}" for i in range(1, _NE + 1)] + [f"te{i}" for i in range(1, _NE + 1)]
           + [f"eta{i}" for i in range(1, _NE + 1)] + ["eta_solv"])  # fmt: skip
_add("ff_js_multishell_ellipsoid", _ms_ell, _MS_ELL,
     {0: (1, 4, "lin"), **{i: (0.5, 5.0, "lin") for i in range(1, 9)}, **{i: (-1.0, 2.0, "lin") for i in range(9, 13)},
      13: (0.0, 0.5, "lin")}, amplitude=_ms_ell_f, sub="Multi-shell bodies", label="Multi-shell ellipsoid of revolution",
     volume=_volume_from(lambda P: 4.0 / 3.0 * math.pi * _sum_first(P, 1, _NE) * _sum_first(P, 1 + _NE, _NE) ** 2),
     notes="Up to 4 shells with polar thickness tp_i and equatorial thickness te_i; identical to Jscatter "
           "multiShellEllipsoid (which integrates adaptively).",
     reduced=lambda q, p: q * float(np.sum(np.abs(p[5 : 5 + round(p[0])]))))  # fmt: skip


# ----------------------------------------------------------------------------- multi-shell cylinder (with caps)
def cap_pair(q, mu, r, L, h, ncap=None):
    """Amplitude of the two spherical caps (radius R = sqrt(r^2 + h^2), centres at ±(L/2 + h)) of a cylinder of radius
    r and length L (Kaya & Souza 2004, eq. 1): 4π R^3 ∫_{-h/R}^1 cos(q mu (R t + h + L/2)) (1 - t^2) J1(k R s)/(k R s) dt,
    s = sqrt(1 - t^2), k = q sqrt(1 - mu^2)."""
    R = math.hypot(r, h)
    if R == 0.0:
        return np.zeros(np.broadcast(q, mu).shape)
    qmax = float(np.max(np.abs(q))) if np.size(q) else 0.0
    n = ncap or int(min(400, 24 + 0.6 * qmax * (R + abs(h) + 0.5 * L)))
    t, w = gauss_legendre(n, -h / R, 1.0)
    s2 = 1.0 - t * t
    k = q * np.sqrt(np.clip(1.0 - mu * mu, 0.0, None))
    ph = np.cos((q * mu)[..., None] * (R * t + h + 0.5 * L))
    return 4.0 * math.pi * R**3 * np.sum(ph * s2 * 0.5 * lam(k[..., None] * R * np.sqrt(s2)) * w, axis=-1)


def cap_volume(r, h):
    """Volume of one Kaya-Souza cap: π (R + h)^2 (2R - h)/3, R = sqrt(r^2 + h^2)."""
    R = np.hypot(r, h)
    return math.pi * (R + h) ** 2 * (2.0 * R - h) / 3.0


def cylinder_amp(q, mu, r, L, caps=False, h=0.0):
    """Amplitude (volume-weighted) of a cylinder of radius r, length L, with optional caps."""
    k = q * np.sqrt(np.clip(1.0 - mu * mu, 0.0, None))
    a = math.pi * r * r * L * lam(k * r) * sinc(0.5 * q * mu * L)
    if caps:
        a = a + cap_pair(q, mu, r, L, h)
    return a


def cylinder_volume(r, L, caps=False, h=0.0):
    return math.pi * r * r * L + (2.0 * cap_volume(r, h) if caps else 0.0)


_NC = 4


def _ms_cyl_parts(p):
    n = _count(p[0], "n", 1, _NC)
    L = float(p[1])
    R = np.cumsum(np.abs(_layers(p, 2, n, _NC)))
    de = _contrasts(_layers(p, 2 + _NC, n, _NC), float(p[2 + 2 * _NC]))
    caps = round(float(p[3 + 2 * _NC])) != 0
    h = float(p[4 + 2 * _NC])
    if L <= 0 and not caps:
        raise ValueError("L > 0 required (or caps)")
    if L < 0:
        raise ValueError("L >= 0 required")
    return R, de, L, caps, h


def _ms_cyl_avg(q, p):
    R, de, L, caps, h = _ms_cyl_parts(p)

    def amp(qq, mu):
        return sum(d * cylinder_amp(qq, mu, r, L, caps, h) for r, d in zip(R, de, strict=True))

    size = max(L + (2.0 * (math.hypot(R[-1], h) + h) if caps else 0.0), 2.0 * R[-1])
    return orient_average(q, size, amp)


def _ms_cyl(q, p):
    return _ms_cyl_avg(q, p)[0]


def _ms_cyl_f(q, p):
    return _ms_cyl_avg(q, p)[1]


def _ms_cyl_vol(P):
    r = _sum_first(P, 2, _NC)
    L = P[..., 1]
    caps = np.rint(P[..., 3 + 2 * _NC]) != 0
    h = P[..., 4 + 2 * _NC]
    return math.pi * r * r * L + np.where(caps, 2.0 * cap_volume(r, h), 0.0)


_MS_CYL = (["n", "L"] + [f"t{i}" for i in range(1, _NC + 1)] + [f"eta{i}" for i in range(1, _NC + 1)]
           + ["eta_solv", "caps", "h"])  # fmt: skip
_add("ff_js_multishell_cylinder", _ms_cyl, _MS_CYL,
     {0: (1, 4, "lin"), 1: (5.0, 60.0, "lin"), **{i: (0.5, 4.0, "lin") for i in range(2, 6)},
      **{i: (-1.0, 2.0, "lin") for i in range(6, 10)}, 10: (0.0, 0.5, "lin")}, amplitude=_ms_cyl_f,
     sub="Multi-shell bodies", label="Multi-shell cylinder (optional spherical caps)", volume=_volume_from(_ms_cyl_vol),
     notes="Radial shells of common length L; caps = 1 adds spherical caps (Kaya & Souza 2004) of radius "
           "sqrt(r_i^2 + h^2) to every shell. Identical to Jscatter multiShellCylinder for flat ends and for h = 0; "
           "for h != 0 Jscatter uses the cylinder radius instead of the cap radius in the cap integrand.",
     reduced=lambda q, p: q * float(p[1]), reduced_label="q L")  # fmt: skip


# ------------------------------------------------------------------------------------------- multi-shell disc
def _ms_disc_parts(p):
    n = _count(p[0], "n", 1, _NC)
    R = np.cumsum(np.abs(_layers(p, 1, n, _NC)))
    D = 2.0 * np.cumsum(np.abs(_layers(p, 1 + _NC, n, _NC)))
    de = _contrasts(_layers(p, 1 + 2 * _NC, n, _NC), float(p[1 + 3 * _NC]))
    return R, D, de


def _ms_disc_avg(q, p):
    R, D, de = _ms_disc_parts(p)

    def amp(qq, mu):
        return sum(d * cylinder_amp(qq, mu, r, dd) for r, dd, d in zip(R, D, de, strict=True))

    return orient_average(q, max(D[-1], 2.0 * R[-1]), amp)


def _ms_disc(q, p):
    return _ms_disc_avg(q, p)[0]


def _ms_disc_f(q, p):
    return _ms_disc_avg(q, p)[1]


_MS_DISC = (["n"] + [f"r{i}" for i in range(1, _NC + 1)] + [f"t{i}" for i in range(1, _NC + 1)]
            + [f"eta{i}" for i in range(1, _NC + 1)] + ["eta_solv"])  # fmt: skip
_add("ff_js_multishell_disc", _ms_disc, _MS_DISC,
     {0: (1, 4, "lin"), **{i: (2.0, 10.0, "lin") for i in range(1, 5)}, **{i: (0.2, 2.0, "lin") for i in range(5, 9)},
      **{i: (-1.0, 2.0, "lin") for i in range(9, 13)}, 13: (0.0, 0.5, "lin")}, amplitude=_ms_disc_f,
     sub="Multi-shell bodies", label="Multi-shell disc",
     volume=_volume_from(lambda P: 2.0 * math.pi * _sum_first(P, 1, _NC) ** 2 * _sum_first(P, 1 + _NC, _NC)),
     notes="Shells enclose the disc in radius (r_i) and thickness (t_i on both faces; the core has thickness 2 t1); "
           "identical to Jscatter multiShellDisc.",
     reduced=lambda q, p: q * float(np.sum(np.abs(p[1 : 1 + round(p[0])]))))  # fmt: skip


# ----------------------------------------------------------------------------------------- multi-shell bicelle
def rim_amp(q, mu, R, rr, zmax, prim, h=1.0 / 16.0):
    """Amplitude of a rim around a disc of radius R: for |z| < zmax the annulus from R to
    R + rr (1 - (z/zmax)^(2p))^(1/(2p)) (superellipse cross section)."""
    if rr <= 0.0 or zmax <= 0.0:
        return np.zeros(np.broadcast(q, mu).shape)
    z, _zc, w = tanh_sinh_ab(0.0, zmax, h)
    u = np.clip(1.0 - (z / zmax) ** (2.0 * prim), 0.0, None)
    rout = R + rr * u ** (1.0 / (2.0 * prim))
    k = (q * np.sqrt(np.clip(1.0 - mu * mu, 0.0, None)))[..., None]
    ann = annulus(k, rout) - annulus(k, R)
    return 2.0 * np.sum(np.cos((q * mu)[..., None] * z) * ann * w, axis=-1)


def rim_volume(R, rr, zmax, prim):
    """Volume of the superellipse rim: 2∫_0^zmax π ((R + rr u^(1/2p))^2 - R^2) dz, u = 1 - (z/zmax)^(2p)."""
    a = 1.0 / (2.0 * prim)
    # ∫_0^1 (1 - s^(2p))^m ds = Γ(1+m) Γ(1+1/(2p)) / Γ(1+m+1/(2p))
    def I(m):
        return special.gamma(1.0 + m) * special.gamma(1.0 + a) / special.gamma(1.0 + m + a)

    return 2.0 * math.pi * zmax * (2.0 * R * rr * I(a) + rr * rr * I(2.0 * a))


_NB = 4


def _bicelle_parts(p):
    n = _count(p[0], "n", 1, _NB)
    R = float(p[1])
    D = 2.0 * np.cumsum(np.abs(_layers(p, 2, n, _NB)))
    rr = np.cumsum(np.abs(_layers(p, 2 + _NB, n, _NB)))
    prim = float(p[2 + 2 * _NB])
    de = _contrasts(_layers(p, 3 + 2 * _NB, n, _NB), float(p[3 + 4 * _NB]))
    der = _contrasts(_layers(p, 3 + 3 * _NB, n, _NB), float(p[3 + 4 * _NB]))
    if R < 0 or prim <= 0:
        raise ValueError("R >= 0 and p_rim > 0 required")
    return R, D, rr, prim, de, der


def _bicelle_avg(q, p):
    R, D, rr, prim, de, der = _bicelle_parts(p)

    def amp(qq, mu):
        a = 0.0
        for i in range(D.size):
            a = a + de[i] * cylinder_amp(qq, mu, R, D[i]) + der[i] * rim_amp(qq, mu, R, rr[i], 0.5 * D[i], prim)
        return a

    return orient_average(q, max(D[-1], 2.0 * (R + rr[-1])), amp)


def _bicelle(q, p):
    return _bicelle_avg(q, p)[0]


def _bicelle_f(q, p):
    return _bicelle_avg(q, p)[1]


def _bicelle_vol(P):
    R = P[..., 1]
    D = 2.0 * _sum_first(P, 2, _NB)
    rr = _sum_first(P, 2 + _NB, _NB)
    prim = P[..., 2 + 2 * _NB]
    return math.pi * R * R * D + rim_volume(R, rr, 0.5 * D, prim)


_BIC = (["n", "R"] + [f"t{i}" for i in range(1, _NB + 1)] + [f"r{i}" for i in range(1, _NB + 1)] + ["p_rim"]
        + [f"eta{i}" for i in range(1, _NB + 1)] + [f"etar{i}" for i in range(1, _NB + 1)] + ["eta_solv"])  # fmt: skip
_add("ff_js_multishell_bicelle", _bicelle, _BIC,
     {0: (1, 4, "lin"), 1: (5.0, 20.0, "lin"), **{i: (0.3, 2.0, "lin") for i in range(2, 6)},
      **{i: (0.3, 2.0, "lin") for i in range(6, 10)}, 10: (0.7, 3.0, "lin"), **{i: (-1.0, 2.0, "lin") for i in range(11, 19)},
      19: (0.0, 0.5, "lin")}, amplitude=_bicelle_f, sub="Multi-shell bodies",
     label="Multi-shell bicelle (disc with superellipse rim)", volume=_volume_from(_bicelle_vol),
     notes="Disc of radius R with layers t_i (core thickness 2 t1) and a rim whose layer i has thickness r_i at the "
           "equator and the shape (x/r)^(2p) + (z/(D/2))^(2p) = 1 (p = 1 round, p >> 1 rectangular). Equals Jscatter "
           "multiShellBicelle with dR = 0 (Jscatter's default smears R by 1 %).",
     reduced=lambda q, p: q * float(p[1]))  # fmt: skip


# ---------------------------------------------------------------------------------------------------- multilayer
_NBOX, _NG = 4, 3
_GH_X, _GH_W = np.polynomial.hermite.hermgauss(24)


def _multilayer_profile(p):
    nb = _count(p[0], "n_box", 0, _NBOX)
    i = 1
    d = np.abs(_layers(p, i, nb, _NBOX))
    i += _NBOX
    eb = _layers(p, i, nb, _NBOX)
    i += _NBOX
    ng = _count(p[i], "n_gauss", 0, _NG)
    i += 1
    zg = _layers(p, i, ng, _NG)
    i += _NG
    sg = np.abs(_layers(p, i, ng, _NG))
    i += _NG
    eg = _layers(p, i, ng, _NG)
    i += _NG
    ds, esol, centred = float(p[i]), float(p[i + 1]), round(float(p[i + 2]))
    if nb + ng == 0:
        raise ValueError("n_box + n_gauss >= 1 required")
    edges = np.r_[0.0, np.cumsum(d)]
    if centred and nb:
        edges = edges - edges[-1] / 2.0
    return edges, eb - esol, zg, sg, eg - esol, abs(ds)


def _multilayer_amp(q, edges, deb, zg, sg, deg):
    """Complex amplitude Σ box + Σ Gauss of the profile (q has the shape of the output)."""
    q = np.asarray(q, float)
    re = np.zeros(q.shape)
    im = np.zeros(q.shape)
    for k in range(deb.size):
        d = edges[k + 1] - edges[k]
        a = 0.5 * (edges[k + 1] + edges[k])
        f = deb[k] * d * sinc(0.5 * q * d)
        re, im = re + f * np.cos(q * a), im + f * np.sin(q * a)
    for k in range(deg.size):
        f = deg[k] * sg[k] * np.exp(-0.5 * (q * sg[k]) ** 2)
        re, im = re + f * np.cos(q * zg[k]), im + f * np.sin(q * zg[k])
    return re, im


def _multilayer_both(q, p):
    edges, deb, zg, sg, deg, ds = _multilayer_profile(p)
    pos = np.r_[0.5 * (edges[1:] + edges[:-1]) if deb.size else [], zg]
    centre = 0.5 * (pos.min() + pos.max())
    if ds == 0.0:
        re, im = _multilayer_amp(q, edges, deb, zg, sg, deg)
        return re * re + im * im, re
    I = 0.0
    F = 0.0
    for x, w in zip(math.sqrt(2.0) * ds * _GH_X, _GH_W / math.sqrt(math.pi), strict=True):
        dx = 0.5 * x  # every edge and position beyond the centre moves by +dx, the others by -dx
        e2 = edges + np.where(edges > centre, dx, -dx)
        z2 = zg + np.where(zg > centre, dx, -dx)
        if deb.size and np.any(np.diff(e2) < 0):
            continue  # thinner than nothing: not possible, weight dropped (ds << layer thickness intended)
        re, im = _multilayer_amp(q, e2, deb, z2, sg, deg)
        I = I + w * (re * re + im * im)
        F = F + w * re
    return I, F


def _multilayer(q, p):
    return _multilayer_both(q, p)[0]


def _multilayer_f(q, p):
    return _multilayer_both(q, p)[1]


_ML = (["n_box"] + [f"d{i}" for i in range(1, _NBOX + 1)] + [f"eta{i}" for i in range(1, _NBOX + 1)] + ["n_gauss"]
       + [f"z{i}" for i in range(1, _NG + 1)] + [f"s{i}" for i in range(1, _NG + 1)]
       + [f"etag{i}" for i in range(1, _NG + 1)] + ["ds", "eta_solv", "centred"])  # fmt: skip
_add("ff_js_multilayer", _multilayer, _ML,
     {0: (1, 4, "lin"), **{i: (0.5, 3.0, "lin") for i in range(1, 5)}, **{i: (-1.0, 2.0, "lin") for i in range(5, 9)},
      9: (0, 3, "lin"), **{i: (-3.0, 3.0, "lin") for i in range(10, 13)}, **{i: (0.2, 1.0, "lin") for i in range(13, 16)},
      **{i: (-1.0, 2.0, "lin") for i in range(16, 19)}, 19: (0.0, 0.3, "lin"), 20: (0.0, 0.5, "lin")},
     amplitude=_multilayer_f, sub="Multi-shell bodies", label="Multilayer profile (boxes and Gaussians)",
     notes="|F(q)|^2 of a planar density profile (units [eta]^2 length^2, no Lorentz factor: multiply by 2π A/q^2 for "
           "randomly oriented sheets of area A). The amplitude returned is Re F. Box layers d_i from z = 0 (centred = 1: "
           "around z = 0), Gaussian layers at z_i with width s_i and area eta_i s_i. ds: Gaussian fluctuation of the "
           "thickness of the central layer (Gauss-Hermite average; Jscatter: 23 points within ±2 ds). Identical to "
           "Jscatter multilayer for ds = 0.",
     reduced_label="q d")  # fmt: skip


# ======================================================================================= decorated core-shell spheres
# Decorations at N independent, uniformly distributed positions on the particle (overlaps between decorations
# neglected): I = A_cs^2 + 2 N A_cs <a> + N <|a|^2> + N (N - 1) <a>^2 with <a> the decoration amplitude averaged over
# its position (= its excess density spherically averaged about the particle centre) and <|a|^2> its own form factor.
_NSH = 3


def _core_shell_radii(p, i0):
    """(radii R_1 = R_core, R_2, ..., SLDs of core and shells) from p[i0:] = [R_core, n_sh, t1..t3, eta_core,
    eta1..eta3, eta_solv]."""
    Rc = float(p[i0])
    nsh = _count(p[i0 + 1], "n_sh", 0, _NSH)
    t = np.abs(np.asarray(p[i0 + 2 : i0 + 2 + nsh], float))
    radii = np.r_[Rc, Rc + np.cumsum(t)]
    etas = np.r_[float(p[i0 + 2 + _NSH]), np.asarray(p[i0 + 3 + _NSH : i0 + 3 + _NSH + nsh], float)]
    esol = float(p[i0 + 3 + 2 * _NSH])
    if Rc < 0:
        raise ValueError("R_core >= 0 required")
    return radii, etas, esol


def _cs_amp(q, radii, etas, esol):
    de = _contrasts(etas, esol)
    q = np.asarray(q, float)
    return sum(d * 4.0 / 3.0 * math.pi * r**3 * sph(q * r) for r, d in zip(radii, de, strict=True))


def _env(r, radii, etas, esol):
    """SLD of the core-shell particle (or the solvent) at radius r."""
    idx = np.searchsorted(radii, r, side="right")
    return np.r_[etas, esol][idx]


def _radial_mean_amp(q, w, drho, edges, h=1.0 / 16.0):
    """∫ 4π r^2 j0(q r) w(r) drho(r) dr over the segments between ``edges`` (w, drho: functions of r arrays)."""
    q = np.asarray(q, float)
    out = np.zeros(q.shape)
    for a, b in itertools.pairwise(edges):
        if b <= a:
            continue
        r, _, wr = tanh_sinh_ab(a, b, h)
        f = 4.0 * math.pi * r * r * w(r) * drho(r) * wr
        out = out + sinc(q[..., None] * r) @ f
    return out


def _slice_ff(q, zseg, zref, rho_max, edge_fn, h=1.0 / 16.0, nmin=40):
    """<|A|^2> over orientations of an axially symmetric excess density given in slices: at height z the slice is a
    set of annuli, ``edge_fn(z)`` -> (edges (nz, m+1) with edges[:, 0] = 0, drho (nz, m)); ``rho_max(z)`` its outer
    radius. A(q, mu) = ∫ dz exp(i q mu (z - zref)) Σ_j drho_j [annulus(k, e_j+1) - annulus(k, e_j)]."""
    zs, ws = [], []
    for a, b in itertools.pairwise(zseg):
        if b > a:
            z, _, w = tanh_sinh_ab(a, b, h)
            zs.append(z)
            ws.append(w)
    z = np.concatenate(zs)
    wz = np.concatenate(ws)
    edges, drho = edge_fn(z)
    size = 2.0 * max(float(np.max(np.abs(z - zref))), float(np.max(rho_max(z))))

    def mod2(qq, mu):
        k = qq * np.sqrt(np.clip(1.0 - mu * mu, 0.0, None))
        ann = annulus(k[..., None, None], edges[None, None, :, :])  # (nq, nmu, nz, m+1)
        S = np.sum(drho * (ann[..., 1:] - ann[..., :-1]), axis=-1) * wz  # (nq, nmu, nz)
        ph = (qq * mu)[..., None] * (z - zref)
        re = np.sum(S * np.cos(ph), axis=-1)
        im = np.sum(S * np.sin(ph), axis=-1)
        return re * re + im * im

    q = np.asarray(q, float)
    qf = q.ravel()
    out = np.empty(qf.size)
    for s in range(0, qf.size, 8):
        qc = qf[s : s + 8]
        n = int(min(800, nmin + 0.8 * np.max(np.abs(qc)) * size))
        mu, w = gauss_legendre(n, 0.0, 1.0)
        out[s : s + 8] = mod2(qc[:, None], mu[None, :]) @ w
    return out.reshape(q.shape)


def _layer_edges(z, radii, rho_cap):
    """Annulus edges at height z: 0, the crossings sqrt(R_i^2 - z^2) of the spheres R_i (clipped to [0, rho_cap]) and
    rho_cap -> shape (nz, len(radii) + 2)."""
    cr = np.sqrt(np.clip(radii[None, :] ** 2 - z[:, None] ** 2, 0.0, None))
    cap = rho_cap[:, None]
    return np.concatenate([np.zeros((z.size, 1)), np.minimum(cr, cap), cap], axis=1)


def _decorated(q, A0, Nd, mean_a, ff_a):
    return A0**2 + 2.0 * Nd * A0 * mean_a + Nd * ff_a + Nd * (Nd - 1.0) * mean_a**2


# ---------------------------------------------------------------------------------------------- drop decorated
def _drop_parts(q, p):
    radii, etas, esol = _core_shell_radii(p, 0)
    i = 4 + 2 * _NSH
    Rd, Nd, H, ed, cut = float(p[i]), float(p[i + 1]), float(p[i + 2]), float(p[i + 3]), round(float(p[i + 4]))
    if Rd <= 0 or Nd < 0:
        raise ValueError("R_drop > 0 and N_drop >= 0 required")
    q = np.asarray(q, float)
    Rout = radii[-1]
    D = Rout + H
    A0 = _cs_amp(q, radii, etas, esol)
    if D < 0:
        raise ValueError("R_out + H_drop >= 0 required")
    if D - Rd >= Rout:  # drop entirely outside the core-shell particle
        a = (ed - esol) * 4.0 / 3.0 * math.pi * Rd**3 * sph(q * Rd)
        return A0, Nd, a * sinc(q * D), a * a
    etas_dec = etas if cut else np.full(etas.shape, ed)

    def drho(r):
        return np.where(r < Rout, etas_dec[np.minimum(np.searchsorted(radii, r, side="right"), etas.size - 1)]
                        - _env(r, radii, etas, esol), ed - esol)  # fmt: skip

    def wfrac(r):
        c = (r * r + D * D - Rd * Rd) / (2.0 * np.maximum(r * D, 1e-300))
        return 0.5 * (1.0 - np.clip(c, -1.0, 1.0))

    rlo = max(D - Rd, 0.0)
    redges = np.unique(np.clip(np.r_[rlo, abs(D - Rd), D + Rd, radii], rlo, D + Rd))
    mean_a = _radial_mean_amp(q, wfrac, drho, redges)

    def edge_fn(z):
        rmax = np.sqrt(np.clip(Rd * Rd - (z - D) ** 2, 0.0, None))
        e = _layer_edges(z, radii, rmax)
        dr = np.r_[etas_dec - etas, ed - esol]
        return e, np.broadcast_to(dr, (z.size, dr.size))

    zcross = (radii**2 + D * D - Rd * Rd) / (2.0 * D) if D > 0 else np.zeros(0)  # sphere R_i meets the drop surface
    zseg = np.unique(np.clip(np.r_[D - Rd, D + Rd, radii, -radii, zcross], D - Rd, D + Rd))
    ff = _slice_ff(q, zseg, D, lambda z: np.sqrt(np.clip(Rd * Rd - (z - D) ** 2, 0.0, None)), edge_fn)
    return A0, Nd, mean_a, ff


def _drop(q, p):
    return _decorated(q, *_drop_parts(q, p))


def _drop_f(q, p):
    A0, Nd, mean_a, _ff = _drop_parts(q, p)
    return A0 + Nd * mean_a


_CS = ["R_core", "n_sh"] + [f"t{i}" for i in range(1, _NSH + 1)] + ["eta_core"] + [f"eta{i}" for i in range(1, _NSH + 1)] + ["eta_solv"]
_add("ff_js_drop_decorated_core_shell", _drop, _CS + ["R_drop", "N_drop", "H_drop", "eta_drop", "cut"],
     {0: (10.0, 30.0, "lin"), 1: (0, 3, "lin"), **{i: (0.5, 3.0, "lin") for i in range(2, 5)}, 5: (-0.5, 1.0, "lin"),
      **{i: (-0.5, 1.5, "lin") for i in range(6, 9)}, 9: (0.0, 0.3, "lin"), 10: (1.0, 5.0, "lin"), 11: (0, 60, "lin"),
      12: (-3.0, 5.0, "lin"), 13: (0.5, 3.0, "lin")}, amplitude=_drop_f, sub="Decorated and inhomogeneous",
     label="Core-shell sphere decorated with drops",
     notes="N_drop spheres (radius R_drop, SLD eta_drop) with centres at R_out + H_drop, independent random positions "
           "(no inter-drop structure); cut = 0: the drop replaces core/shell where it overlaps them, cut = 1: only "
           "the part outside R_out exists. Jscatter dropDecoratedCoreShell places the drops on a Fibonacci lattice "
           "or quasi-randomly and builds them from grid points: agreement at low q.",
     reduced=lambda q, p: q * (float(p[0]) + float(np.sum(np.abs(p[2 : 2 + round(p[1])])))))  # fmt: skip


# ---------------------------------------------------------------------------------------------- raft decorated
def _raft_parts(q, p):
    radii, etas, esol = _core_shell_radii(p, 0)
    i = 4 + 2 * _NSH
    Rr, Nr = float(p[i]), float(p[i + 1])
    er = np.asarray(p[i + 2 : i + 2 + _NSH], float)[: radii.size - 1]
    if radii.size < 2:
        raise ValueError("rafts need at least one shell (n_sh >= 1)")
    if Rr <= 0 or Nr < 0:
        raise ValueError("R_raft > 0 and N_raft >= 0 required")
    q = np.asarray(q, float)
    A0 = _cs_amp(q, radii, etas, esol)
    Rc, Rout = radii[0], radii[-1]
    dsh = er - etas[1:]  # excess of the raft in each shell layer

    def drho(r):
        idx = np.clip(np.searchsorted(radii, r, side="right") - 1, 0, dsh.size - 1)
        return np.where((r >= Rc) & (r <= Rout), dsh[idx], 0.0)

    def wfrac(r):
        s = np.clip(Rr / np.maximum(r, 1e-300), 0.0, 1.0)
        return 0.5 * (1.0 - np.sqrt(1.0 - s * s))

    redges = np.unique(np.r_[radii, np.clip(Rr, Rc, Rout)])
    mean_a = _radial_mean_amp(q, wfrac, drho, redges)

    def edge_fn(z):
        e = _layer_edges(z, radii, np.full(z.size, Rr))
        dr = np.r_[0.0, dsh, 0.0]
        return e, np.broadcast_to(dr, (z.size, dr.size))

    zlo = math.sqrt(max(Rc * Rc - Rr * Rr, 0.0))
    zseg = np.unique(np.clip(np.r_[zlo, Rout, radii, np.sqrt(np.clip(radii**2 - Rr * Rr, 0.0, None))], zlo, Rout))
    ff = _slice_ff(q, zseg, 0.5 * (zlo + Rout), lambda z: np.full(z.shape, Rr), edge_fn)
    return A0, Nr, mean_a, ff


def _raft(q, p):
    return _decorated(q, *_raft_parts(q, p))


def _raft_f(q, p):
    A0, Nr, mean_a, _ff = _raft_parts(q, p)
    return A0 + Nr * mean_a


_add("ff_js_raft_decorated_core_shell", _raft, _CS + ["R_raft", "N_raft"] + [f"etar{i}" for i in range(1, _NSH + 1)],
     {0: (10.0, 30.0, "lin"), 1: (1, 3, "lin"), **{i: (0.5, 3.0, "lin") for i in range(2, 5)}, 5: (-0.5, 1.0, "lin"),
      **{i: (-0.5, 1.5, "lin") for i in range(6, 9)}, 9: (0.0, 0.3, "lin"), 10: (2.0, 8.0, "lin"), 11: (0, 40, "lin"),
      **{i: (-0.5, 1.5, "lin") for i in range(12, 15)}}, amplitude=_raft_f, sub="Decorated and inhomogeneous",
     label="Core-shell sphere with rafts in the shell",
     notes="N_raft patches of the shell (columns of radius R_raft along a radius, through all shell layers) with "
           "their own SLD etar_i per layer, at independent random positions. Jscatter raftDecoratedCoreShell builds "
           "the rafts from grid points on a Fibonacci lattice: agreement at low q.",
     reduced=lambda q, p: q * (float(p[0]) + float(np.sum(np.abs(p[2 : 2 + round(p[1])])))))  # fmt: skip


# ==================================================================================== inhomogeneous sphere / cylinder
# N drops (spheres) at independent uniform positions in a region of the particle (core, shell or both): with the
# normalised amplitude F_reg of the region (Fourier transform of the uniform position density),
# I = |A_host + Σ_k N_k a_k F_k|^2 + Σ_k N_k a_k^2 (1 - F_k^2), N_k = V_k / D_drops^3, a_k = (eta_drop - eta_k) V_d Φ.
def _where_regions(where):
    w = round(float(where))
    if w not in (0, 1, 2):
        raise ValueError("where must be 0 (core), 1 (shell) or 2 (core and shell)")
    return {0: (True, False), 1: (False, True), 2: (True, True)}[w]


def _inh_sphere_parts(q, p):
    Rc, t, Rd, Dd, ec, es, ed, esol, where = (float(v) for v in p[:9])
    in_core, in_shell = _where_regions(where)
    if Rc <= 0 or t < 0 or Rd < 0 or Dd <= 0:
        raise ValueError("R_core > 0, t_shell >= 0, R_drop >= 0 and D_drops > 0 required")
    q = np.asarray(q, float)
    Ro = Rc + t
    Vc, Vo = 4.0 / 3.0 * math.pi * Rc**3, 4.0 / 3.0 * math.pi * Ro**3
    A_host = (ec - es) * Vc * sph(q * Rc) + (es - esol) * Vo * sph(q * Ro)
    vd = 4.0 / 3.0 * math.pi * Rd**3 * sph(q * Rd)
    pops = []
    if in_core:
        pops.append((Vc / Dd**3, (ed - ec) * vd, sph(q * Rc)))
    if in_shell and t > 0:
        Fs = (Vo * sph(q * Ro) - Vc * sph(q * Rc)) / (Vo - Vc)
        pops.append(((Vo - Vc) / Dd**3, (ed - es) * vd, Fs))
    return A_host, pops


def _inh_sphere(q, p):
    A, pops = _inh_sphere_parts(q, p)
    mean = A + sum(N * a * F for N, a, F in pops)
    return mean**2 + sum(N * a * a * (1.0 - F * F) for N, a, F in pops)


def _inh_sphere_f(q, p):
    A, pops = _inh_sphere_parts(q, p)
    return A + sum(N * a * F for N, a, F in pops)


_add("ff_js_inhomogeneous_sphere", _inh_sphere, ["R_core", "t_shell", "R_drop", "D_drops", "eta_core", "eta_shell",
                                                 "eta_drop", "eta_solv", "where"],
     {0: (10.0, 40.0, "lin"), 1: (0.0, 5.0, "lin"), 2: (0.5, 3.0, "lin"), 3: (4.0, 12.0, "lin"), 4: (0.5, 2.0, "lin"),
      5: (0.0, 1.5, "lin"), 6: (-0.5, 1.0, "lin"), 7: (0.0, 0.3, "lin")}, amplitude=_inh_sphere_f,
     sub="Decorated and inhomogeneous", label="Inhomogeneous sphere (drops inside a core-shell sphere)",
     volume=_volume_from(lambda P: 4.0 / 3.0 * math.pi * (P[..., 0] + np.abs(P[..., 1])) ** 3),
     notes="Drops of radius R_drop, on average one per volume D_drops^3, at independent uniform positions in the core "
           "(where = 0), the shell (1) or both (2). Jscatter inhomogeneousSphere places them on a (quasi-)random or fcc "
           "lattice: agreement up to the inter-drop structure at q ~ 2π/D_drops.",
     reduced=lambda q, p: q * (float(p[0]) + abs(float(p[1]))))  # fmt: skip


def _inh_cyl_parts(p):
    Rc, t, L, caps, h, Rd, Dd, ec, es, ed, esol, where = (float(v) for v in p[:12])
    in_core, in_shell = _where_regions(where)
    caps = round(caps) != 0
    if Rc <= 0 or t < 0 or L < 0 or Rd < 0 or Dd <= 0 or (L == 0 and not caps):
        raise ValueError("R_core > 0, t_shell >= 0, L > 0 (or caps), R_drop >= 0 and D_drops > 0 required")
    Ro = Rc + t
    Vc, Vo = cylinder_volume(Rc, L, caps, h), cylinder_volume(Ro, L, caps, h)
    return Rc, Ro, L, caps, h, Rd, Dd, ec, es, ed, esol, in_core, in_shell and t > 0, Vc, Vo


def _inh_cyl_avg(q, p):
    Rc, Ro, L, caps, h, Rd, Dd, ec, es, ed, esol, in_core, in_shell, Vc, Vo = _inh_cyl_parts(p)
    q = np.asarray(q, float)

    def both(qq, mu):
        Ac = cylinder_amp(qq, mu, Rc, L, caps, h)
        Ao = cylinder_amp(qq, mu, Ro, L, caps, h) if Ro > Rc else Ac
        vd = 4.0 / 3.0 * math.pi * Rd**3 * sph(qq * Rd)
        mean = (ec - es) * Ac + (es - esol) * Ao
        inc = 0.0
        if in_core:
            N, a, F = Vc / Dd**3, (ed - ec) * vd, Ac / Vc
            mean, inc = mean + N * a * F, inc + N * a * a * (1.0 - F * F)
        if in_shell:
            N, a, F = (Vo - Vc) / Dd**3, (ed - es) * vd, (Ao - Ac) / (Vo - Vc)
            mean, inc = mean + N * a * F, inc + N * a * a * (1.0 - F * F)
        return mean, inc

    size = max(L + (2.0 * (math.hypot(Ro, h) + h) if caps else 0.0), 2.0 * Ro)
    I_mean, F_mean = orient_average(q, size, lambda qq, mu: both(qq, mu)[0])
    I_inc, _ = orient_average(q, size, lambda qq, mu: np.sqrt(np.clip(both(qq, mu)[1], 0.0, None)))
    return I_mean + I_inc, F_mean


def _inh_cyl(q, p):
    return _inh_cyl_avg(q, p)[0]


def _inh_cyl_f(q, p):
    return _inh_cyl_avg(q, p)[1]


_add("ff_js_inhomogeneous_cylinder", _inh_cyl, ["R_core", "t_shell", "L", "caps", "h", "R_drop", "D_drops",
                                                "eta_core", "eta_shell", "eta_drop", "eta_solv", "where"],
     {0: (5.0, 15.0, "lin"), 1: (0.0, 3.0, "lin"), 2: (20.0, 80.0, "lin"), 5: (0.5, 2.0, "lin"), 6: (3.0, 8.0, "lin"),
      7: (0.5, 2.0, "lin"), 8: (0.0, 1.5, "lin"), 9: (-0.5, 1.0, "lin"), 10: (0.0, 0.3, "lin")},
     amplitude=_inh_cyl_f, sub="Decorated and inhomogeneous", label="Inhomogeneous cylinder (drops inside a cylinder)",
     volume=_volume_from(lambda P: math.pi * (P[..., 0] + np.abs(P[..., 1])) ** 2 * P[..., 2]
                         + np.where(np.rint(P[..., 3]) != 0, 2.0 * cap_volume(P[..., 0] + np.abs(P[..., 1]), P[..., 4]), 0.0)),
     notes="Cylinder (core radius R_core, radial shell t_shell, length L, optional caps as ff_js_multishell_cylinder) "
           "with drops at independent uniform positions in the core (where = 0), shell (1) or both (2). Jscatter "
           "inhomogeneousCylinder averages nconf grid configurations: agreement up to the inter-drop structure.",
     reduced=lambda q, p: q * float(p[2]), reduced_label="q L")  # fmt: skip


# ------------------------------------------------------------------------------------- ellipsoid-filled cylinder
def _efc_parts(q, p):
    R, L, Ra, Rb, phi, ec, ee, em, fpy = (float(v) for v in p[:9])
    if R <= 0 or L <= 0 or Ra <= 0 or Rb <= 0 or not 0.0 <= phi < 1.0:
        raise ValueError("R, L, R_a, R_b > 0 and 0 <= phi < 1 required")
    q = np.asarray(q, float)
    Vc = math.pi * R * R * L
    Ve = 4.0 / 3.0 * math.pi * Ra * Rb * Rb
    N = phi * Vc / Ve
    # isotropic ellipsoid amplitude moments
    mu, w = gauss_legendre(int(min(800, 48 + 0.8 * float(np.max(q, initial=0.0)) * 2 * max(Ra, Rb))), 0.0, 1.0)
    fe = sph(q[..., None] * np.sqrt(Rb * Rb * (1.0 - mu * mu) + Ra * Ra * mu * mu))
    a1 = (ee - ec) * Ve * (fe @ w)
    a2 = ((ee - ec) * Ve) ** 2 * ((fe * fe) @ w)
    F2, F1 = orient_average(q, max(L, 2.0 * R), lambda qq, m: cylinder_amp(qq, m, R, L) / Vc)
    from .sqliquid import hs_py

    Rpy = fpy * (Ra * Rb * Rb) ** (1.0 / 3.0)
    S = hs_py(q, Rpy, min(fpy**3 * phi, 0.999)) if phi > 0 else np.ones(q.shape)
    return (ec - em) * Vc, N, a1, a2, F2, F1, S


def _efc(q, p):
    Ac, N, a1, a2, F2, _F1, S = _efc_parts(q, p)
    return (Ac + N * a1) ** 2 * F2 + N * (a2 - a1 * a1 * F2) + N * a1 * a1 * (S - 1.0)


def _efc_f(q, p):
    Ac, N, a1, _a2, _F2, F1, _S = _efc_parts(q, p)
    return (Ac + N * a1) * F1


_add("ff_js_ellipsoid_filled_cylinder", _efc, ["R", "L", "R_a", "R_b", "phi", "eta_cyl", "eta_ell", "eta_matrix",
                                               "f_PY"],
     {0: (10.0, 30.0, "lin"), 1: (50.0, 200.0, "lin"), 2: (1.0, 4.0, "lin"), 3: (1.0, 4.0, "lin"), 4: (0.0, 0.3, "lin"),
      5: (0.0, 1.0, "lin"), 6: (1.0, 2.0, "lin"), 7: (-0.5, 0.5, "lin"), 8: (0.8, 1.2, "lin")}, amplitude=_efc_f,
     sub="Decorated and inhomogeneous", label="Cylinder filled with ellipsoids (Percus-Yevick)",
     volume=_volume_from(lambda P: math.pi * P[..., 0] ** 2 * P[..., 1]),
     notes="Randomly oriented cylinder holding N = phi V_cyl/V_ell randomly oriented ellipsoids with hard-sphere PY "
           "correlations (radius f_PY (R_a R_b^2)^(1/3), volume fraction f_PY^3 phi) in the decoupling approximation. "
           "Jscatter ellipsoidFilledCylinder treats a single cylinder orientation and convolves the PY structure "
           "factor with the cylinder form factor numerically (different approximation).",
     reduced=lambda q, p: q * float(p[0]))  # fmt: skip


# ================================================================================================ bead models
def _bead_debye(q, d_r2, counts, Rb, b):
    """b^2 Φ(q Rb)^2 Σ counts_k sinc(q r_k) over the distinct distances r_k (with multiplicities counts_k)."""
    q = np.asarray(q, float)
    r = np.sqrt(d_r2)
    out = np.empty(q.shape)
    qf, of = q.ravel(), out.reshape(-1)
    step = max(1, 4_000_000 // max(r.size, 1))
    for i in range(0, qf.size, step):
        of[i : i + step] = sinc(qf[i : i + step, None] * r[None, :]) @ counts
    return b * b * sph(q * Rb) ** 2 * out


def helix_beads(L, R, P, n):
    N = round(L * n / P)
    if N < 1:
        raise ValueError("L n/P >= 1 bead required")
    return N, 2.0 * math.pi / n, P / n


def _helix(q, p):
    L, R, P, n, Rb, b = (float(v) for v in p[:6])
    if P <= 0 or n <= 0 or R < 0:
        raise ValueError("P > 0, n > 0 and R >= 0 required")
    N, dphi, dh = helix_beads(L, R, P, n)
    d = np.arange(N)
    r2 = (2.0 * R * np.sin(0.5 * d * dphi)) ** 2 + (d * dh) ** 2
    counts = np.where(d == 0, float(N), 2.0 * (N - d))
    return _bead_debye(q, r2, counts, Rb, b)


_add("ff_js_ideal_helix", _helix, ["L", "R", "P", "n", "R_bead", "b"],
     {0: (2.0, 10.0, "lin"), 1: (0.1, 1.0, "lin"), 2: (0.3, 1.0, "lin"), 3: (2.0, 12.0, "lin"), 4: (0.0, 0.2, "lin"),
      5: (0.5, 2.0, "lin")}, sub="Bead models", label="Ideal helix of beads",
     notes="N = round(L n/P) beads (scattering length b, sphere radius R_bead) on a helix of radius R and pitch P, n "
           "beads per turn; exact Debye sum, I(0) = (N b)^2. Jscatter idealHelix uses point scatterers, averages "
           "numerically and normalises by its value at the first q of the call (not at q = 0).",
     reduced=lambda q, p: q * float(p[0]), reduced_label="q L")  # fmt: skip


def polygon_points(L, n, N):
    """N*n distinct bead positions along the perimeter of a regular N-gon of side L (n beads per side)."""
    if N < 3 or n < 1:
        raise ValueError("N >= 3 sides and n >= 1 bead per side required")
    ext = math.pi - (N - 2) * math.pi / N  # exterior angle
    pts = [np.zeros(2)]
    for i in range(N):
        beta = ext * i
        step = (L / n) * np.array([math.cos(beta), math.sin(beta)])
        last = pts[-1]
        pts.extend(last + step * k for k in range(1, n + 1))
    return np.array(pts[:-1])  # the last point closes the polygon on the first one


def _polygon(q, p):
    L, n, N, Rb, b = float(p[0]), _count(p[1], "n"), _count(p[2], "N", 3), float(p[3]), float(p[4])
    x = polygon_points(L, n, N)
    d = np.sqrt(np.sum((x[:, None, :] - x[None, :, :]) ** 2, axis=-1))
    iu = np.triu_indices(len(x), 1)
    r = np.r_[0.0, d[iu]]
    counts = np.r_[float(len(x)), np.full(iu[0].size, 2.0)]
    return _bead_debye(q, r * r, counts, Rb, b)


_add("ff_js_polygon_beads", _polygon, ["L", "n", "N", "R_bead", "b"],
     {0: (2.0, 10.0, "lin"), 1: (1, 20, "lin"), 2: (3, 8, "lin"), 3: (0.0, 0.3, "lin"), 4: (0.5, 2.0, "lin")},
     sub="Bead models", label="Regular polygon of beads",
     notes="Regular N-gon of side L with n beads per side (N n beads, scattering length b, sphere radius R_bead); exact "
           "Debye sum, I(0) = (N n b)^2. Jscatter polygon adds the starting bead twice (N n + 1 points).",
     reduced=lambda q, p: q * float(p[0]), reduced_label="q L")  # fmt: skip
