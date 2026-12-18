"""Batch 10 (micelles sub-batch, 2026-11-27): polymer rings, confined polymers, bottle brushes, Boucher planar
profile, sphere_2nd+R^-a_Rc, broken worm star, Jülich core-shell micelle, rod-like micelle with PRISM structure
factor and PEGylated vesicles.

* ``ff_ringpolymerCasassa``: Casassa ring, I0 √2/u D(u/√2) (D Dawson function, u = q Rg).
* ``ff_mmemberedtwistedring``, ``ff_daisylikering``: m rings of Rg,1r; non-integer m interpolates linearly between
  floor(m) and floor(m)+1 (as in C). The daisy ring had I0 twice in C (I0³ scaling, fixed).
* ``ff_polymer_confined``: I0 ₂F₂(D/2, 1; 3/2, 3; -q²R0²/6) (closed form of C via ₁F₁; at D = 2 and D = 4 the
  closed form is 0/0: mpmath hyp2f2 there).
* ``ff_dolgushev_krutyeva_polymer``: Rouse chain (N segments, <b²> = l²) in a harmonic transverse confinement
  (Dolgushev & Krutyeva 2012). Continuous chain: double integral over the contour positions μ < ν (C: cubature over
  the half square; the factor 2 of the symmetric other half was missing, I(0) was I0/2; fixed 2026-11-27).
  2026-12-12: the transverse distance A had the coefficient 1 instead of 2 at cosh a (A < 0, I(q) grew with q) and
  a = sqrt(2N/3) l/d instead of the continuum limit sqrt(8/3) N l/d of the discrete modes; fixed in C and here, the
  continuous branch now agrees with the discrete one. I0 < 0: discrete Rouse sums (C branch, eigenvectors
  cos(pπ(n-1/2)/N) since 2026-12-12), I(0) = |I0|.
  2026-12-18: the double integral is taken in t = ν - μ on geometric panels, μ on panels graded towards both
  chain ends (C: t = x⁴ substitution); the former
  96 x 96 Gauss-Legendre grid on the triangle was too coarse for q R0 >~ 100 (30 % at q R0 = 400). C works on a
  local copy of the parameters (Q and a/π were written into p[MAXPAR-2..-1] of the caller); d <= 0 and Nl <= 0
  are rejected.
* ``ff_bottlebrush_emp`` / ``_sim``: squared Hankel transform 2π ∫ r ρ(r) J0(qr) dr of the empirical / simulated
  radial profile (``ff_bottlebrush_profile_*``: the profile itself).
* ``ff_boucher_planar``: Δη √π x Γ(α/2)/Γ((α+1)/2) ₀F₁((α+1)/2; -(qx)²/4) averaged (squared) over a log-normal
  half thickness x (median t/2). ``ff_profile_boucher_planar``: (1 - (2x/T)²)^{α/2-1}.
* ``ff_sphere_2nd_r__a_rc``: as ff_sphere_r__a_rc with V_core = V_tot - |V_brush|.
* ``ff_broken_worms_star``: f Koyama worm arms joined at the centre: I0 (P + (f-1) F²)/f.
* ``ff_juelichcoreshell``: three-shell micelle (core, inner shell, star-like/parabolic corona) of the Jülich
  group; lengths in Å, scattering length densities in cm⁻², result in cm⁻¹ (C units).
* ``ff_rodlike_micelle_plusprism``: core-shell rod (elliptical core) times the PRISM structure factor of rods.
* ``ff_vesicle_peg_piecew_const`` (and the ``_thin_approx`` / ``_gaussian_thin_approx`` variants, which are
  copies of it in C): head/tail/head bilayer vesicle with PEG chains (random-walk brushes) on both sides,
  log-normal R and t.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
from scipy import integrate, special

from .common import debye, debye_amplitude, make_spec, phi_sphere
from .micelles_worm import _rma
from .quadrature import gauss_legendre
from .thin_objects import _lognorm_axis
from .worms import _koyama_f

__all__ = ["SPECS"]


def _q(q):
    return np.atleast_1d(np.asarray(q, float))


# ---------------------------------------------------------------------------------------------- rings
def _casassa(u):
    u = np.abs(np.asarray(u, float))
    small = u < 1e-4
    us = np.where(small, 1.0, u)
    return np.where(small, 1.0 - u * u / 6.0, math.sqrt(2.0) / us * special.dawsn(us / math.sqrt(2.0)))


def ringpolymer_casassa(q, p):
    """p = [Rg, dummy, dummy, I0]."""
    if p[0] < 0:
        raise ValueError("Rg >= 0 required")
    return p[3] * _casassa(_q(q) * p[0]).reshape(np.shape(q))


def _m_check(p):
    if p[0] < 0 or p[1] < 1:
        raise ValueError("Rg,1r >= 0 and m >= 1 required")


def mmemberedtwistedring(q, p):
    """p = [Rg,1r, m, dummy, I0]: P_m = P1/k + 2/k² P1² Σ_{i<k} (k-i) exp(-u² (i-1)/2), u = q Rg.

    Model of Burchard, Michel & Trappe, Macromolecules 29, 5934 (1996). Gaussian statistics require the
    junction-to-junction factor to depend on q² (exp(-q² 3Rg²/6) for junctions half a ring apart); the C code had
    exp(-u (i-1)/2), odd in q (no Guinier law), fixed 2026-12-10 (paper not checked: paywalled)."""
    _m_check(p)
    q = _q(q)
    u = q * p[0]
    P1 = _casassa(u)
    k0 = math.floor(p[1])
    w = p[1] - k0

    def pm(k):
        s = np.zeros_like(u)
        for i in range(1, k):
            s = s + (k - i) * np.exp(-0.5 * u * u * (i - 1.0))
        return P1 / k + 2.0 / (k * k) * P1 * P1 * s

    return (p[3] * ((1.0 - w) * pm(k0) + w * pm(k0 + 1))).reshape(np.shape(q) if np.ndim(q) else ())


def daisylikering(q, p):
    """p = [Rg,1r, m, dummy, I0]: P_m = (P1 + (k-1) P1²)/k."""
    _m_check(p)
    q = _q(q)
    P1 = _casassa(q * p[0])
    k0 = math.floor(p[1])
    w = p[1] - k0

    def pm(k):
        return (P1 + (k - 1.0) * P1 * P1) / k

    return p[3] * ((1.0 - w) * pm(k0) + w * pm(k0 + 1))


# ---------------------------------------------------------------------------------------------- confined polymers
def _pc_closed(X, D):
    return 12.0 * (6.0 - 4.0 * X + D * X - 6.0 * special.hyp1f1(D / 2.0 - 2.0, -0.5, -X / 6.0)) / (
        (D - 4.0) * (D - 2.0) * X * X)


def polymer_confined(q, p):
    """p = [R0, D, I0]: I0 ₂F₂(D/2, 1; 3/2, 3; -q²R0²/6). R0: end-to-end distance of the bulk chain; the D free
    directions keep the variance R0²/3 each, so the confined chain has <R²> = D R0²/3, Rg² = D R0²/18."""
    if p[0] < 0 or p[1] < 0:
        raise ValueError("R0 >= 0 and D >= 0 required")
    q = _q(q)
    R0, D, I0 = p[0], p[1], p[2]
    X = (q * R0) ** 2
    out = np.empty_like(X)
    small = X < 1.0  # power series of 2F2 (the closed form cancels like 1/X² for small X)
    x = -X[small] / 6.0
    term = np.ones_like(x)
    s = np.ones_like(x)
    for k in range(40):
        term = term * (D / 2.0 + k) * (1.0 + k) / ((1.5 + k) * (3.0 + k) * (k + 1.0)) * x
        s = s + term
    out[small] = s
    big = ~small
    Xb = X[big]
    if D == 1.0:
        z = Xb / 6.0
        out[big] = (4.0 * np.sqrt(math.pi * z) * z * special.erf(np.sqrt(z)) - 6.0 * z + 2.0
                    - 2.0 * np.exp(-z) * (1.0 - 2.0 * z)) / (3.0 * z * z)
    elif D == 3.0:
        z = Xb / 6.0
        out[big] = 2.0 * (np.expm1(-z) + z) / (z * z)
    elif abs(D - 2.0) < 1e-4 or abs(D - 4.0) < 1e-4:
        import mpmath as mp
        out[big] = [float(mp.hyp2f2(D / 2.0, 1, 1.5, 3, -x / 6.0)) for x in Xb]
    else:
        out[big] = _pc_closed(Xb, D)
    return I0 * out


def _dk_a(p):
    """a = sqrt(8/3) N l / d: continuum limit of the confinement term 16 N/d² of X21p (2026-12-12; C and port had
    sqrt(2N/3) l/d, smaller by 2 sqrt(N))."""
    return math.sqrt(8.0 / 3.0) * p[3] * p[2] / p[1]


def _dk_ratio(a, mu, nu):
    """[2 cosh a - 2 cosh(a(1-ν-μ)) - 2 cosh(a(1-ν+μ)) + cosh(a(1-2ν)) + cosh(a(1-2μ))] / sinh a without cancellation
    (power series for a <= 1) or overflow (exponential form for a > 1), as in C."""
    c = (2.0, -2.0, -2.0, 1.0, 1.0)
    t = (np.ones_like(mu), 1 - nu - mu, 1 - nu + mu, 1 - 2 * nu, 1 - 2 * mu)
    if a <= 1.0:
        a2, term, tot = a * a, 1.0, np.zeros(np.broadcast(mu, nu).shape)
        tk = [np.ones_like(ti) for ti in t]
        for k in range(1, 15):
            term *= a2 / ((2.0 * k - 1) * (2.0 * k))
            tk = [tki * ti * ti for tki, ti in zip(tk, t)]
            tot = tot + term * sum(ci * tki for ci, tki in zip(c, tk))
        return tot / math.sinh(a)
    tot = sum(ci * (np.exp(a * (ti - 1)) + np.exp(-a * (ti + 1))) for ci, ti in zip(c, t))
    return tot / -math.expm1(-2.0 * a)


def _dk_kernel(qi, mu, nu, p):
    """C kernel for mu <= nu: transverse (A) and axial (B) half mean-square distances of the continuous chain,
    A = N l²/(12 a sinh a) [2 cosh a - ...] (2026-12-12: the coefficient of cosh a was 1 in C, A < 0)."""
    a = _dk_a(p)
    R2 = p[3] * p[2] ** 2
    B = R2 / 6.0 * np.abs(nu - mu)
    A = R2 / (12.0 * a) * _dk_ratio(a, mu, nu) if a > 0 else B
    A = np.minimum(A, B)
    x = qi * np.sqrt(B - A)
    small = x < 1e-4
    xs = np.where(small, 1.0, x)
    f = np.where(small, 2.0 / math.sqrt(math.pi) - 2.0 / (3.0 * math.sqrt(math.pi)) * x * x, special.erf(xs) / xs)
    return f * np.exp(-A * qi * qi)


_DK_N = 96


def dolgushev_krutyeva(q, p):
    """p = [R0 (unused), d, l, Nl, I0]: I0 √π ∫∫_{μ<ν} erf(q√(B-A))/(q√(B-A)) e^{-A q²} dμ dν (C kernel; I0 < 0:
    discrete sums over N = round(Nl) segments, -I0 √π/(2N²) Σ_m Σ_n ...)."""
    if p[1] <= 0 or p[2] < 0 or p[3] <= 0:
        raise ValueError("d > 0, l >= 0 and Nl > 0 required")
    q = _q(q)
    out = np.empty_like(q)
    if p[4] < 0:
        N = round(p[3])
        d, l = p[1], p[2]
        pp = np.arange(1, N)
        s2 = np.sin(math.pi * pp / (2 * N)) ** 2
        X21 = 1.0 / (24 * N / (l * l) * s2 + 16 * N / (d * d))
        X23 = 1.0 / (24 * N / (l * l) * s2)
        m = np.arange(1, N + 1) - 0.5  # Rouse eigenvectors cos(p π (n - 1/2)/N) (2026-12-12, C had n)
        c = np.cos(np.outer(pp, m) * math.pi / N)  # (p, m)
        diff2 = (c[:, :, None] - c[:, None, :]) ** 2  # (p, m, n)
        A = 2 * np.tensordot(X21, diff2, axes=1)
        B = 2 * np.tensordot(X23, diff2, axes=1)
        A = np.minimum(A, B)
        for i, qi in enumerate(q):
            x = qi * np.sqrt(B - A)
            small = np.abs(x) < 1e-4
            xs = np.where(small, 1.0, x)
            f = np.where(small, 2 / math.sqrt(math.pi) - 2 / (3 * math.sqrt(math.pi)) * x * x, special.erf(xs) / xs)
            out[i] = np.sum(f * np.exp(-A * qi * qi))
        return -p[4] * out * math.sqrt(math.pi) / (2 * N * N)
    # triangle mu < nu as t = nu - mu in [0, 1], mu in [0, 1 - t]. The integrand is concentrated in a layer
    # t <~ 6/(q² N l²) at large q: geometric panels in t (before 2026-12-18 a 96 x 96 Gauss-Legendre grid on the
    # triangle, which was too low for q R0 >~ 100, e.g. 30 % at q R0 = 400).
    edges = np.concatenate([[0.0], np.geomspace(1e-10, 1.0, 41)])
    t, wt = gauss_legendre(8, edges[:-1], edges[1:])
    t, wt = t.ravel(), wt.ravel()
    # mu in [0, 1 - t]: for strong confinement A has boundary layers of width ~1/a at the chain ends: panels graded
    # geometrically towards both ends (fractions of 1 - t)
    g = np.geomspace(1e-8, 0.5, 18)
    fe = np.concatenate([[0.0], g, 1.0 - g[-2::-1], [1.0]])
    fs, fw = gauss_legendre(8, fe[:-1], fe[1:])
    fs, fw = fs.ravel(), fw.ravel()
    m = (1.0 - t)[:, None] * fs[None, :]  # (nt, nmu)
    T = t[:, None]
    W = wt[:, None] * (1.0 - t)[:, None] * fw[None, :]
    for i, qi in enumerate(q):
        out[i] = np.sum(W * _dk_kernel(qi, m, m + T, p))
    return p[4] * math.sqrt(math.pi) * out


# ---------------------------------------------------------------------------------------------- bottle brushes
def _hankel(q, rho, r_edges, r_end):
    """2π ∫_0^r_end r ρ(r) J0(qr) dr by Gauss-Legendre on panels (given edges, at most π/(2q) wide)."""
    q = _q(q)
    out = np.empty_like(q)
    for i, qi in enumerate(q):
        width = math.pi / (2.0 * qi) if qi > 0 else r_end
        edges = [0.0]
        for a, b in zip(r_edges[:-1], r_edges[1:]):  # noqa: RUF007
            n = max(1, math.ceil((b - a) / width))
            edges.extend(np.linspace(a, b, n + 1)[1:])
        edges = np.unique(edges)
        x, w = gauss_legendre(24, edges[:-1], edges[1:])
        x, w = x.ravel(), w.ravel()
        out[i] = np.sum(w * 2.0 * math.pi * x * rho(x) * special.j0(qi * x))
    return out


def _bbe_check(p):
    Rc, k, Rs, sg = p[1], abs(p[2]), p[3], abs(p[4])
    if Rc <= 0 or k <= 0 or Rs <= 0 or Rs <= Rc or sg <= 0:
        raise ValueError("Rc > 0, k > 0, Rs > Rc and sigma_s > 0 required")


def bottlebrush_profile_emp(r, p):
    """p = [eta, Rc, k, Rs, sigma_s]: η for r <= Rc, η α r^{-k}/(1 + e^{(r-Rs)/σ}) beyond (continuous at Rc)."""
    _bbe_check(p)
    eta, Rc, k, Rs, sg = p[0], p[1], abs(p[2]), p[3], abs(p[4])
    r = np.abs(np.asarray(r, float))
    alpha = (1.0 + math.exp((Rc - Rs) / sg)) * Rc**k
    with np.errstate(over="ignore", divide="ignore"):
        tail = eta * alpha * np.power(np.where(r > 0, r, 1.0), -k) * special.expit(-(r - Rs) / sg)
    return np.where(r <= Rc, eta, tail)


def bottlebrush_emp_f(q, p):
    _bbe_check(p)
    Rc, Rs, sg = p[1], p[3], abs(p[4])
    r_end = Rs + 60.0 * sg
    edges = np.unique(np.concatenate([[0.0, Rc], np.linspace(Rc, r_end, 64)]))
    return _hankel(q, lambda r: bottlebrush_profile_emp(r, p), edges, r_end).reshape(np.shape(q))


def bottlebrush_emp(q, p):
    return bottlebrush_emp_f(q, p) ** 2


def _bbs_check(p):
    if p[0] < 0 or p[1] <= 0 or p[2] < 0 or p[3] <= 0 or p[4] <= 0:
        raise ValueError("sigma_eta >= 0, r1 > 0, x1 >= 0, r2 > 0 and x2 > 0 required")


def bottlebrush_profile_sim(r, p):
    """p = [sigma_eta, r1, x1, r2, x2]: σ_η/(1 + (r/r1)^x1) exp(-(r/r2)^x2)."""
    if p[0] < 0 or p[1] < 0 or p[2] < 0 or p[3] < 0 or p[4] < 0:
        raise ValueError("all parameters >= 0 required")
    r = np.abs(np.asarray(r, float))
    return p[0] / (1.0 + (r / p[1]) ** p[2]) * np.exp(-((r / p[3]) ** p[4]))


def bottlebrush_sim_f(q, p):
    _bbs_check(p)
    r1, r2, x2 = p[1], p[3], p[4]
    r_end = r2 * 45.0 ** (1.0 / x2)  # exp(-45) ~ 3e-20
    scale = min(r1, r2)
    edges = np.unique(np.concatenate([[0.0], np.geomspace(scale * 1e-8, r_end, 120)]))
    return _hankel(q, lambda r: bottlebrush_profile_sim(r, p), edges, r_end).reshape(np.shape(q))


def bottlebrush_sim(q, p):
    return bottlebrush_sim_f(q, p) ** 2


# ---------------------------------------------------------------------------------------------- Boucher planar
def _boucher_planar_amp(p):
    a, deta = p[3], p[7]
    c = deta * math.sqrt(math.pi) * math.exp(special.gammaln(a / 2.0) - special.gammaln((a + 1.0) / 2.0))
    return lambda qi, x: c * x * special.hyp0f1((a + 1.0) / 2.0, -0.25 * (qi * x) ** 2)


def _bp_check(p):
    if p[0] < 0 or p[3] <= 0:
        raise ValueError("t >= 0 and alpha > 0 required")


def boucher_planar(q, p):
    """p = [t, sigma_t, dummy, alpha, dummy, dummy, dummy, Deta]: <F(q, x)²> over log-normal x (median t/2)."""
    _bp_check(p)
    f = _boucher_planar_amp(p)
    q = _q(q)
    out = np.empty_like(q)
    for i, qi in enumerate(q):
        nu, w = _lognorm_axis(abs(p[1]), qi * p[0] / 2.0, 2.0 * p[1] ** 2)
        out[i] = np.sum(w * f(qi, p[0] / 2.0 * nu) ** 2)
    return out


def boucher_planar_f(q, p):
    """<F(q, x)> (C used t instead of t/2 for sigma_t = 0; fixed)."""
    _bp_check(p)
    f = _boucher_planar_amp(p)
    q = _q(q)
    out = np.empty_like(q)
    for i, qi in enumerate(q):
        nu, w = _lognorm_axis(abs(p[1]), qi * p[0] / 2.0, p[1] ** 2)
        out[i] = np.sum(w * f(qi, p[0] / 2.0 * nu))
    return out


def boucher_planar_v(x, p, dist):
    return np.asarray(x, float) + 0.0 * p[0]


def profile_boucher_planar(x, p):
    """p = [T, dummy, dummy, alpha, ...]: (1 - (2x/T)²)^{α/2-1} for |x| <= T/2."""
    T, a = abs(p[0]), p[3]
    if a <= 0:
        raise ValueError("alpha > 0 required")
    x = np.abs(np.asarray(x, float))
    inside = x <= T / 2.0
    z = np.where(inside, x / (T / 2.0) if T > 0 else 0.0, 0.0)
    with np.errstate(divide="ignore"):
        return np.where(inside, (1.0 - z * z) ** (a / 2.0 - 1.0), 0.0)


# ---------------------------------------------------------------------------------------------- sphere 2nd R^-a
def sphere_2nd_r_a_rc(q, p):
    """p = [R_core, V_tot, V_brush, eta_core, eta_brush, eta_solv, alpha, t, L/Rg, b/nu, xsolv_core, exvol]:
    ff_sphere_r__a_rc with V_core = V_tot - |V_brush| (> 0)."""
    pm = np.array(p, float)
    pm[1] = p[1] - abs(p[2])
    if pm[1] <= 0:
        raise ValueError("V_tot > |V_brush| required")
    return _rma(_q(q), pm, "rc")


# ---------------------------------------------------------------------------------------------- broken worm star
def _koyama_PF(q, B, L):
    """(P, F) of a Koyama worm: P = 2/X² ∫(X-x)φ, F = 1/X ∫φ, φ = exp(-s² f/3) j0(s g), s = q lb/2, X = 2L/lb
    (panels as worms.koyama)."""
    q = _q(q)
    X = 2.0 * L / B
    P, F = np.empty_like(q), np.empty_like(q)
    xg0 = np.concatenate([[0.0], np.geomspace(min(1e-6, X * 1e-6), X, 600)])
    f0, g20 = _koyama_f(xg0)
    g0 = np.sqrt(np.maximum(g20, 0.0))
    for i, qi in enumerate(q):
        if qi == 0:
            P[i] = F[i] = 1.0
            continue
        s = qi * B / 2.0
        expo = s * s * f0 / 3.0
        top = X
        if expo[-1] > 80.0:
            top = xg0[int(np.argmax(expo > 80.0))]
        u = s * g0 + expo + np.log1p(xg0)
        keep = xg0 <= top
        umax = float(np.interp(top, xg0[keep], u[keep])) if top < X else float(u[-1])
        npan = max(4, math.ceil(umax / 0.75))
        levels = np.linspace(0.0, umax, npan + 1)
        edges = np.interp(levels, u[keep] if top < X else u, xg0[keep] if top < X else xg0)
        edges[0], edges[-1] = 0.0, top
        edges = np.unique(edges)
        xq, wq = gauss_legendre(20, edges[:-1], edges[1:])
        xq, wq = xq.ravel(), wq.ravel()
        f, g2 = _koyama_f(xq)
        sg = s * np.sqrt(np.maximum(g2, 0.0))
        j0 = np.where(sg < 1e-8, 1.0 - sg * sg / 6.0, np.sin(sg) / np.where(sg == 0, 1.0, sg))
        phi = np.exp(-s * s * f / 3.0) * j0
        P[i] = np.sum(wq * 2.0 * (X - xq) / (X * X) * phi)
        F[i] = np.sum(wq * phi) / X
    return P, F


def broken_worms_star(q, p):
    """p = [I0, L, lb, dummy, f]: I0 (P + (f-1) F²)/f with Koyama worm arms of contour length L."""
    if p[1] <= 0 or p[2] <= 0 or p[4] < 1:
        raise ValueError("L > 0, lb > 0 and f >= 1 required")
    P, F = _koyama_PF(q, p[2], p[1])
    return p[0] * (P + (p[4] - 1.0) * F * F) / p[4]


# ---------------------------------------------------------------------------------------------- Jülich core-shell
_XU = 1e-8  # Å -> cm


def _fermi(x, sigma):
    if sigma > 0:
        return special.expit(-np.asarray(x, float) / sigma)
    return np.where(np.asarray(x, float) < 0, 1.0, 0.0)


def juelichcoreshell(q, p):
    """p = [C, Mcore, Mbrush, rho_core, rho_brush, b_core, b_brush, Nagg, d1+, part23, d2+, d3+, sigma1, sigma2,
    sigma3, partstar, gamma, lparabol, f_brush, f_core, rhosolv] (C units: Å, g/mol, g/cm³, cm⁻²)."""
    p = [float(v) for v in p]
    amp = p[0]
    mcore, mbrush, rhoc, rhob = abs(p[1]), abs(p[2]), abs(p[3]), abs(p[4])
    bcore, bbrush, nagg = p[5], p[6], abs(p[7])
    d1p, part23, d2p, d3p = abs(p[8]) * _XU, p[9], abs(p[10]) * _XU, abs(p[11]) * _XU
    s1, s2, s3 = abs(p[12]) * _XU, abs(p[13]) * _XU, abs(p[14]) * _XU
    fstar = 2.0 * math.atan(abs(p[15])) / math.pi
    gam, lpar = p[16], abs(p[17]) * _XU
    fb, fc, rs = p[18], p[19], p[20]
    if rhoc == 0 or rhob == 0:
        raise ValueError("rho_core, rho_brush > 0 required")
    Nav = 6.022045e23
    VC = nagg * mcore / (rhoc * Nav)
    R1 = (3.0 / (4.0 * math.pi) * VC) ** (1.0 / 3.0) + d1p
    VCS = 4.0 / 3.0 * math.pi * R1**3
    swC = 1.0 if VC == 0 else VCS / VC
    VB = nagg * mbrush / (rhob * Nav)
    fs2 = part23 / (1.0 + part23) + 1e-5
    fs3 = 1.0 - fs2
    VS2 = fs2 * VB
    R2 = (3.0 / (4.0 * math.pi) * (VCS + VS2)) ** (1.0 / 3.0) + d2p
    VS2S = 4.0 / 3.0 * math.pi * R2**3
    sw2 = 1.0 if VS2 == 0 else (VS2S - VCS) / VS2
    VS3 = fs3 * VB
    R3 = (3.0 / (4.0 * math.pi) * (VS3 + VS2S)) ** (1.0 / 3.0) + d3p
    VS3S = 4.0 / 3.0 * math.pi * R3**3
    sw3 = 1.0 if VS3 == 0 else (VS3S - VS2S) / VS3
    phi0 = [0.0 if s == 0 else 1.0 / s for s in (swC, sw2, sw3)]
    yl = max(lpar, 1e-4 * _XU)

    def phi(r, k):
        if k == 1:
            return phi0[0] * _fermi(r - R1, s1)
        if k == 2:
            return phi0[1] * (1.0 - _fermi(r - R1, s1)) * _fermi(r - R2, s2)
        rp = max(r, R2)
        x = rp - R2
        par = 1.0 if x < 0 else (0.0 if x > yl else 1.0 - (x / yl) ** 2)
        star = fstar / (rp / _XU + (0.0 if rp > 0 else 1e-100)) ** gam
        return phi0[2] * (1.0 - _fermi(r - R2, s2)) * _fermi(r - R3, s3) * ((1.0 - fstar) * par + star)

    ends = {1: (R1, s1), 2: (R2, s2), 3: (R3, s3)}

    def shell_int(k, Q):
        R, sg = ends[k]
        top = R + 10.0 * sg
        pts = [v for v in (R1, R2, R3, R2 + yl) if 0 < v < top]
        if Q == 0:
            f = lambda r: 4.0 * math.pi * float(phi(r, k)) * r * r
        else:
            f = lambda r: 4.0 * math.pi * float(phi(r, k)) * math.sin(Q * r) * r / Q
        lim = 400 + (int(Q * top / math.pi) if Q > 0 else 0)
        with warnings.catch_warnings():  # epsrel 1e-12 is at the round-off limit for some integrands
            warnings.simplefilter("ignore", integrate.IntegrationWarning)
            return integrate.quad(f, 0.0, top, points=pts or None, limit=lim, epsabs=0.0, epsrel=1e-12)[0]

    V1, V2, V3 = shell_int(1, 0.0), shell_int(2, 0.0), shell_int(3, 0.0)
    delta = part23 * V3 / V2 if V2 > 0 else 0.0
    alpha = VB / (V3 * (1.0 + part23))
    a1, a2, a3 = VC / V1, delta * alpha, alpha
    dbc = bcore - rs * (1.0 - fc)
    dbb = bbrush - rs * (1.0 - fb)
    af = amp / (VC + VB)
    q = _q(q)
    out = np.empty_like(q)
    for i, qi in enumerate(q):
        Q = qi / _XU
        f1, f2, f3 = a1 * shell_int(1, Q), a2 * shell_int(2, Q), a3 * shell_int(3, Q)
        out[i] = af * (dbc * f1 + dbb * (f2 + f3)) ** 2
    return out


# ---------------------------------------------------------------------------------------------- rod micelle + PRISM
def _p_rod(u):
    u = np.abs(np.asarray(u, float))
    small = u < 1e-3
    us = np.where(small, 1.0, u)
    return np.where(small, 1.0 - u * u / 36.0, 2.0 * special.sici(us)[0] / us - (np.sin(us / 2) / (us / 2)) ** 2)


def _jinc2(x):
    x = np.asarray(x, float)
    small = np.abs(x) < 1e-6
    xs = np.where(small, 1.0, x)
    return np.where(small, 1.0 - x * x / 8.0, 2.0 * special.j1(xs) / xs)


def _sinc(x):
    x = np.asarray(x, float)
    return np.sinc(x / math.pi)


def _rm_vol(p):
    R, eps, L, T = p[0], p[1], p[2], p[3]
    return math.pi * (R + T) * (R * eps + T) * L


def _rm_beta(p):
    R, eps, L, T, phi, par, how = p[0], p[1], p[2], p[3], p[7], p[8], p[9]
    r = math.sqrt((R + T) * (R * eps + T))
    Vp = _rm_vol(p)
    n = phi / Vp
    B = math.pi * r * r * (L + 2 * T) * n
    C = 4.0 / 3.0 * math.pi * r**3 * n
    D = 0.5 * math.pi * r * (L + 2 * T) ** 2 * n
    k = int(abs(math.fmod(how, 10)) + 0.5)
    S0 = -1.0
    if k in (3, 4):
        Rp = math.pi * r / 4.0 + (L + 2 * T) / 4.0
        if eps == 1:
            Ap = 2 * math.pi * R
        elif eps < 1:
            Ap = 4 * R * special.ellipe(eps * eps)
        else:
            Ap = 4 * R * eps * special.ellipe(1.0 / eps**2)
        B2 = (Vp + Ap * Rp) / Vp
    if k == 1:
        S0 = (1 - B - C) ** 4 / ((1 + 2 * (B + C)) ** 2 + 2 * D * (1 + B + 5 / 4 * C))
    elif k == 2:
        S0 = (1 - B - C) ** 4 / ((1 + 2 * (B + C) ** 2) + 2 * D * (1 + B + 5 / 4 * C))
    elif k == 3:
        B3 = (Vp**2 + 2 * Rp * Ap * Vp + 1 / 3 * (Rp * Ap) ** 2) / Vp**2
        S0 = (1 - phi) ** 4 / (1 + 2 * (B2 - 2) * phi + (3 * B3 - 8 * B2 + 6) * phi**2)
    elif k == 4:
        B3 = (Vp**2 + 2 * Rp * Ap * Vp + 1 / (12 * math.pi) * Ap**3) / Vp**2
        S0 = (1 - phi) ** 4 / (1 + 2 * (B2 - 2) * phi + (3 * B3 - 8 * B2 + 6) * phi**2)
    elif k == 5:
        S0 = 1.0 / (1.0 + 2.0 * par * phi)
    if S0 < 0:
        raise ValueError(f"S0 ({S0}) < 0 (how must be 1..5 modulo 10)")
    return (1.0 - S0) / S0, r


def _rm_check(p):
    if p[0] < 0 or p[1] < 0 or p[2] < 0 or p[7] < 0:
        raise ValueError("R, epsilon, L and phi >= 0 required")


_RM_N = 48


def rodlike_micelle_plusprism(q, p):
    """p = [R, epsilon, L, t, eta_core, eta_sh, eta_sol, phi, d_eff/B3, how]: P(q) S_PRISM(q); how = 10 j + k:
    j = 1 decoupled L² P_rod(qL) P_cs(q), otherwise orientation average; k = 1 Cotton, 2 Pedersen, 3 B3 SPT,
    4 B3 FMT, 5 B_eff = d_eff/B3 (S0 = 1/(1 + 2 B φ))."""
    _rm_check(p)
    R, eps, L, T, ec, es, eo = p[0], p[1], p[2], p[3], p[4], p[5], p[6]
    q = _q(q)
    beta, r = _rm_beta(p)
    u = 2.0 * q * r
    cq = phi_sphere(u)
    S = 1.0 / (1.0 + beta * cq * _p_rod(q * (L - 2.0 * R)))
    th, wth = gauss_legendre(_RM_N, np.array(0.0), np.array(math.pi / 2))
    th, wth = th.ravel(), wth.ravel()
    rth = R * np.sqrt(np.sin(th) ** 2 + eps * eps * np.cos(th) ** 2)
    if math.floor(p[9] / 10) == 1:
        b1 = math.pi * R * R * eps * (ec - es)
        b2 = math.pi * (R + T) ** 2 * eps * (es - eo)
        P = np.empty_like(q)
        for i, qi in enumerate(q):
            A = b1 * _jinc2(qi * rth) + b2 * _jinc2(qi * (rth + T))
            pcs = float(A[0] ** 2) if eps == 1 else 2.0 / math.pi * float(np.sum(wth * A * A))
            P[i] = L * L * float(_p_rod(qi * L)) * pcs
        return P * S
    b1 = math.pi * R * R * eps * L * (ec - es)
    b2 = math.pi * (R + T) ** 2 * eps * (L + 2 * T) * (es - eo)
    P = np.empty_like(q)
    for i, qi in enumerate(q):
        nal = max(4, math.ceil(qi * (L / 2 + T) / 2.0))
        edges = np.linspace(0.0, math.pi / 2, nal + 1)
        al, wal = gauss_legendre(_RM_N, edges[:-1], edges[1:])
        al, wal = al.ravel()[:, None], wal.ravel()
        A = (b1 * _sinc(qi * L / 2 * np.cos(al)) * _jinc2(qi * rth[None, :] * np.sin(al))
             + b2 * _sinc(qi * (L / 2 + T) * np.cos(al)) * _jinc2(qi * (rth[None, :] + T) * np.sin(al)))
        if eps == 1:
            inner = A[:, 0] ** 2
        else:
            inner = 2.0 / math.pi * (A * A) @ wth
        P[i] = float(np.sum(wal * inner * np.sin(al.ravel())))
    return P * S


def rodlike_micelle_plusprism_v(x, p, dist):
    return _rm_vol(p) + 0.0 * np.asarray(x, float)


# ---------------------------------------------------------------------------------------------- PEGylated vesicle
def _vp_check(p):
    if p[0] < 0 or p[2] < 0 or p[6] < 0 or not (0 <= p[7] <= 1) or not (0 <= p[8] <= 1) or p[9] < 0 or p[11] < 0 \
            or p[13] <= 0:
        raise ValueError("R, t, Rg, V_PEG, V_head >= 0, V_tail > 0 and 0 <= f_PEG_i, f_PEG_o <= 1 required")


def _vp_core(q, Rint, Tint, p):
    """I(q) of one vesicle (C function vesicle_pegulated); q, Rint, Tint broadcastable."""
    Rg, fi, fo, Vpeg, epeg, Vh, eh, Vt, et, es = p[6], p[7], p[8], p[9], p[10], p[11], p[12], p[13], p[14], p[15]
    RI, RO = Rint - Tint / 2.0, Rint + Tint / 2.0
    no = 4.0 / 3.0 * math.pi / Vt * (RO**3 - Rint**3) * fo
    ni = 4.0 / 3.0 * math.pi / Vt * (Rint**3 - RI**3) * fi
    HO = -Rint - Tint / 2.0 + 0.5 * np.cbrt((2 * Rint + Tint) ** 3 + (12 * Rint**2 * Tint + 6 * Rint * Tint**2 + Tint**3) * Vh / Vt)
    tmp = (2 * Rint - Tint) ** 3 - (12 * Rint**2 * Tint - 6 * Rint * Tint**2 + Tint**3) * Vh / Vt
    HI = np.sign(tmp) * (Rint - Tint / 2.0 - 0.5 * np.cbrt(np.abs(tmp)))
    ok = (HI >= 0) & (Rint - Tint / 2.0 - Rg - HI >= 0)

    def sv(Rr):
        return 4.0 / 3.0 * math.pi * Rr**3 * phi_sphere(q * Rr)

    Phi = ((eh - es) * (sv(RO + HO) - sv(RO)) + (et - es) * (sv(RO) - sv(RI)) + (eh - es) * (sv(RI) - sv(RI - HI)))
    N = ni + no
    bp = (epeg - es) * Vpeg
    w = debye_amplitude((q * Rg) ** 2)
    so = _sinc(q * (RO + HO + Rg))
    si = _sinc(q * (RI - HI - Rg))
    res = (Phi * Phi + N * bp * bp * debye((q * Rg) ** 2) + no * (no - 1) * (bp * w * so) ** 2
           + ni * (ni - 1) * (bp * w * si) ** 2 + 2 * ni * no * (bp * w) ** 2 * so * si
           + 2 * ni * bp * w * Phi * si + 2 * no * bp * w * Phi * so)
    return np.where(ok, res, 0.0)


def vesicle_peg(q, p):
    """p = [R, sigma_R, t, sigma_t, dummy, dummy, Rg, f_PEG_i, f_PEG_o, V_PEG, eta_PEG, V_head, eta_head, V_tail,
    eta_tail, eta_sol]: log-normal average over R (weight ~R⁴) and t."""
    _vp_check(p)
    q = _q(q)
    R, sR, T, sT = p[0], abs(p[1]), p[2], abs(p[3])
    out = np.empty_like(q)
    for i, qi in enumerate(q):
        nuR, wR = _lognorm_axis(sR, qi * R, 4.0 * sR**2)
        nuT, wT = _lognorm_axis(sT, qi * T, 2.0 * sT**2)
        val = _vp_core(qi, R * nuR[:, None], T * nuT[None, :], p)
        out[i] = float(wR @ val @ wT)
    return out


# ---------------------------------------------------------------------------------------------- specs
_PR = "plugins/polymer_rings/sasfit_ff_"
_PC = "plugins/polymer_confined/sasfit_ff_"
_BB = "plugins/pcs_bottle_brush/sasfit_ff_"
_BPL = "plugins/pcs_fuzzy_planar/sasfit_ff_"
_VP = "plugins/vesicle_peg/sasfit_ff_"
_RING = {0: (2.0, 50.0, "log"), 3: (0.5, 5.0, "log")}
_VPS = {0: (300.0, 800.0, "log"), 1: (0.0, 0.2, "lin"), 2: (35.0, 45.0, "lin"), 3: (0.0, 0.1, "lin"),
        6: (10.0, 25.0, "lin"), 7: (0.0, 0.1, "lin"), 8: (0.0, 0.1, "lin"), 9: (2000.0, 5000.0, "log"),
        10: (5e10, 7e10, "lin"), 11: (300.0, 340.0, "lin"), 12: (1e11, 2e11, "lin"), 13: (800.0, 1000.0, "lin"),
        14: (-5e9, 0.0, "lin"), 15: (6e10, 6.4e10, "lin")}  # fmt: skip
_VPP = ["R", "sigma_R", "T", "sigma_T", "dummy", "dummy", "Rg", "f_PEG_i", "f_PEG_o", "V_PEG", "eta_PEG", "V_head",
        "eta_head", "V_tail", "eta_tail", "eta_sol"]
_JCP = ["C", "Mcore", "Mbrush", "rho_core", "rho_brush", "b_core", "b_brush", "Nagg", "d1_plus", "part23", "d2_plus",
        "d3_plus", "sigma1", "sigma2", "sigma3", "partstar", "gamma", "lparabol", "f_brush", "f_core", "rhosolv"]
_JCS = {0: (0.5, 2.0, "lin"), 1: (5000.0, 20000.0, "log"), 2: (5000.0, 20000.0, "log"), 3: (1.0, 1.2, "lin"),
        4: (1.0, 1.2, "lin"), 5: (0.5e10, 1.5e10, "lin"), 6: (0.3e10, 1e10, "lin"), 7: (20.0, 100.0, "log"),
        8: (0.0, 10.0, "lin"), 9: (0.5, 3.0, "lin"), 10: (0.0, 10.0, "lin"), 11: (0.0, 20.0, "lin"),
        12: (1.0, 5.0, "lin"), 13: (1.0, 5.0, "lin"), 14: (2.0, 10.0, "lin"), 15: (1.0, 100.0, "log"),
        16: (1.0, 1.5, "lin"), 17: (0.0, 5.0, "lin"), 18: (0.0, 0.5, "lin"), 19: (0.0, 0.5, "lin"),
        20: (5e10, 6.4e10, "lin")}  # fmt: skip
_RMS = {0: (15.0, 30.0, "lin"), 1: (0.6, 1.5, "lin"), 2: (100.0, 400.0, "log"), 3: (5.0, 15.0, "lin"),
        4: (0.0, 1.0, "lin"), 5: (1.0, 2.0, "lin"), 6: (5.0, 6.4, "lin"), 7: (0.001, 0.05, "log"),
        8: (1.0, 5.0, "lin")}  # fmt: skip

SPECS = [
    make_spec("ff_ringpolymerCasassa", ringpolymer_casassa, ["Rg", "dummy", "dummy", "I0"], _RING,
              source=_PR + "ringpolymerCasassa.c", rtol=1e-12, group="ff_polymer_rings"),
    make_spec("ff_mmemberedtwistedring", mmemberedtwistedring, ["Rg,1r", "m", "dummy", "I0"],
              {**_RING, 1: (1.0, 8.0, "lin")}, source=_PR + "mmemberedtwistedring.c", rtol=1e-12,
              group="ff_polymer_rings"),
    make_spec("ff_daisylikering", daisylikering, ["Rg,1r", "m", "dummy", "I0"], {**_RING, 1: (1.0, 8.0, "lin")},
              source=_PR + "daisylikering.c", rtol=1e-12, group="ff_polymer_rings"),
    make_spec("ff_polymer_confined", polymer_confined, ["R0", "D", "I0"],
              {0: (2.0, 50.0, "log"), 1: (0.5, 6.0, "lin"), 2: (0.5, 5.0, "log")}, source=_PC + "polymer_confined.c",
              rtol=1e-9, group="ff_polymer_confined"),
    make_spec("ff_dolgushev_krutyeva_polymer", dolgushev_krutyeva, ["R0", "d", "l", "Nl", "I0"],
              {0: (1.0, 2.0, "lin"), 1: (20.0, 60.0, "lin"), 2: (2.0, 6.0, "lin"), 3: (20.0, 200.0, "log"),
               4: (0.5, 5.0, "log")}, source=_PC + "dolgushev_krutyeva_polymer.c", rtol=1e-6, c_integrates=True,
              notes="since 2026-12-18 C integrates in t = nu - mu (t = x^4); port and C with reference quadrature agree to 4e-8",
              group="ff_polymer_confined"),
    make_spec("ff_bottlebrush_emp", bottlebrush_emp, ["eta", "Rc", "k", "Rs", "sigma_s"],
              {0: (0.5, 2.0, "lin"), 1: (5.0, 20.0, "lin"), 2: (0.5, 2.0, "lin"), 3: (30.0, 60.0, "lin"),
               4: (2.0, 8.0, "lin")}, amplitude=bottlebrush_emp_f, source=_BB + "bottlebrush_emp.c", rtol=1e-8,
              c_integrates=True, group="ff_pcs_bottle_brush"),
    make_spec("ff_bottlebrush_profile_emp", bottlebrush_profile_emp, ["eta", "Rc", "k", "Rs", "sigma_s"],
              {0: (0.5, 2.0, "lin"), 1: (5.0, 20.0, "lin"), 2: (0.5, 2.0, "lin"), 3: (30.0, 60.0, "lin"),
               4: (2.0, 8.0, "lin")}, source=_BB + "bottlebrush_profile_emp.c", rtol=1e-13,
              group="ff_pcs_bottle_brush"),
    make_spec("ff_bottlebrush_sim", bottlebrush_sim, ["sigma_eta", "r1", "x1", "r2", "x2"],
              {0: (0.5, 2.0, "lin"), 1: (5.0, 20.0, "lin"), 2: (1.0, 3.0, "lin"), 3: (20.0, 60.0, "lin"),
               4: (1.0, 4.0, "lin")}, amplitude=bottlebrush_sim_f, source=_BB + "bottlebrush_sim.c", rtol=1e-8,
              c_integrates=True, group="ff_pcs_bottle_brush"),
    make_spec("ff_bottlebrush_profile_sim", bottlebrush_profile_sim, ["sigma_eta", "r1", "x1", "r2", "x2"],
              {0: (0.5, 2.0, "lin"), 1: (5.0, 20.0, "lin"), 2: (1.0, 3.0, "lin"), 3: (20.0, 60.0, "lin"),
               4: (1.0, 4.0, "lin")}, source=_BB + "bottlebrush_profile_sim.c", rtol=1e-13,
              group="ff_pcs_bottle_brush"),
    make_spec("ff_boucher_planar", boucher_planar, ["t", "sigma_t", "dummy", "alpha", "dummy", "dummy", "dummy", "Deta"],
              {0: (2.0, 40.0, "log"), 3: (0.5, 6.0, "lin"), 7: (0.5, 2.0, "lin")}, amplitude=boucher_planar_f,
              volume=boucher_planar_v, source=_BPL + "boucher_planar.c", rtol=1e-10, c_integrates=True,
              group="ff_pcs_fuzzy_planar"),
    make_spec("ff_profile_boucher_planar", profile_boucher_planar,
              ["T", "dummy", "dummy", "alpha", "dummy", "dummy", "dummy", "Deta"],
              {0: (2.0, 40.0, "log"), 3: (0.5, 6.0, "lin")}, source=_BPL + "profile_boucher_planar.c", rtol=1e-13,
              group="ff_pcs_fuzzy_planar"),
    make_spec("ff_sphere_2nd_r__a_rc", sphere_2nd_r_a_rc,
              ["R_core", "V_tot", "V_brush", "eta_core", "eta_brush", "eta_solv", "alpha", "t", "L/Rg", "b/nu",
               "xsolv_core", "exvol"],
              {0: (2.0, 30.0, "log"), 1: (2500.0, 4000.0, "log"), 2: (100.0, 2000.0, "log"), 3: (0.5, 6.0, "lin"),
               4: (0.5, 2.0, "lin"), 5: (0.0, 1.0, "lin"), 6: (0.0, 2.9, "lin"), 7: (1.0, 20.0, "log"),
               8: (5.0, 200.0, "log"), 9: (0.5, 20.0, "log"), 10: (0.0, 0.5, "lin"), 11: (0.0, 1.0, "lin")},
              source="plugins/spherical_ellipsoidal_micelles/sasfit_ff_sphere_2nd_r__a_rc.c", rtol=1e-9,
              c_integrates=True, group="ff_spherical_micelles"),
    make_spec("ff_broken_worms_star", broken_worms_star, ["I0", "L", "lb", "dummy", "f"],
              {0: (0.5, 5.0, "log"), 1: (20.0, 400.0, "log"), 2: (5.0, 40.0, "log"), 4: (1.0, 20.0, "lin")},
              source="plugins/polymer_stars/sasfit_ff_broken_worms_star.c", rtol=1e-7, c_integrates=True,
              group="ff_polymer_stars"),
    make_spec("ff_juelichcoreshell", juelichcoreshell, _JCP, _JCS,
              source="plugins/juelichcoreshell/sasfit_ff_juelichcoreshell.c", rtol=1e-8, c_integrates=True,
              group="ff_juelichcoreshell"),
    make_spec("ff_rodlike_micelle_plusprism", rodlike_micelle_plusprism,
              ["R", "epsilon", "L", "t", "eta_core", "eta_sh", "eta_sol", "phi", "d_eff/B3", "how"], _RMS,
              volume=rodlike_micelle_plusprism_v, source="plugins/rod_micelle_prism/sasfit_ff_rodlike_micelle_plusprism.c",
              rtol=1e-8, c_integrates=True, group="ff_rod_micelle_prism"),
    make_spec("ff_vesicle_peg_piecew_const", vesicle_peg, _VPP, _VPS, source=_VP + "vesicle_peg_piecew_const.c",
              rtol=1e-8, c_integrates=True, group="ff_vesicle_peg"),
    make_spec("ff_vesicle_peg_piecew_const_thin_approx", vesicle_peg, _VPP, _VPS,
              source=_VP + "vesicle_peg_piecew_const_thin_approx.c", rtol=1e-8, c_integrates=True,
              group="ff_vesicle_peg", notes="same function as ff_vesicle_peg_piecew_const (copy in C)"),
    make_spec("ff_vesicle_peg_gaussian_thin_approx", vesicle_peg, _VPP, _VPS,
              source=_VP + "vesicle_peg_gaussian_thin_approx.c", rtol=1e-8, c_integrates=True,
              group="ff_vesicle_peg", notes="same function as ff_vesicle_peg_piecew_const (copy in C)"),
]  # fmt: skip
