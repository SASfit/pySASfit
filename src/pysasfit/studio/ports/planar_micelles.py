"""Python ports of the local planar micelles (plugin local_planar_micelles, implemented 2026-12-10) and of the
spherical block copolymer micelle with an r^-alpha corona of libsasfit (CopolymerMicelleR^-a):

* DISC / SphULV / EllULV / CylULV + Chain(RW) (``ff_disc_chain_rw_``, ``_lc``, ``_nagg``; ``ff_sphulv_chain_rw_``,
  ``_tc``, ``_nagg``; ...): a planar bilayer (core of thickness L_core, Gaussian chains on both faces) folded into a
  thin disc or a spherical, ellipsoidal or cylindrical unilamellar vesicle,

      I = P'(q) [Nagg² rs² Fs² + Nagg (Nagg-1) rc² Scc + 2 Nagg² rs rc Ssc] + Nagg rc² Fc,

  with the planar terms of DISC+Chains(RW) (sasfit_planar_gauss_chains) and the form factor P' (P'(0) = 1) of the
  infinitely thin mid surface (disc, sphere, spheroid R, R, eps R, closed cylinder R, L; the spheroid with the thin-shell
  amplitude of ff_ellipsoidal_shell_0 since 2026-12-23, C and port). Nagg = 2 S nagg (S: area of
  the mid surface, nagg: chains per area and face) and L_core (1 - xsolv_core) = 2 nagg V_core in all three
  parametrisations (L_core, nagg), (L_core, V_core) and (nagg, V_core);
* CopolymerMicelleR^-a (``ff_CoPolymerMicelleSphericalProfile``): spherical core of radius Rc with
  Nagg = 4/3 π Rc³/Vc core blocks, corona of density ∝ r^-α between Rc and Rc + t (thickness or α reduced so that the
  corona can take up Nagg Vsh at a volume fraction <= 1 at Rc), worm-like chains with excluded volume
  (WormLikeChainEXV of libsasfit: Pötschke/Pedersen parametrisation of the Monte Carlo S(q)).

Orientation averages by Gauss-Legendre on panels in the angle α (exact to rounding).
"""

from __future__ import annotations

import math

import numpy as np
from scipy import special

from .common import make_spec, phi_sphere
from .quadrature import gauss_legendre
from .thin_objects import thin_ellipsoidal_shell_amp

__all__ = ["SPECS"]


# ---------------------------------------------------------------------------------------------- planar terms
def _gauss_fc(q, rg):
    """Debye function of u = (q Rg)² (sasfit_gauss_fc, fixed: series below u = 0.5)."""
    u = (np.asarray(q, float) * rg) ** 2
    small = u < 0.5
    t = np.ones_like(u)
    s = np.zeros_like(u)
    for k in range(18):
        s = s + t
        t = t * (-np.where(small, u, 0.0) / (k + 3.0))
    us = np.where(small, 1.0, u)
    return np.where(small, s, 2.0 * (np.expm1(-us) + us) / (us * us))


def _rwbrush_w(q, rg):
    """(1 - e^-u)/u, u = (q Rg)² (sasfit_rwbrush_w)."""
    u = (np.asarray(q, float) * rg) ** 2
    small = u <= 1e-4
    us = np.where(small, 1.0, u)
    ser = (1 - u / 10.0 + u * u / 60.0) / (1.0 + 2.0 * u / 5.0 + u * u / 20.0)
    return np.where(small, ser, -np.expm1(-us) / us)


def planar_gauss_chains(q, Lc, rg, d, nagg_tot, rc, rs, pprime):
    """Local planar micelle: P' [N² rs² Fs² + N (N-1) rc² Scc + 2 N² rs rc Ssc] + N rc² Fc."""
    q = np.asarray(q, float)
    fc = _gauss_fc(q, rg)
    w = _rwbrush_w(q, rg)
    x = q * Lc / 2.0
    fs = np.where(x == 0, 1.0, np.sin(x) / np.where(x == 0, 1.0, x))
    cs = np.cos(q * (Lc / 2.0 + d * rg))
    N = nagg_tot
    return (pprime * N * N * rs * rs * fs * fs + N * rc * rc * fc
            + pprime * N * (N - 1.0) * (0.0 if N < 1.0 else 1.0) * rc * rc * (w * cs) ** 2
            + pprime * 2.0 * N * N * rs * rc * w * fs * cs)  # fmt: skip


def surface(shape, a, b=0.0):
    """Area of the mid surface: disc (a = D, one face), sphere (a = R), spheroid (R = a, eps = b), closed cylinder
    (R = a, L = b)."""
    if shape == "disc":
        return math.pi * a * a / 4.0
    if shape == "sph":
        return 4.0 * math.pi * a * a
    if shape == "ell":
        if b < 1.0:
            e = math.sqrt(1.0 - b * b)
            return 2.0 * math.pi * a * a * (1.0 + b * b * math.atanh(e) / e)
        if b > 1.0:
            e = math.sqrt(1.0 - 1.0 / (b * b))
            return 2.0 * math.pi * a * a * (1.0 + b * math.asin(e) / e)
        return 4.0 * math.pi * a * a
    if shape == "cyl":
        return 2.0 * math.pi * a * a + 2.0 * math.pi * a * b
    raise ValueError(shape)


def _angle_average(q, f, scale):
    """∫_0^π/2 f(q_i, α) sin α dα per q_i (α: angle between the axis and q; in μ = cos α the phase of J(qR sin α)
    is singular at μ = 1), Gauss-Legendre (20 points) on panels of at most ~1 rad phase (scale = largest length)."""
    out = np.empty(q.shape)
    for i, qi in enumerate(q):
        npan = max(4, math.ceil(qi * scale * math.pi / 2.0))
        e = np.linspace(0.0, math.pi / 2.0, npan + 1)
        x, w = gauss_legendre(20, e[:-1], e[1:])
        out[i] = np.sum(w * np.sin(x) * f(qi, x))
    return out


def pprime(q, shape, a, b=0.0):
    """Form factor of the thin mid surface, P'(0) = 1 (0 for a = 0)."""
    q = np.atleast_1d(np.asarray(q, float))
    if a <= 0.0:
        return np.zeros_like(q)
    if shape == "disc":
        u = 0.5 * a * q
        small = u < 1.0
        t = np.full(u.shape, 0.5)
        s = np.zeros(u.shape)
        for k in range(1, 15):  # 2/u² (1 - J1(2u)/u) = 2 Σ_k≥1 (-1)^(k+1) u^(2k-2)/(k! (k+1)!)
            s = s + t
            t = -t * u * u / ((k + 1.0) * (k + 2.0))
        us = np.where(small, 1.0, u)
        return np.where(small, 2.0 * s, 2.0 / us**2 * (1.0 - special.j1(2.0 * us) / us))
    if shape == "sph" or (shape == "ell" and b == 1.0):
        u = q * a
        return np.where(u == 0, 1.0, (np.sin(u) / np.where(u == 0, 1.0, u)) ** 2)
    if shape == "ell":
        # amplitude of the thin shell (R, R, εR) → (R+t, R+t, εR+t) of ff_ellipsoidal_shell_0, normalised to 1 at q = 0
        # (2026-12-23, C and port; was the homothetic sin(u)/u)
        v1 = 4.0 * math.pi / 3.0 * (1.0 + 2.0 * b)

        def f(qi, al):
            u = qi * a * np.sqrt(np.sin(al) ** 2 + (b * np.cos(al)) ** 2)
            return (thin_ellipsoidal_shell_amp(u, b, al) / v1) ** 2

        return np.where(q == 0, 1.0, _angle_average(q, f, a * max(1.0, b)))
    if shape == "cyl":
        R, H = a, b

        def f(qi, al):
            x = qi * R * np.sin(al)
            y = qi * H * np.cos(al) / 2.0
            xs = np.where(x == 0, 1.0, x)
            ys = np.where(y == 0, 1.0, y)
            xi = R / (R + H) * np.where(x == 0, 1.0, 2.0 * special.j1(xs) / xs) * np.cos(y)
            xi = xi + H / (R + H) * special.j0(x) * np.where(y == 0, 1.0, np.sin(ys) / ys)
            return xi * xi

        return np.where(q == 0, 1.0, _angle_average(q, f, max(R, H / 2.0)))
    raise ValueError(shape)


def _core(p, variant):
    """(L_core, nagg, V_core) of the parametrisation."""
    x = 1.0 - p[6]
    if variant == "plain":
        Lc, nagg = p[0], p[1]
        return Lc, nagg, (Lc * x / (2.0 * nagg) if nagg > 0 else 0.0)
    if variant == "lc":
        Lc, vc = p[0], p[1]
        return Lc, (Lc * x / (2.0 * vc) if vc > 0 else 0.0), vc
    nagg, vc = p[0], p[1]
    return 2.0 * nagg * vc / x, nagg, vc


def _shape_ab(p, shape):
    return float(p[9]), (0.0 if shape in ("disc", "sph") else float(p[10]))


def _check(p, shape, variant):
    if p[0] < 0:
        raise ValueError(f"p0({p[0]:g}) < 0")
    if p[1] <= 0:
        raise ValueError(("nagg" if variant == "plain" else "V_core") + f"({p[1]:g}) <= 0")
    if p[2] < 0 or p[7] < 0 or p[9] < 0:
        raise ValueError("V_brush, Rg and the size must not be negative")
    if not 0.0 <= p[6] < 1.0:
        raise ValueError(f"xsolv_core({p[6]:g}) not in [0,1)")
    if shape == "ell" and p[10] <= 0:
        raise ValueError(f"epsilon({p[10]:g}) <= 0")
    if shape == "cyl" and p[10] < 0:
        raise ValueError(f"L({p[10]:g}) < 0")


def local_planar(q, p, shape, variant):
    p = np.asarray(p, float)
    _check(p, shape, variant)
    Lc, nagg, vc = _core(p, variant)
    a, b = _shape_ab(p, shape)
    N = 2.0 * surface(shape, a, b) * nagg
    rs = vc * (p[3] - p[5])
    rc = p[2] * (p[4] - p[5])
    return planar_gauss_chains(q, Lc, p[7], p[8], N, rc, rs, pprime(q, shape, a, b))


def local_planar_volume(x, p, dist, shape, variant):
    """Core volume S L_core; x replaces p[dist]."""
    p = np.array(p, float)
    x = np.asarray(x, float)
    out = np.empty(x.shape)
    for i, xi in np.ndenumerate(x):
        pi = p.copy()
        if 0 <= dist < len(pi):
            pi[dist] = xi
        Lc, _, _ = _core(pi, variant)
        a, b = _shape_ab(pi, shape)
        out[i] = surface(shape, a, b) * Lc
    return out


# ---------------------------------------------------------------------------------------------- CopolymerMicelleR^-a
_A1 = np.array([-0.1222, 0.3051, -0.0711, 0.0584, 1.761, 2.252, -1.291, 0.6994, -26.04, 20.0, 4.382, 1.594])
_A2 = np.array([0.1212, -0.4169, 0.1988, 0.3435, 0.017, -0.4731, 0.1869, 0.335])
_B1 = np.array([-0.0699, -0.09, 0.2677, 0.1342, 0.0138, 0.1898, -0.202, -0.0114, 0.0123])
_B2 = np.array([-0.5171, -0.2028, -0.3112, 0.695, -0.3238, -0.5403])
_PI7 = 3.1415927  # as the C code


def _s_exv_app(x):
    """Debye function with excluded volume (s_exv_app__), x = q Rg."""
    x2 = x * x
    if x2 < 0.01:
        sdeb = 1.0 - x2 * 0.333333333
    else:
        sdeb = ((math.exp(-x2) if x2 <= 74.0 else 0.0) + x2 - 1.0) * 2.0 / (x2 * x2)
    if x < 0.3:
        return sdeb
    w = (math.tanh((x - 1.6251) / 0.13939) + 1.0) * 0.5
    y2 = (1.29532 / x**1.66666667 + 1.79731 / x**3.33333333 - 2.3221670999000001 / x**3.5 + 0.14975 / x**5.1
          - 0.9913 / x**6.8)  # fmt: skip
    return (1.0 - w) * sdeb + w * y2


def _si(x):
    return special.sici(x)[0]


def s_kp_exv(q, rl, rll):
    """S(q) of a worm-like chain with excluded volume (s_kp_exv__ with i_exvol = 1): contour length rl, Kuhn
    length rll."""
    k = q * rll
    L = rl / rll
    kk = k > 10.0
    kmem = k
    if kk:
        k = 10.0
    aexp = math.exp(-2.0 * L) if 2.0 * L <= 74.0 else 0.0
    expan = (1.0 + abs(L / 3.12) ** 2 + abs(L / 8.67) ** 3) ** (0.17 / 3.0)
    s2 = (L / 6.0 - 0.25 + 0.25 / L - (1.0 - aexp) / (L * 8.0 * L)) * expan
    fdeb = _s_exv_app(k * math.sqrt(s2))
    a = k * L
    frod = _si(a) * 2.0 / a - 4.0 / (a * a) * math.sin(a * 0.5) ** 2
    psi = k * (_PI7 / abs(L * 1.103)) ** 1.5 * s2**1.282
    e = 1.0 / psi**5
    chi = 0.0 if e > 74.0 else math.exp(-e)
    fip = (1.0 - chi) * fdeb + chi * frod
    e40 = 40.0 / (L * 4.0)
    aexp = 0.0 if e40 > 74.0 else math.exp(-e40)
    aexp1 = 0.0 if 2.0 * L > 74.0 else math.exp(-2.0 * L)
    aa = []
    for i in range(2, 6):
        s = 0.0
        for ii in range(3):
            if ii == 0:
                s += _A1[i + 4 * ii - 2] / L**ii * aexp
            else:
                s += _A1[i + 4 * ii - 2] / L**ii * aexp + _A2[i + 4 * ii - 6] * L**ii * aexp1
        aa.append(s)
    bb = []
    for i in range(3):
        s = 0.0
        for ii in range(3):
            if ii == 0:
                s += _B1[i + 3 * ii] / L**ii
            else:
                s += _B1[i + 3 * ii] / L**ii + _B2[i + 3 * ii - 3] * L**ii * aexp1
        bb.append(s)
    f1 = sum(aa[i - 2] * psi**i for i in range(2, 6))
    f2 = sum(bb[i] / psi**i for i in range(3))
    fgamma = (1.0 - chi) * f1 + 1.0 + chi * f2
    if not kk:
        return fip * fgamma
    const = (fip * fgamma - _PI7 / (L * 10.0)) * 100.0
    return _PI7 / (kmem * L) + const / (kmem * kmem)


def worm_like_chain_exv(q, L, b):
    """sasfit_ff_WormLikeChainEXV(q, [1, L, b, 0]) (S(0) = 1)."""
    L = 1e-6 if L == 0 else L
    b = 1e-6 if b == 0 else b
    return np.array([1.0 if qi == 0 else s_kp_exv(qi, L, b) for qi in np.atleast_1d(q)])


def _rma_norm(rc, rm, alpha):
    if alpha == 3.0:
        return 4.0 * math.pi * math.log(rm / rc)
    return 4.0 / (3.0 - alpha) * math.pi * (rm ** (3.0 - alpha) - rc ** (3.0 - alpha))


def _corona(rc, t, alpha, nagg, vsh):
    """(thickness, alpha) of the corona after the space constraint."""
    tmin = (rc**3 + 3.0 / (4.0 * math.pi) * vsh * nagg) ** (1.0 / 3.0) - rc
    if tmin >= t:
        return tmin, 0.0
    if rc**alpha * _rma_norm(rc, rc + t, alpha) >= nagg * vsh:
        return t, alpha
    c0 = 4.0 * math.pi * rc**3 / (nagg * vsh)
    lr = math.log((rc + t) / rc)
    z = -c0 * lr * math.exp(-c0 * lr)
    ws = []
    for k in (0, -1):
        try:
            w = special.lambertw(z, k)
            ws.append(float(w.real) if abs(w.imag) < 1e-12 else -c0 * lr)
        except (ValueError, OverflowError):
            ws.append(-c0 * lr)
    w = ws[0] if abs(ws[0] + c0 * lr) > abs(ws[1] + c0 * lr) else ws[1]
    return t, max(0.0, 3.0 + c0 + w / lr)


def corona_amplitude(q, rc, rm, alpha):
    """∫_Rc^Rm r^-α 4π r² sin(qr)/(qr) dr / ∫_Rc^Rm r^-α 4π r² dr (Gauss-Legendre on panels)."""
    q = np.atleast_1d(np.asarray(q, float))
    out = np.empty(q.shape)
    norm = _rma_norm(rc, rm, alpha)
    for i, qi in enumerate(q):
        npan = max(4, math.ceil(qi * (rm - rc) / 1.5))
        e = np.linspace(rc, rm, npan + 1)
        x, w = gauss_legendre(24, e[:-1], e[1:])
        u = qi * x
        out[i] = np.sum(w * x ** (-alpha) * 4.0 * math.pi * x * x * np.where(u == 0, 1.0, np.sin(u) / np.where(u == 0, 1.0, u))) / norm
    return out


def copolymer_micelle_r_a(q, p):
    """p = [Rc, Vc, Vsh, rho_c, rho_sh, rho_solv, alpha, t, L, b]."""
    rc, vc, vsh, rho_c, rho_sh, rho_s, alpha, t, L, b = (float(v) for v in p[:10])
    if rc <= 0 or vc <= 0:
        raise ValueError("Rc > 0 and Vc > 0 required")
    if vsh < 0 or t < 0 or alpha < 0:
        raise ValueError("Vsh, t and alpha must not be negative")
    q = np.atleast_1d(np.asarray(q, float))
    nagg = 4.0 / 3.0 * math.pi * rc**3 / vc
    bc = vc * (rho_c - rho_s)
    bsh = vsh * (rho_sh - rho_s)
    fc = phi_sphere(q * rc)
    tt, ae = _corona(rc, t, alpha, nagg, vsh)
    fsh = np.zeros_like(q) if (tt == 0 or bsh == 0) else corona_amplitude(q, rc, rc + tt, ae)
    plocal = worm_like_chain_exv(q, L, b)
    return (nagg * nagg * bc * bc * fc * fc + nagg * (nagg - 1.0) * bsh * bsh * fsh * fsh * (0.0 if nagg < 1 else 1.0)
            + 2.0 * nagg * nagg * bc * bsh * fc * fsh + nagg * bsh * bsh * plocal)  # fmt: skip


def copolymer_micelle_r_a_volume(x, p, dist=0):
    """Core volume 4/3 π Rc³ (x replaces p[dist])."""
    x = np.asarray(x, float)
    rc = x if dist == 0 else np.full(x.shape, float(p[0]))
    return 4.0 / 3.0 * math.pi * rc**3


# ---------------------------------------------------------------------------------------------- specs
_LP = "plugins/local_planar_micelles/sasfit_ff_"
_COMMON = ["V_brush", "eta_core", "eta_brush", "eta_sol", "xsolv_core", "Rg", "d"]
_FIRST = {"plain": ["L_core", "nagg"], "lc": ["L_core", "V_core"], "nagg": ["nagg", "V_core"]}
_SHAPE_PARS = {"disc": ["D", "dummy"], "sph": ["R", "dummy"], "ell": ["R", "epsilon"], "cyl": ["R", "L"]}
_S_COMMON = {2: (100.0, 2000.0, "log"), 3: (0.5, 3.0, "lin"), 4: (0.5, 2.0, "lin"), 5: (0.0, 1.0, "lin"),
             6: (0.0, 0.5, "lin"), 7: (1.0, 8.0, "log"), 8: (0.5, 1.5, "lin")}  # fmt: skip
_S_FIRST = {"plain": {0: (2.0, 10.0, "lin"), 1: (0.005, 0.05, "log")},
            "lc": {0: (2.0, 10.0, "lin"), 1: (50.0, 500.0, "log")},
            "nagg": {0: (0.005, 0.05, "log"), 1: (50.0, 500.0, "log")}}  # fmt: skip
_S_SHAPE = {"disc": {9: (20.0, 400.0, "log")}, "sph": {9: (20.0, 300.0, "log")},
            "ell": {9: (20.0, 200.0, "log"), 10: (0.3, 3.0, "log")},
            "cyl": {9: (20.0, 200.0, "log"), 10: (20.0, 400.0, "log")}}  # fmt: skip
_NAMES = {"disc": ("disc", {"plain": "_", "lc": "__lc", "nagg": "__nagg"}),
          "sph": ("sphulv", {"plain": "_", "lc": "__tc", "nagg": "__nagg"}),
          "ell": ("ellulv", {"plain": "_", "lc": "__tc", "nagg": "__nagg"}),
          "cyl": ("cylulv", {"plain": "_", "lc": "__tc", "nagg": "__nagg"})}  # fmt: skip
_LABELS = {"disc": "DISC", "sph": "SphULV", "ell": "EllULV", "cyl": "CylULV"}
_SUFFIX = {"plain": "", "lc": "_Lc", "nagg": "_nagg"}


def _make(shape, variant):
    base, suf = _NAMES[shape]
    name = f"ff_{base}_chain_rw{suf[variant]}"
    first = list(_FIRST[variant])
    if shape != "disc" and variant != "nagg":
        first[0] = "t_core"
    sfx = "_tc" if (shape != "disc" and variant == "lc") else _SUFFIX[variant]

    def intensity(q, p):
        return local_planar(q, p, shape, variant)

    def volume(x, p, dist=0):
        return local_planar_volume(x, p, dist, shape, variant)

    intensity.__doc__ = (f"p = [{', '.join(first + _COMMON + _SHAPE_PARS[shape])}]: local planar bilayer with "
                         f"Gaussian chains on a thin {shape} (P' of the mid surface).")  # fmt: skip
    return make_spec(name, intensity, first + _COMMON + _SHAPE_PARS[shape],
                     {**_S_COMMON, **_S_FIRST[variant], **_S_SHAPE[shape]}, volume=volume,
                     source=_LP + name[3:] + ".c", rtol=1e-9, group="ff_local_planar_micelles",
                     label=f"{_LABELS[shape]}+Chain(RW){sfx}",
                     notes=("C and port changed 2026-12-23: P' with the thin-shell amplitude of ff_ellipsoidal_shell_0 "
                            "(was [sin u/u]^2)") if shape == "ell" else "")  # fmt: skip


SPECS = [_make(s, v) for s in ("disc", "sph", "ell", "cyl") for v in ("nagg", "lc", "plain")] + [
    make_spec("ff_CoPolymerMicelleSphericalProfile", copolymer_micelle_r_a,
              ["Rc", "Vc", "Vsh", "rho_c", "rho_sh", "rho_solv", "alpha", "t", "L", "b"],
              {0: (3.0, 15.0, "log"), 1: (50.0, 500.0, "log"), 2: (100.0, 2000.0, "log"), 3: (0.5, 3.0, "lin"),
               4: (0.5, 2.0, "lin"), 5: (0.0, 1.0, "lin"), 6: (0.0, 3.5, "lin"), 7: (2.0, 40.0, "log"),
               8: (20.0, 200.0, "log"), 9: (2.0, 20.0, "log")},
              volume=copolymer_micelle_r_a_volume, source="libsasfit_ff/sasfit_ff_CoPolymerMicelleSphericalProfile.c",
              rtol=1e-9, group="libsasfit", label="CopolymerMicelleR^-a"),
]  # fmt: skip
