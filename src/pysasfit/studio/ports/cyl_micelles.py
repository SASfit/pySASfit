"""Python ports of the plugin local_cyl_micelle (implemented 2026-12-11 as plugin versions of the libsasfit
functions CYL/WORM/ROD+Chains(RW), ROD+R^-a, ROD+Gauss and ROD+Exp), each as plain (R_core, n_agg), _Rc
(R_core, V_core) and _nagg variant:

* ``ff_cyl_chains_rw_*``: finite cylinder (radius R, length H) with Gaussian chains, orientation averaged
  (core amplitude Ψ = 2J1(qR sinα)/(qR sinα) sinc(qH cosα/2), chain shell Ξ at R + d Rg, H + 2 d Rg);
* ``ff_worm_chains_rw_*``: worm-like micelle (Kholodenko worm of Kuhn length l, contour length L) with
  Gaussian chains;
* ``ff_rod_chains_rw_*``, ``ff_rod__r__a*``, ``ff_rod_gauss*``, ``ff_rod_exp*``: rods of length H (thin-rod
  average 2 Si(qH)/(qH) - sinc²(qH/2)) with Gaussian chains or a radial corona profile r^-α, plateau + Gaussian
  tail, or exponential (normalised amplitude ∫ φ(r) J0(qr) r dr / ∫ φ(r) r dr) and a self term of the corona.

Nagg = n_agg S (S = 2πRH for rods/worms, + 2πR² for the cylinder), V_core = πR²H(1-x)/Nagg; _Rc:
Nagg = πR²H(1-x)/V_core; _nagg: R = 2 n_agg V_core/(1-x) (rods, worms), cylinder p0 = Nagg,
R = sqrt(Nagg V_core/((1-x)πH)).
"""

from __future__ import annotations

import itertools
import math

import numpy as np
from scipy import special

from .common import make_spec
from .planar_micelles import _gauss_fc, _rwbrush_w
from .quadrature import gauss_legendre

__all__ = ["SPECS"]


def _jinc2(x):
    x = np.asarray(x, float)
    xs = np.where(np.abs(x) < 1e-4, 1.0, x)
    return np.where(np.abs(x) < 1e-4, 1.0 - x * x / 8.0, 2.0 * special.j1(xs) / xs)


def _sinc(x):
    x = np.asarray(x, float)
    xs = np.where(np.abs(x) < 1e-4, 1.0, x)
    return np.where(np.abs(x) < 1e-4, 1.0 - x * x / 6.0, np.sin(xs) / xs)


_PP_SER = [2.0 * (1.0 / ((2 * k + 1) * math.factorial(2 * k + 1)) - 1.0 / math.factorial(2 * k + 2)) for k in range(12)]


def rod_pp(q, H):
    """2 Si(qH)/(qH) - sinc²(qH/2), 1 at q = 0 (series below qH = 0.5)."""
    x = np.asarray(q, float) * H
    small = x < 0.5
    ser = np.zeros_like(x)
    for k, c in enumerate(_PP_SER):
        ser = ser + c * (-x * x) ** k
    xs = np.where(small, 1.0, x)
    return np.where(small, ser, 2.0 * special.sici(xs)[0] / xs - (np.sin(0.5 * xs) / (0.5 * xs)) ** 2)


def kholodenko(q, l, L):
    """Kholodenko worm S(q) (R = 0), ∫_0^{3N} 2/(3N) (1 - x/(3N)) f(x) dx, N = L/l (for q l/3 > 1 at most to 50)."""
    q = np.atleast_1d(np.asarray(q, float))
    out = np.ones(q.shape)
    if l <= 0 or L <= 0:
        return out
    N = L / l
    for i, qi in enumerate(q):
        if qi == 0:
            continue
        a = qi * l / 3.0
        top = min(3.0 * N, 50.0) if a > 1.0 else 3.0 * N  # for a > 1 the integrand decays like e^-x
        width = 1.0 if a <= 1.0 else min(1.0, 1.5 / math.sqrt(a * a - 1.0))
        n = max(4, math.ceil(top / width))
        e = np.linspace(0.0, top, n + 1)
        x, w = gauss_legendre(20, e[:-1], e[1:])
        x, w = x.ravel(), w.ravel()
        sh = np.sinh(x)
        if a == 1.0:
            fy = x / sh
        elif a < 1.0:
            E = math.sqrt(1.0 - a * a)
            fy = np.sinh(E * x) / (E * sh)
        else:
            F = math.sqrt(a * a - 1.0)
            fy = np.sin(F * x) / (F * sh)
        out[i] = np.sum(w * 2.0 / (3.0 * N) * (1.0 - x / (3.0 * N)) * fy)
    return out


def _rod_core(variant, p0, p1, x, H):
    if variant == "plain":
        Nagg = p1 * 2.0 * math.pi * p0 * H
        return p0, Nagg, (math.pi * p0 * p0 * H * (1.0 - x) / Nagg if Nagg > 0 else 0.0)
    if variant == "rc":
        return p0, math.pi * p0 * p0 * H * (1.0 - x) / p1, p1
    Rc = 2.0 * p0 * p1 / (1.0 - x)
    return Rc, p0 * 2.0 * math.pi * Rc * H, p1


def _long_cyl_chains(q, Pp, Rc, rg, d, N, r_core, r_chain):
    w = _rwbrush_w(q, rg)
    J = _jinc2(q * Rc)
    J0 = special.j0(q * (Rc + d * rg))
    Pcs = (r_core * J) ** 2 + N * (N - 1.0) * r_chain**2 * (w * J0) ** 2 * (0.0 if N < 1 else 1.0) \
        + 2.0 * N * r_chain * r_core * w * J * J0
    return Pp * Pcs + r_chain**2 * N * _gauss_fc(q, rg)


def _check(p, variant, x_index=6):
    if p[0] < 0 or p[1] < 0 or p[2] < 0:
        raise ValueError("p0, p1 and V_brush must not be negative")
    if variant != "plain" and p[1] <= 0:
        raise ValueError(f"V_core({p[1]:g}) <= 0")
    if x_index is not None and not 0.0 <= p[x_index] < 1.0:
        raise ValueError(f"xsolv_core({p[x_index]:g}) not in [0,1)")


# ---------------------------------------------------------------------------------------------- WORM+Chains(RW)
def worm_chains(q, p, variant):
    p = np.asarray(p, float)
    _check(p, variant)
    if p[7] < 0 or p[9] <= 0:
        raise ValueError("Rg >= 0 and L > 0 required")
    q = np.atleast_1d(np.asarray(q, float))
    Rc, N, vc = _rod_core(variant, p[0], p[1], p[6], p[9])
    if N == 0:
        return np.zeros_like(q)
    return _long_cyl_chains(q, kholodenko(q, p[8], p[9]), Rc, p[7], 1.0, N, N * vc * (p[3] - p[5]),
                            p[2] * (p[4] - p[5]))  # fmt: skip


# ---------------------------------------------------------------------------------------------- CYL+Chains(RW)
def _xi(q, R, H, a):
    xR, xH = q * R * np.sin(a), q * H * np.cos(a) / 2.0
    if R + H == 0:
        return np.zeros_like(a)
    return R / (R + H) * _jinc2(xR) * np.cos(xH) + H / (R + H) * special.j0(xR) * _sinc(xH)


def _cyl_cores(q, R, H, rg, d):
    """(∫Ψ² sinα, ∫(wΞ)² sinα, ∫wΨΞ sinα) over [0, π/2]."""
    scale = max(R + d * rg, (H + 2 * d * rg) / 2.0, 1e-300)
    n = max(4, math.ceil(q * scale * math.pi / 2.0))
    e = np.linspace(0.0, math.pi / 2.0, n + 1)
    a, w = gauss_legendre(20, e[:-1], e[1:])
    a, w = a.ravel(), w.ravel()
    ww = float(_rwbrush_w(q, rg))
    psi = _jinc2(q * R * np.sin(a)) * _sinc(q * H * np.cos(a) / 2.0)
    xi = _xi(q, R + d * rg, H + 2.0 * d * rg, a)
    s = np.sin(a) * w
    return np.sum(psi * psi * s), np.sum((ww * xi) ** 2 * s), np.sum(ww * psi * xi * s)


def cyl_chains(q, p, variant):
    p = np.asarray(p, float)
    _check(p, variant)
    x, rg, d, H = p[6], p[7], p[8], p[9]
    if rg < 0 or H < 0:
        raise ValueError("Rg >= 0 and H >= 0 required")
    if variant == "plain":
        R = p[0]
        N = p[1] * (2.0 * math.pi * R * H + 2.0 * math.pi * R * R)
        vc = math.pi * R * R * H * (1.0 - x) / N if N > 0 else 0.0
    elif variant == "rc":
        R, vc = p[0], p[1]
        N = math.pi * R * R * H * (1.0 - x) / vc
    else:
        if H <= 0:
            raise ValueError(f"H({H:g}) <= 0")
        N, vc = p[0], p[1]
        R = math.sqrt(N * vc / ((1.0 - x) * math.pi * H))
    rcore = N * vc * (p[3] - p[5])
    rch = p[2] * (p[4] - p[5])
    q = np.atleast_1d(np.asarray(q, float))
    out = np.empty(q.shape)
    for i, qi in enumerate(q):
        i0, i1, i2 = (1.0, 1.0, 1.0) if qi == 0 else _cyl_cores(qi, R, H, rg, d)
        out[i] = rcore**2 * i0 + N * rch**2 * float(_gauss_fc(qi, rg)) \
            + N * (N - 1.0) * rch**2 * i1 * (0.0 if N < 1 else 1.0) + 2.0 * N * rcore * rch * i2
    return out


# ---------------------------------------------------------------------------------------------- rods
def _phi(r, kind, Rc, a, b, c):
    if kind == "rma":
        return r ** (-a)
    if kind == "gauss":
        return np.where(r < Rc + a, 1.0, np.exp(-0.5 * ((r - (Rc + a)) / b) ** 2))
    arg = (r - Rc) / b
    if c < 0:
        return 1.0 + (a - 1.0) * arg * np.exp((1.0 - arg) * c)
    return a + (1.0 - a) * (1.0 - arg) * np.exp(-arg * c)


def _profile_amplitude(q, kind, Rc, rmax, a, b=0.0, c=0.0):
    """∫ φ(r) J0(qr) r dr / ∫ φ(r) r dr over [Rc, rmax] (split at the end of the plateau of the Gauss profile)."""
    breaks = [Rc, rmax]
    if kind == "gauss" and Rc < Rc + a < rmax:
        breaks = [Rc, Rc + a, rmax]
    out = np.empty(q.shape)
    nodes = list(itertools.pairwise(breaks))

    def integ(qi):
        tot = 0.0
        for lo, hi in nodes:
            n = max(2, math.ceil(qi * (hi - lo) / 1.5))
            e = np.linspace(lo, hi, n + 1)
            r, w = gauss_legendre(24, e[:-1], e[1:])
            r, w = r.ravel(), w.ravel()
            tot += np.sum(w * _phi(r, kind, Rc, a, b, c) * r * (special.j0(qi * r) if qi else 1.0))
        return tot

    f0 = integ(0.0)
    for i, qi in enumerate(q):
        out[i] = 1.0 if qi == 0 else integ(qi) / f0
    return out


def _rma_local(x, alpha):
    nu = 2.0 * (1.0 - alpha)
    x = np.asarray(x, float)
    xs = np.where(x == 0, 1.0, x)
    if abs(nu) < 1e-12:
        v = np.arctan(xs) / xs
    else:
        v = np.sin(nu * np.arctan(xs)) / (nu * xs * (1.0 + xs * xs) ** (0.5 * nu))
    return np.where(x == 0, 1.0, v)


def rod_profile(q, p, kind, variant):
    p = np.asarray(p, float)
    _check(p, variant, None if kind == "exp" else 6)
    H = p[9]
    if H <= 0:
        raise ValueError(f"H({H:g}) <= 0")
    q = np.atleast_1d(np.asarray(q, float))
    x = 0.0 if kind == "exp" else p[6]
    Rc, N, vc = _rod_core(variant, p[0], p[1], x, H)
    if N == 0 or Rc == 0:
        return np.zeros_like(q)
    bc = vc * (p[3] - p[5])
    bsh = p[2] * (p[4] - p[5])
    Pp = rod_pp(q, H)
    if kind == "chains":
        if p[7] < 0:
            raise ValueError(f"Rg({p[7]:g}) < 0")
        return _long_cyl_chains(q, Pp, Rc, p[7], p[8], N, N * bc, bsh)
    if kind == "rma":
        if p[8] < 0:
            raise ValueError(f"t({p[8]:g}) < 0")
        args, rmax, local = (p[7],), Rc + p[8], _rma_local(q * p[8], p[7])
    elif kind == "gauss":
        if p[7] < 0 or p[8] < 0:
            raise ValueError("t >= 0 and sigma >= 0 required")
        args, rmax, local = (p[7], p[8]), Rc + p[7] + 4.0 * p[8], rod_pp(q, p[7] + 2.0 * p[8])
    else:
        if p[7] < 0:
            raise ValueError(f"t({p[7]:g}) < 0")
        args, rmax, local = (p[6], p[7], p[8]), Rc + p[7], rod_pp(q, p[7])
    Fc = _jinc2(q * Rc)
    Fsh = np.zeros_like(q) if (bsh == 0 or rmax == Rc) else _profile_amplitude(q, kind, Rc, rmax, *args)
    Pcs = N * N * bc * bc * Fc * Fc + N * (N - 1.0) * bsh * bsh * Fsh * Fsh * (0.0 if N < 1 else 1.0) \
        + 2.0 * N * N * bc * bsh * Fc * Fsh
    return Pp * Pcs + N * bsh * bsh * local


def volume(xv, p, dist, shape, variant):
    p = np.array(p, float)
    xv = np.asarray(xv, float)
    out = np.empty(xv.shape)
    for i, xi in np.ndenumerate(xv):
        pi = p.copy()
        if 0 <= dist < len(pi):
            pi[dist] = xi
        H = pi[9]
        x = 0.0 if shape == "exp" else pi[6]
        if shape == "cyl":
            Rc = (math.sqrt(pi[0] * pi[1] / ((1.0 - x) * math.pi * H)) if H > 0 else 0.0) if variant == "nagg" \
                else pi[0]
        else:
            Rc = _rod_core(variant, pi[0], pi[1], x, H)[0]
        out[i] = math.pi * Rc * Rc * H
    return out


# ---------------------------------------------------------------------------------------------- specs
_LC = "plugins/local_cyl_micelle/sasfit_ff_"
_B = ["V_brush", "eta_core", "eta_brush", "eta_solv"]
_FIRST = {"plain": ["R_core", "n_agg"], "rc": ["R_core", "V_core"], "nagg": ["n_agg", "V_core"]}
_TAIL = {"cyl": ["xsolv_core", "Rg", "d", "H"], "worm": ["xsolv_core", "Rg", "l", "L"],
         "chains": ["xsolv_core", "Rg", "d", "H"], "rma": ["xsolv_core", "alpha", "t", "H"],
         "gauss": ["xsolv_core", "t", "sigma", "H"], "exp": ["ro", "t", "alpha", "H"]}  # fmt: skip
_BASE = {"cyl": "cyl_chains_rw_", "worm": "worm_chains_rw_", "chains": "rod_chains_rw_", "rma": "rod__r__a",
         "gauss": "rod_gauss", "exp": "rod_exp"}  # fmt: skip
_LABEL = {"cyl": "cyl_chains(RW)", "worm": "worm_chains(RW)", "chains": "rod_chains(RW)", "rma": "rod_+R^-a",
          "gauss": "rod_Gauss", "exp": "rod_exp"}  # fmt: skip
_S = {2: (100.0, 2000.0, "log"), 3: (0.5, 3.0, "lin"), 4: (0.5, 2.0, "lin"), 5: (0.0, 0.4, "lin")}
_S_FIRST = {"plain": {0: (2.0, 10.0, "lin"), 1: (0.005, 0.05, "log")},
            "rc": {0: (2.0, 10.0, "lin"), 1: (50.0, 500.0, "log")},
            "nagg": {0: (0.005, 0.05, "log"), 1: (50.0, 500.0, "log")}}  # fmt: skip
_S_TAIL = {"cyl": {6: (0.0, 0.5, "lin"), 7: (1.0, 5.0, "log"), 8: (0.5, 1.5, "lin"), 9: (20.0, 200.0, "log")},
           "worm": {6: (0.0, 0.5, "lin"), 7: (1.0, 5.0, "log"), 8: (20.0, 100.0, "log"), 9: (100.0, 2000.0, "log")},
           "chains": {6: (0.0, 0.5, "lin"), 7: (1.0, 5.0, "log"), 8: (0.5, 1.5, "lin"), 9: (100.0, 2000.0, "log")},
           "rma": {6: (0.0, 0.5, "lin"), 7: (0.0, 1.4, "lin"), 8: (2.0, 30.0, "log"), 9: (100.0, 2000.0, "log")},
           "gauss": {6: (0.0, 0.5, "lin"), 7: (1.0, 10.0, "log"), 8: (0.5, 5.0, "log"), 9: (100.0, 2000.0, "log")},
           "exp": {6: (0.0, 1.0, "lin"), 7: (2.0, 30.0, "log"), 8: (-3.0, 3.0, "lin"), 9: (100.0, 2000.0, "log")}}  # fmt: skip
_NAGG_FIRST = {"cyl": ["Nagg", "V_core"]}
_S_CYL_NAGG = {0: (20.0, 500.0, "log"), 1: (50.0, 500.0, "log")}


def _make(shape, variant):
    suf = {"plain": "", "rc": "_rc", "nagg": "_nagg"}[variant]
    name = "ff_" + _BASE[shape] + suf
    first = _NAGG_FIRST.get(shape, _FIRST["nagg"]) if variant == "nagg" else _FIRST[variant]
    sample = {**_S, **_S_FIRST[variant], **_S_TAIL[shape]}
    if shape == "cyl" and variant == "nagg":
        sample.update(_S_CYL_NAGG)
    if shape == "cyl":
        f = cyl_chains
    elif shape == "worm":
        f = worm_chains
    else:

        def f(q, p, variant, _k=shape):
            return rod_profile(q, p, _k, variant)

    def intensity(q, p):
        return f(q, p, variant)

    def vol(x, p, dist=0):
        return volume(x, p, dist, shape, variant)

    intensity.__doc__ = f"p = [{', '.join(first + _B + _TAIL[shape])}]"
    return make_spec(name, intensity, first + _B + _TAIL[shape], sample, volume=vol, source=_LC + name[3:] + ".c",
                     rtol=1e-9, group="ff_local_cyl_micelle",
                     label=_LABEL[shape] + {"plain": "", "rc": "_Rc", "nagg": "_nagg"}[variant])  # fmt: skip


SPECS = [_make(s, v) for s in ("cyl", "worm", "chains", "rma", "gauss", "exp") for v in ("nagg", "rc", "plain")]
