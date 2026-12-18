"""Python ports of the SASfit plugin hyperbranched_polymer (batch 8, 2026-11-24): combs, ideal dendrimers,
fractal hyperbranched polymers and f-functional homopolymers (Gaussian statistics, I(0) = I0).

Combs (x = q Rg, s = x², backbone fraction K = lambda, number of side chains per backbone f = zeta; a = s(1 - K)/f
side-chain and b = s K backbone Debye variables): written with the positive auxiliary functions
g(z) = (e^{-z} - 1 + z)/z² and h(z) = (1 - e^{-z})/z, so that no terms cancel,

* ff_comb_hetero:  I = 2 I0 [f a² g(a) + g(b)(b + f a h(a))²] / (x⁴ (1 + (1 - K)²/f)),
* ff_comb_random:  I = 2 I0 [f a² g(a) + g(b)(b² + 2 f a b h(a) + f(f - 1) a² h(a)²)] / x⁴,
* ff_comb_regular: I = 2 I0 [f a² g(a) + b² g(b) + 2 f a h(a) c (G₊(c)/H₊(c) + f g(f c)/H₊(c))
  + (f - 1) a² h(a)² (G₊(c)/H₊(c)² + (f - 1) g((f - 1) c)/H₊(c)²)] / x⁴, c = b/(f + 1),
  G₊(c) = (e^c - 1 - c)/c², H₊(c) = (e^c - 1)/c;

algebraically identical to the C formulas (which subtract O(x²) terms to get O(x⁴) and returned 2 I0/x² or
2 I0/(x⁴(1 + (1-K)²/f)) where their 0/0 gave NaN, e.g. for K = 0).

* ff_ideal_dendrimer: ideal (Gaussian) tri-functional dendrimer with g branching shells (Burchard, Kajiwara &
  Nerger 1982): n = 3(2^g - 1) segments of equal length, u = (q a)², v = u/n,
  I = [2 n g(v) + h(v)² Σ_d N_d e^{-d v}]/n², N_d the number of ordered segment pairs with d segments between them
  (closed form, equal to the path counts of Jura & Bishop 2023); g = 0 is a linear chain (Debye). Non-integer g
  interpolates linearly between floor(g) and floor(g) + 1. Before 2026-12-18 (C and port) the closed forms of
  generations 1-9 were tabulated and the table skipped the 45-segment dendrimer: g = 4 ... 9 were the dendrimers of
  5 ... 10 shells.
* ff_fract_hyperbranched_polym: I0 P_DB(q ξ_b)/P_lin(q ξ_l), P_lin(u) = sin((d - 1) atan u)/((d - 1) u
  (1 + u²)^{(d-1)/2}), P_DB = P_lin², ξ_b² = (C + 1) Rg²/(d(d + 1)), ξ_l² = 2C Rg²/(d(d + 1)).
* ff_f_funct_homo_polym: randomly branched f-functional polycondensate (extent of reaction alpha, bond length
  sigma; Burchard 1983, eqs. C.28-C.30, Kajiwara, Burchard & Gordon), z-average ⟨S²⟩_z = σ² f α/(2(1 + α)(1 - α(f-1))),
  type 0: I0/(1 + q²⟨S²⟩_z/3) (Zimm form), 1: I0 (1 + αφ)(1 - α(f-1))/((1 + α)(1 - α(f-1)φ)), φ = e^{-q²σ²/6},
  2 and 3: I0 ∫_0^∞ (1 - α_s) exp(-(1 - α_s) n - (σq)² n^{2ν}/6) dn (ν = 0.588) and with the exponent 2.18 ν and
  6.2 (α_s = α(1 - f); SASfit's own approximations). C before 2026-11-24: types 2 and 3 were not multiplied by I0;
  before 2026-12-18: types 0 and 1 used ⟨S²⟩ = σ²/(2(1 - α(f-1))) and type 1 lacked the self term of the units
  (I = I0 φ'(1 - α(f-1))/(1 - α(f-1)φ'), φ' = e^{-q²⟨S²⟩/6}).
"""

from __future__ import annotations

import math

import numpy as np
from scipy import integrate

from .common import make_spec

__all__ = ["SPECS", "g_aux", "h_aux"]


def g_aux(z):
    """(e^{-z} - 1 + z)/z² (1/2 at 0), series below 0.1."""
    z = np.asarray(z, float)
    small = np.abs(z) < 0.1
    zs = np.where(small, 1.0, z)
    ser = np.zeros_like(z)
    t = np.full_like(z, 0.5)
    for n in range(1, 14):
        ser = ser + t
        t = -t * z / (n + 2)
    with np.errstate(over="ignore", invalid="ignore"):
        direct = (np.expm1(-zs) + zs) / (zs * zs)
    return np.where(small, ser, direct)


def h_aux(z):
    """(1 - e^{-z})/z (1 at 0)."""
    z = np.asarray(z, float)
    zs = np.where(z == 0, 1.0, z)
    return np.where(z == 0, 1.0, -np.expm1(-zs) / zs)


def _gplus(c):
    """G₊(c)/H₊(c) and G₊(c)/H₊(c)², G₊ = (e^c - 1 - c)/c², H₊ = (e^c - 1)/c, without overflow."""
    c = np.asarray(c, float)
    small = c < 0.1
    cs = np.where(small, 0.1, c)
    ser = np.zeros_like(c)
    t = np.full_like(c, 0.5)
    for n in range(1, 14):
        ser = ser + t
        t = t * c / (n + 2)
    hp = np.where(c == 0, 1.0, np.expm1(np.where(small, c, 0.0)) / np.where(c == 0, 1.0, c))
    em = np.exp(-cs)
    hp = np.where(small, hp, 1.0)
    r1 = np.where(small, ser / hp, (1.0 - (1.0 + cs) * em) / (cs * (-np.expm1(-cs))))
    r2 = np.where(small, ser / (hp * hp), (em - (1.0 + cs) * em * em) / np.expm1(-cs) ** 2)
    inv = np.where(small, 1.0 / hp, cs * em / (-np.expm1(-cs)))
    return r1, r2, inv


def _comb_vars(q, p):
    x2 = (np.asarray(q, float) * p[0]) ** 2
    f, K = p[1], p[2]
    return x2, f, K, x2 * (1.0 - K) / f, x2 * K


def _comb_check(p, name):
    if p[0] <= 0 or p[1] <= 1 or not 0 <= p[2] <= 1:
        raise ValueError(f"{name}: Rg > 0, zeta > 1 and 0 <= lambda <= 1 required")


def comb_hetero(q, p):
    """p = [a (Rg), zeta (f), lambda (K), I0]."""
    _comb_check(p, "comb_hetero")
    x2, f, K, a, b = _comb_vars(q, p)
    T = f * a * a * g_aux(a) + g_aux(b) * (b + f * a * h_aux(a)) ** 2
    x4 = np.where(x2 == 0, 1.0, x2 * x2)
    return np.where(x2 == 0, p[3], 2.0 * p[3] * T / (x4 * (1.0 + (1.0 - K) ** 2 / f)))


def comb_random(q, p):
    _comb_check(p, "comb_random")
    x2, f, K, a, b = _comb_vars(q, p)
    ha = h_aux(a)
    T = f * a * a * g_aux(a) + g_aux(b) * (b * b + 2.0 * f * a * b * ha + f * (f - 1.0) * (a * ha) ** 2)
    x4 = np.where(x2 == 0, 1.0, x2 * x2)
    return np.where(x2 == 0, p[3], 2.0 * p[3] * T / x4)


def comb_regular(q, p):
    _comb_check(p, "comb_regular")
    x2, f, K, a, b = _comb_vars(q, p)
    c = b / (f + 1.0)
    ha = h_aux(a)
    r1, r2, inv = _gplus(c)
    T = (f * a * a * g_aux(a) + b * b * g_aux(b)
         + 2.0 * f * a * ha * c * (r1 + f * g_aux(f * c) * inv)
         + (f - 1.0) * (a * ha) ** 2 * (r2 + (f - 1.0) * g_aux((f - 1.0) * c) * inv * inv))  # fmt: skip
    x4 = np.where(x2 == 0, 1.0, x2 * x2)
    return np.where(x2 == 0, p[3], 2.0 * p[3] * T / x4)


def dendrimer_pairs(gen):
    """Segments n = 3(2^gen - 1) of the tri-functional dendrimer with gen branching shells and the number N_d of
    ordered pairs of different segments with d segments between them, {d: N_d} (sum n(n - 1))."""
    gen = int(gen)
    n = 3 * (2**gen - 1)
    pairs = {}
    for li in range(1, gen + 1):
        for lj in range(1, gen + 1):
            if lj > li:  # j in the subtree hanging below i (and the reverse order)
                pairs[lj - li - 1] = pairs.get(lj - li - 1, 0) + 2 * 3 * 2 ** (lj - 1)
            d = li + lj - 2  # i and j on different branches of the core
            pairs[d] = pairs.get(d, 0) + 6 * 2 ** (li + lj - 2)
            for m in range(1, min(li, lj)):  # i and j below different children of a branch point in shell m
                d = li + lj - 2 * m - 2
                pairs[d] = pairs.get(d, 0) + 3 * 2 ** (li + lj - m - 2)
    return n, pairs


def _dendrimer_gen(u, gen):
    if gen == 0:
        return 2.0 * g_aux(u)
    n, pairs = dendrimer_pairs(gen)
    v = u / n
    s = sum(c * np.exp(-d * v) for d, c in pairs.items())
    return (2.0 * n * g_aux(v) + h_aux(v) ** 2 * s) / (n * n)


GMAX_DENDRIMER = 10


def ideal_dendrimer(q, p):
    """p = [a (R_g of the linear chain of all segments), dummy, g (branching shells 0 ... 10), I0]."""
    if p[0] <= 0 or not 0 <= p[2] <= GMAX_DENDRIMER:
        raise ValueError(f"ideal_dendrimer: a > 0 and 0 <= g <= {GMAX_DENDRIMER} required")
    u = (np.asarray(q, float) * p[0]) ** 2
    gl = min(int(math.floor(p[2])), GMAX_DENDRIMER)
    w = p[2] - gl
    res = _dendrimer_gen(u, gl)
    if w > 0:
        res = (1.0 - w) * res + w * _dendrimer_gen(u, gl + 1)
    return p[3] * res


def _plin(u, d):
    u = np.asarray(u, float)
    th = np.arctan(u)
    us = np.where(u == 0, 1.0, u)
    val = np.sinc((d - 1.0) * th / math.pi) * th / us * (1.0 + u * u) ** (-(d - 1.0) / 2.0)
    return np.where(u == 0, 1.0, val)


def fract_hyperbranched_polym(q, p):
    """p = [Rg, d, C, I0]."""
    Rg, d, C, I0 = p[0], p[1], p[2], p[3]
    if Rg <= 0 or not 1 <= d <= 3 or not 0 <= C <= 1 or I0 < 0:
        raise ValueError("fract_hyperbranched_polym: Rg > 0, 1 <= d <= 3, 0 <= C <= 1, I0 >= 0 required")
    q = np.asarray(q, float)
    xb = math.sqrt((C + 1.0) / (d * (d + 1.0))) * Rg
    xl = math.sqrt(2.0 * C / (d * (d + 1.0))) * Rg
    return I0 * _plin(q * xb, d) ** 2 / _plin(q * xl, d)


def f_funct_homo_polym(q, p):
    """p = [sigma, f, alpha, I0, type]."""
    sig, f, al, I0, typ = p[0], p[1], p[2], p[3], int(round(p[4]))
    if sig <= 0 or f <= 1 or not 0 <= al <= 1:
        raise ValueError("f_funct_homo_polym: sigma > 0, f > 1 and 0 <= alpha <= 1 required")
    if al * (f - 1.0) >= 1.0:
        raise ValueError("f_funct_homo_polym: alpha (f - 1) < 1 required (below the gel point)")
    q = np.atleast_1d(np.asarray(q, float))
    A = al * (f - 1.0)
    if typ == 0:
        s2z = sig * sig * f * al / (2.0 * (1.0 + al) * (1.0 - A))
        out = I0 / (1.0 + q * q * s2z / 3.0)
    elif typ == 1:
        phi = np.exp(-(q * sig) ** 2 / 6.0)
        out = I0 * (1.0 + al * phi) * (1.0 - A) / ((1.0 + al) * (1.0 - A * phi))
    elif typ in (2, 3):
        a_s = al * (1.0 - f)
        e, den = (2.0 * 0.588, 6.0) if typ == 2 else (2.18 * 0.588, 6.2)
        k = 1.0 - a_s
        out = np.empty(q.shape)
        for i, qi in enumerate(q):
            beta = (sig * qi) ** 2 / den / k ** e        # n = t/k
            fn = lambda t: math.exp(-t - beta * t ** e)  # noqa: E731
            out[i] = I0 * integrate.quad(fn, 0.0, np.inf, epsabs=0.0, epsrel=1e-13, limit=200)[0]
    else:
        raise ValueError(f"f_funct_homo_polym: type {typ} unknown (0 ... 3)")
    return out


# ------------------------------------------------------------------------------------------------ specs
_SRC = "plugins/hyperbranched_polymer/sasfit_ff_"
_GROUP = "ff_polymer_branched"
_CS = {0: (1.0, 30.0, "log"), 1: (1.5, 20.0, "log"), 2: (0.05, 0.95, "lin"), 3: (0.5, 2.0, "lin")}


def _red(q, p):
    return np.asarray(q, float) * abs(p[0])


SPECS = [
    make_spec("ff_comb_hetero", comb_hetero, ["a", "zeta", "lambda", "I0"], _CS, source=_SRC + "comb_hetero.c",
              reduced=_red, reduced_label="q a", rtol=1e-9, group=_GROUP),
    make_spec("ff_comb_random", comb_random, ["a", "zeta", "lambda", "I0"], _CS, source=_SRC + "comb_random.c",
              reduced=_red, reduced_label="q a", rtol=1e-9, group=_GROUP),
    make_spec("ff_comb_regular", comb_regular, ["Rg", "zeta", "lambda", "I0"], _CS, source=_SRC + "comb_regular.c",
              reduced=_red, reduced_label="q Rg", rtol=1e-9, group=_GROUP),
    make_spec("ff_ideal_dendrimer", ideal_dendrimer, ["a", "dummy", "g", "I0"],
              {0: (1.0, 30.0, "log"), 2: (0.0, 10.0, "int"), 3: (0.5, 2.0, "lin")}, source=_SRC + "ideal_dendrimer.c",
              reduced=_red, reduced_label="q a", rtol=1e-9, group=_GROUP),
    make_spec("ff_fract_hyperbranched_polym", fract_hyperbranched_polym, ["Rg", "d", "C", "I0"],
              {0: (1.0, 30.0, "log"), 1: (1.1, 2.9, "lin"), 2: (0.05, 1.0, "lin"), 3: (0.5, 2.0, "lin")},
              source=_SRC + "fract_hyperbranched_polym.c", reduced=_red, reduced_label="q Rg", rtol=1e-9,
              group=_GROUP),
    make_spec("ff_f_funct_homo_polym", f_funct_homo_polym, ["sigma", "f", "alpha", "I0", "type"],
              {0: (1.0, 20.0, "log"), 1: (2.5, 4.0, "lin"), 2: (0.05, 0.3, "lin"), 3: (0.5, 2.0, "lin"),
               4: (0.0, 3.0, "int")}, source=_SRC + "f_funct_homo_polym.c",
              reduced=lambda q, p: np.asarray(q, float) * abs(p[0]), reduced_label="q sigma", rtol=1e-9,
              group=_GROUP),
]
