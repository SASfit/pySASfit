"""Python ports of SASfit's remaining size-distribution plugins (batch 10, 2026-11-24): johnsondistribution,
generalized_johnson_distribution, generalized_beta, lognorm_fp, skew_normal, exponentially_modified_gaussian,
spline (sd and ff), guwelop (sd_p_guwelop) and fractal_series (sd_fractal_series1/2/3).

Every size distribution has the complete statistics function ``_v(u, p, dist)`` of batch 9 (selectors 0 ... 10, see
:mod:`.distributions`): PROBABILITY and CUMULATIVE are N p(x) and N F(x); the other statistics refer to the
normalised shape without the clipping to [l, u] / [bl, bu] and without the x^alpha weighting. Two plugins
normalise their density on x >= 0 (skew normal, exponentially modified Gaussian: division by 1 - F(0)); their
statistics are those of the distribution truncated to x >= 0 (the intensity of the C code is not cut at x = 0).

Most distributions are monotone transforms X = T(W) of a normal, logistic, Cauchy or beta variable W: density,
CDF and quantile are then exact (scipy.stats), moments come from quadrature of the quantile function, the mode
from maximising the density. The C fixes made together with these ports are listed in the module test and in
docs/studio_manual/python_ports.md.
"""

from __future__ import annotations

import math
import warnings

import numpy as np
from scipy import integrate, interpolate, optimize, special, stats

from . import guwelop as _guw
from .common import make_spec
from .distributions import _NRIQ, _Dist, _stat

__all__ = ["SPECS"]


# ============================================================================== generic helpers
def _qmoment(Q, k, kmax=math.inf):
    """E[X^k] = int_0^1 Q(y)^k dy (nan / inf where the moment does not exist)."""
    if k >= kmax:
        return np.inf
    g = lambda y: float(Q(np.array([min(max(y, 1e-300), 1.0 - 2.0**-53)]))[0]) ** k  # noqa: E731
    tot = 0.0
    # QUADPACK warns when 1e-12 is out of reach at the singular ends y -> 0, 1 (y resolves only ~1e-16 there); the
    # moments of the sheets were checked against the integrals over the base variable: 1e-11 or better (2026-12-23)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", integrate.IntegrationWarning)
        for a, b in ((0.0, 1e-6), (1e-6, 0.5), (0.5, 1 - 1e-6), (1 - 1e-6, 1.0)):
            v, err = integrate.quad(g, a, b, limit=500, epsabs=0, epsrel=1e-12)
            if not np.isfinite(v):
                return np.nan
            tot += v
    return tot


class _QStats(_Dist):
    """Statistics from an exact quantile function (moments by quadrature of Q, mode by maximising p)."""

    kmax = math.inf

    def moment(self, k):
        return _qmoment(self.Q, k, self.kmax)

    def var(self):
        if 2 >= self.kmax:
            return np.inf
        m1 = self.mean()
        if not np.isfinite(m1):
            return np.nan
        return _qmoment(lambda y: self.Q(y) - m1, 2)

    def mode(self):
        ys = np.concatenate([np.logspace(-12, -2, 40), np.linspace(0.01, 0.99, 197), 1 - np.logspace(-2, -12, 40)])
        xs = np.unique(self.Q(ys))
        xs = xs[np.isfinite(xs)]
        v = np.asarray(self.pdf(xs), float)
        v = np.where(np.isfinite(v), v, np.inf)
        k = int(np.argmax(v))
        if not np.isfinite(v[k]) or k == 0 or k == xs.size - 1:
            return float(xs[k])
        r = optimize.minimize_scalar(lambda x: -float(self.pdf(np.array([x]))[0]), bounds=(xs[k - 1], xs[k + 1]),
                                     method="bounded", options={"xatol": 1e-12 * max(1.0, abs(xs[k]))})  # fmt: skip
        return float(r.x)


class _Tr(_QStats):
    """X = T(W) with W from a frozen scipy distribution; w(x) = T^-1(x), dw(x) = dw/dx, t(w) = T."""

    def __init__(self, base, w, dw, t, lo=-np.inf, hi=np.inf, kmax=math.inf):
        self.base, self._w, self._dw, self._t = base, w, dw, t
        self.lo, self.hi, self.kmax = lo, hi, kmax
        x0 = t(base.ppf(0.5))
        self.incr = float(dw(np.array([x0]))[0]) > 0

    def _inside(self, x):
        return (x > self.lo) & (x < self.hi)

    def pdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        ok = self._inside(x)
        xs = np.where(ok, x, 0.5 * (self.lo + self.hi) if np.isfinite(self.lo + self.hi) else 0.0)
        with np.errstate(all="ignore"):
            v = self.base.pdf(self._w(xs)) * np.abs(self._dw(xs))
        return np.where(ok & np.isfinite(v), v, 0.0)

    def cdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        ok = self._inside(x)
        xs = np.where(ok, x, 0.5 * (self.lo + self.hi) if np.isfinite(self.lo + self.hi) else 0.0)
        with np.errstate(all="ignore"):
            w = self._w(xs)
            f = self.base.cdf(w) if self.incr else self.base.sf(w)
        return np.where(ok, f, np.where(x <= self.lo, 0.0, 1.0))

    def Q(self, y):
        y = np.atleast_1d(np.asarray(y, float))
        with np.errstate(all="ignore"):
            w = self.base.ppf(y) if self.incr else self.base.isf(y)
            x = self._t(w)
        return np.where(y <= 0, self.lo, np.where(y >= 1, self.hi, x))


_NORM, _LOGI, _CAUCHY = stats.norm(), stats.logistic(), stats.cauchy()


def _clip(x, v, lo, hi):
    return np.where((x <= lo) | (x >= hi), 0.0, v)


def _sd_spec(name, pars, shape, smp, intensity, plugin, notes="", rtol=1e-10):
    def vol(u, p, dist, shape=shape):
        sh, scale = shape(p)
        return _stat(sh, u, dist, scale=scale)

    return make_spec(name, intensity, pars, smp, volume=vol, group="size distribution", rtol=rtol,
                     source=f"plugins/{plugin}/sasfit_{name}.c", notes=notes)  # fmt: skip


# ============================================================================== johnsondistribution
def _johnson(kind, p):
    xi, lam = p[3], abs(p[4])
    g = p[6]
    if kind == "sn":
        return _Tr(_NORM, lambda x: g + (x - xi) / lam, lambda x: np.full(np.shape(x), 1.0 / lam),
                   lambda w: xi + lam * (w - g))  # fmt: skip
    if kind == "su":
        d = abs(p[5])
        return _Tr(_NORM, lambda x: g + d * np.arcsinh((x - xi) / lam), lambda x: d / np.hypot(x - xi, lam),
                   lambda w: xi + lam * np.sinh((w - g) / d))  # fmt: skip
    if kind == "sb":
        d = abs(p[5])
        return _Tr(_NORM, lambda x: g + d * np.log((x - xi) / (xi + lam - x)),
                   lambda x: d * lam / ((x - xi) * (xi + lam - x)),
                   lambda w: xi + lam * special.expit((w - g) / d), lo=xi, hi=xi + lam)  # fmt: skip
    d = p[5]  # sl: z = gamma + ln((x - xi)/lambda)/delta (C), lognormal
    return _Tr(_NORM, lambda x: g + np.log((x - xi) / lam) / d, lambda x: 1.0 / (d * (x - xi)),
               lambda w: xi + lam * np.exp(d * (w - g)), lo=xi)  # fmt: skip


def _johnson_closed(kind, p, tr):
    """closed-form mean and variance of S_N, S_U, S_L (2026-12-12; as in the C _v): the quadrature of Q^2 is
    inaccurate for the heavy S_U / S_L tails"""
    xi, lam, g = p[3], abs(p[4]), p[6]
    if kind == "sn":
        tr.mean, tr.var = (lambda: xi - lam * g), (lambda: lam * lam)
    elif kind == "su":
        d = abs(p[5])
        tr.mean = lambda: xi - lam * math.sinh(g / d) * math.exp(0.5 / (d * d))
        tr.var = lambda: 0.5 * lam * lam * math.expm1(1 / (d * d)) * (math.exp(1 / (d * d)) * math.cosh(2 * g / d) + 1)
    elif kind == "sl":
        d = p[5]
        tr.mean = lambda: xi + lam * math.exp(-d * g + 0.5 * d * d)
        tr.var = lambda: lam * lam * math.exp(-2 * d * g + d * d) * math.expm1(d * d)
    return tr


def _johnson_specs():
    out = []
    pars = {"sn": ["N", "l", "u", "xi", "lambda", "dummy", "gamma"],
            "sb": ["N", "dummy", "dummy", "xi", "lambda", "delta", "gamma"]}  # fmt: skip
    for kind in ("sn", "sb", "su", "sl"):
        def inten(x, p, kind=kind):
            x = np.asarray(x, float)
            v = p[0] * _johnson(kind, p).pdf(x)
            if kind != "sb":
                v = _clip(x, v, min(p[1], p[2]), max(p[1], p[2]))
            return v

        smp = {0: (0.5, 2.0, "lin"), 1: (0.0, 1.0, "lin"), 2: (80.0, 100.0, "lin"), 3: (5.0, 15.0, "lin"),
               4: (1.0, 5.0, "lin"), 5: (0.5, 2.0, "lin"), 6: (-1.0, 1.0, "lin")}  # fmt: skip
        if kind == "sb":
            smp.update({1: (0.0, 0.0, "lin"), 2: (0.0, 0.0, "lin"), 4: (10.0, 30.0, "lin")})
        out.append(_sd_spec(f"sd_johnson_{kind}", pars.get(kind, ["N", "l", "u", "xi", "lambda", "delta", "gamma"]),
                            lambda p, kind=kind: (_johnson_closed(kind, p, _johnson(kind, p)), p[0]), smp, inten, "johnsondistribution",
                            notes="clipped to (l, u) except SB (support (xi, xi+lambda)); statistics without clipping"))  # fmt: skip
    return out


# ============================================================================== generalized_johnson_distribution
def _gjohnson(base, variant, p):
    L, U, xi, lam, d, g = p[1], p[2], p[3], p[4], p[5], p[6]
    G = {"n": _NORM, "l": _LOGI, "c": _CAUCHY}[base]
    if variant == "":
        km = {"n": math.inf, "l": 1.0 / d, "c": 0.0}[base]
        tr = _Tr(G, lambda x: (np.arcsinh((x - xi) / lam) - d * g) / d, lambda x: 1.0 / (d * np.hypot(x - xi, lam)),
                 lambda w: xi + lam * np.sinh(d * (g + w)), kmax=km)  # fmt: skip
        # closed forms (2026-12-12, as in C): E[exp(tW)] = M(t), normal exp(t^2/2), logistic pi t/sin(pi t) (|t| < 1);
        # the quadrature of Q converges badly for the logistic case with delta -> 1
        M = {"n": lambda t: math.exp(0.5 * t * t), "l": lambda t: math.pi * t / math.sin(math.pi * t) if t else 1.0}.get(base)
        if M is not None and (base == "n" or abs(d) < 1):
            tr.mean = lambda: xi + lam * math.sinh(d * g) * M(d)
            if base == "n" or abs(d) < 0.5:
                tr.var = lambda: lam * lam * (0.5 * (math.cosh(2 * d * g) * M(2 * d) - 1) - (math.sinh(d * g) * M(d)) ** 2)
        return tr
    if variant == "s":
        a = math.asinh(d * g)
        c = d * g + math.sqrt(1 + (d * g) ** 2)
        km = {"n": math.inf, "l": 1.0 / (lam * d * c), "c": 0.0}[base]

        def w(x):
            ell = np.log((x - L) / xi) / lam
            return -np.sinh(a - np.arcsinh(ell)) / d

        def dw(x):
            ell = np.log((x - L) / xi) / lam
            return np.cosh(a - np.arcsinh(ell)) / (d * lam * (x - L) * np.sqrt(1 + ell * ell))

        return _Tr(G, w, dw, lambda ww: L + xi * np.exp(lam * np.sinh(a + np.arcsinh(d * ww))), lo=L, kmax=km)
    # "b": y = G^-1((x-L)/(U-L)), t = xi - y, W = gamma + asinh(t/lambda)/delta, F = 1 - G(W)
    def w(x):
        t = xi - G.ppf((x - L) / (U - L))
        return g + np.arcsinh(t / lam) / d

    def dw(x):
        y = G.ppf((x - L) / (U - L))
        return -1.0 / (d * np.hypot(xi - y, lam) * (U - L) * G.pdf(y))

    return _Tr(G, w, dw, lambda ww: L + (U - L) * G.cdf(xi - lam * np.sinh(d * (ww - g))), lo=L, hi=U)


def _gjohnson_specs():
    out = []
    for variant in ("", "s", "b"):
        for base in ("n", "l", "c"):
            name = f"sd_g_{base}_pdf" + (f"_{variant}" if variant else "")

            def inten(x, p, base=base, variant=variant):
                x = np.asarray(x, float)
                return _clip(x, p[0] * _gjohnson(base, variant, p).pdf(x), p[1], p[2])

            smp = {0: (0.5, 2.0, "lin"), 1: (0.0, 2.0, "lin"), 2: (80.0, 100.0, "lin"), 3: (10.0, 30.0, "lin"),
                   4: (2.0, 8.0, "lin"), 5: (0.3, 1.0, "lin"), 6: (-1.0, 1.0, "lin")}  # fmt: skip
            if variant == "s":
                smp.update({3: (5.0, 15.0, "lin"), 4: (0.5, 2.0, "lin"), 5: (0.3, 1.0, "lin"), 6: (-0.5, 0.5, "lin")})
            if variant == "b":  # larger lambda, delta push the mass against l and u (beyond double precision)
                smp.update({3: (-1.0, 1.0, "lin"), 4: (0.3, 1.0, "lin"), 5: (0.3, 0.6, "lin")})
            out.append(_sd_spec(name, ["N", "l", "u", "xi", "lambda", "delta", "gamma"],
                                lambda p, base=base, variant=variant: (_gjohnson(base, variant, p), p[0]), smp, inten,
                                "generalized_johnson_distribution", rtol=1e-9,
                                notes="generalised Johnson S_U-type transform of a normal/logistic/Cauchy variable; "
                                      "_s: semi-bounded (x > l), _b: bounded (l, u); clipped to (l, u)"))  # fmt: skip
    return out


# ============================================================================== generalized_beta
def _std_beta(p):
    bl, bu = min(p[1], p[2]), max(p[1], p[2])
    pp, qq = abs(p[4]), abs(p[5])

    class _B(_QStats):
        lo, hi = bl, bu
        sp = stats.beta(pp, qq, loc=bl, scale=bu - bl)

        def pdf(self, x):
            x = np.atleast_1d(np.asarray(x, float))
            return np.where((x <= bl) | (x >= bu), 0.0, self.sp.pdf(x))

        def cdf(self, x):
            return self.sp.cdf(np.asarray(x, float))

        def Q(self, y):
            return self.sp.ppf(np.asarray(y, float))

        def mean(self):
            return bl + (bu - bl) * pp / (pp + qq)

        def var(self):
            return pp * qq / ((pp + qq) ** 2 * (pp + qq + 1)) * (bu - bl) ** 2

        def mode(self):  # C (fixed): end point / nan for p, q <= 1
            if pp <= 1 and qq > 1:
                return bl
            if pp > 1 and qq <= 1:
                return bu
            if pp <= 1 and qq <= 1:
                return np.nan
            return bl + (bu - bl) * (pp - 1) / (pp + qq - 2)

    return _B()


def std_beta(x, p):
    x = np.asarray(x, float)
    with np.errstate(all="ignore"):
        w = np.where(x == 0, 0.0, np.power(np.where(x == 0, 1.0, x), p[3]))
    return p[0] * w * _std_beta(p).pdf(x)


def _beta_moments(tr, a, b, pp, qq, prime):
    """closed-form E[X^m] = b^m B(p+m/a, q-m/a)/B(p, q) (BetaPrime) or b^m B(p+m/a, q)/B(p, q) (2026-12-12, as in C)"""
    def mom(m):
        if m >= tr.kmax:
            return np.inf
        return b**m * math.exp(special.betaln(pp + m / a, qq - (m / a if prime else 0.0)) - special.betaln(pp, qq))

    tr.mean = lambda: mom(1)
    tr.var = lambda: np.inf if 2 >= tr.kmax else mom(2) - mom(1) ** 2
    return tr


def _wgb1(p):
    a, b, k, P, Q = p[1], abs(p[2]), p[3], abs(p[4]), abs(p[5])
    tr = _Tr(stats.beta(P + k / a, Q), lambda x: (x / b) ** a, lambda x: a * (x / b) ** a / x,
             lambda w: b * np.power(w, 1.0 / a), lo=0.0, hi=b)  # fmt: skip
    return _beta_moments(tr, a, b, P + k / a, Q, False)


def _wgb2(p):
    a, b, k, P, Q = abs(p[1]), abs(p[2]), p[3], abs(p[4]), abs(p[5])
    tr = _Tr(stats.betaprime(P + k / a, Q - k / a), lambda x: (x / b) ** a, lambda x: a * (x / b) ** a / x,
             lambda w: b * np.power(w, 1.0 / a), lo=0.0, kmax=a * Q - k)  # fmt: skip
    return _beta_moments(tr, a, b, P + k / a, Q - k / a, True)


def _gb(p):
    # 2026-12-19: parameters N, a, b, c, p, q (the unused bl, bu, alpha = p[1..3] were removed, as in C)
    a, b, c, P, Q = p[1], abs(p[2]), special.expit(p[3]), abs(p[4]), abs(p[5])
    xe = b * (1 - c) ** (-1.0 / a)  # (x/b)^a = 1/(1-c): end of the support
    lo, hi = (0.0, xe) if a > 0 else (xe, np.inf)

    def w(x):
        t = (x / b) ** a
        return t / (1 + c * t)

    def dw(x):
        t = (x / b) ** a
        return a * t / (x * (1 + c * t) ** 2)

    def t_(y):
        return b * np.power(y / (1 - c * y), 1.0 / a)

    return _Tr(stats.beta(P, Q), w, dw, t_, lo=lo, hi=hi, kmax=math.inf if a > 0 else abs(a) * P)


def _gbeta_specs():
    out = [_sd_spec("sd_std_beta", ["N", "bl", "bu", "alpha", "p", "q"], lambda p: (_std_beta(p), p[0]),
                    {0: (0.5, 2.0, "lin"), 1: (1.0, 5.0, "lin"), 2: (50.0, 80.0, "lin"), 3: (-1.0, 2.0, "lin"),
                     4: (0.5, 5.0, "lin"), 5: (0.5, 5.0, "lin")}, std_beta, "generalized_beta",
                    notes="N x^alpha Beta(p,q) on (bl, bu); statistics of the beta distribution")]  # fmt: skip

    def mk(name, shape, pars, smp, notes):
        def inten(x, p, shape=shape):
            return p[0] * shape(p).pdf(np.asarray(x, float))

        out.append(_sd_spec(name, pars, lambda p, shape=shape: (shape(p), p[0]), smp, inten, "generalized_beta",
                            notes=notes, rtol=1e-9))  # fmt: skip

    mk("sd_wgb1", _wgb1, ["N", "a", "b", "k", "p", "q"],
       {0: (0.5, 2.0, "lin"), 1: (0.5, 3.0, "lin"), 2: (50.0, 100.0, "lin"), 3: (-0.3, 2.0, "lin"), 4: (0.5, 4.0, "lin"),
        5: (0.5, 4.0, "lin")}, "x^k weighted GB1: (x/b)^a ~ Beta(p+k/a, q)")
    mk("sd_wgb2", _wgb2, ["N", "a", "b", "k", "p", "q"],
       {0: (0.5, 2.0, "lin"), 1: (1.0, 4.0, "lin"), 2: (10.0, 50.0, "lin"), 3: (-0.5, 0.5, "lin"), 4: (0.5, 4.0, "lin"),
        5: (1.0, 4.0, "lin")}, "x^k weighted GB2: (x/b)^a ~ BetaPrime(p+k/a, q-k/a)")
    mk("sd_gb", _gb, ["N", "a", "b", "c", "p", "q"],
       {0: (0.5, 2.0, "lin"), 1: (0.5, 4.0, "lin"), 2: (10.0, 50.0, "lin"), 3: (-3.0, 3.0, "lin"), 4: (0.5, 4.0, "lin"),
        5: (0.5, 4.0, "lin")},
       "generalised beta (McDonald-Xu), c = 1/(1+exp(-p[3])): Y = t/(1+c t), t = (x/b)^a, Y ~ Beta(p, q) "
       "(2026-12-19: the unused bl, bu, alpha removed)")
    return out


# ============================================================================== lognorm_fp
def _lognorm_shape(s, p, mu):
    """x^-p exp(-ln(x/mu)^2/(2 s^2)), normalised: lognormal with scale mu exp((1-p) s^2)."""
    return _Scipy1(stats.lognorm(abs(s), scale=mu * math.exp((1 - p) * s * s)))


class _Scipy1(_QStats):
    def __init__(self, sp):
        self.sp = sp
        self.lo, self.hi = sp.support()

    def pdf(self, x):
        return self.sp.pdf(np.asarray(x, float))

    def cdf(self, x):
        return self.sp.cdf(np.asarray(x, float))

    def Q(self, y):
        return self.sp.ppf(np.asarray(y, float))

    def mean(self):
        return float(self.sp.mean())

    def var(self):
        return float(self.sp.var())

    def mode(self):
        if self.sp.dist.name == "lognorm":  # closed form (2026-12-12, as in the C _v)
            s = float(self.sp.args[0]) if self.sp.args else float(self.sp.kwds["s"])
            return float(self.sp.kwds.get("loc", 0.0)) + float(self.sp.kwds.get("scale", 1.0)) * math.exp(-s * s)
        return super().mode()


def std_lognorm(x, p):
    x = np.asarray(x, float)
    with np.errstate(all="ignore"):
        c = 1.0 / math.sqrt(2 * math.pi) / p[1] / p[3] ** (1 - p[2]) / math.exp(0.5 * (p[1] * (1 - p[2])) ** 2)
        v = p[0] * c * np.power(np.where(x > 0, x, 1.0), -p[2]) * np.exp(-0.5 * (np.log(np.where(x > 0, x, 1.0) / p[3]) / p[1]) ** 2)
    return np.where(x <= 0, 0.0, v)


def shifted_lognorm(x, p):
    x = np.asarray(x, float)
    n, s, x0, mu = p[:4]
    xs = np.where(x > x0, x - x0, 1.0)
    v = n / (math.sqrt(2 * math.pi) * s) / xs * np.exp(-0.5 * (np.log(xs / mu) / s) ** 2)
    return np.where(x <= x0, 0.0, v)


def _xn(n, p):
    sig, P, mu = abs(p[1]), p[2], p[3]
    return mu**n * math.exp(0.5 * sig * sig * n * (2 - 2 * P + n))


def lognorm_fp_norm(p):
    """N of sd_lognorm_fp from the volume fraction fp and the shape (C switch, 1 ... 18)."""
    fp, l2, l3 = p[0], abs(p[4]), abs(p[5])
    X = lambda n: _xn(n, p)  # noqa: E731
    k = 1e21 * math.pi
    tab = {
        1: lambda: 3.0 / 4.0 * fp / 1e21 / math.pi / X(3),
        2: lambda: fp / k / (X(2) * l2),
        3: lambda: fp / k / (X(1) * l2**2),
        4: lambda: fp / 4.0 / k / (X(3) / 3 + l2 * X(2) + l2**2 * X(1) + l2**3 * X(0) / 3),
        5: lambda: fp / 4.0 / k / (l2**3 * X(0) / 3 + l2**2 * X(1) + l2 * X(2) + X(3) / 3),
        6: lambda: fp * 3.0 / 4.0 / k / X(3),
        7: lambda: fp * 3.0 / 4.0 / k / (l2**3 * X(0)),
        8: lambda: fp / 4.0 / k / (l2 * X(2) + l2**2 * X(1) + l2**3 * X(0) / 3),
        9: lambda: fp / 4.0 / k / (l2**2 * X(1) + l2 * X(2) + X(3) / 3),
        10: lambda: fp / k / (l3 * (l2**2 * X(0) + 2 * l2 * X(1) + X(2))),
        11: lambda: fp / k / (l3 * (l2**2 * X(0) + 2 * l2 * X(1) + X(2))),
        12: lambda: fp / k / (X(1) * (l3**2 + 2 * l2 * l3 + l2**2)),
        13: lambda: fp / k / (l3 * X(2)),
        14: lambda: fp / k / (l3 * l2**2 * X(0)),
        15: lambda: fp / k / (l2**2 * X(1)),
        16: lambda: fp / k / (l3 * (l2**2 * X(0) + 2 * X(1) * l2)),
        17: lambda: fp / k / (l3 * (X(2) + 2 * l2 * X(1))),
        18: lambda: fp / k / (X(1) * (l3**2 + 2 * l2 * l3)),
    }
    shape = int(np.round(p[6])) if abs(p[6] - np.round(p[6])) != 0.5 else int(math.copysign(math.floor(abs(p[6]) + 0.5), p[6]))
    if shape not in tab:
        raise ValueError("UNKNOWN shape parameter, SHAPE in [1,18]")
    return tab[shape]()


def lognorm_fp(x, p):
    q = np.array(p, float)
    q[0] = lognorm_fp_norm(p)
    q[1] = abs(p[1])
    return std_lognorm(x, q)


class _Mix(_QStats):
    """Mixture sum_i w_i shape_i(x - x0) (bilognorm)."""

    def __init__(self, ws, shapes, x0):
        tot = sum(ws)
        self.ws = [w / tot for w in ws]
        self.sh, self.x0 = shapes, x0
        self.lo, self.hi = x0, np.inf

    def pdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        return sum(w * s.pdf(x - self.x0) for w, s in zip(self.ws, self.sh))

    def cdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        return sum(w * s.cdf(x - self.x0) for w, s in zip(self.ws, self.sh))

    def Q(self, y):
        y = np.atleast_1d(np.asarray(y, float))
        out = np.empty(y.shape)
        for i, yi in np.ndenumerate(y):
            if yi <= 0:
                out[i] = self.lo
            elif yi >= 1:
                out[i] = np.inf
            else:
                a = min(float(s.Q(np.array([yi]))[0]) for s in self.sh)
                b = max(float(s.Q(np.array([yi]))[0]) for s in self.sh)
                f = lambda t: float(self.cdf(np.array([self.x0 + t]))[0]) - yi  # noqa: E731
                out[i] = self.x0 + (a if a == b else optimize.brentq(f, a, b, xtol=1e-300, rtol=1e-15, maxiter=500))
        return out

    def moment(self, k):
        # E[(x0 + Y)^k] by the binomial sum of the component moments
        tot = 0.0
        for w, s in zip(self.ws, self.sh):
            tot += w * sum(math.comb(k, j) * self.x0 ** (k - j) * (float(s.sp.moment(j)) if j else 1.0) for j in range(k + 1))
        return tot

    def var(self):
        return self.moment(2) - self.moment(1) ** 2


def bilognorm(x, p):
    x = np.asarray(x, float)
    q1 = [p[0], abs(p[1]), p[2], p[3]]
    q2 = [p[4], abs(p[5]), p[6], p[7]]
    v = std_lognorm(x - p[8], q1) + std_lognorm(x - p[8], q2)
    return np.where(x <= p[8], 0.0, v)


def _bilog_shape(p):
    s1, s2 = _lognorm_shape(p[1], p[2], p[3]), _lognorm_shape(p[5], p[6], p[7])
    return _Mix([p[0], p[4]], [s1, s2], p[8]), p[0] + p[4]


def _lognorm_specs():
    out = [
        _sd_spec("sd_std_lognorm", ["N", "s", "p", "mu"], lambda p: (_lognorm_shape(p[1], p[2], p[3]), p[0]),
                 {0: (0.5, 2.0, "lin"), 1: (0.1, 0.8, "lin"), 2: (-1.0, 3.0, "lin"), 3: (5.0, 50.0, "log")}, std_lognorm,
                 "lognorm_fp", notes="N c x^-p exp(-ln(x/mu)^2/(2 s^2)): lognormal with scale mu exp((1-p) s^2)"),
        _sd_spec("sd_shifted_lognorm", ["N", "s", "x0", "mu"],
                 lambda p: (_Scipy1(stats.lognorm(p[1], loc=p[2], scale=p[3])), p[0]),
                 {0: (0.5, 2.0, "lin"), 1: (0.1, 0.8, "lin"), 2: (0.0, 20.0, "lin"), 3: (5.0, 50.0, "log")},
                 shifted_lognorm, "lognorm_fp", notes="lognormal shifted by x0 (C fixed: 0 for x <= x0)"),
        _sd_spec("sd_lognorm_fp", ["fp", "sigma", "p", "mu", "length2", "length3", "shape"],
                 lambda p: (_lognorm_shape(abs(p[1]), p[2], p[3]), lognorm_fp_norm(p)),
                 {0: (1e-3, 0.1, "log"), 1: (0.1, 0.6, "lin"), 2: (0.0, 2.0, "lin"), 3: (5.0, 50.0, "log"),
                  4: (2.0, 20.0, "lin"), 5: (10.0, 100.0, "lin"), 6: (1.0, 18.0, "int")}, lognorm_fp, "lognorm_fp",
                 notes="lognormal with N from the volume fraction fp for 18 particle shapes (shape = 1 ... 18)"),
        _sd_spec("sd_bilognorm", ["N_1", "s_1", "p_1", "mu_1", "N_2", "s_2", "p_2", "mu_2", "shift"], _bilog_shape,
                 {0: (0.5, 2.0, "lin"), 1: (0.1, 0.6, "lin"), 2: (0.0, 2.0, "lin"), 3: (5.0, 20.0, "lin"),
                  4: (0.5, 2.0, "lin"), 5: (0.1, 0.6, "lin"), 6: (0.0, 2.0, "lin"), 7: (30.0, 60.0, "lin"),
                  8: (0.0, 5.0, "lin")}, bilognorm, "lognorm_fp",
                 notes="sum of two SASfit LogNorm distributions shifted by 'shift'; statistics of the normalised "
                       "mixture, N = N_1 + N_2"),
    ]
    return out


# ============================================================================== skew normal, EMG (truncated to x >= 0)
class _Trunc0(_QStats):
    """scipy distribution normalised on x >= 0 (density and quantile of the truncated distribution)."""

    lo, hi = 0.0, np.inf

    def __init__(self, sp, kmax=math.inf):
        self.sp, self.kmax = sp, kmax
        self.F0 = float(sp.cdf(0.0))
        self.S0 = float(sp.sf(0.0))

    def pdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        return np.where(x < 0, 0.0, self.sp.pdf(x) / self.S0)

    def cdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        return np.where(x <= 0, 0.0, 1.0 - self.sp.sf(np.maximum(x, 0.0)) / self.S0)

    def Q(self, y):
        y = np.atleast_1d(np.asarray(y, float))
        return np.where(y <= 0, 0.0, self.sp.isf(np.clip((1.0 - y) * self.S0, 0, 1)))

    def moment(self, k):
        # quadrature of x^k p(x) between quantiles (scipy's isf of the skew normal is not reliable deep in the tail)
        pts = [0.0] + [float(self.sp.isf(t * self.S0)) for t in (0.99, 0.9, 0.5, 0.1, 0.01, 1e-4, 1e-8)] + [np.inf]
        f = lambda t: t**k * float(self.sp.pdf(t)) / self.S0  # noqa: E731
        return sum(integrate.quad(f, a, b, limit=200, epsabs=0, epsrel=1e-12)[0] for a, b in zip(pts[:-1], pts[1:]))

    def var(self):
        m = self.moment(1)
        pts = [0.0] + [float(self.sp.isf(t * self.S0)) for t in (0.99, 0.9, 0.5, 0.1, 0.01, 1e-4, 1e-8)] + [np.inf]
        f = lambda t: (t - m) ** 2 * float(self.sp.pdf(t)) / self.S0  # noqa: E731
        return sum(integrate.quad(f, a, b, limit=200, epsabs=0, epsrel=1e-12)[0] for a, b in zip(pts[:-1], pts[1:]))


def skew_normal(x, p):
    x = np.asarray(x, float)
    sp = stats.skewnorm(p[3], loc=p[2], scale=abs(p[1]))
    return np.where(x < 0, 0.0, p[0] * sp.pdf(x) / float(sp.sf(0.0)))  # 0 for x < 0 (C, 2026-12-19)


def emg(x, p):
    x = np.asarray(x, float)
    sp = stats.exponnorm(abs(p[3]) / abs(p[1]), loc=p[2], scale=abs(p[1]))
    return np.where(x < 0, 0.0, p[0] * sp.pdf(x) / float(sp.sf(0.0)))  # 0 for x < 0 (C, 2026-12-19)


def _skew_specs():
    return [
        _sd_spec("sd_skew_normal", ["N", "omega", "xi", "alpha"],
                 lambda p: (_Trunc0(stats.skewnorm(p[3], loc=p[2], scale=abs(p[1]))), p[0]),
                 {0: (0.5, 2.0, "lin"), 1: (2.0, 10.0, "lin"), 2: (10.0, 30.0, "lin"), 3: (-4.0, 4.0, "lin")},
                 skew_normal, "skew_normal", rtol=2e-7,
                 notes="skew normal normalised on x >= 0 and 0 for x < 0 (C divides by 1 - F(0); C CDF fixed for alpha < 0); the C Owen T function (AS 76 type) is accurate to ~1e-8 relative, the port uses scipy.special.owens_t"),
        _sd_spec("sd_exponentially_modified_gaussian", ["N", "sigma", "mu", "tau"],
                 lambda p: (_Trunc0(stats.exponnorm(abs(p[3]) / abs(p[1]), loc=p[2], scale=abs(p[1]))), p[0]),
                 {0: (0.5, 2.0, "lin"), 1: (1.0, 5.0, "lin"), 2: (10.0, 30.0, "lin"), 3: (1.0, 10.0, "lin")},
                 emg, "exponentially_modified_gaussian", rtol=1e-8,
                 notes="EMG normalised on x >= 0 and 0 for x < 0 (C CDF fixed)"),
    ]


# ============================================================================== spline (8 inner nodes)
def _steffen_slopes(x, y):
    h = np.diff(x)
    s = np.diff(y) / h
    d = np.empty_like(y)
    d[0], d[-1] = s[0], s[-1]
    for i in range(1, len(x) - 1):
        p = (s[i - 1] * h[i] + s[i] * h[i - 1]) / (h[i - 1] + h[i])
        d[i] = (np.sign(s[i - 1]) + np.sign(s[i])) * min(abs(s[i - 1]), abs(s[i]), 0.5 * abs(p))
    return d


def _spline(kind, p):
    xmin, xmax = p[0], p[1]
    xs = xmin + np.arange(10) * (xmax - xmin) / 9.0
    xs[9] = xmax
    ys = np.concatenate([[0.0], np.asarray(p[2:10], float), [0.0]])
    if kind == "cspline":
        return interpolate.CubicSpline(xs, ys, bc_type="natural")
    if kind == "akima":
        return interpolate.Akima1DInterpolator(xs, ys)
    return interpolate.CubicHermiteSpline(xs, ys, _steffen_slopes(xs, ys))


def _spline_eval(kind, x, p):
    x = np.asarray(x, float)
    if p[0] > p[1]:  # C: the bounds are checked before they are swapped -> 0 everywhere
        return np.zeros(x.shape)
    if p[0] == p[1]:
        return np.zeros(x.shape)
    v = _spline(kind, p)(np.clip(x, p[0], p[1]))
    return np.where((x < p[0]) | (x > p[1]), 0.0, v)


class _SplineDist(_Dist):
    def __init__(self, kind, p):
        self.s = _spline(kind, p)
        self.lo, self.hi = p[0], p[1]
        self.A = self.s.antiderivative()
        self.I = float(self.A(self.hi) - self.A(self.lo))

    def pdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        return np.where((x < self.lo) | (x > self.hi), 0.0, self.s(np.clip(x, self.lo, self.hi)) / self.I)

    def cdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        return (self.A(np.clip(x, self.lo, self.hi)) - self.A(self.lo)) / self.I

    def _ppf1(self, y):
        if y <= 0:
            return self.lo
        if y >= 1:
            return self.hi
        xs = np.linspace(self.lo, self.hi, 901)
        F = self.cdf(xs) - y
        k = int(np.argmax(F >= 0))
        return optimize.brentq(lambda t: float(self.cdf(np.array([t]))[0]) - y, xs[max(k - 1, 0)], xs[k], xtol=1e-14, rtol=1e-15)

    def moment(self, k):
        return integrate.quad(lambda t: t**k * float(self.s(t)), self.lo, self.hi, points=list(self.s.x[1:-1]),
                              limit=200, epsabs=0, epsrel=1e-13)[0] / self.I  # fmt: skip

    def var(self):
        m = self.moment(1)
        return self.moment(2) - m * m

    def mode(self):
        xs = np.linspace(self.lo, self.hi, 2001)
        v = self.s(xs)
        k = int(np.argmax(v))
        if k == 0 or k == xs.size - 1:
            return float(xs[k])
        r = optimize.minimize_scalar(lambda t: -float(self.s(t)), bounds=(xs[k - 1], xs[k + 1]), method="bounded",
                                     options={"xatol": 1e-12})  # fmt: skip
        return float(r.x)


def _spline_specs():
    out = []
    pars = ["xmin", "xmax"] + [f"y{i}" for i in range(1, 9)]
    smp = {0: (0.0, 10.0, "lin"), 1: (50.0, 100.0, "lin"), **{i: (0.1, 2.0, "lin") for i in range(2, 10)}}
    for kind in ("akima", "cspline", "steffen"):
        def inten(x, p, kind=kind):
            return _spline_eval(kind, x, p)

        out.append(make_spec(f"ff_{kind}8", inten, pars, smp, rtol=1e-11, source=f"plugins/spline/sasfit_ff_{kind}8.c",
                             notes=f"GSL {kind} interpolation through 8 equidistant nodes in (xmin, xmax), 0 at the ends"))  # fmt: skip

        def vol(u, p, dist, kind=kind):
            sh = _SplineDist(kind, p)
            return _stat(sh, u, dist, scale=sh.I)

        out.append(make_spec(f"sd_{kind}8", inten, pars, smp, volume=vol, group="size distribution", rtol=1e-11,
                             source=f"plugins/spline/sasfit_sd_{kind}8.c",
                             notes="spline as size distribution (not normalised: N = its integral, PROBABILITY = the spline, "
                                   "CUMULATIVE = its integral); statistics of the normalised spline (meaningful for a non-negative spline)"))  # fmt: skip
    return out


# ============================================================================== guwelop: sd_p_guwelop
class _PGuwelop(_Dist):
    native = "quantile"
    lo, hi = 0.0, np.inf

    def __init__(self, p):
        self.p = np.asarray(p, float)
        _, _, self.th, self.al, self.be, self.ga, self.la = _guw._pars(p)

    def Q(self, y):
        y = np.atleast_1d(np.asarray(y, float))
        yy = np.where(y >= 1, 1 - _NRIQ, y)
        return np.where(y <= 0, 0.0, _guw.quantile(yy, self.p))

    def q(self, y):
        y = np.atleast_1d(np.asarray(y, float))
        th, al, be, ga, la = self.th, self.al, self.be, self.ga, self.la
        with np.errstate(all="ignore"):
            e = math.exp(th)
            g = np.log(e + y - e * y)
            lg = np.log(1 - g / th)
            v = ((-1 + e) * ga * la * np.power(np.log(1 + be**ga / np.power(-lg, ga)), -1 + 1 / al)) / (
                al * (e * (-1 + y) - y) * (th - g) * lg * (1 + np.power(-(lg / be), ga)))
        return np.where(y == 0, np.inf, v)

    def pdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        th, al, be, ga, la = self.th, self.al, self.be, self.ga, self.la
        xs = np.where(x > 0, x, 1.0)
        with np.errstate(all="ignore"):
            t = np.power(xs / la, al)
            em = np.expm1(t)
            b = be / np.power(em, 1 / ga)
            v = (al * be * np.exp(-b + th - th * np.exp(-b) + t) * th * t) / (math.expm1(th) * np.power(em, (1 + ga) / ga) * ga * xs)
        return np.where((x <= 0) | np.isnan(v), 0.0, v)  # nan: inf/inf in the far tail (C fixed)

    def cdf(self, x):
        return _guw.cdf(np.atleast_1d(np.asarray(x, float)), self.p)


def p_guwelop(x, p):
    x = np.asarray(x, float)
    bl, bu = min(p[1], p[2]), max(p[1], p[2])
    v = p[0] * _PGuwelop(p).pdf(x)
    return np.where((x < bl) | (x > bu), 0.0, v)


# ============================================================================== fractal_series (sd)
def _fs_segments(name, p):
    n = p[0]
    if name == "sd_fractal_series1":
        return [(n, p[2], p[1], p[3])]
    if name == "sd_fractal_series2":
        xmin, fd1, x12, fd2, xmax = p[1:6]
        den = fd2 * x12**fd1 * xmax**fd2 - (fd1 * x12**fd2 + (fd2 - fd1) * xmax**fd2) * xmin**fd1
        a1 = fd2 * n * xmax**fd2 * (x12**fd1 - xmin**fd1) / den
        a2 = fd1 * n * (x12**fd2 - xmax**fd2) * xmin**fd1 / (-den)
        return [(a1, fd1, xmin, x12), (a2, fd2, x12, xmax)]
    xmin, fd1, x12, fd2, x23, fd3, xmax = p[1:8]
    D = (fd2 * fd3 * x12**fd1 * x23**fd2 * xmax**fd3
         - (fd1 * fd2 * x12**fd2 * x23**fd3 + (-(fd1 * (fd2 - fd3) * x12**fd2) + (-fd1 + fd2) * fd3 * x23**fd2) * xmax**fd3) * xmin**fd1)  # fmt: skip
    a1 = fd2 * fd3 * n * x23**fd2 * xmax**fd3 * (x12**fd1 - xmin**fd1) / D
    a2 = fd1 * fd3 * n * (x12**fd2 - x23**fd2) * xmax**fd3 * xmin**fd1 / (-D)
    a3 = fd1 * fd2 * n * x12**fd2 * (x23**fd3 - xmax**fd3) * xmin**fd1 / (-D)
    return [(a1, fd1, xmin, x12), (a2, fd2, x12, x23), (a3, fd3, x23, xmax)]


def _fs_single(x, a, fd, lo, hi):
    with np.errstate(all="ignore"):
        return a * np.power(x, -(1 + fd)) * fd / (lo**-fd - hi**-fd)


def fractal_series_sd(name):
    def f(x, p):
        x = np.asarray(x, float)
        segs = _fs_segments(name, p)
        out = np.zeros(x.shape)
        if len(segs) == 1:
            a, fd, lo, hi = segs[0]
            m = (x >= min(lo, hi)) & (x <= max(lo, hi))  # C fixed (clip, 2026-11-24)
            return np.where(m, _fs_single(np.where(m, x, 1.0), a, fd, lo, hi), 0.0)
        done = np.zeros(x.shape, bool)
        for i, (a, fd, lo, hi) in enumerate(segs):
            m = ((x >= lo) if i == 0 else (x > lo)) & (x <= hi) & ~done
            out = np.where(m, _fs_single(np.where(m, x, 1.0), a, fd, lo, hi), out)
            done |= m
        return out

    return f


class _PowerSeries(_Dist):
    """Continuous piecewise power law x^-(1+fd_i) on [xmin, xmax] (closed-form CDF, quantile and moments)."""

    def __init__(self, segs):
        n = sum(s[0] for s in segs)
        self.segs = [(a / n, fd, lo, hi) for a, fd, lo, hi in segs]
        self.lo, self.hi = segs[0][2], segs[-1][3]

    def pdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        out = np.zeros(x.shape)
        for i, (c, fd, lo, hi) in enumerate(self.segs):
            m = ((x >= lo) if i == 0 else (x > lo)) & (x <= hi)
            out = np.where(m, _fs_single(np.where(m, x, 1.0), c, fd, lo, hi), out)
        return out

    def cdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        out = np.zeros(x.shape)
        for c, fd, lo, hi in self.segs:
            xx = np.clip(x, lo, hi)
            out += c * (lo**-fd - xx**-fd) / (lo**-fd - hi**-fd)
        return out

    def Q(self, y):
        y = np.atleast_1d(np.asarray(y, float))
        out = np.full(y.shape, self.lo)
        acc = 0.0
        for c, fd, lo, hi in self.segs:
            m = (y > acc) & (y <= acc + c + 1e-300)
            u = np.clip((y - acc) / c, 0.0, 1.0)
            xv = np.power(lo**-fd - u * (lo**-fd - hi**-fd), -1.0 / fd)
            out = np.where(m, xv, out)
            acc += c
        return np.where(y >= 1, self.hi, out)

    def moment(self, k):
        tot = 0.0
        for c, fd, lo, hi in self.segs:
            nrm = c * fd / (lo**-fd - hi**-fd)
            tot += nrm * (math.log(hi / lo) if k == fd else (hi ** (k - fd) - lo ** (k - fd)) / (k - fd))
        return tot

    def var(self):
        m = self.moment(1)
        return self.moment(2) - m * m

    def mode(self):
        return self.lo


def _fractal_specs():
    out = []
    defs = {
        "sd_fractal_series1": (["N", "xmin", "fd1", "xmax"],
                               {0: (0.5, 2.0, "lin"), 1: (1.0, 5.0, "lin"), 2: (0.5, 3.0, "lin"), 3: (50.0, 200.0, "lin")}),
        "sd_fractal_series2": (["N", "xmin", "fd1", "x12", "fd2", "xmax"],
                               {0: (0.5, 2.0, "lin"), 1: (1.0, 5.0, "lin"), 2: (0.5, 3.0, "lin"), 3: (10.0, 30.0, "lin"),
                                4: (0.5, 3.0, "lin"), 5: (50.0, 200.0, "lin")}),
        "sd_fractal_series3": (["N", "xmin", "fd1", "x12", "fd2", "x23", "fd3", "xmax"],
                               {0: (0.5, 2.0, "lin"), 1: (1.0, 5.0, "lin"), 2: (0.5, 3.0, "lin"), 3: (10.0, 20.0, "lin"),
                                4: (0.5, 3.0, "lin"), 5: (30.0, 50.0, "lin"), 6: (0.5, 3.0, "lin"), 7: (80.0, 200.0, "lin")}),
    }  # fmt: skip
    for name, (pars, smp) in defs.items():
        out.append(_sd_spec(name, pars, lambda p, name=name: (_PowerSeries(_fs_segments(name, p)), p[0]), smp,
                            fractal_series_sd(name), "fractal_series", rtol=1e-11,
                            notes="continuous piecewise power law N x^-(1+fd_i) on [xmin, xmax] (total N)"))  # fmt: skip
    return out


SPECS = (_johnson_specs() + _gjohnson_specs() + _gbeta_specs() + _lognorm_specs() + _skew_specs() + _spline_specs()
         + [_sd_spec("sd_p_guwelop", ["N", "bl", "bu", "dummy", "theta", "alpha", "beta", "gamma", "lambda"],
                     lambda p: (_PGuwelop(p), p[0]),
                     {0: (0.5, 2.0, "lin"), 1: (0.0, 0.0, "lin"), 2: (100.0, 200.0, "lin"), 4: (-2.0, 2.0, "lin"),
                      5: (1.0, 3.0, "lin"), 6: (0.5, 2.0, "lin"), 7: (0.5, 2.0, "lin"), 8: (5.0, 20.0, "lin")},
                     p_guwelop, "guwelop", rtol=1e-10,
                     notes="GUWELOP size distribution (quantile defined), clipped to [bl, bu]")]
         + _fractal_specs())  # fmt: skip
