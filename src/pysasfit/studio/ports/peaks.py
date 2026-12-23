"""Python ports of SASfit's ``peak`` plugin: the 74 peak functions ``peak_<name>_area`` / ``peak_<name>_amplitude``.

Area versions are ``backgr + A p(x)`` with a normalised density p, amplitude versions ``backgr + A p(x) / p(mode)``.
Every port has the statistics function ``_v(u, p, dist)`` of batch 9 (selectors 0 ... 10, see
:mod:`.distributions`); the statistics refer to the normalised shape p (without A and backgr). The C plugin
returns 0 for all of them. The shapes are scipy.stats distributions where one exists (beta, chi2, gamma, norm,
laplace, logistic, cauchy, maxwell, t, weibull_min, lognorm, gumbel_r, invgamma, fatiguelife, fisk, exponnorm,
skewnorm, gennorm, f, gengamma, powernorm, powerlognorm), affine transformed; the others are written out with
closed-form cumulative functions where possible (Kumaraswamy, logit-normal, pulse family, Haarhoff-Van der Linde,
Gaussian-Lorentzian sum) or numerical integration of the density (erfc, Gaussian-Lorentzian product, Pearson IV,
Voigt, Giddings).

The intensities follow the C code after the fixes of 2026-11-24 (patch 15a_peaks.patch, see
docs/studio_manual/python_ports.md): beta and Kumaraswamy area (divided twice by the width), Gaussian-Lorentzian
cross product (background missing), Giddings (background read
from p[3], height at x = 0), fatigue life area (sign in the Birnbaum-Saunders density), log-logistic mode with
location, logit amplitude for mu = 0, background of pulse_with_2nd_width / pulse_with_power_term / student_t read
from p[4], Voigt area (factor pi), Pearson VII area (factor 2).
"""

from __future__ import annotations

import math

import numpy as np
from scipy import integrate, optimize, special, stats

from .common import make_spec
from .distributions import _Dist, _GenNormal, _Scipy, _stat

__all__ = ["SPECS"]

LN2 = math.log(2.0)
DBL_MAX = np.finfo(float).max
_SRC = "plugins/peak/sasfit_{}.c"


# ============================================================================== helpers
def _argmax(f, a, b, n=401):
    """Maximum of a scalar function on [a, b] (grid + bounded refinement)."""
    xs = np.linspace(a, b, n)
    v = np.array([f(x) for x in xs])
    v = np.where(np.isfinite(v), v, -np.inf)
    k = int(np.argmax(v))
    lo, hi = xs[max(k - 1, 0)], xs[min(k + 1, n - 1)]
    r = optimize.minimize_scalar(lambda x: -f(x), bounds=(lo, hi), method="bounded",
                                 options={"xatol": 1e-14 * max(1.0, abs(xs[k]))})  # fmt: skip
    return float(r.x)


class _Affine(_Dist):
    """x = a + b t with t from another distribution (b may be negative: mirrored)."""

    def __init__(self, base, a, b):
        self.base, self.a, self.b = base, float(a), float(b)
        lo, hi = a + b * base.lo, a + b * base.hi
        self.lo, self.hi = (lo, hi) if b > 0 else (hi, lo)
        self.kmax = getattr(base, "kmax", math.inf)

    def _t(self, x):
        return (np.asarray(x, float) - self.a) / self.b

    def pdf(self, x):
        return np.asarray(self.base.pdf(self._t(x)), float) / abs(self.b)

    def cdf(self, x):
        F = np.asarray(self.base.cdf(self._t(x)), float)
        return F if self.b > 0 else 1.0 - F

    def Q(self, y):
        y = np.asarray(y, float)
        return self.a + self.b * np.asarray(self.base.Q(y if self.b > 0 else 1.0 - y), float)

    def mode(self):
        return self.a + self.b * self.base.mode()

    def mean(self):
        m = self.base.mean()
        return self.a + self.b * m if np.isfinite(m) else np.nan

    def var(self):
        return self.b**2 * self.base.var()

    def median(self):
        return float(self.Q(np.array([0.5]))[0])


class _Custom(_Dist):
    """Density-defined distribution: pdf (normalised), optional closed cdf / quantile, support, mode."""

    def __init__(self, pdf, lo=-np.inf, hi=np.inf, mode=None, cdf=None, Q=None, kmax=math.inf, scale=1.0):
        self._p, self._c, self._q = pdf, cdf, Q
        self.lo, self.hi, self._m, self.kmax, self._s = lo, hi, mode, kmax, scale

    def pdf(self, x):
        x = np.asarray(x, float)
        with np.errstate(all="ignore"):
            v = np.asarray(self._p(x), float)
        return np.where((x > self.lo) & (x < self.hi) & np.isfinite(v), v, 0.0)

    def cdf(self, x):
        if self._c is None:
            return super().cdf(x)
        x = np.asarray(x, float)
        with np.errstate(all="ignore"):
            return np.clip(np.where(x <= self.lo, 0.0, np.where(x >= self.hi, 1.0, self._c(x))), 0.0, 1.0)

    def Q(self, y):
        if self._q is None:
            return super().Q(y)
        y = np.atleast_1d(np.asarray(y, float))
        with np.errstate(all="ignore"):
            return np.where(y <= 0, self.lo, np.where(y >= 1, self.hi, self._q(y)))

    def mode(self):
        return float(self._m)

    def _scale(self):
        return self._s


def _sc(dist, mode=None):
    return _Scipy(dist, mode)


def _p6(p):
    p = np.asarray(p, float)
    return np.concatenate([p, np.zeros(max(0, 6 - p.size))])


# ============================================================================== shapes and intensities
# Every entry: name -> (parameters, shape(p) -> _Dist, area(x, p) or None, amplitude(x, p) or None, samples, extra)
FAMILIES = {}


def family(name, pars, sample, rtol=1e-12, c_integrates=False):
    def deco(fn):
        FAMILIES[name] = dict(pars=pars, sample=sample, rtol=rtol, c_integrates=c_integrates, make=fn)
        return fn

    return deco


_A = (0.5, 3.0, "lin")
_C = (-1.0, 1.0, "lin")
_W = (0.3, 2.0, "log")
_BG = (0.0, 0.2, "lin")


# ---- beta
def _minmax(p):
    return (p[2], p[1]) if p[1] > p[2] else (p[1], p[2])


@family("beta", ["A", "x_min", "x_max", "alpha", "beta", "backgr"],
        {0: _A, 1: (-1.0, 0.0, "lin"), 2: (1.0, 3.0, "lin"), 3: (1.2, 4.0, "lin"), 4: (1.2, 4.0, "lin"), 5: _BG})
def _beta(p):
    lo, hi = _minmax(p)
    d = stats.beta(p[3], p[4], loc=lo, scale=hi - lo)
    m = (p[3] - 1) / (p[3] + p[4] - 2) * (hi - lo) + lo if p[3] > 1 and p[4] > 1 else None
    shape = _sc(d, m)

    def h(x):
        z = (x - lo) / (hi - lo)
        with np.errstate(all="ignore"):
            v = z ** (p[3] - 1) * (1 - z) ** (p[4] - 1)
        return np.where((x > lo) & (x < hi), v, 0.0)

    def area(x):
        with np.errstate(all="ignore"):
            return p[5] + p[0] * np.where((x > lo) & (x < hi), d.pdf(x), 0.0)

    def ampl(x):
        mode = (p[3] - 1) / (p[3] + p[4] - 2) * (hi - lo) + lo
        return p[5] + p[0] / h(np.array([mode]))[0] * h(x)

    return shape, area, ampl


# ---- chi squared
@family("chi_squared", ["A", "mode", "X0", "width", "shape", "backgr"],
        {0: _A, 1: _C, 2: (-0.5, 0.5, "lin"), 3: _W, 4: (2.2, 8.0, "lin"), 5: _BG})
def _chi2(p):
    W, k = abs(p[3]), p[4]
    M = p[1] + p[2]
    u, v = k - 2.0, 0.5 * k - 1.0
    lo = M - u * W
    shape = _sc(stats.chi2(k, loc=lo, scale=W), M if k >= 2 else lo)

    def g(x):
        y = (x - M) / W + u
        with np.errstate(all="ignore"):
            r = np.power(y, v) * np.exp(-0.5 * y)
        return np.where(y < 0, 0.0, r), y

    def area(x):
        r, _ = g(x)
        return p[5] + p[0] / (W * 2.0 ** (0.5 * k) * special.gamma(0.5 * k)) * r

    def ampl(x):
        r, _ = g(x)
        return p[5] + p[0] / u**v * math.exp(v) * r

    return shape, area, ampl


# ---- erfc
_J_ERFC = special.gamma(0.75) / math.sqrt(math.pi)  # int_0^inf erfc(t^2) dt


@family("erfc", ["A", "center", "dummy", "width", "dummy", "backgr"],
        {0: _A, 1: _C, 3: _W, 5: _BG}, rtol=1e-9, c_integrates=True)
def _erfc(p):
    c, W = p[1], abs(p[3])
    nrm = 2.0 * W * _J_ERFC
    shape = _Custom(lambda x: special.erfc(((x - c) / W) ** 2) / nrm, mode=c, scale=W)

    def area(x):
        return p[5] + p[0] / nrm * special.erfc(((x - c) / p[3]) ** 2)

    def ampl(x):
        return p[5] + p[0] * special.erfc(((x - c) / p[3]) ** 2)

    return shape, area, ampl


# ---- error (generalised normal with exponent 2/shape)
@family("error", ["A", "center", "dummy", "width", "shape", "backgr"],
        {0: _A, 1: _C, 3: _W, 4: (0.3, 3.0, "log"), 5: _BG})
def _error(p):
    c, W, s = p[1], abs(p[3]), abs(p[4])
    shape = _sc(stats.gennorm(2.0 / s, loc=c, scale=(2.0 * W) ** (0.5 * s)), c)

    def g(x):
        return np.exp(-0.5 * np.abs(x - c) ** (2.0 / s) / W)

    def area(x):
        return p[5] + p[0] / (W ** (0.5 * s) * 2.0 ** (0.5 * s + 1) * special.gamma(0.5 * s + 1)) * g(x)

    def ampl(x):
        return p[5] + p[0] * g(x)

    return shape, area, ampl


# ---- exponentially modified Gaussian
def _emg_dist(c, W, tau):
    base = _Scipy(stats.exponnorm(abs(tau) / W, loc=0.0, scale=W))
    base._m = _argmax(lambda t: float(base._sp.logpdf(t)), -4 * W, 4 * W + 3 * abs(tau))
    return _Affine(base, c, 1.0 if tau > 0 else -1.0)


# scipy.stats.exponnorm (erfc form); the C code evaluated exp(...)*(erf(z)+-1), which cancels on the flank (errors up
# to 0.4%), and was changed to exp(arg + log erfc) (2026-11-27)
@family("exponentially_modified_gaussian", ["A", "center", "dummy", "width", "distortion", "backgr"],
        {0: _A, 1: _C, 3: _W, 4: (0.2, 2.0, "lin"), 5: _BG}, rtol=1e-11)
def _emg(p):
    c, W, tau = p[1], abs(p[3]), p[4]
    shape = _emg_dist(c, W, tau)

    def area(x):
        return p[5] + p[0] * shape.pdf(x)

    def ampl(x):
        return p[5] + p[0] * shape.pdf(x) / shape.pdf(np.array([shape.mode()]))[0]

    return shape, area, ampl


# ---- extreme value (Gumbel)
@family("extreme_value", ["A", "center", "dummy", "width", "dummy", "backgr"], {0: _A, 1: _C, 3: _W, 5: _BG})
def _ev(p):
    c, W = p[1], p[3]
    shape = _sc(stats.gumbel_r(loc=c, scale=W), c)

    def area(x):
        z = (x - c) / W
        with np.errstate(over="ignore"):
            return p[5] + p[0] / W * np.exp(-np.exp(-z) - z)

    def ampl(x):
        z = (x - c) / W
        with np.errstate(over="ignore"):
            return p[5] + p[0] * np.exp(-np.exp(-z) - z + 1)

    return shape, area, ampl


# ---- fatigue life (Birnbaum-Saunders)
def _fatigue_mode(g):
    """Mode of the standard Birnbaum-Saunders density (closed form of the C code, else numerical)."""
    t1 = g * g
    t2 = t1 * t1
    t6 = t2 * t1
    a1 = -27 * t6 + 276 * t2 - 192 * t1 + 192
    if a1 >= 0:
        a2 = 12 * math.sqrt(a1) * g + 48 * t1 + 84 * t2 - 8 * t6 + 64
        if a2 >= 0:
            t16 = a2 ** (1.0 / 3.0)
            return 1.0 / t16 * (-2 * t16 * t1 - 28 * t1 - 2 * t16 + t16 * t16 + 4 * t2 + 16) / 6.0
    d = stats.fatiguelife(g)
    return _argmax(lambda z: float(d.pdf(z)), 1e-9, 1.0 + g * g)


@family("fatique_life", ["A", "X0", "dummy", "beta", "gamma", "backgr"],
        {0: _A, 1: _C, 3: _W, 4: (0.2, 2.0, "log"), 5: _BG}, rtol=1e-10)
def _fatigue(p):
    X0, b, g = p[1], p[3], p[4]
    d = stats.fatiguelife(g, loc=X0, scale=b)
    m = _fatigue_mode(g) * b + X0
    shape = _sc(d, m)

    def area(x):
        return p[5] + p[0] * np.where(x > X0, d.pdf(x), 0.0)

    def ampl(x):
        return p[5] + p[0] * np.where(x > X0, d.pdf(x), 0.0) / float(d.pdf(m))

    return shape, area, ampl


# ---- F (variance ratio)
@family("f_variance", ["A", "center", "width", "shape1", "shape2", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (2.5, 10.0, "lin"), 4: (2.5, 10.0, "lin"), 5: _BG})
def _fvar(p):
    c, W, d1, d2 = p[1], p[2], p[3], p[4]
    u, v, w, t = (d1 - 2) / (d2 + 2), d2 / d1, d1 / 2 - 1, (d1 + d2) / 2
    shape = _sc(stats.f(d1, d2, loc=c - v * u * W, scale=W), c)

    def area(x):
        z = (x - c) / W + v * u
        with np.errstate(all="ignore"):
            r = 1 / z * (d1 * z / (d1 * z + d2)) ** (d1 / 2) * (1 - d1 * z / (d1 * z + d2)) ** (d2 / 2)
        return p[5] + np.where(z <= 0, 0.0, p[0] / W / special.beta(d1 / 2, d2 / 2) * r)

    def ampl(x):
        z = (x - c) / W + v * u
        with np.errstate(all="ignore"):
            r = z**w / (1 + z / v) ** t
        return p[5] + np.where(z < 0, 0.0, p[0] * (1 + u) ** t / (v * u) ** w * r)

    return shape, area, ampl


# ---- gamma
@family("gamma", ["A", "center", "width", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (1.2, 6.0, "lin"), 5: _BG})
def _gamma(p):
    c, W, k = p[1], abs(p[2]), p[3]
    shape = _sc(stats.gamma(k, loc=c - (k - 1) * W, scale=W), c)

    def area(x):
        z = (x - c) / W + k - 1
        with np.errstate(all="ignore"):
            r = np.exp(-z) * z ** (k - 1)
        return p[5] + np.where(z < 0, 0.0, p[0] / W / special.gamma(k) * r)

    def ampl(x):
        z = (x - c) / W
        with np.errstate(all="ignore"):
            r = np.exp(-z) * ((z + k - 1) / (k - 1)) ** (k - 1)
        return p[5] + np.where(z + k - 1 < 0, 0.0, p[0] * r)

    return shape, area, ampl


# ---- Gaussian
@family("gaussian", ["A", "center", "width", "dummy", "dummy", "backgr"], {0: _A, 1: _C, 2: _W, 5: _BG})
def _gauss(p):
    c, W = p[1], p[2]
    shape = _sc(stats.norm(c, W), c)

    def area(x):
        return p[5] + p[0] / (math.sqrt(2 * math.pi) * W) * np.exp(-0.5 * ((x - c) / W) ** 2)

    def ampl(x):
        return p[5] + p[0] * np.exp(-0.5 * ((x - c) / W) ** 2)

    return shape, area, ampl


# ---- Gaussian-Lorentzian cross product
def _glx_norm(W, s):
    if s == 0.0:
        return W * math.sqrt(2 * math.pi)
    u = 0.5 * (1 - s) / s
    return W * math.pi / math.sqrt(s) * special.erfcx(math.sqrt(u))


@family("gaussian_lorentzian_cross_product", ["A", "center", "width", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.0, 0.9, "lin"), 5: _BG})
def _glx(p):
    c, W, s = p[1], abs(p[2]), p[3]

    def g(x):
        z = (x - c) / W
        return 1.0 / ((1 + s * z * z) * np.exp((1 - s) * 0.5 * z * z))

    nrm = _glx_norm(W, s)
    shape = _Custom(lambda x: g(x) / nrm, mode=c, kmax=1.0 if s >= 1 else math.inf, scale=W)

    def area(x):
        return p[5] + p[0] / nrm * g(x)

    def ampl(x):
        return p[5] + p[0] * g(x)

    return shape, area, ampl


# ---- Gaussian-Lorentzian sum (pseudo-Voigt)
@family("gaussian_lorentzian_sum", ["A", "center", "width", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.0, 1.0, "lin"), 5: _BG})
def _gls(p):
    c, W, s = p[1], abs(p[2]), p[3]
    u = s * math.sqrt(LN2) / (W * math.sqrt(math.pi))
    v = (1 - s) / (math.pi * W)
    sg = W / (2 * math.sqrt(2 * LN2))

    def g(x):
        z = (x - c) / W
        return u * np.exp(-4 * LN2 * z * z) + v / (1 + 4 * z * z)

    def cdf(x):
        return s * special.ndtr((x - c) / sg) + (1 - s) * (0.5 + np.arctan(2 * (x - c) / W) / math.pi)

    shape = _Custom(lambda x: 2 * g(x), mode=c, cdf=cdf, kmax=1.0 if s < 1 else math.inf, scale=W)

    def area(x):
        return p[5] + 2 * p[0] * g(x)

    def ampl(x):
        return p[5] + p[0] * g(x) / (u + v)

    return shape, area, ampl


# ---- generalized Gaussian 1 (exponential power)
@family("generalized_gaussian1", ["A", "location", "scale", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.5, 4.0, "log"), 5: _BG})
def _gg1(p):
    L, a, b = p[1], p[2], p[3]
    shape = _sc(stats.gennorm(b, loc=L, scale=a), L)

    def g(x):
        return np.exp(-((np.abs(x - L) / a) ** b))

    def area(x):
        return p[5] + p[0] * b / (2 * a * special.gamma(1 / b)) * g(x)

    def ampl(x):
        return p[5] + p[0] * g(x)

    return shape, area, ampl


# ---- generalized Gaussian 2 (skewed)
@family("generalized_gaussian2", ["A", "location", "scale", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (-0.8, 0.8, "lin"), 5: _BG})
def _gg2(p):
    xi, a, k = p[1], p[2], p[3]
    shape = _GenNormal(a, k, xi)

    def g(x, pref):
        x = np.asarray(x, float)
        with np.errstate(all="ignore"):
            if k == 0.0:
                z = (x - xi) / a
            else:
                z = -1.0 / k * np.log(1.0 - k * (x - xi) / a)
            r = pref / (a - k * (x - xi)) * np.exp(-z * z / 2)
        if k > 0:
            r = np.where(xi + a / k <= x, 0.0, r)
        elif k < 0:
            r = np.where(xi + a / k >= x, 0.0, r)
        return r

    def area(x):
        return p[5] + g(x, p[0] / math.sqrt(2 * math.pi))

    def ampl(x):
        return p[5] + g(x, a * math.exp(-0.5 * k * k) * p[0])

    return shape, area, ampl


# ---- generalized Maxwell (generalised gamma)
@family("generalized_maxwell", ["A", "offset", "width", "m", "n", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.3, 4.0, "lin"), 4: (0.5, 4.0, "lin"), 5: _BG})
def _gmax(p):
    o, W, m, n = p[1], abs(p[2]), p[3], p[4]
    mode = (2 * m / n) ** (1 / n) * W + o
    shape = _sc(stats.gengamma((m + 1) / n, n, loc=o, scale=W * 2 ** (1 / n)), mode)

    def g(x):
        y = x - o
        with np.errstate(all="ignore"):
            r = y**m * np.exp(-0.5 * (y / W) ** n)
        return np.where(x <= o, 0.0, r)

    def area(x):
        cn = 2 ** ((1 + m) / n) * W ** (1 + m) * special.gamma((1 + m) / n) / abs(n)
        return p[5] + p[0] / cn * g(x)

    def ampl(x):
        cm = (mode - o) ** m * math.exp(-0.5 * ((mode - o) / W) ** n)
        return p[5] + p[0] / cm * g(x)

    return shape, area, ampl


# ---- GEX (generalised exponential = generalised gamma with location)
@family("gex", ["A", "mode", "X0", "beta", "lambda", "backgr"],
        {0: _A, 1: (0.5, 1.5, "lin"), 2: (-0.5, 0.3, "lin"), 3: (0.6, 3.0, "lin"), 4: (0.0, 2.0, "lin"), 5: _BG})
def _gex(p):
    xm, X0, b, lam = p[1], p[2], p[3], p[4]
    gam = (xm - X0) * ((lam + 1) / b) ** (-1 / b)
    shape = _sc(stats.gengamma((lam + 2) / b, b, loc=X0, scale=gam), xm)

    def lc(x):
        with np.errstate(all="ignore"):
            return (math.log(abs(b) / gam) - special.gammaln((lam + 2) / b) + (lam + 1) * np.log((x - X0) / gam)
                    - ((x - X0) / gam) ** b)  # fmt: skip

    def area(x):
        with np.errstate(all="ignore"):
            return p[5] + np.where(x >= X0, p[0] * np.exp(lc(x)), 0.0)

    def ampl(x):
        cm = float(lc(np.array([xm]))[0])
        with np.errstate(all="ignore"):
            return p[5] + np.where(x >= X0, p[0] * np.exp(lc(x) - cm), 0.0)

    return shape, area, ampl


# ---- Giddings
def _giddings_f(x, c, w):
    """Giddings density without the normalisation of the part x > 0: sqrt(c/x)/w I1(2 sqrt(cx)/w) e^{-(x+c)/w}."""
    x = np.asarray(x, float)
    with np.errstate(all="ignore"):
        t = 2 * np.sqrt(c * x) / w
        r = np.sqrt(c / x) / w * special.ive(1, t) * np.exp(-((np.sqrt(x) - math.sqrt(c)) ** 2) / w)
    return np.where(x == 0, math.exp(-c / w) * c / w**2, np.where(x < 0, 0.0, r))


@family("giddings", ["A", "center", "width", "dummy", "dummy", "backgr"],
        {0: _A, 1: (0.5, 3.0, "lin"), 2: (0.2, 1.5, "log"), 5: _BG}, rtol=1e-8)
def _gidd(p):
    c, w = p[1], p[2]
    nrm = 1.0 - math.exp(-c / w)  # int_0^inf of _giddings_f
    m = _argmax(lambda x: float(_giddings_f(np.array([x]), c, w)[0]), 0.0, c + 10 * w + 10 * math.sqrt(c * w))
    shape = _Custom(lambda x: _giddings_f(x, c, w) / nrm, lo=0.0, mode=m, scale=w + math.sqrt(c * w))

    def area(x):
        return p[5] + p[0] / nrm * _giddings_f(x, c, w)

    def ampl(x):
        return p[5] + p[0] * _giddings_f(x, c, w) / float(_giddings_f(np.array([m]), c, w)[0])

    return shape, area, ampl


# ---- Haarhoff-Van der Linde
_DERFC_C1 = (0.00127109764952614092, 1.19314022838340944e-4, -0.003963850973605135, -8.70779635317295828e-4,
             0.00773672528313526668, 0.00383335126264887303, -0.0127223813782122755, -0.0133823644533460069,
             0.0161315329733252248, 0.0390976845588484035, 0.00249367200053503304)  # fmt: skip
_DERFC_C2 = (-0.0838864557023001992, -0.119463959964325415, 0.0166207924969367356, 0.357524274449531043,
             0.805276408752910567, 1.18902982909273333, 1.37040217682338167, 1.31314653831023098,
             1.07925515155856677, 0.774368199119538609, 0.490165080585318424, 0.275374741597376782)  # fmt: skip


def _derfc(x):
    """erfc of the C code (Ooura's approximation, as in sasfit_peak_haarhoff_vander_linde_area.c)."""
    x = np.asarray(x, float)
    t = 3.97886080735226 / (np.abs(x) + 3.97886080735226)
    u = t - 0.5
    y = np.zeros_like(u)
    for a in _DERFC_C1:
        y = y * u + a
    for a in _DERFC_C2:
        y = y * u + a
    ax = np.minimum(np.abs(x), 40.0)  # e^(-x^2) = 0 in double beyond |x| = 27.3; avoids the overflow of x*x
    y = y * t * np.exp(-ax * ax)
    return np.where(x < 0, 2 - y, y)


def _hvl1(x, A, c, W, D, bg):
    """One value of the C function (all branches)."""
    L = math.log(DBL_MAX) / 1.1
    z = float((x - c) / (math.sqrt(2) * W))  # Python float: z*z -> inf without a numpy overflow warning (e^-inf = 0)
    k = c * D / (W * W)
    s2 = math.sqrt(2 * math.pi)
    if abs(k) < 1e-8:
        e = float(_derfc(-z))
        return bg + A * math.exp(-z * z) * (24 + 12 * k + 4 * k**2 + k**3 - k * (12 + 12 * k + 7 * k**2) * e
                                             + 3 * k**2 * (2 + 3 * k) * e**2 - 3 * k**3 * e**3) / (24.0 * s2 * W)  # fmt: skip
    if 0 < k <= L:
        return bg + A * math.exp(-z * z) / (k * s2 * W * (1 / math.expm1(k) + float(_derfc(-z)) / 2))
    if k >= -L:
        cond0 = 1.0 / math.expm1(k) + float(_derfc(-(z + 0.5))) / 2.0
        if abs(cond0) > 0.0:
            cond0 = 1.0 / math.expm1(k) + float(_derfc(-z)) / 2.0
            return bg + A * math.exp(-z * z) / (k * s2 * W) / cond0
        if k + z * z <= L:
            return bg + A / (math.exp(k + z * z) * s2 / math.expm1(k) - (3 - 2 * z * z + 4 * z**4)
                             / (4 * math.sqrt(2) * z**5)) / (k * W)  # fmt: skip
        return bg
    cond0 = (2 - float(_derfc(-z))) * k * W / math.sqrt(2.0 / math.pi)
    if abs(cond0) > 0:
        return bg - A * math.exp(-z * z) / cond0
    if -L < k + z * z <= L:
        return bg + A / (2 * math.exp(k + z * z) + (-3 + 2 * z * z - 4 * z**4) / (4.0 * math.sqrt(math.pi) * z**5)) / (k * W)
    return bg


class _HVL(_Dist):
    """Haarhoff-Van der Linde density (closed cumulative function and quantile)."""

    def __init__(self, c, W, D):
        self.c, self.W, self.k = c, W, c * D / (W * W)

    def pdf(self, x):
        x = np.atleast_1d(np.asarray(x, float))
        return np.array([_hvl1(v, 1.0, self.c, self.W, self.k * self.W**2 / self.c, 0.0) for v in x.ravel()]).reshape(x.shape)

    def cdf(self, x):
        P = special.ndtr((np.asarray(x, float) - self.c) / self.W)
        k = self.k
        if abs(k) < 1e-12:
            return P
        return np.log1p(math.expm1(k) * P) / k

    def Q(self, y):
        y = np.asarray(y, float)
        k = self.k
        r = y if abs(k) < 1e-12 else np.expm1(k * y) / math.expm1(k)
        return self.c + self.W * special.ndtri(r)

    def mode(self):
        return _argmax(lambda x: float(self.pdf(np.array([x]))[0]), self.c - 6 * self.W, self.c + 6 * self.W)

    def _scale(self):
        return self.W


@family("haarhoff_vander_linde", ["A", "center", "width", "distortion", "dummy", "backgr"],
        {0: _A, 1: (0.5, 3.0, "lin"), 2: _W, 3: (-0.5, 0.5, "lin"), 5: _BG}, rtol=1e-11)
def _hvl(p):
    c, W, D = p[1], p[2], p[3]
    shape = _HVL(c, W, D)

    def area(x):
        x = np.asarray(x, float)
        return np.array([_hvl1(v, p[0], c, W, D, p[5]) for v in x.ravel()]).reshape(x.shape)

    return shape, area, None


# ---- half-Gaussian modified Gaussian (skew normal)
@family("half_gaussian_modified_gaussian", ["A", "center", "width", "distortion", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (-2.0, 2.0, "lin"), 5: _BG})
def _hgmg(p):
    c, W, D = p[1], p[2], p[3]
    om = math.sqrt(D * D + W * W)
    d = stats.skewnorm(D / W, loc=c, scale=om)
    shape = _sc(d)

    def area(x):
        return p[5] + p[0] / (math.sqrt(2 * math.pi) * om) * np.exp(-0.5 * (x - c) ** 2 / om**2) * (
            1 + special.erf(D * (x - c) / (math.sqrt(2) * W * om)))

    return shape, area, None


# ---- inverted gamma
@family("inverted_gamma", ["A", "center", "width", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.5, 5.0, "lin"), 5: _BG})
def _invg(p):
    c, W, s = p[1], p[2], p[3]
    shape = _sc(stats.invgamma(s, loc=c - W / (s + 1), scale=W), c)

    def area(x):
        u = s * x + x + W - c * s - c
        with np.errstate(all="ignore"):
            r = (s + 1) * np.exp(-W * (s + 1) / u) * (W * (s + 1) / u) ** s / u / special.gamma(s)
        return p[5] + np.where(u <= 0, 0.0, p[0] * r)

    def ampl(x):
        u = s * x + x + W - c * s - c
        z = x - c
        with np.errstate(all="ignore"):
            r = W * np.exp(z * (s + 1) ** 2 / u) * (u / W) ** (-s) / u
        return p[5] + np.where(u <= 0, 0.0, p[0] * r)

    return shape, area, ampl


# ---- Kumaraswamy
@family("kumaraswamy", ["A", "xmin", "xmax", "alpha", "beta", "backgr"],
        {0: _A, 1: (-1.0, 0.0, "lin"), 2: (1.0, 3.0, "lin"), 3: (1.2, 4.0, "lin"), 4: (1.2, 4.0, "lin"), 5: _BG})
def _kuma(p):
    lo, hi = _minmax(p)
    a, b, D = p[3], p[4], hi - lo

    def h(x):
        z = (x - lo) / D
        with np.errstate(all="ignore"):
            v = z ** (a - 1) * (1 - z**a) ** (b - 1)
        return np.where((x >= lo) & (x <= hi), v, 0.0)

    mode = ((a - 1) / (a * b - 1)) ** (1 / a) * D + lo if a >= 1 and b >= 1 and a * b > 1 else (lo if a < 1 else hi)
    shape = _Custom(lambda x: a * b / D * h(x), lo=lo, hi=hi, mode=mode,
                    cdf=lambda x: 1 - (1 - ((x - lo) / D) ** a) ** b,
                    Q=lambda y: lo + D * (1 - (1 - y) ** (1 / b)) ** (1 / a), scale=D)  # fmt: skip
    shape.mean = lambda: lo + D * b * special.beta(1 + 1 / a, b)
    shape.var = lambda: D**2 * (b * special.beta(1 + 2 / a, b) - (b * special.beta(1 + 1 / a, b)) ** 2)

    def area(x):
        return p[5] + p[0] / D * a * b * h(x)

    def ampl(x):
        return p[5] + p[0] / float(h(np.array([mode]))[0]) * h(x)

    return shape, area, ampl


# ---- Laplace
@family("laplace", ["A", "center", "width", "dummy", "dummy", "backgr"], {0: _A, 1: _C, 2: _W, 5: _BG})
def _lapl(p):
    c, W = p[1], p[2]
    shape = _sc(stats.laplace(c, W), c)

    def area(x):
        return p[5] + p[0] / (2 * W) * np.exp(-np.abs(x - c) / W)

    def ampl(x):
        return p[5] + p[0] * np.exp(-np.abs(x - c) / W)

    return shape, area, ampl


# ---- logistic
@family("logistic", ["A", "center", "width", "dummy", "dummy", "backgr"], {0: _A, 1: _C, 2: _W, 5: _BG})
def _logi(p):
    c, W = p[1], p[2]
    shape = _sc(stats.logistic(c, W), c)

    def g(x):
        e = np.exp(-np.abs((x - c) / W))
        return e / (1 + e) ** 2

    def area(x):
        return p[5] + p[0] / W * g(x)

    def ampl(x):
        return p[5] + 4 * p[0] * g(x)

    return shape, area, ampl


# ---- logit-normal
def _logit_g(z, mu, s):
    with np.errstate(all="ignore"):
        return np.exp(-(((special.logit(z) - mu) / s) ** 2) / 2) / (z * (1 - z))


def _logit_zmode(mu, s):
    """Mode in z of the C code: for s^2 <= 2 the only root of logit(z) - mu - s^2 (2z - 1) (bisection in C),
    otherwise the maximum in (0, 1/2) for mu < 0 and in (1/2, 1) for mu >= 0 (GSL minimiser in C)."""
    if s * s <= 2:
        h = lambda z: special.logit(z) - mu - s * s * (2 * z - 1)  # noqa: E731
        return optimize.brentq(h, 1e-300, 1 - 1e-16, xtol=1e-300, rtol=1e-15, maxiter=500)
    a, b = (0.0, 0.5) if mu < 0 else (0.5, 1.0)
    eps = 1e-12
    return _argmax(lambda z: float(_logit_g(np.array([z]), mu, s)[0]), a + eps, b - eps, n=2001)


@family("logit", ["A", "x_min", "x_max", "mu", "sigma", "backgr"],
        {0: _A, 1: (-1.0, 0.0, "lin"), 2: (1.0, 3.0, "lin"), 3: (-1.5, 1.5, "lin"), 4: (0.3, 1.4, "lin"), 5: _BG},
        rtol=1e-12)
def _logit(p):
    lo, hi = _minmax(p)
    D, mu, s = hi - lo, p[3], abs(p[4])
    zm = _logit_zmode(mu, s)
    shape = _Custom(lambda x: _logit_g((x - lo) / D, mu, s) / (s * math.sqrt(2 * math.pi) * D), lo=lo, hi=hi,
                    mode=lo + D * zm, cdf=lambda x: special.ndtr((special.logit((x - lo) / D) - mu) / s),
                    Q=lambda y: lo + D * special.expit(mu + s * special.ndtri(y)), scale=D)  # fmt: skip

    def area(x):
        z = (x - lo) / D
        return p[5] + np.where((x > lo) & (x < hi), p[0] / D / (s * math.sqrt(2 * math.pi)) * _logit_g(z, mu, s), 0.0)

    def ampl(x):
        z = (x - lo) / D
        sc = float(_logit_g(np.array([zm]), mu, s)[0])
        return p[5] + np.where((x > lo) & (x < hi), p[0] * _logit_g(z, mu, s) / sc, 0.0)

    return shape, area, ampl


# ---- log-logistic (Fisk)
@family("loglogistic", ["A", "x0", "mu", "sigma", "dummy", "backgr"],
        {0: _A, 1: (-1.0, 0.5, "lin"), 2: (0.5, 3.0, "lin"), 3: (0.1, 0.8, "lin"), 5: _BG})
def _llog(p):
    L, mu, s = p[1], p[2], p[3]
    mode = L + mu * ((1 - s) / (1 + s)) ** s
    shape = _sc(stats.fisk(1 / s, loc=L, scale=mu), mode)

    def g(x):
        with np.errstate(all="ignore"):
            z = np.log((x - L) / mu) / s
            e = np.exp(-np.abs(z))
            return e / (1 + e) ** 2 / (x - L), z

    def area(x):
        r, _ = g(x)
        return p[5] + np.where(x <= L, 0.0, p[0] / s * r)

    def ampl(x):
        r, z = g(x)
        a0 = float(g(np.array([mode]))[0][0])
        return p[5] + np.where((x <= L) | ~(np.abs(z) <= 100), 0.0, p[0] / a0 * r)

    return shape, area, ampl


# ---- log-normal 4 parameter
@family("lognormal4parameter", ["A", "center", "width", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.3, 3.0, "log"), 5: _BG})
def _ln4(p):
    c, W, s = p[1], p[2], p[3]
    if s == 1:
        shape = _sc(stats.norm(c, W / math.sqrt(8 * LN2)), c)
    else:
        st = abs(math.log(s)) / math.sqrt(2 * LN2)
        k = s * W / (s * s - 1)
        base = _Scipy(stats.lognorm(st, scale=math.exp(st * st)), 1.0)
        shape = _Affine(base, c - k, k)

    def g(x):
        if s == 1:
            return 2.0 ** (-4 * ((x - c) / W) ** 2), np.zeros(np.shape(x), bool)
        b = c - W * s / (s * s - 1)
        out = (x >= b) if s < 1 else (x <= b)
        with np.errstate(all="ignore"):
            r = np.exp(-LN2 / math.log(s) ** 2 * np.log((x - c) * (s * s - 1) / (s * W) + 1) ** 2)
        return r, out

    def area(x):
        r, out = g(x)
        if s == 1:
            return p[5] + p[0] * math.sqrt(LN2) / (W * math.sqrt(math.pi)) * 2 * r
        ls = math.log(s)
        a = p[0] * math.sqrt(LN2) * (s * s - 1) / (W * s * ls * math.sqrt(math.pi) * math.exp(ls * ls / (4 * LN2)))
        return p[5] + np.where(out, 0.0, a * r)

    def ampl(x):
        r, out = g(x)
        return p[5] + np.where(out, 0.0, p[0] * r)

    return shape, area, ampl


# ---- log-normal
@family("lognormal", ["A", "mu", "sigma", "x0", "dummy", "backgr"],
        {0: _A, 1: (0.5, 3.0, "lin"), 2: (0.1, 1.0, "lin"), 3: (-0.5, 0.5, "lin"), 5: _BG})
def _lnorm(p):
    mu, s, L = p[1], p[2], p[3]
    shape = _sc(stats.lognorm(abs(s), loc=L, scale=mu), L + math.exp(-s * s) * mu)

    def g(x):
        z = x - L
        with np.errstate(all="ignore"):
            r = np.exp(-0.5 * (np.log(z / mu) / s) ** 2) / z
        return np.where(z <= 0, 0.0, r)

    def area(x):
        return p[5] + p[0] / (math.sqrt(2 * math.pi) * abs(s)) * g(x)

    def ampl(x):
        mode = math.exp(-s * s) * mu
        return p[5] + p[0] * mode * math.exp(0.5 * s * s) * g(x)

    return shape, area, ampl


# ---- Lorentzian
@family("lorentzian", ["A", "center", "width", "dummy", "dummy", "backgr"], {0: _A, 1: _C, 2: _W, 5: _BG})
def _lor(p):
    c, W = p[1], abs(p[2])
    shape = _sc(stats.cauchy(c, W), c)
    shape.kmax = 1.0

    def area(x):
        return p[5] + p[0] / (math.pi * W) / (1 + ((x - c) / W) ** 2)

    def ampl(x):
        return p[5] + p[0] / (1 + ((x - c) / p[2]) ** 2)

    return shape, area, ampl


# ---- Maxwell
@family("maxwell", ["A", "x0", "width", "dummy", "dummy", "backgr"], {0: _A, 1: _C, 2: _W, 5: _BG})
def _maxw(p):
    o, W = p[1], abs(p[2])
    mode = math.sqrt(2) * W + o
    shape = _sc(stats.maxwell(loc=o, scale=W), mode)

    def g(x):
        return np.where(x <= o, 0.0, math.sqrt(2 / math.pi) / W**3 * (x - o) ** 2 * np.exp(-0.5 * ((x - o) / W) ** 2))

    def area(x):
        return p[5] + p[0] * g(x)

    def ampl(x):
        return p[5] + p[0] / float(g(np.array([mode]))[0]) * g(x)

    return shape, area, ampl


# ---- Pearson IV
@family("pearsonIV", ["A", "center", "width", "shape1", "shape2", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.8, 4.0, "lin"), 4: (-2.0, 2.0, "lin"), 5: _BG})
def _p4(p):
    c, W, m, nu = p[1], p[2], p[3], p[4]
    u = nu / (2 * m)
    lt = c + W * u
    k = math.exp(2 * (special.loggamma(m + 0.5j * nu).real - special.gammaln(m))) / (W * special.beta(m - 0.5, 0.5))

    def g(x):
        z = (x - lt) / W
        return (1 + z * z) ** (-m) * np.exp(-nu * np.arctan(z))

    shape = _Custom(lambda x: k * g(x), mode=c, kmax=2 * m - 1, scale=W)

    def area(x):
        return p[5] + p[0] * k * g(x)

    def ampl(x):
        return p[5] + p[0] * math.exp(-nu * math.atan(u)) / (1 + u * u) ** (-m) * g(x)

    return shape, area, ampl


# ---- Pearson VII (Student t)
@family("pearsonVII", ["A", "center", "width", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.7, 6.0, "lin"), 5: _BG})
def _p7(p):
    c, W, m = p[1], p[2], p[3]
    a = W / (2 * math.sqrt(2 ** (1 / m) - 1))
    nu = 2 * m - 1
    shape = _sc(stats.t(nu, loc=c, scale=a / math.sqrt(nu)), c)

    def g(x):
        z = (x - c) / W
        return (1 + 4 * z * z * (2 ** (1 / m) - 1)) ** (-m)

    def area(x):
        a0 = 2 * p[0] * m * special.gamma(m) * math.sqrt((2 ** (1 / m) - 1) / m) / (
            W * math.sqrt(math.pi * m) * special.gamma(m - 0.5))
        return p[5] + a0 * g(x)

    def ampl(x):
        return p[5] + p[0] * g(x)

    return shape, area, ampl


# ---- power log-normal
@family("powerlognormal", ["A", "location", "width", "shape", "p", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.3, 1.5, "lin"), 4: (0.3, 4.0, "log"), 5: _BG})
def _plogn(p):
    X0, sg, s, pp = p[1], abs(p[2]), p[3], p[4]

    def area(x):
        z = (x - X0) / sg
        with np.errstate(all="ignore"):
            r = pp / (z * abs(sg * s)) * stats.norm.pdf(np.log(z) / s) * special.ndtr(-np.log(z) / s) ** (pp - 1)
        return p[5] + np.where(z <= 0, 0.0, p[0] * r)

    if s > 0:
        shape = _sc(stats.powerlognorm(pp, s, loc=X0, scale=sg))
    else:
        shape = _Custom(lambda x: (area(x) - p[5]) / p[0] if p[0] else 0.0, lo=X0, scale=sg)
        shape._m = _argmax(lambda x: float(shape.pdf(np.array([x]))[0]), X0, X0 + 20 * sg, n=2001)
    return shape, area, None


# ---- power normal
@family("powernormal", ["A", "location", "width", "dummy", "shape", "backgr"],
        {0: _A, 1: _C, 2: _W, 4: (0.3, 4.0, "log"), 5: _BG})
def _pnorm(p):
    X0, sg, pp = p[1], abs(p[2]), p[4]
    shape = _sc(stats.powernorm(pp, loc=X0, scale=sg))

    def area(x):
        z = (x - X0) / sg
        return p[5] + p[0] * pp / sg * np.exp(stats.norm.logpdf(z) + (pp - 1) * special.log_ndtr(-z))  # no 0*inf

    return shape, area, None


# ---- pulse family: (s+1) e^-z (1 - e^-z)^s, z = (x - c) / w > 0 (CDF (1 - e^-z)^(s+1))
class _PulsePower(_Dist):
    def __init__(self, c, w, s):
        self.c, self.w, self.s = c, w, s
        self.lo = c

    def pdf(self, x):
        z = (np.asarray(x, float) - self.c) / self.w
        with np.errstate(all="ignore"):
            r = (self.s + 1) / self.w * np.exp(-z) * (-np.expm1(-z)) ** self.s
        return np.where(z < 0, 0.0, r)

    def cdf(self, x):
        z = (np.asarray(x, float) - self.c) / self.w
        with np.errstate(all="ignore"):
            return np.where(z <= 0, 0.0, (-np.expm1(-z)) ** (self.s + 1))

    def Q(self, y):
        y = np.asarray(y, float)
        with np.errstate(all="ignore"):
            return self.c - self.w * np.log1p(-(y ** (1 / (self.s + 1))))

    def mode(self):
        return self.c + self.w * math.log(self.s + 1)

    def mean(self):
        return self.c + self.w * (special.digamma(self.s + 2) - special.digamma(1))

    def var(self):
        return self.w**2 * (special.polygamma(1, 1) - special.polygamma(1, self.s + 2))


@family("pulse", ["A", "center", "width", "dummy", "dummy", "backgr"], {0: _A, 1: _C, 2: _W, 5: _BG})
def _pulse(p):
    c, W = p[1], abs(p[2])
    shape = _PulsePower(c, W, 1.0)

    def g(x):
        z = (x - c) / W
        return np.where(z < 0, 0.0, np.exp(-z) * (1 - np.exp(-z)))

    def area(x):
        return p[5] + p[0] * 2 / W * g(x)

    def ampl(x):
        return p[5] + 4 * p[0] * g(x)

    return shape, area, ampl


@family("pulse_with_power_term", ["A", "center", "width", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.3, 5.0, "log"), 5: _BG})
def _pulsep(p):
    c, W, s = p[1], p[2], p[3]
    shape = _PulsePower(c, W, s)

    def g(x):
        z = (x - c) / W
        with np.errstate(all="ignore"):
            r = np.exp(-z) * (1 - np.exp(-z)) ** s
        return np.where(z < 0, 0.0, r)

    def area(x):
        return p[5] + p[0] * (s + 1) / W * g(x)

    def ampl(x):
        return p[5] + p[0] / (s**s * (s + 1) ** (-(s + 1))) * g(x)

    return shape, area, ampl


class _Pulse2(_Dist):
    """(w1 + w2)/w2^2 e^{-y/w2} (1 - e^{-y/w1}), y = x - c > 0."""

    def __init__(self, c, w1, w2):
        self.c, self.w1, self.w2 = c, w1, w2
        self.wp = w1 * w2 / (w1 + w2)
        self.k = (w1 + w2) / w2**2
        self.lo = c

    def pdf(self, x):
        y = np.asarray(x, float) - self.c
        return np.where(y < 0, 0.0, self.k * np.exp(-y / self.w2) * (-np.expm1(-y / self.w1)))

    def cdf(self, x):
        y = np.maximum(np.asarray(x, float) - self.c, 0.0)
        return self.k * (self.w2 * (-np.expm1(-y / self.w2)) - self.wp * (-np.expm1(-y / self.wp)))

    def mode(self):
        return self.c + self.w1 * math.log((self.w1 + self.w2) / self.w1)

    def mean(self):
        return self.c + self.k * (self.w2**2 - self.wp**2)

    def var(self):
        m = self.k * (self.w2**2 - self.wp**2)
        return self.k * 2 * (self.w2**3 - self.wp**3) - m * m

    def _scale(self):
        return self.w1 + self.w2


@family("pulse_with_2nd_width", ["A", "center", "width1", "width2", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: _W, 5: _BG})
def _pulse2(p):
    c, w1, w2 = p[1], p[2], p[3]
    shape = _Pulse2(c, w1, w2)

    def g(x):
        return np.where(x - c < 0, 0.0, np.exp(-(x - c) / w2) * (1 - np.exp(-(x - c) / w1)))

    def area(x):
        return p[5] + p[0] * (w1 + w2) / (w2 * w2) * g(x)

    def ampl(x):
        u = w1 / (w1 + w2)
        return p[5] + p[0] * u ** (-w1 / w2) / (1 - u) * g(x)

    return shape, area, ampl


# ---- Student t
@family("student_t", ["A", "center", "width", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.5, 10.0, "log"), 5: _BG})
def _stud(p):
    c, W, nu = p[1], p[2], p[3]
    shape = _sc(stats.t(nu, loc=c, scale=W), c)

    def g(x):
        return (1 + ((x - c) / W) ** 2 / nu) ** (-(nu + 1) / 2)

    def area(x):
        return p[5] + p[0] / (W * math.sqrt(math.pi * nu)) * math.exp(special.gammaln((nu + 1) / 2) - special.gammaln(nu / 2)) * g(x)

    def ampl(x):
        return p[5] + p[0] * g(x)

    return shape, area, ampl


# ---- Voigt
@family("voigt", ["A", "center", "sigma", "gamma", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (0.0, 1.5, "lin"), 5: _BG})
def _voigt(p):
    mu, sg, gm = p[1], p[2], p[3]

    def area(x):
        # sigma: FWHM of the Gaussian part (C: xi = 2 sqrt(ln 2) x / sigma), gamma: HWHM of the Lorentzian part
        s = sg / (2 * math.sqrt(2 * LN2))
        return p[5] + p[0] * special.voigt_profile(x - mu, s, gm)

    def ampl(x):
        # sigma: standard deviation of the Gaussian part
        return p[5] + p[0] * special.voigt_profile(x - mu, sg, gm) / special.voigt_profile(0.0, sg, gm)

    def make_shape(s):
        return _Custom(lambda x: special.voigt_profile(x - mu, s, gm), mode=mu, kmax=1.0 if gm > 0 else math.inf,
                       scale=s + gm)  # fmt: skip

    return (make_shape(sg / (2 * math.sqrt(2 * LN2))), make_shape(sg)), area, ampl


# ---- Weibull
@family("weibull", ["A", "center", "width", "shape", "dummy", "backgr"],
        {0: _A, 1: _C, 2: _W, 3: (1.2, 5.0, "lin"), 5: _BG})
def _weib(p):
    c, W, s = p[1], p[2], p[3]
    u = (s - 1) / s
    shape = _sc(stats.weibull_min(s, loc=c - W * u ** (1 / s), scale=W), c)

    def zz(x):
        return (x - c) / W + u ** (1 / s)

    def area(x):
        z = zz(x)
        with np.errstate(all="ignore"):
            r = s / W**s * (z * W) ** (s - 1) * np.exp(-(z**s))
        return p[5] + np.where(z < 0, 0.0, p[0] * r)

    def ampl(x):
        z = zz(x)
        with np.errstate(all="ignore"):
            r = u ** (-u) * z ** (s - 1) * np.exp(-(z**s) + u)
        return p[5] + np.where(z < 0, 0.0, p[0] * r)

    return shape, area, ampl


# ============================================================================== specs
# area-only and amplitude-only names of the C plugin
_ONLY_AREA = {"haarhoff_vander_linde", "half_gaussian_modified_gaussian", "powerlognormal", "powernormal"}
# header names that differ per version
_PARS = {"peak_beta_area": None, "peak_pulse_with_power_term_amplitude": None}


def _specs():
    out = []
    for fam, info in FAMILIES.items():
        for kind in ("area", "amplitude"):
            if kind == "amplitude" and fam in _ONLY_AREA:
                continue
            name = f"peak_{fam}_{kind}"

            def parts(p, make=info["make"]):
                return make(_p6(p))

            def inten(x, p, kind=kind, parts=parts):
                _, area, ampl = parts(p)
                f = area if kind == "area" else ampl
                return np.asarray(f(np.asarray(x, float)), float)

            def vol(u, p, dist, kind=kind, parts=parts):
                shape = parts(p)[0]
                if isinstance(shape, tuple):  # Voigt: different meaning of sigma in the two versions
                    shape = shape[0] if kind == "area" else shape[1]
                return _stat(shape, u, dist)

            inten.__doc__ = f"SASfit {name} ({'area' if kind == 'area' else 'height'} A, background backgr)."
            sample = dict(info["sample"])
            out.append(make_spec(name, inten, info["pars"], sample, volume=vol, group="peak", rtol=info["rtol"],
                                 source=_SRC.format(name), c_integrates=info["c_integrates"]))  # fmt: skip
    return out


SPECS = _specs()
