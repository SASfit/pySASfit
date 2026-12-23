"""Batch 10 (2026-11-27), sub-batch sqother: structure factors of the plugins multi_lamellar, sq_1d, two_dim_fluid,
hard_spheres_1d, fractal_obj (sq_mass_fractal__*), thin_objects (sq_p__q___*, sq_freely_joined_chain_of_rods,
sq_koyama_worms, sq_gGC), random_flight, simple_clusters, solid_angle, scaling, pra, powerlawsq,
mass_fractal_w_nn_pertub and oneyukawafractalwith_nn.

Conventions of the C plugins kept: N of the lamellar / paracrystal models is interpolated linearly between the
integer stack sizes floor(|N|) and floor(|N|)+1; the sign of N of the lamellar models only selects the C algorithm
(closed form for N < 0), the ports give the same value for both signs. Exact finite sums replace the closed forms
and small-q series of the C code where those lose precision (see the notes of each spec)."""

from __future__ import annotations

import math

import numpy as np
from scipy import integrate, special

from .common import make_spec
from .polymers import generalized_gaussian_coil
from .quadrature import gauss_legendre
from .thin_objects import (
    disc_pprime,
    lognorm_average,
    rod_pprime,
    thin_ellipsoidal_shell_pprime,
    thin_hollow_cylinder_pprime,
)
from .worms import freely_jointed, kholodenko, koyama, worm_ps1, worm_ps2, worm_ps3

_ML = "plugins/multi_lamellar/sasfit_sq_"
_S1 = "plugins/sq_1d/sasfit_sq_"
_TD = "plugins/two_dim_fluid/sasfit_sq_"
_TO = "plugins/thin_objects/sasfit_sq_"
_FO = "plugins/fractal_obj/sasfit_sq_"


def _q(q):
    return np.atleast_1d(np.asarray(q, float))


def _out(q, v):
    return np.asarray(v, float).reshape(np.shape(q))


def _err(cond, msg):
    if cond:
        raise ValueError(msg)


def _lround(x):
    """C lround for the values used here (half away from zero)."""
    return int(math.floor(abs(x) + 0.5)) * (1 if x >= 0 else -1)


def _psi(p, i, psi):
    return math.radians(p[i]) if psi is None else psi


# ===================================================================================================== multi_lamellar
def _ml_ck(model, q, d, x, kmax):
    """c_k(q), k = 0..kmax (rows) of S_n = n + 2 sum_{k<n} (n-k) c_k."""
    k = np.arange(kmax + 1, dtype=float)[:, None]
    qd = (q * d)[None, :]
    c = np.cos(k * qd)
    if model == "thermal":
        c = c * np.exp(-((q * x) ** 2) / 2.0)[None, :]
    elif model == "para":
        c = c * np.exp(-k * ((q * x) ** 2)[None, :] / 2.0)
    elif model == "caille":
        with np.errstate(divide="ignore"):
            lk = np.where(k > 0, np.log(math.pi * np.maximum(k, 1.0)), 0.0)
        c = c * np.exp(-((qd * 0.5 / math.pi) ** 2) * x * (np.euler_gamma + lk))
    return c


def _ml_S(c, n):
    """S_n for integer n >= 0 (array of n, shape (len(n), nq)); S_0 = 0, S_1 = 1."""
    n = np.asarray(n, int)
    kk = np.arange(c.shape[0], dtype=float)[:, None]
    A = np.cumsum(np.vstack([np.zeros((1, c.shape[1])), c[1:]]), axis=0)  # A_m = sum_{k=1}^m c_k
    B = np.cumsum(np.vstack([np.zeros((1, c.shape[1])), (kk * c)[1:]]), axis=0)
    m = np.maximum(n - 1, 0)
    return n[:, None] + 2.0 * (n[:, None] * A[m] - B[m])


def _ml_check(p, name):
    _err(p[1] < 0, f"{name}: d >= 0 required")
    _err(p[2] < 0, f"{name}: p[2] >= 0 required")
    _err(p[3] < 0, f"{name}: Nu >= 0 required")


def _ml_single(model):
    def intensity(q, p):
        q = _q(q)
        _ml_check(p, "sq_" + model)
        N = abs(p[0])
        NN = int(math.floor(N))
        w = N - NN
        c = _ml_ck(model, q, p[1], p[2], NN + 1)
        S = _ml_S(c, [NN, NN + 1])
        return p[3] + (1.0 - w) * S[0] + w * S[1]

    return intensity


def _sd_sigma(N):
    return math.sqrt(N) if N >= 5 else 0.5 * (N - 1.0)


def _ml_sum(model):
    def intensity(q, p):
        q = _q(q)
        _ml_check(p, "sq_" + model + "_sum")
        N = abs(p[0])
        _err(N <= 1, "|N| > 1 required (width of the distribution of N)")
        NN = int(math.floor(N))
        w = N - NN
        s = _sd_sigma(N)
        n = np.arange(_lround(NN - 2 * s), _lround(NN + 2 * s) + 1)
        n = n[n >= 0]
        c = _ml_ck(model, q, p[1], p[2], int(n.max()) + 1)
        g = np.exp(-(((n - NN) / s) ** 2) / 2.0)
        S1, S2 = _ml_S(c, n), _ml_S(c, n + 1)
        return p[3] + g @ ((1.0 - w) * S1 + w * S2) / g.sum()  # normalised weights (C fixed 2026-12-13)

    return intensity


def _ml_sd(model):
    """NU + int_a^b G(x; |N|, sigma) S(x) dx / int_a^b G dx, a = |N|-2 sigma, b = |N|+12 sigma, S linear between the
    integers (exact per interval)."""

    def intensity(q, p):
        q = _q(q)
        _ml_check(p, "sq_" + model + "_sd")
        mu = abs(p[0])
        _err(mu <= 1, "|N| > 1 required (width of the distribution of N)")
        s = _sd_sigma(mu)
        a, b = mu - 2.0 * s, mu + 12.0 * s
        m0, m1 = int(math.floor(a)), int(math.ceil(b))
        ms = np.arange(m0, m1)
        lo = np.maximum(ms, a)
        hi = np.minimum(ms + 1, b)
        z = lambda x: (x - mu) / (s * math.sqrt(2.0))  # noqa: E731
        P = 0.5 * (special.erf(z(hi)) - special.erf(z(lo)))
        pdf = lambda x: np.exp(-(((x - mu) / s) ** 2) / 2.0) / (s * math.sqrt(2.0 * math.pi))  # noqa: E731
        X = mu * P - s * s * (pdf(hi) - pdf(lo))  # int x G
        T = X - ms * P  # int (x - m) G
        c = _ml_ck(model, q, p[1], p[2], m1 + 1)
        Sm, Sm1 = _ml_S(c, ms), _ml_S(c, ms + 1)
        return p[3] + ((P - T) @ Sm + T @ Sm1) / P.sum()  # truncated Gaussian normalised (C fixed 2026-12-13)

    return intensity


# ============================================================================================================== sq_1d
def _pc_terms(N):
    NN = int(math.floor(N))
    return NN, N - NN


def _pc_aligned_S(t, D, sigma, n):
    """S_n(t) = 1 + 2/n sum_{k<n} (n-k) cos(k D t) exp(-k t² sigma²/2), t = q cos(gamma)."""
    if n <= 1:
        return np.ones_like(t)
    k = np.arange(1, n, dtype=float)[:, None]
    c = np.cos(k * D * t) * np.exp(-k * (t * sigma) ** 2 / 2.0)
    return 1.0 + 2.0 / n * ((n - k) * c).sum(axis=0)


def _cosgamma(p, psi):
    ps = _psi(p, 5, psi)
    th, ph = math.radians(p[3]), math.radians(p[4])
    return math.cos(ps) * math.cos(th) + math.sin(ps) * math.sin(th) * math.cos(ph)


def _pc_check(p, name, sigma_zero_ok=True):
    _err(p[0] < 0, f"{name}: D >= 0 required")
    _err(p[2] < 1, f"{name}: N >= 1 required")
    _err((not sigma_zero_ok) and p[1] == 0, f"{name}: sigma != 0 required")


def sq_paracrystal_1d_aligned(q, p, psi=None):
    """p = [D, sigma, N, theta, phi, psi] (deg): 1D Gaussian paracrystal along the direction (theta, phi)."""
    q = _q(q)
    _pc_check(p, "sq_paracrystal_1d_aligned")
    _err(p[1] < 0, "sigma >= 0 required")
    NN, w = _pc_terms(p[2])
    t = q * _cosgamma(p, psi)
    return (1 - w) * _pc_aligned_S(t, p[0], p[1], NN) + w * _pc_aligned_S(t, p[0], p[1], NN + 1)


def _avg_cos_gauss(a, b):
    """int_0^1 cos(a c) exp(-b c²) dc (b >= 0) = √π/(2√b) Re[exp(-a²/4b) - exp(i a - b) w(a/(2√b) + i √b)]."""
    a, b = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float))
    out = np.empty(a.shape)
    zb = b <= 0
    with np.errstate(all="ignore"):
        az = np.where(a == 0, 1.0, a)
        out[zb] = np.where(a[zb] == 0, 1.0, np.sin(az[zb]) / az[zb])
        s = np.sqrt(np.where(zb, 1.0, b))
        val = (math.sqrt(math.pi) / (2 * s)) * (np.exp(-(a * a) / (4 * s * s))
                                               - (np.exp(1j * a - s * s) * special.wofz(a / (2 * s) + 1j * s)).real)  # fmt: skip
    out[~zb] = val[~zb]
    return out


def _pc_random_S(q, D, sigma, n):
    if n <= 1:
        return np.ones_like(q)
    k = np.arange(1, n, dtype=float)[:, None]
    I = _avg_cos_gauss(k * D * q[None, :], k * (q * sigma)[None, :] ** 2 / 2.0)
    return 1.0 + 2.0 / n * ((n - k) * I).sum(axis=0)


def _pc_random(name, sigma_zero_ok):
    def intensity(q, p):
        q = _q(q)
        _pc_check(p, name, sigma_zero_ok)
        sg = abs(p[1])
        NN, w = _pc_terms(p[2])
        return (1 - w) * _pc_random_S(q, p[0], sg, NN) + w * _pc_random_S(q, p[0], sg, NN + 1)

    return intensity


sq_paracrystal_1d_random = _pc_random("sq_paracrystal_1d_random", False)
sq_paracrystal_orig_1d_random = _pc_random("sq_paracrystal_orig_1d_random", True)


def sq_paracrystal_orig_1d_aligned(q, p, psi=None):
    """p = [D, sigma, N, theta, phi, psi] (deg); same function as sq_paracrystal_1d_aligned (direct sum in C)."""
    q = _q(q)
    _pc_check(p, "sq_paracrystal_orig_1d_aligned")
    _err(p[1] < 0, "sigma >= 0 required")
    NN, w = _pc_terms(p[2])
    t = q * _cosgamma(p, psi)
    return (1 - w) * _pc_aligned_S(t, p[0], p[1], NN) + w * _pc_aligned_S(t, p[0], p[1], NN + 1)


# ================================================================================ two_dim_fluid, hard_spheres_1d
def _jinc(x):
    """J1(x)/x (1/2 at 0), as sasfit_jinc."""
    x = np.asarray(x, float)
    xs = np.where(np.abs(x) < 1e-8, 1.0, x)
    return np.where(np.abs(x) < 1e-8, 0.5 - x * x / 16.0, special.j1(xs) / xs)


def _rosenfeld(qR, eta):
    G = 1.0 / (1.0 - eta)
    XI = (1.0 + eta) / (1.0 - eta) ** 3
    B = ((1.0 - eta) * XI - 1.0 - 3.0 * eta * G) / eta
    A = (1.0 + (2.0 * eta - 1.0) * XI + 2 * eta * G) / eta
    j = _jinc(qR)
    return 1.0 / (1.0 + 4.0 * eta * (A * j * j + B * special.j0(qR) * j + G * 2 * _jinc(2.0 * qR)))


def _disk_check(p, name, strict):
    _err(p[0] < 0, f"{name}: R >= 0 required")
    if strict:
        _err(not (0 < p[1] < 1), f"{name}: 0 < eta < 1 required")
    else:
        _err(p[1] < 0, f"{name}: eta >= 0 required")


def _gamma_disk(p, psi):
    ps = _psi(p, 4, psi)
    th, ph = math.radians(p[2]), math.radians(p[3])
    return math.acos(max(-1.0, min(1.0, math.cos(ps) * math.sin(th) * math.cos(ph)
                                   + math.sin(ps) * math.sin(th) * math.sin(ph))))  # fmt: skip


def sq__d_hard_disks__rosenfeld_aligned(q, p, psi=None):
    """p = [R, eta, theta, phi, psi] (deg): 2D hard disks (Rosenfeld), in-plane component q sin(gamma)."""
    q = _q(q)
    _disk_check(p, "sq__d_hard_disks__rosenfeld_aligned", True)
    return _rosenfeld(q * math.sin(_gamma_disk(p, psi)) * p[0], p[1])


_X64, _W64 = gauss_legendre(64, 0.0, 1.0)
_X64, _W64 = _X64.ravel(), _W64.ravel()


def _x_panels(n=8, m=24):
    e = np.linspace(0.0, 1.0, n + 1)
    x, w = gauss_legendre(m, e[:-1], e[1:])
    return x.ravel(), w.ravel()


def sq__d_hard_disks__rosenfeld_random(q, p):
    """p = [R, eta]: Rosenfeld 2D hard disks averaged over the orientation of the plane, q sqrt(1 - x²), x in [0, 1]."""
    q = _q(q)
    _disk_check(p, "sq__d_hard_disks__rosenfeld_random", True)
    x, wx = _x_panels(max(8, int(math.ceil(q.max() * p[0] / 2.0)) if q.size else 8))
    qr = q[:, None] * p[0] * np.sqrt(1 - x * x)[None, :]
    return _rosenfeld(qr, p[1]) @ wx


def _guo_C(Qs, R, eta):
    """C(Q) = int_0^1 2π σ² c(r') J0(Q σ r') r' dr' (Guo et al. direct correlation function of hard disks)."""
    pp = (4.0 * math.sqrt(3.0) * math.pi - 12.0) / math.pi ** 2
    a = 0.3699 * eta ** 4 - 1.2511 * eta ** 3 + 2.0199 * eta ** 2 - 2.2373 * eta + 2.1
    sig = 2 * R
    pre = -(1 - pp * eta * eta) / (1 - 2 * eta + pp * eta * eta) ** 2
    npan = max(4, int(math.ceil(np.max(Qs) * sig / 3.0)) if np.size(Qs) else 4)
    e = np.linspace(0.0, 1.0, npan + 1)
    r, wr = gauss_legendre(24, e[:-1], e[1:])
    r, wr = r.ravel(), wr.ravel()
    ra = r / a
    cr = pre * (1 - a * a * eta + a * a * eta / (math.pi / 2) * (np.arccos(ra) - ra * np.sqrt(1 - ra * ra)))
    return (2 * math.pi * sig * sig * cr * r * special.j0(np.asarray(Qs)[..., None] * sig * r)) @ wr


def sq__d_hard_disks__guo_aligned(q, p, psi=None):
    """p = [R, eta, theta, phi, psi] (deg): 2D hard disks with the Guo direct correlation function."""
    q = _q(q)
    _disk_check(p, "sq__d_hard_disks__guo_aligned", False)
    C = _guo_C(q * math.sin(_gamma_disk(p, psi)), p[0], p[1])
    return 1.0 / (1.0 - p[1] / (math.pi * p[0] ** 2) * C)


def sq__d_hard_disks__guo_random(q, p):
    """p = [R, eta]: Guo hard disks averaged over the plane orientation, in-plane q sqrt(1 - x²) (the C code used
    q x, fixed 2026-11-27)."""
    q = _q(q)
    _disk_check(p, "sq__d_hard_disks__guo_random", False)
    x, wx = _x_panels(max(8, int(math.ceil(q.max() * p[0] / 2.0)) if q.size else 8))
    Qs = q[:, None] * np.sqrt(1 - x * x)[None, :]
    C = _guo_C(Qs, p[0], p[1])
    return (1.0 / (1.0 - p[1] / (math.pi * p[0] ** 2) * C)) @ wx


def _hs1d(xq, R, eta):
    D = 2.0 * R
    nn = eta / D
    xi = 1.0 - eta
    xq = np.asarray(xq, float)
    small = np.abs(xq) < 1e-4
    xs = np.where(small, 1.0, xq)
    tmp = np.where(small, (D / xi) ** 2 * nn / 2.0 - (D * D * xq / xi) ** 2 * nn / 24.0
                   + D ** 6 * xq ** 4 * nn / (720 * xi * xi),
                   nn / (xs * xi) ** 2 * (1 - np.cos(xs * D)))  # fmt: skip
    cQ = -2 * (D / xi * np.sinc(xq * D / math.pi) + tmp)
    return 1.0 / (1.0 - cQ * nn)


def _hs1d_check(p, name):
    _err(p[0] < 0, f"{name}: R >= 0 required")
    _err(not (0 <= p[1] < 1), f"{name}: 0 <= eta < 1 required")


def sq_one_d_hard_spheres_aligned(q, p, psi=None):
    """p = [R, eta, theta, phi, psi] (deg): 1D hard rods (Percus) along (theta, phi), q cos(gamma)."""
    q = _q(q)
    _hs1d_check(p, "sq_one_d_hard_spheres_aligned")
    if p[0] == 0 or p[1] == 0:
        return np.ones_like(q)
    ps = _psi(p, 4, psi)
    th, ph = math.radians(p[2]), math.radians(p[3])
    cg = math.cos(ps) * math.cos(th) + math.sin(ps) * math.sin(th) * math.cos(ph)
    return _hs1d(q * cg, p[0], p[1])


def sq_one_d_hard_spheres_random_orient(q, p):
    """p = [R, eta]: 1D hard rods averaged over the orientation, int_0^1 S(q x) dx."""
    q = _q(q)
    _hs1d_check(p, "sq_one_d_hard_spheres_random_orient")
    if p[0] == 0 or p[1] == 0:
        return np.ones_like(q)
    x, wx = _x_panels(max(8, int(math.ceil(q.max() * 2 * p[0] / 2.0)) if q.size else 8))
    return _hs1d(q[:, None] * x[None, :], p[0], p[1]) @ wx


# ========================================================================================================= fractals
def _fr_check(p, name, xi_ge_r0=False, d_le_3=False):
    _err(p[0] <= 0, f"{name}: r0 > 0 required")
    _err(p[1] <= 0 if not xi_ge_r0 else p[1] < p[0], f"{name}: xi > 0 (xi >= r0) required")
    _err(p[2] <= 1, f"{name}: D > 1 required")
    _err(d_le_3 and p[2] > 3, f"{name}: D <= 3 required")


def sq_mass_fractal__exp_cut_off_(q, p):
    """p = [r0, xi, D]: 1 + D Γ(D-1) (q r0)^-D sin((D-1) atan(q xi)) / (1 + 1/(q xi)²)^((D-1)/2)."""
    q = _q(q)
    _fr_check(p, "sq_mass_fractal__exp_cut_off_", xi_ge_r0=True)
    r0, xi, D = p[0], p[1], p[2]
    with np.errstate(divide="ignore", invalid="ignore"):
        v = (D * special.gamma(D - 1.0) / (q * r0) ** D / (1.0 + 1.0 / (q * xi) ** 2) ** ((D - 1.0) / 2.0)
             * np.sin((D - 1.0) * np.arctan(q * xi)))  # fmt: skip
    # q -> 0: limit Γ(D+1) (xi/r0)^D, used below q xi = 1e-6 as in C (fixed 2026-12-13: C gave NaN at q = 0)
    v = np.where(q * xi < 1e-6, special.gamma(D + 1.0) * (xi / r0) ** D, v)
    return 1.0 + v


def sq_mass_fractal__gaussian_cut_off_(q, p):
    """p = [r0, xi, D]: 1 + (D/2) Γ(D/2) (xi/r0)^D 1F1(D/2; 3/2; -(q xi)²/4)."""
    q = _q(q)
    _fr_check(p, "sq_mass_fractal__gaussian_cut_off_", xi_ge_r0=True)
    r0, xi, D = p[0], p[1], p[2]
    z = 0.25 * (q * xi) ** 2
    a, b = D / 2.0, 1.5
    # Kummer: 1F1(a;b;-z) = exp(-z) 1F1(b-a;b;z) for small z, mpmath (asymptotic series) above z = 20
    f = np.exp(-np.minimum(z, 20.0)) * special.hyp1f1(b - a, b, np.minimum(z, 20.0))
    big = z > 20
    if np.any(big):
        import mpmath

        f[big] = [float(mpmath.hyp1f1(a, b, -zz)) for zz in z[big]]
    return 1.0 + special.gamma(a) * a * (xi / r0) ** D * f


def _fourier_tail(fun, q, a, b=np.inf, scale=None):
    """int_a^b fun(x) sin(q x) dx (q > 0): QUADPACK QAWO / QAWF, plain adaptive quadrature when q scale < 5 (QAWF
    fails for few oscillations over the decay length ``scale`` of fun)."""
    if scale is not None and q * scale < 5.0:
        g = lambda x: fun(x) * math.sin(q * x)  # noqa: E731
        if np.isinf(b):  # the tail beyond 20 decay lengths only to 1e-15 of the main part (it is often ~1e-300)
            v = integrate.quad(g, a, a + 20 * scale, limit=500, epsabs=0, epsrel=1e-12)[0]
            return v + integrate.quad(g, a + 20 * scale, np.inf, limit=500, epsabs=1e-15 * abs(v), epsrel=1e-12)[0]
        return integrate.quad(g, a, b, limit=500, epsabs=0, epsrel=1e-12)[0]
    return integrate.quad(fun, a, b, weight="sin", wvar=q, limit=500)[0]


def sq_mass_fractal__exp__x_a__cut_off_(q, p):
    """p = [r0, xi, D, alpha]: 1 + int_0^inf D/r0^D x^(D-1) exp(-(x/xi)^alpha) j0(q x) dx; for q xi > 100 the C
    power law C (q xi)^-D matched at q xi = 100 (as in C)."""
    q = _q(q)
    _fr_check(p, "sq_mass_fractal__exp__x_a__cut_off_", d_le_3=True)
    _err(p[3] <= 0, "alpha > 0 required")  # C 2026-12-13: alpha = 0 diverges
    r0, xi, D, al = p[:4]
    pre = D / r0 ** D

    def one(qq):
        if qq == 0:
            return pre * xi ** D * special.gamma(D / al) / al
        f = lambda x: pre * x ** (D - 2.0) * math.exp(-((x / xi) ** al)) / qq  # noqa: E731
        return _fourier_tail(f, qq, 0.0, scale=xi)

    out = np.empty(q.shape)
    for i, qq in enumerate(q):
        if qq * xi > 100.0:
            Q = 100.0 / xi
            out[i] = one(Q) * (Q * xi) ** D * (qq * xi) ** (-D)
        else:
            out[i] = one(qq)
    return 1.0 + out


def sq_mass_fractal__overapsph_cut_off_(q, p):
    """p = [r0, xi, D]: 1 + int_0^{2 xi} D/r0^D x^(D-1) (1 + x/(4 xi)) (1 - x/(2 xi))² j0(q x) dx; for q xi > 50 the
    power law matched at q xi = 50 (as in C)."""
    q = _q(q)
    _fr_check(p, "sq_mass_fractal__overapsph_cut_off_", d_le_3=True)
    r0, xi, D = p[0], p[1], p[2]
    pre = D / r0 ** D

    # absolute floor: 1e-14 of the q = 0 scale pre (2 xi)^D / D (the j0 oscillations cancel the integral at larger q
    # below 1e-12 of itself, which QUADPACK reported as round-off)
    eps = 1e-14 * pre * (2 * xi) ** D / D

    def one(qq):  # QUADPACK QAWS: weight x^(D-1) at 0
        f = lambda x: pre * (1 + x / (4 * xi)) * (1 - x / (2 * xi)) ** 2 * math.sin(qq * x) / (qq * x) if qq * x > 0 \
            else pre * (1 + x / (4 * xi)) * (1 - x / (2 * xi)) ** 2  # noqa: E731
        return integrate.quad(f, 0.0, 2 * xi, weight="alg", wvar=(D - 1.0, 0.0), limit=1000, epsabs=eps, epsrel=1e-12)[0]

    out = np.empty(q.shape)
    for i, qq in enumerate(q):
        if qq * xi > 50.0:
            Q = 50.0 / xi
            out[i] = one(Q) * (Q * xi) ** D * (qq * xi) ** (-D)
        else:
            out[i] = one(qq)
    return 1.0 + out


# ======================================================================================================= thin_objects
def _to_check(p, name, n=1):
    _err(p[0] < 0, f"{name}: p[0] >= 0 required")
    _err(n > 1 and p[1] < 0, f"{name}: p[1] >= 0 required")


def sq_p__q___rod(q, p):
    """p = [L, dummy, sigma]: P'(q) = <L² (2 Si(qL)/(qL) - sinc²(qL/2))> over a log-normal L."""
    q = _q(q)
    _to_check(p, "sq_p__q___rod")
    return _out(q, rod_pprime(q, p[0], p[2]))


def sq_p__q___thin_disc(q, p):
    """p = [R, dummy, sigma]: P'(q) of an infinitely thin disc, log-normal R."""
    q = _q(q)
    _to_check(p, "sq_p__q___thin_disc")
    return _out(q, disc_pprime(q, p[0], p[2]))


def sq_p__q___thin_spherical_shell(q, p):
    """p = [R, dummy, sigma]: <(4π R² j0(qR))²> over a log-normal R (sigma <= 1e-6: monodisperse, as in C)."""
    q = _q(q)
    _to_check(p, "sq_p__q___thin_spherical_shell")
    f = lambda qi, x: (4 * math.pi * x * x * np.sinc(qi * x / math.pi)) ** 2  # noqa: E731
    sg = abs(p[2])
    if sg <= 1e-6 or p[0] == 0:
        return f(q, p[0])
    return _out(q, lognorm_average(q, f, p[0], sg, 4.0))


def sq_p__q___thin_ellipsoidal_shell(q, p):
    """p = [R, epsilon, sigma_R]: P'(q) of an infinitely thin spheroidal shell, log-normal R."""
    q = _q(q)
    _to_check(p, "sq_p__q___thin_ellipsoidal_shell")
    _err(p[1] <= 0, "epsilon > 0 required")
    return _out(q, thin_ellipsoidal_shell_pprime(q, p[0], p[1], p[2], 2))


def sq_p__q___thin_hollow_cylinder(q, p):
    """p = [R, H, sigma_R, sigma_H]: P'(q) of an infinitely thin closed cylindrical shell, log-normal R and H."""
    q = _q(q)
    _to_check(p, "sq_p__q___thin_hollow_cylinder", 2)
    return _out(q, thin_hollow_cylinder_pprime(q, p[0], p[1], p[2], p[3]))


def _worm_check(p, name, strict_lb=False, strict_L=False):
    _err(p[0] <= 0 if strict_lb else p[0] < 0, f"{name}: lb >= 0 required")
    _err(p[1] <= 0 if strict_L else p[1] < 0, f"{name}: L >= 0 required")


def _L2S(q, L, S):
    return np.where(q * L <= 1e-16, L * L, L * L * np.asarray(S, float).reshape(q.shape))


def sq_p__q___worm_ps1_(q, p):
    """p = [lb, L, exvol]: L² S(q) of the Pedersen-Schurtenberger worm, method 1."""
    q = _q(q)
    _worm_check(p, "sq_p__q___worm_ps1_", True, True)
    return _L2S(q, p[1], worm_ps1(np.where(q == 0, 1e-300, q), p[0], p[1], p[2]))


def sq_p__q___worm_ps2_(q, p):
    """p = [lb, L]: L² S(q), method 2."""
    q = _q(q)
    _worm_check(p, "sq_p__q___worm_ps2_", True, True)
    return _L2S(q, p[1], worm_ps2(np.where(q == 0, 1e-300, q), p[0], p[1]))


def _ps3(q, lb, L, exvol):
    return _L2S(q, L, worm_ps3(np.where(q == 0, 1e-300, q), lb, L, exvol))


def sq_p__q___worm_ps3_(q, p):
    """p = [lb, L, exvol]: L² S(q), method 3."""
    q = _q(q)
    _worm_check(p, "sq_p__q___worm_ps3_", True, True)
    return _ps3(q, p[0], p[1], p[2])


def sq_p__q___kholodenko_worm(q, p):
    """p = [lb, L]: L² S(q) of the Kholodenko worm."""
    q = _q(q)
    _worm_check(p, "sq_p__q___kholodenko_worm", True, True)
    return _L2S(q, p[1], kholodenko(np.where(q == 0, 1e-300, q), p[0], p[1]))


def sq_freely_joined_chain_of_rods(q, p):
    """p = [lb, L]: L² S(q) of the freely jointed chain of rods."""
    q = _q(q)
    _worm_check(p, "sq_freely_joined_chain_of_rods", True, True)
    return _L2S(q, p[1], freely_jointed(np.where(q == 0, 1e-300, q), p[0], p[1]))


def sq_koyama_worms(q, p):
    """p = [lb, L]: L² S(q) of the Koyama worm."""
    q = _q(q)
    _worm_check(p, "sq_koyama_worms", True, True)
    return _L2S(q, p[1], koyama(np.where(q == 0, 1e-300, q), p[0], p[1]))


def _rod_iq(q, L):
    u = q * L
    us = np.where(u == 0, 1.0, u)
    si, _ = special.sici(us)
    h = us / 2
    return np.where(u == 0, L * L, L * L * (2 * si / us - (np.sin(h) / h) ** 2))


def _ps3_exp_sd(q, p):
    """int_0^inf exp(-x/L)/L [x > lb/3: L_x² S_ps3(q; lb, x, exvol); else rod(q; x)] dx (C: PS3_EXP_SD)."""
    lb, Lm, ex = p[0], p[1], p[2]
    out = np.empty(q.shape)
    brk = sorted({lb / 3.0, 4 * lb, 10 * lb})
    for i, qq in enumerate(q):
        qa = np.array([qq])
        f_rod = lambda x: math.exp(-x / Lm) / Lm * float(_rod_iq(qa, x)[0])  # noqa: E731
        f_w = lambda x: math.exp(-x / Lm) / Lm * float(_ps3(qa, lb, x, ex)[0])  # noqa: E731
        tot = integrate.quad(f_rod, 0.0, lb / 3.0, limit=200, epsabs=0, epsrel=1e-11)[0]
        edges = brk + [max(brk[-1], 60 * Lm)]
        for a, b in zip(edges[:-1], edges[1:]):
            if b > a:
                tot += integrate.quad(f_w, a, b, limit=400, epsabs=0, epsrel=1e-11)[0]
        tot += integrate.quad(f_w, edges[-1], np.inf, limit=200, epsabs=0, epsrel=1e-11)[0]
        out[i] = tot
    return out


def _prism(cq_fun, name, check_rc=False):
    def intensity(q, p):
        q = _q(q)
        _worm_check(p, name, True, True)
        _err(check_rc and p[4] < 0, "Rc >= 0 required")
        S0 = 2.0 * p[1] ** 2
        Swc = _ps3_exp_sd(q, p) if p[5] > 0 else _ps3(q, p[0], p[1], p[2])
        return Swc / (1.0 + p[3] * cq_fun(q, p) * Swc / S0)

    return intensity


def _cq_rpa(q, p):
    return np.ones_like(q)


def _cq_prism1(q, p):
    sigma = math.exp(p[4] / 2.0 - 2.0)
    return np.sinc(q * p[4] / math.pi) * np.exp(-((q * sigma) ** 2))


def _cq_prism2(q, p):
    u = q * p[4]
    us = np.where(u == 0, 1.0, u)
    si, _ = special.sici(us)
    h = us / 2
    return np.where(u == 0, 1.0, 2.0 * si / us - (np.sin(h) / h) ** 2)


def _cq_prism3(q, p):
    u = q * 2 * p[4]
    small = np.abs(u) < 1e-6
    us = np.where(small, 1.0, u)
    return np.where(small, 1 - u * u / 10.0 + u ** 4 / 280.0, 3 * special.spherical_jn(1, us) / us)


sq_p__q___worm_ps3_RPA = _prism(_cq_rpa, "sq_p__q___worm_ps3_RPA")
sq_p__q___worm_ps3_PRISM1 = _prism(_cq_prism1, "sq_p__q___worm_ps3_PRISM1", check_rc=True)
sq_p__q___worm_ps3_PRISM2 = _prism(_cq_prism2, "sq_p__q___worm_ps3_PRISM2")
sq_p__q___worm_ps3_PRISM3 = _prism(_cq_prism3, "sq_p__q___worm_ps3_PRISM3")


def sq_gGC(q, p):
    """p = [Rg, nu]: generalized Gaussian coil P(q) with I0 = 1."""
    q = _q(q)
    _err(p[0] <= 0 or p[1] <= 0, "sq_gGC: Rg > 0 and nu > 0 required")
    return generalized_gaussian_coil(q, p[0], p[1])


# ===================================================================================================== random flight
def _flight_S(a, n):
    """1 + 2/n sum_{k<n} (n-k) a^k."""
    if n <= 1:
        return np.ones_like(a)
    k = np.arange(1, n, dtype=float)[:, None]
    return 1.0 + 2.0 / n * ((n - k) * a[None, :] ** k).sum(axis=0)


def sq_random_flight(q, p):
    """p = [D, n]: random flight of n steps of length D, S_n = 1 + 2/n sum (n-k) sinc(qD)^k."""
    q = _q(q)
    _err(p[0] < 0, "D >= 0 required")
    _err(p[1] < 1, "n >= 1 required")
    a = np.sinc(q * p[0] / math.pi)
    return _flight_mix(a, p[1], _flight_S)


def _flight_mix(a, N, f):
    NN, w = _pc_terms(N)
    return (1 - w) * f(a, NN) + w * f(a, NN + 1)


def sq_pc_random_flight(q, p):
    """p = [D, n, Delta]: random flight with Gaussian step-length fluctuation, a = sinc(qD) exp(-(q Delta)²/2)."""
    q = _q(q)
    _err(p[0] < 0, "D >= 0 required")
    _err(p[2] <= 0, "Delta > 0 required")
    _err(p[1] < 1, "n >= 1 required")
    a = np.sinc(q * p[0] / math.pi) * np.exp(-((q * p[2]) ** 2) / 2.0)
    return _flight_mix(a, p[1], _flight_S)


# =================================================================================================== simple clusters
def _cluster(R, q):
    n = R.shape[0]
    qr = q[:, None, None] * R[None, :, :]
    return np.sinc(qr / math.pi).sum(axis=(1, 2)) / n


def sq_cluster__linear_chain_(q, p):
    """p = [L/2, n]: int(n) particles on a line at distance 2 L/2: (1/n) sum_ij sinc(q r_ij)."""
    q = _q(q)
    _err(p[0] < 0 or p[1] < 0, "L_2 >= 0 and n >= 0 required")
    n = int(p[1])
    _err(n < 1, "n >= 1 required")
    i = np.arange(n)
    R = np.abs(i[:, None] - i[None, :]) * p[0] * 2.0
    return _cluster(R, q)


def sq_cluster__tetrahedron_(q, p):
    """p = [L/2, n]: the first int(n) of 5 particles, all at distance 2 L/2 except r_45 = √2 · 2 L/2 (as in C)."""
    q = _q(q)
    _err(p[0] <= 0, "L_2 > 0 required")
    _err(not (1 <= p[1] <= 5), "1 <= n <= 5 required")
    n = int(p[1])
    R = np.full((5, 5), p[0] * 2.0)
    np.fill_diagonal(R, 0.0)
    R[3, 4] = R[4, 3] = math.sqrt(6.0 / 3.0) * p[0] * 2.0
    return _cluster(R[:n, :n], q)


# ============================================================================================ solid angle, misc
def _sa_factor(T0, two_theta):
    """T0 ln T0 u / (T0^(1+u) - T0), u = 1/cos(2θ) - 1 (limit 1 for u -> 0 or T0 -> 1)."""
    u = 1.0 / np.cos(two_theta) - 1.0
    lt = math.log(T0)
    x = u * lt
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):  # expm1(x) = inf for large x: r -> 0
        r = np.where(np.abs(x) < 1e-300, 1.0, x / np.expm1(np.where(np.abs(x) < 1e-300, 1.0, x)))
    return r


def sq_solid_angle_correction(q, p):
    """p = [lambda, T0]: cos³(2θ) T0 ln T0 (1/cos 2θ - 1)/(T0^(1/cos 2θ) - T0) (1 at q = 0)."""
    q = _q(q)
    _err(p[0] < 0, "lambda >= 0 required")
    _err(p[1] <= 0, "T0 > 0 required")
    tt = 2 * np.arcsin(q * p[0] / (4 * math.pi))
    return np.cos(tt) ** 3 * _sa_factor(p[1], tt)


def _flat_multi_inc(dth, T, t):
    """FlatMultiInc of sasfit_sq_flat_panel_correction.c (Mathematica CForm), Ei = scipy.special.expi."""
    Ei = special.expi
    EG = np.euler_gamma
    lT = math.log(T)
    Li = Ei(lT)
    A = (t * (T * (-3 - 6 * EG + 3 * T ** 2 - 6 * Ei(2 * lT) * (1 + lT) + math.log(64 / (T ** 6 * lT ** 6))
                   + lT * (6 * EG + 12 * t + math.log(64 * lT ** 6))) + 6 * (1 + T ** 2) * Li)) / (12. * lT)
    dth = np.asarray(dth, float)
    small = dth < 1e-2
    B = (t * (T * (325 + 720 * EG - 450 * T ** 2 + math.log(4096) - 360 * Ei(2 * lT) * (-2 + lT ** 2)
                   + math.log(lT ** -12) + 366 * math.log(lT ** 2 / 4.)
                   + 180 * lT * (4 - 4 * EG + T ** 2 + math.log(lT ** -4) + lT * (-3 + 2 * EG + 4 * t + math.log(4 * lT ** 2))))
              + 720 * (-1 - T ** 2 + T ** 2 * lT) * Li)) / (2880. * lT)  # fmt: skip
    d = np.where(small, 0.1, dth)
    sec = 1.0 / np.cos(d)
    with np.errstate(all="ignore"):
        res = (-(t * (T * (EG + 2 * t + math.log(-lT) + np.cos(d) * (-Ei(lT * (1 + sec)) + np.log(1 + sec)))
                      + (-1 + np.cos(d)) * Li))
               + t * T ** sec * (2 * t - Ei(2 * lT) + np.cos(d) * Ei(-(lT * (-1 + sec))) + math.log(2) + T * Li
                                 - np.cos(d) * (np.log(-1 + sec) + T * Li))) / (2. * lT * (-1 + sec))  # fmt: skip
    return np.where(small, 1 + B / A * dth ** 2, res / A)


def sq_flat_panel_correction(q, p):
    """p = [lambda, T0sample, T0flat, D_sample, D_flat]: ratio of the multiple-scattering-corrected transmission
    factors of sample and flat field (Mathematica expressions of the C code)."""
    q = _q(q)
    _err(p[0] < 0 or p[1] < 0 or p[2] < 0, "lambda, T0sample, T0flat >= 0 required")
    tt = 2 * np.arcsin(q * p[0] / (4 * math.pi))
    return _flat_multi_inc(tt, p[1], p[3]) / _flat_multi_inc(tt, p[2], p[4])


def sq_scaling(q, p):
    """p = [l, alpha]: l^-alpha (0 for l = 0 and alpha > 0)."""
    q = _q(q)
    _err(p[0] < 0 or p[1] < 0, "l >= 0 and alpha >= 0 required")
    v = 0.0 if (p[0] == 0 and p[1] > 0) else p[0] ** (-p[1])
    return np.full(q.shape, v)


def sq_p_ra(q, p):
    """p = [b, f, nw]: (f nw - (nw-1)(1 - j0(qb)))/(f nw + (f-1) nw (nw-1)(1 - j0(qb)))."""
    q = _q(q)
    _err(p[0] < 0 or p[1] < 0 or p[2] < 0, "b, f, nw >= 0 required")
    b, f, nw = p[0], p[1], p[2]
    x = 1 - np.sinc(q * b / math.pi)
    return (f * nw - (nw - 1) * x) / (f * nw + (f - 1) * nw * (nw - 1) * x)


def sq_simple_sq_power_law(q, p):
    """p = [A, alpha]: 1 + A q^-alpha."""
    q = _q(q)
    _err(p[0] < 0 or p[1] < 0, "A >= 0 and alpha >= 0 required")
    with np.errstate(divide="ignore"):
        return 1 + p[0] * q ** (-p[1])


# ==================================================================================== mass fractals with nn shell
def _mf_tail(q, D, xi, a):
    """int_a^inf r^(D-1) exp(-r/xi) j0(q r) dr."""
    out = np.empty(q.shape)
    for i, qq in enumerate(q):
        if qq == 0:
            out[i] = xi ** D * special.gamma(D) * special.gammaincc(D, a / xi)
        else:
            f = lambda r: r ** (D - 2.0) * math.exp(-r / xi) / qq  # noqa: E731
            out[i] = _fourier_tail(f, qq, a, scale=xi)
    return out


def sq_mass_fractal_incl__nn_pertubation(q, p):
    """p = [R, z1, xi, D, N]: 1 + z1 j0(2qR) + zA int_{2R}^inf r^(D-1) exp(-r/xi) j0(qr) dr, zA from S(0) = N."""
    q = _q(q)
    R, z1, xi, D, N = p[:5]
    _err(R < 0 or z1 < 0, "R >= 0 and z1 >= 0 required")
    _err(xi <= 0, "xi > 0 required")
    _err(D <= 1, "D > 1 required")
    _err(N <= 0, "N > 0 required")
    zA = (N - z1 - 1) / (xi ** D * special.gamma(D) * special.gammaincc(D, 2 * R / xi))
    return 1 + z1 * np.sinc(2 * q * R / math.pi) + zA * _mf_tail(q, D, xi, 2 * R)


def _lca_F(i, d, e, f, m):
    return d * (i - e) ** m / ((i - e) ** m + f)


def _lca_pars(R, N, kind):
    if kind == "dlca":
        h, kf, Df = 0.957, 0.46, 1.85
        Nnn = _lca_F(N, 2.0342, 1.1477, 0.9997, 1)
        a = _lca_F(N, 0.0095, 4.1292, 0.1997, 2)
        b = 0.0 if N < 7 else _lca_F(N, 0.6425, 6.2352, 5.1747, 1)
        gam = 3.0 if N < 4.505 else _lca_F(N, 2.1976, 3.8377, -0.1784, 1)
    else:
        h, kf, Df = 0.91, 0.33, 2.05
        Nnn = _lca_F(N, 2.0415, 1.1511, 1.0086, 1)
        a = _lca_F(N, 0.0138, 2.7544, 4.1792, 2)
        b = 0.0 if N < 10 else _lca_F(N, 0.4857, 9.6836, 11.6665, 1)
        gam = 3.0 if N < 3.7786 else _lca_F(N, 2.16, 0.1966, -3.5926, 2)
    xi = h * R * (N / kf) ** (1.0 / Df)
    ginc = special.gamma(Df / gam) * special.gammaincc(Df / gam, 4.0 ** gam * (R / xi) ** gam)
    c = (gam * ((3 + b) * (-1 + N - Nnn) + 2.0 ** (5 + b) * a * math.pi - 4.0 ** (4 + b) * a * math.pi)) / \
        (4. * (3 + b) * math.pi * (xi / R) ** Df * ginc)
    return Nnn, a, b, c, xi, gam, Df


def _lca(kind):
    def intensity(q, p):
        q = _q(q)
        R, N = p[0], p[1]
        _err(R < 0, "R >= 0 required")
        _err(N < 1, "N >= 1 required")
        Nnn, a, b, c, xi, gam, Df = _lca_pars(R, N, kind)
        out = np.empty(q.shape)
        # shell 2R..4R: a/R^(b+3) r^b 4π r² j0(qr)
        npan = 8
        for i, qq in enumerate(q):
            np_ = max(npan, int(math.ceil(qq * 2 * R / 2.0)))
            e = np.linspace(2 * R, 4 * R, np_ + 1)
            r, wr = gauss_legendre(24, e[:-1], e[1:])
            r, wr = r.ravel(), wr.ravel()
            s1 = float((a / R ** (b + 3) * r ** b * 4 * math.pi * r * r * np.sinc(qq * r / math.pi)) @ wr)
            g = lambda rr: c / R ** Df * rr ** (Df - 3) * math.exp(-((rr / xi) ** gam)) * 4 * math.pi * rr * rr  # noqa: E731
            if qq == 0:
                s2 = integrate.quad(g, 4 * R, np.inf, limit=400, epsabs=0, epsrel=1e-12)[0]
            else:
                s2 = _fourier_tail(lambda rr: g(rr) / (qq * rr), qq, 4 * R, scale=xi)
            out[i] = s1 + s2
        return 1 + Nnn * np.sinc(2 * q * R / math.pi) + out

    return intensity


sq_dlca_incl_nn_pertubation = _lca("dlca")
sq_rlca_incl_nn_pertubation = _lca("rlca")


def sq_oneyukawa_on_fractal_incl_nn(q, p):
    """p = [Rcluster, K, lambda, phi, molarity, R, z1, xi, D, N]: sq_one_yukawa(Rcluster, K, lambda, phi, molarity)
    times sq_mass_fractal_incl__nn_pertubation(R, z1, xi, D, N) (one Yukawa: port of sub-batch sqliquid)."""
    from . import get

    q = _q(q)
    _err(p[0] < 0 or p[2] < 0 or p[3] < 0, "Rcluster, lambda, phi >= 0 required")
    yk = get("sq_one_yukawa")
    py = np.zeros(len(yk.parameters))
    py[0], py[1], py[2], py[5], py[6] = p[0], p[1], p[2], p[3], p[4]
    S1 = np.asarray(yk.intensity(q, py), float)
    return S1 * sq_mass_fractal_incl__nn_pertubation(q, p[5:10])


# ========================================================================================================== specs
def _aniso(name, fn, pars, sample, psi_index, rtol, source, notes="", c_integrates=False):
    d = make_spec(name, fn, pars, sample, rtol=rtol, source=source, notes=notes, c_integrates=c_integrates,
                  group="sq")  # fmt: skip

    def inten(q, p, psi=None, c_compat=False):
        return np.asarray(fn(_q(q), np.asarray(p, float), psi), float).reshape(np.shape(q))

    inten.__doc__ = fn.__doc__
    d["intensity"] = inten
    d["psi_index"] = psi_index
    return d


_N = (2.0, 30.0, "lin")
_D = (5.0, 100.0, "log")
_ML_S = {0: _N, 1: _D, 2: (0.0, 5.0, "lin"), 3: (0.0, 1.0, "lin")}
_ML_SD = {0: (2.0, 20.0, "lin"), 1: _D, 2: (0.0, 5.0, "lin"), 3: (0.0, 1.0, "lin")}
_ML_NOTE = ("exact finite sums; C fixed 2026-11-27: fractional part of |N| (abs() of int / N - floor(N) for N < 0), "
            "closed forms of the _f branches (N < 0), n = 0 term of the _sum, NU of the _sd; 2026-12-13: weights of the N "
            "distribution normalised (_sum, _sd), no scratch writes into the parameter block")
_PC = {0: _D, 1: (0.1, 5.0, "log"), 2: (1.0, 20.0, "lin"), 3: (0.0, 90.0, "lin"), 4: (0.0, 360.0, "lin"),
       5: (0.0, 360.0, "lin")}  # fmt: skip
_DISK = {0: (1.0, 50.0, "log"), 1: (0.05, 0.6, "lin"), 2: (0.0, 90.0, "lin"), 3: (0.0, 360.0, "lin"),
         4: (0.0, 360.0, "lin")}  # fmt: skip
_W = {0: (2.0, 50.0, "log"), 1: (20.0, 2000.0, "log"), 2: (0.0, 1.0, "int")}
_WP = {0: (2.0, 50.0, "log"), 1: (20.0, 2000.0, "log"), 2: (0.0, 1.0, "int"), 3: (0.0, 5.0, "lin"),
       4: (1.0, 50.0, "log"), 5: (0.0, 0.0, "lin")}  # fmt: skip

SPECS = []
for _m, _nm in (("perfect", "perfect_ordered"), ("thermal", "thermaldisorder"), ("para", "paracrystalline"),
                ("caille", "modifiedcaille")):  # fmt: skip
    _p3 = {"perfect": "dummy", "thermal": "Delta", "para": "Delta", "caille": "eta"}[_m]
    _pars = ["N", "d", _p3, "Nu"]
    SPECS += [
        make_spec("sq_" + _nm, _ml_single(_m), _pars, _ML_S, rtol=1e-10, source=_ML + _nm + ".c", notes=_ML_NOTE,
                  group="sq"),
        make_spec("sq_" + _nm + "_sum", _ml_sum(_m), _pars, _ML_SD, rtol=1e-10, source=_ML + _nm + "_sum.c",
                  notes=_ML_NOTE, group="sq"),
        make_spec("sq_" + _nm + "_sd", _ml_sd(_m), _pars, _ML_SD, rtol=1e-10, source=_ML + _nm + "_sd.c",
                  notes=_ML_NOTE + "; exact per integer interval (C: sasfit_intdeo, replaced 2026-11-27: errors up to 70%)",
                  group="sq"),
    ]

SPECS += [
    _aniso("sq_paracrystal_1d_aligned", sq_paracrystal_1d_aligned, ["D", "sigma", "N", "theta", "phi", "psi"], _PC,
           5, 1e-10, _S1 + "paracrystal_1d_aligned.c",
           notes="direct sum; C fixed: gamma = acos(cosgamma), S_(N+1) for fractional N, the small-q series"),
    make_spec("sq_paracrystal_1d_random", sq_paracrystal_1d_random, ["D", "sigma", "N"],
              {k: v for k, v in _PC.items() if k < 3}, rtol=1e-7, source=_S1 + "paracrystal_1d_random.c",
              notes="orientation average in closed form with the Faddeeva function; C fixed: fractional N", group="sq"),
    _aniso("sq_paracrystal_orig_1d_aligned", sq_paracrystal_orig_1d_aligned, ["D", "sigma", "N", "theta", "phi", "psi"],
           _PC, 5, 1e-10, _S1 + "paracrystal_orig_1d_aligned.c", notes="C fixed: S_(N+1) for fractional N"),
    make_spec("sq_paracrystal_orig_1d_random", sq_paracrystal_orig_1d_random, ["D", "sigma", "N"],
              {k: v for k, v in _PC.items() if k < 3}, rtol=1e-6, source=_S1 + "paracrystal_orig_1d_random.c",
              c_integrates=True, group="sq"),
    _aniso("sq__d_hard_disks__rosenfeld_aligned", sq__d_hard_disks__rosenfeld_aligned, ["R", "eta", "theta", "phi", "psi"],
           _DISK, 4, 1e-11, _TD + "_d_hard_disks__rosenfeld_aligned.c"),
    make_spec("sq__d_hard_disks__rosenfeld_random", sq__d_hard_disks__rosenfeld_random, ["R", "eta"],
              {0: _DISK[0], 1: _DISK[1]}, rtol=1e-6, source=_TD + "_d_hard_disks__rosenfeld_random.c",
              c_integrates=True, group="sq"),
    _aniso("sq__d_hard_disks__guo_aligned", sq__d_hard_disks__guo_aligned, ["R", "eta", "theta", "phi", "psi"],
           _DISK, 4, 1e-6, _TD + "_d_hard_disks__guo_aligned.c", c_integrates=True),
    make_spec("sq__d_hard_disks__guo_random", sq__d_hard_disks__guo_random, ["R", "eta"],
              {0: _DISK[0], 1: _DISK[1]}, rtol=1e-6, source=_TD + "_d_hard_disks__guo_random.c",
              notes="C fixed 2026-11-27: in-plane q sqrt(1 - x²) as in the Rosenfeld version (was q x)",
              c_integrates=True, group="sq"),
    _aniso("sq_one_d_hard_spheres_aligned", sq_one_d_hard_spheres_aligned, ["R", "eta", "theta", "phi", "psi"],
           {0: (1.0, 50.0, "log"), 1: (0.05, 0.8, "lin"), 2: (0.0, 90.0, "lin"), 3: (0.0, 360.0, "lin"),
            4: (0.0, 360.0, "lin")}, 4, 1e-11, "plugins/hard_spheres_1d/sasfit_sq_one_d_hard_spheres_aligned.c"),
    make_spec("sq_one_d_hard_spheres_random_orient", sq_one_d_hard_spheres_random_orient, ["R", "eta"],
              {0: (1.0, 50.0, "log"), 1: (0.05, 0.8, "lin")}, rtol=1e-6,
              source="plugins/hard_spheres_1d/sasfit_sq_one_d_hard_spheres_random_orient.c", c_integrates=True,
              group="sq"),
    make_spec("sq_mass_fractal__exp__x_a__cut_off_", sq_mass_fractal__exp__x_a__cut_off_, ["r0", "xi", "D", "alpha"],
              {0: (1.0, 10.0, "log"), 1: (20.0, 500.0, "log"), 2: (1.5, 3.0, "lin"), 3: (0.5, 3.0, "lin")},
              rtol=1e-5, source=_FO + "mass_fractal__exp__x_a__cut_off_.c", c_integrates=True, group="sq"),
    make_spec("sq_mass_fractal__overapsph_cut_off_", sq_mass_fractal__overapsph_cut_off_, ["r0", "xi", "D"],
              {0: (1.0, 10.0, "log"), 1: (20.0, 500.0, "log"), 2: (1.5, 3.0, "lin")}, rtol=1e-5,
              source=_FO + "mass_fractal__overapsph_cut_off_.c", c_integrates=True, group="sq"),
    make_spec("sq_mass_fractal__gaussian_cut_off_", sq_mass_fractal__gaussian_cut_off_, ["r0", "xi", "D"],
              {0: (1.0, 10.0, "log"), 1: (20.0, 500.0, "log"), 2: (1.5, 3.0, "lin")}, rtol=1e-9,
              source=_FO + "mass_fractal__gaussian_cut_off_.c",
              notes="C fixed: large q xi branch (returned P16 without the 1F1 factor; NaN asymptotic)", group="sq"),
    make_spec("sq_mass_fractal__exp_cut_off_", sq_mass_fractal__exp_cut_off_, ["r0", "xi", "D"],
              {0: (1.0, 10.0, "log"), 1: (20.0, 500.0, "log"), 2: (1.5, 3.0, "lin")}, rtol=1e-12,
              source=_FO + "mass_fractal__exp_cut_off_.c", group="sq"),
    make_spec("sq_p__q___thin_disc", sq_p__q___thin_disc, ["R", "dummy", "sigma"],
              {0: (1.0, 100.0, "log"), 2: (0.0, 0.0, "lin")}, rtol=1e-10, source=_TO + "p__q___thin_disc.c",
              group="sq"),
    make_spec("sq_p__q___thin_spherical_shell", sq_p__q___thin_spherical_shell, ["R", "dummy", "sigma"],
              {0: (1.0, 100.0, "log"), 2: (0.0, 0.0, "lin")}, rtol=1e-12, source=_TO + "p__q___thin_spherical_shell.c",
              group="sq"),
    make_spec("sq_p__q___thin_ellipsoidal_shell", sq_p__q___thin_ellipsoidal_shell, ["R", "epsilon", "sigma_R"],
              {0: (1.0, 100.0, "log"), 1: (0.3, 3.0, "log"), 2: (0.0, 0.0, "lin")}, rtol=1e-6,
              source=_TO + "p__q___thin_ellipsoidal_shell.c", c_integrates=True, group="sq"),
    make_spec("sq_p__q___thin_hollow_cylinder", sq_p__q___thin_hollow_cylinder, ["R", "H", "sigma_R", "sigma_H"],
              {0: (1.0, 100.0, "log"), 1: (1.0, 200.0, "log"), 2: (0.0, 0.0, "lin"), 3: (0.0, 0.0, "lin")},
              rtol=1e-6, source=_TO + "p__q___thin_hollow_cylinder.c", c_integrates=True, group="sq"),
    make_spec("sq_p__q___rod", sq_p__q___rod, ["L", "dummy", "sigma"], {0: (1.0, 500.0, "log"), 2: (0.0, 0.0, "lin")},
              rtol=1e-10, source=_TO + "p__q___rod.c", group="sq"),
    make_spec("sq_p__q___worm_ps1_", sq_p__q___worm_ps1_, ["lb", "L", "exvol"], _W, rtol=1e-9,
              source=_TO + "p__q___worm_ps1_.c", group="sq"),
    make_spec("sq_p__q___worm_ps2_", sq_p__q___worm_ps2_, ["lb", "L"], {0: _W[0], 1: _W[1]}, rtol=1e-9,
              source=_TO + "p__q___worm_ps2_.c", group="sq"),
    make_spec("sq_p__q___worm_ps3_", sq_p__q___worm_ps3_, ["lb", "L", "exvol"], _W, rtol=1e-8,
              source=_TO + "p__q___worm_ps3_.c", group="sq"),
    make_spec("sq_p__q___worm_ps3_RPA", sq_p__q___worm_ps3_RPA, ["lb", "L", "exvol", "beta", "dummy", "CLD"], _WP,
              rtol=1e-8, source=_TO + "p__q___worm_ps3_RPA.c", group="sq",
              notes="CLD > 0: exponential distribution of L (C: PS3_EXP_SD, sasfit_intdei)"),
    make_spec("sq_p__q___worm_ps3_PRISM1", sq_p__q___worm_ps3_PRISM1, ["lb", "L", "exvol", "beta", "Rc", "CLD"], _WP,
              rtol=1e-8, source=_TO + "p__q___worm_ps3_PRISM1.c", group="sq"),
    make_spec("sq_p__q___worm_ps3_PRISM2", sq_p__q___worm_ps3_PRISM2, ["lb", "L", "exvol", "beta", "Lc", "CLD"], _WP,
              rtol=1e-8, source=_TO + "p__q___worm_ps3_PRISM2.c", group="sq"),
    make_spec("sq_p__q___worm_ps3_PRISM3", sq_p__q___worm_ps3_PRISM3, ["lb", "L", "exvol", "beta", "Rc", "CLD"], _WP,
              rtol=1e-8, source=_TO + "p__q___worm_ps3_PRISM3.c", group="sq",
              notes="C fixed: abs() of int made the u <= 1 range use the 3 j1(u)/u series"),
    make_spec("sq_p__q___kholodenko_worm", sq_p__q___kholodenko_worm, ["lb", "L"], {0: _W[0], 1: _W[1]}, rtol=1e-9,
              source=_TO + "p__q___kholodenko_worm.c", group="sq"),
    make_spec("sq_freely_joined_chain_of_rods", sq_freely_joined_chain_of_rods, ["lb", "L"], {0: _W[0], 1: _W[1]},
              rtol=1e-9, source=_TO + "freely_joined_chain_of_rods.c", group="sq"),
    make_spec("sq_koyama_worms", sq_koyama_worms, ["lb", "L"], {0: _W[0], 1: _W[1]}, rtol=1e-6, c_integrates=True,
              source=_TO + "koyama_worms.c", group="sq"),
    make_spec("sq_gGC", sq_gGC, ["Rg", "nu"], {0: (1.0, 100.0, "log"), 1: (0.3, 0.8, "lin")}, rtol=1e-8,
              source=_TO + "gGC.c", group="sq"),
    make_spec("sq_random_flight", sq_random_flight, ["D", "n"], {0: _D, 1: (1.0, 50.0, "lin")}, rtol=1e-10,
              source="plugins/random_flight/sasfit_sq_random_flight.c",
              notes="direct sum (C closed form cancels for small q D; fixed)", group="sq"),
    make_spec("sq_pc_random_flight", sq_pc_random_flight, ["D", "n", "Delta"],
              {0: _D, 1: (1.0, 50.0, "lin"), 2: (0.5, 10.0, "log")}, rtol=1e-10,
              source="plugins/random_flight/sasfit_sq_pc_random_flight.c", notes="direct sum", group="sq"),
    make_spec("sq_cluster__tetrahedron_", sq_cluster__tetrahedron_, ["L_2", "n"],
              {0: (1.0, 50.0, "log"), 1: (1.0, 5.0, "int")}, rtol=1e-12,
              source="plugins/simple_clusters/sasfit_sq_cluster__tetrahedron_.c", group="sq"),
    make_spec("sq_cluster__linear_chain_", sq_cluster__linear_chain_, ["L_2", "n"],
              {0: (1.0, 50.0, "log"), 1: (1.0, 20.0, "int")}, rtol=1e-12,
              source="plugins/simple_clusters/sasfit_sq_cluster__linear_chain_.c", group="sq"),
    make_spec("sq_solid_angle_correction", sq_solid_angle_correction, ["lambda", "T0"],
              {0: (0.2, 2.0, "lin"), 1: (0.05, 0.95, "lin")}, rtol=1e-11,
              source="plugins/solid_angle/sasfit_sq_solid_angle_correction.c", notes="C fixed: 0/0 at q = 0",
              group="sq"),
    make_spec("sq_flat_panel_correction", sq_flat_panel_correction, ["lambda", "T0sample", "T0flat", "D_sample", "D_flat"],
              {0: (0.2, 2.0, "lin"), 1: (0.3, 0.95, "lin"), 2: (0.3, 0.95, "lin"), 3: (0.1, 2.0, "lin"),
               4: (0.1, 2.0, "lin")}, rtol=1e-8, source="plugins/solid_angle/sasfit_sq_flat_panel_correction.c",
              group="sq"),
    make_spec("sq_scaling", sq_scaling, ["l", "alpha"], {0: (0.1, 10.0, "log"), 1: (0.0, 3.0, "lin")}, rtol=1e-14,
              source="plugins/scaling/sasfit_sq_scaling.c", group="sq"),
    make_spec("sq_p_ra", sq_p_ra, ["b", "f", "nw"], {0: (1.0, 50.0, "log"), 1: (1.0, 10.0, "lin"), 2: (1.0, 20.0, "lin")},
              rtol=1e-12, source="plugins/pra/sasfit_sq_p_ra.c", group="sq"),
    make_spec("sq_simple_sq_power_law", sq_simple_sq_power_law, ["A", "alpha"],
              {0: (0.0, 10.0, "lin"), 1: (0.0, 4.0, "lin")}, rtol=1e-14,
              source="plugins/powerlawsq/sasfit_sq_simple_sq_power_law.c", group="sq"),
    make_spec("sq_mass_fractal_incl__nn_pertubation", sq_mass_fractal_incl__nn_pertubation, ["R", "z1", "xi", "D", "N"],
              {0: (1.0, 10.0, "log"), 1: (0.0, 6.0, "lin"), 2: (20.0, 200.0, "log"), 3: (1.5, 3.0, "lin"),
               4: (10.0, 1000.0, "log")}, rtol=1e-5, c_integrates=True,
              source="plugins/mass_fractal_w_nn_pertub/sasfit_sq_mass_fractal_incl__nn_pertubation.c", group="sq"),
    make_spec("sq_rlca_incl_nn_pertubation", sq_rlca_incl_nn_pertubation, ["R", "N"],
              {0: (1.0, 10.0, "log"), 1: (12.0, 1000.0, "log")}, rtol=1e-5, c_integrates=True,
              source="plugins/mass_fractal_w_nn_pertub/sasfit_sq_rlca_incl_nn_pertubation.c", group="sq"),
    make_spec("sq_dlca_incl_nn_pertubation", sq_dlca_incl_nn_pertubation, ["R", "N"],
              {0: (1.0, 10.0, "log"), 1: (12.0, 1000.0, "log")}, rtol=1e-5, c_integrates=True,
              source="plugins/mass_fractal_w_nn_pertub/sasfit_sq_dlca_incl_nn_pertubation.c", group="sq"),
    make_spec("sq_oneyukawa_on_fractal_incl_nn", sq_oneyukawa_on_fractal_incl_nn,
              ["Rcluster", "K", "lambda", "phi", "molarity", "R", "z1", "xi", "D", "N"],
              {0: (30.0, 60.0, "log"), 1: (-2.0, -0.5, "lin"), 2: (0.3, 1.0, "lin"), 3: (0.02, 0.15, "lin"),
               4: (0.0, 0.0, "lin"), 5: (1.0, 10.0, "log"), 6: (0.0, 6.0, "lin"), 7: (20.0, 200.0, "log"),
               8: (1.5, 3.0, "lin"), 9: (10.0, 1000.0, "log")}, rtol=1e-5, c_integrates=True,
              source="plugins/oneyukawafractalwith_nn/sasfit_sq_oneyukawa_on_fractal_incl_nn.c",
              notes="needs sq_one_yukawa (sub-batch sqliquid)", group="sq"),
]  # fmt: skip
