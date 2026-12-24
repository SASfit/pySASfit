"""Python ports of the liquid-state structure factors (batch 10 / sqliquid, 2026-11-27).

Plugins: hard_spheres (Percus-Yevick, Gaussian-hole correction GH and the rational-function approximation of
Yuste & Santos with the equations of state LHR, MV, (4,3) and Carnahan-Starling), hs_plus_shoulder_or_well
(sticky hard spheres, square wells, two-step potential), twoyukawa, RMSA, clusteryukawa,
extended_cluster_structure_factor, baba_ahmed and pickering. Details and accuracy per function in the notes of
each spec and in BATCH_NOTES.md of the sub-batch.
"""

from __future__ import annotations

import math
import threading
import warnings

import numpy as np

SPECS = []
_SRC = "plugins/"


def _p(p, n):
    p = np.asarray(p, float)
    if p.size < n:
        p = np.concatenate([p, np.zeros(n - p.size)])
    return p


def _add(name, f, pars, sample, rtol=1e-10, source="", notes="", **kw):
    SPECS.append({"name": name, "intensity": f, "parameters": pars, "sample": sample, "rtol": rtol,
                  "source": source, "notes": notes, **kw})  # fmt: skip


# ---- kernels -----------------------------------------------------------------------------------------------------
# Fourier kernels of polynomial direct correlation functions on 0 < r < sigma with their Taylor series for |x| < 1
# (the closed forms cancel as 1/x^n; C and port 2026-12-12):
#   kf1 = (1-cos x)/x², kf2 = (sin x - x cos x)/x³, kf3 = (2x sin x - (x²-2) cos x - 2)/x⁴,
#   kf5 = ((4x³-24x) sin x - (x⁴-12x²+24) cos x + 24)/x⁶
_KF_C = np.array([
    [1 / 2, -1 / 24, 1 / 720, -1 / 40320, 1 / 3628800, -1 / 479001600, 1 / 87178291200, -1 / 20922789888000,
     1 / 6402373705728000, -1 / 2432902008176640000],
    [1 / 3, -1 / 30, 1 / 840, -1 / 45360, 1 / 3991680, -1 / 518918400, 1 / 93405312000, -1 / 22230464256000,
     1 / 6758061133824000, -1 / 2554547108585472000],
    [1 / 4, -1 / 36, 1 / 960, -1 / 50400, 1 / 4354560, -1 / 558835200, 1 / 99632332800, -1 / 23538138624000,
     1 / 7113748561920000, -1 / 2676192208994304000],
    [1 / 6, -1 / 48, 1 / 1200, -1 / 60480, 1 / 5080320, -1 / 638668800, 1 / 112086374400, -1 / 26153487360000,
     1 / 7825123418112000, -1 / 2919482409811968000]])  # fmt: skip


def _kf(j, x):
    x = np.asarray(x, float)
    small = np.abs(x) < 1.0
    xs = np.where(small, 2.0, x)
    s, c = np.sin(xs), np.cos(xs)
    if j == 0:
        big = (1.0 - c) / xs**2
    elif j == 1:
        big = (s - xs * c) / xs**3
    elif j == 2:
        big = (2.0 * xs * s - (xs * xs - 2.0) * c - 2.0) / xs**4
    else:
        big = ((4.0 * xs**3 - 24.0 * xs) * s - (xs**4 - 12.0 * xs * xs + 24.0) * c + 24.0) / xs**6
    ser = np.polyval(_KF_C[j][::-1], x * x)
    return np.where(small, ser, big)


def _sinc(x):
    x = np.asarray(x, float)
    return np.where(x == 0, 1.0, np.sin(x) / np.where(x == 0, 1.0, x))


# ---- hard spheres ------------------------------------------------------------------------------------------------
def _gpy_a(fp, A):
    """G(A)/A of the PY solution via the kernels (C 2026-12-12: the closed form cancelled as 1/A⁵, S(q) was wrong
    for 1e-6 < 2qR < ~0.05)."""
    alpha = (1.0 + 2.0 * fp) ** 2 / (1.0 - fp) ** 4
    beta = -6.0 * fp * (1.0 + fp / 2.0) ** 2 / (1.0 - fp) ** 4
    gamma = fp * alpha / 2.0
    return alpha * _kf(1, A) + beta * _kf(2, A) + gamma * _kf(3, A)


def hs_py(q, R, fp):
    """Percus-Yevick hard-sphere S(q) (sasfit_sq_hard_sphere__py_)."""
    q = np.asarray(q, float)
    if fp == 0.0:
        return np.ones_like(q)
    return 1.0 / (1.0 + 24.0 * fp * _gpy_a(fp, 2.0 * R * q))


def _hs_check(R, eta, py=False):
    if R < 0:
        raise ValueError(f"R({R}) < 0")
    if eta < 0:
        raise ValueError(f"eta({eta}) < 0")
    if py and eta >= 1:
        raise ValueError(f"eta({eta}) >= 1")


def _sq_py(q, p, psi=None):
    p = _p(p, 2)
    _hs_check(p[0], p[1], True)
    return hs_py(q, p[0], p[1])


def _sq_hard_shell_py(q, p, psi=None):
    p = _p(p, 3)
    R, eta, dR = p[0], p[1], p[2]
    _hs_check(R, eta, True)
    if dR < 0:
        raise ValueError(f"Delta_R({dR}) < 0")
    with np.errstate(divide="ignore", invalid="ignore"):
        e = eta * (1 + dR / R) ** 3
    if not math.isfinite(e):
        e = eta
    if e >= 1:  # C: the PY call fails silently and returns 0
        raise ValueError(f"effective volume fraction eta (1+Delta_R/R)^3 = {e} >= 1")
    return hs_py(q, R + dR, e)


# equations of state Z(eta) of the rational-function approximation (Yuste & Santos); the C code differentiates Z
# numerically (gsl_deriv_central, h = 1e-8, rel. error ~1e-8), the port with a complex step (exact)
def _z_lhr(e):
    # Robles & López de Haro, EPL 62, 56 (2003), Eq. (15); C and port 2026-12-13: η² coefficient 0.428376 (was 0.428476)
    return (1 + 0.153555 * e - 0.428376 * e**2 - 2.7987 * e**3 - 0.317417 * e**4 - 0.105806 * e**5) / (
        1 - 3.84644 * e + 4.9574 * e**2 - 2.16386 * e**3)


def _z_mv(e):
    return (1 + 1.0560 * e + 1.6539 * e**2 + 0.3262 * e**3) / ((1 + 0.0560 * e + 0.5979 * e**2 + 0.3076 * e**3)
                                                                   * (1 - e) ** 3)  # fmt: skip


def _z_43(e):
    return (1 + 1.024385 * e + 1.104537 * e**2 - 0.4611472 * e**3 - 0.7430382 * e**4) / (
        1 - 2.975615 * e + 3.007000 * e**2 - 1.097758 * e**3)


def _z_cs(e):
    return (1 + e + e**2 - e**3) / (1 - e) ** 3


def _rfa_coeffs(eta, Z):
    zhs = Z(eta)
    dz = (Z(complex(eta, 1e-30)).imag / 1e-30)
    chi = 1.0 / (eta * dz + zhs)
    e2 = eta * eta
    zpy = (1 + 2 * eta + 3 * eta * eta) / (1 - eta) ** 2
    chipy = (1 - eta) ** 4 / (1 + 2 * eta) ** 2
    S4 = (1 - eta) / (36 * eta * (zhs - 1.0 / 3.0)) * (1 - math.sqrt(1 + (zhs - 1.0 / 3.0) / (zhs - zpy) * (chi / chipy - 1.0)))
    L2 = -3 * (zhs - 1) * S4
    S3 = 1.0 / 12.0 * (2 * eta - e2 + 12 * e2 * L2 - 12 * eta * L2 - 1 - 72 * e2 * S4) / ((2 * eta + 1) * eta)
    S2 = -0.5 * (-eta + 8 * eta * L2 + 1 - 2 * L2 - 24 * eta * S4) / (2 * eta + 1)
    S1 = 1.5 * eta * (-1 + 4 * L2 - 8 * S4) / (2 * eta + 1)
    L1 = 0.5 * (eta + 12 * eta * L2 + 2 - 24 * eta * S4) / (2 * eta + 1)
    return S1, S2, S3, S4, L1, L2


def hs_rfa(q, R, eta, Z):
    """S(q) of hard spheres in the rational-function approximation with the equation of state Z."""
    q = np.asarray(q, float)
    S1, S2, S3, S4, L1, L2 = _rfa_coeffs(eta, Z)
    x = q * 2 * R

    def f(t):
        phi = (1 + S1 * t + S2 * t**2 + S3 * t**3 + S4 * t**4) / (1 + L1 * t + L2 * t**2)
        G = t / (1 - np.exp(t) * phi) / (12.0 * eta)
        return (t**2 * G - 1) / t**3

    out = np.empty_like(x)
    big = np.abs(x) >= 0.25
    with np.errstate(all="ignore"):
        out[big] = np.real(f(1j * x[big]))
    if np.any(~big):
        # (t^2 G - 1)/t^3 is analytic at t = 0 but cancels there: Taylor coefficients from samples on |t| = 0.5
        # (trapezoid rule = FFT, spectrally accurate), series evaluated for |q sigma| < 0.25
        n = 64
        tc = 0.5 * np.exp(2j * np.pi * np.arange(n) / n)
        a = np.fft.fft(f(tc)) / n / 0.5 ** np.arange(n)
        xs = x[~big]
        out[~big] = np.real(np.polyval(a[:40][::-1], 1j * xs))
    return 1 - 24 * eta * out


def _sq_rfa(Z):
    def f(q, p, psi=None):
        p = _p(p, 2)
        _hs_check(p[0], p[1])
        return hs_rfa(q, p[0], p[1], Z)

    return f


def _g0(s, eta0):
    return (1 + 0.5 * eta0) / (1 - eta0) ** 2 - 4.5 * eta0 * (1 + eta0) / (1 - eta0) ** 3 * (s - 1)


_GL10 = np.polynomial.legendre.leggauss(10)


def _gh_shell(q, sigma0, sigma, eta0):
    """∫_σ0^σ 4π r² g0(r/σ0) j0(qr) dr by 10-point Gauss-Legendre (as in C since 2026-12-12)."""
    x, w = _GL10
    c, h = 0.5 * (sigma + sigma0), 0.5 * (sigma - sigma0)
    r = c + h * x
    qr = np.multiply.outer(np.atleast_1d(np.asarray(q, float)), r)
    j0 = np.where(np.abs(qr) < 1e-4, 1.0 - qr * qr / 6.0, np.sin(qr) / np.where(qr == 0, 1.0, qr))
    return h * (j0 * (w * 4 * math.pi * r * r * _g0(r / sigma0, eta0))).sum(axis=-1)


def _sq_gh(q, p, psi=None):
    """Percus-Yevick with the Verlet-Weis density/diameter shift and the Henderson-Grundke tail.

    g(r) = 0 (r < σ), g_PY(r; σ0, η0) + C/r exp(-m(r-σ)) cos(m(r-σ)) (r > σ); C from the Carnahan-Starling contact
    value, m from the Carnahan-Starling compressibility. 2026-12-12 (C and port): the shell term of the
    compressibility condition had the wrong sign (m < 0: S(0) = 0.146 instead of χ_CS = 0.212 at η = 0.2, S < 0 at
    η = 0.4); m = 12ηC/σ² (was σ0²); prefactor n = 6η/(πσ³) (was 6η0/(πσ³)); shell integral by quadrature (the
    closed form cancelled as 1/(qσ0)³ at small q).
    """
    p = _p(p, 2)
    R, ETA = p[0], p[1]
    _hs_check(R, ETA, True)
    q = np.asarray(q, float)
    if ETA == 0.0:
        return np.ones_like(q)
    sigma = 2 * R
    sigma0 = (1 - ETA / 16.0) ** (1.0 / 3.0) * sigma
    eta0 = ETA * (1.0 - ETA / 16.0)
    n = 6 * ETA / (math.pi * sigma**3)
    C = sigma * ((2 - ETA) / (2 * (1 - ETA) ** 3) - _g0(sigma / sigma0, eta0))
    shell0 = float(_gh_shell(0.0, sigma0, sigma, eta0)[0])
    m = ((1 - ETA) ** 4 / (1 + 4 * ETA + 4 * ETA * ETA - 4 * ETA**3 + ETA**4) - (1 - eta0) ** 4 / (1 + 2 * eta0) ** 2
         + n * shell0)  # fmt: skip
    m = 12 * ETA * C / sigma**2 / m
    small = q * sigma < 1e-8
    qb = np.where(small, 1.0, q)
    with np.errstate(all="ignore"):
        tail = 2 * math.pi / qb * C * (
            np.cos(qb * sigma) * ((qb + m) / (m * m + (qb + m) ** 2) + (qb - m) / (m * m + (qb - m) ** 2))
            + np.sin(qb * sigma) * (m / (m * m + (qb + m) ** 2) + m / (m * m + (qb - m) ** 2)))  # fmt: skip
    tail = np.where(small, 2 * math.pi * C * sigma / m, tail)
    shell = _gh_shell(q, sigma0, sigma, eta0).reshape(q.shape)
    return n * (tail - shell) + hs_py(q, sigma0 / 2.0, eta0)


_HS = "plugins/hard_spheres/sasfit_sq_hard_sphere_"
_HSPAR = ["R", "eta"]
_HSS = {0: (1.0, 50.0, "log"), 1: (0.01, 0.45, "lin")}
_add("sq_hard_sphere__py_", _sq_py, _HSPAR, _HSS, source=_HS + "_py_.c", notes="Percus-Yevick")
_add("sq_hard_sphere_hard_shell_py", _sq_hard_shell_py, ["R", "eta", "Delta R"],
     {0: (5.0, 50.0, "log"), 1: (0.01, 0.2, "lin"), 2: (0.0, 2.0, "lin")}, source=_HS + "hard_shell_py.c",
     notes="PY with R+ΔR and eta (1+ΔR/R)^3")
for _k, _Z, _lab in (("lhr", _z_lhr, "LHR"), ("mv", _z_mv, "MV"), ("4_3", _z_43, "(4,3)"), ("cs", _z_cs, "CS")):
    _add(f"sq_hard_sphere__{_k}_", _sq_rfa(_Z), _HSPAR, _HSS, rtol=1e-6, source=_HS + f"_{_k}_.c",
         notes=f"rational-function approximation (Yuste-Santos) with the {_lab} equation of state; the C code "
               "differentiates Z numerically (h = 1e-8), hence rtol 1e-6")
_add("sq_hard_sphere__gh_", _sq_gh, _HSPAR, _HSS, rtol=1e-9, source=_HS + "_gh_.c",
     notes="Verlet-Weis / Henderson-Grundke: PY at (sigma0, eta0) plus the HG tail; C fix 2026-12-12 (sign of "
           "the shell term in the compressibility condition for m, m with sigma^2, prefactor with eta, shell by "
           "quadrature)")


# ---- hs_plus_shoulder_or_well ------------------------------------------------------------------------------------
_HW = "plugins/hs_plus_shoulder_or_well/sasfit_sq_"


def _sq_sticky_hs(q, p, psi=None):
    """Sticky hard spheres (Baxter, Percus-Yevick; Menon et al.), stickiness tau."""
    p = _p(p, 3)
    R, fp, tau = p[0], p[1], p[2]
    if R < 0 or fp < 0 or tau < 0:
        raise ValueError("RHS, fp and tau must be >= 0")
    q = np.asarray(q, float)
    if fp == 0:
        return np.ones_like(q)
    k = 2.0 * q * R
    epsi = tau + fp / (1.0 - fp)
    gama = fp * (1 + fp / 2.0) / (3.0 * (1.0 - fp) ** 2)
    if epsi * epsi - gama < 0:
        raise ValueError(f"tau({tau}) is too small")
    lamb = 6.0 / fp * (epsi - math.sqrt(epsi * epsi - gama))
    mu = lamb * fp * (1 - fp)
    beta = -(3.0 * fp * (2.0 + fp) ** 2 - 2.0 * mu * (1.0 + 7.0 * fp + fp * fp) + mu * mu * (2.0 + fp)) / (2.0 * (1.0 - fp) ** 4)
    alpha = (1.0 + 2.0 * fp - mu) ** 2 / (1 - fp) ** 4
    # C 2026-12-12: kernels for all k (the former series for k <= 1e-2 was wrong: S(0) = 0.714 instead of 0.296 at
    # fp = 0.2, tau = 1)
    cq = (-24.0 * fp * (alpha * _kf(1, k) + beta * _kf(2, k) + 0.5 * fp * alpha * _kf(3, k))
          - 2 * (fp * lamb) ** 2 * _kf(0, k) + 2.0 * fp * lamb * _sinc(k))  # fmt: skip
    return 1.0 / (1.0 - cq)


def _sq_sticky_hs2(q, p, psi=None):
    """Sticky hard spheres with a well of width Delta (sigma = 2 RHS + Delta)."""
    p = _p(p, 4)
    R, fp, tau, D = p[0], p[1], p[2], p[3]
    if R < 0 or fp < 0 or tau < 0 or D < 0:
        raise ValueError("RHS, fp, tau and Delta must be >= 0")
    q = np.asarray(q, float)
    if fp == 0:
        return np.ones_like(q)
    sigma = 2.0 * R + D
    k = q * sigma
    phi = fp * (sigma / (2 * R)) ** 3
    lt = 6.0 * (tau / phi + 1.0 / (1.0 - phi))
    disc = lt**2 - 12.0 / phi * (1.0 + 0.5 * phi) / (1 - phi) ** 2
    if disc < 0:
        raise ValueError(f"tau({tau}) is too small")
    l1, l2 = lt + math.sqrt(disc), lt - math.sqrt(disc)
    lam = l1 if abs(l1) < abs(l2) else l2
    mu = lam * phi * (1.0 - phi)
    A = 0.5 * (1.0 + 2.0 * phi - mu) / (1.0 - phi) ** 2
    B = 0.5 * sigma * (mu - 3.0 * phi) / (1 - phi) ** 2
    C = -A * sigma**2 - B * sigma + lam * sigma**2 / 12.0
    # C 2026-12-12: kernels (the closed forms cancelled for small k, NaN at q = 0)
    I0 = _sinc(k)
    I1 = I0 - _kf(0, k)
    I2 = I0 - 2.0 * _kf(1, k)
    J0 = k * _kf(0, k)
    J1 = k * _kf(1, k)
    J2 = k * _kf(2, k)
    al = 1.0 - 12.0 * phi * (C / sigma**2 * I0 + B / sigma * I1 + A * I2)
    be = 12.0 * phi * (C / sigma**2 * J0 + B / sigma * J1 + A * J2)
    return 1.0 / (al * al + be * be)


def _sq_square_well(q, p, psi=None):
    """Square well in the mean spherical approximation of Sharma & Sharma (1977)."""
    p = _p(p, 4)
    R, fp, e, lam = p[0], p[1], p[2], p[3]
    if R < 0 or fp < 0 or fp >= 1 or lam <= 1:
        raise ValueError("RHS >= 0, 0 <= fp < 1, lambda > 1 required")
    q = np.asarray(q, float)
    alpha = ((1.0 + 2.0 * fp) ** 2 + fp**3 * (fp - 4.0)) / (1 - fp) ** 4
    beta = -fp / 3.0 * (18.0 + 20.0 * fp - 12.0 * fp**2 + fp**4) / (1 - fp) ** 4
    gamma = fp * 0.5 * alpha
    k = q * 2 * R
    lk = k * lam
    # C 2026-12-12: kernels (the closed form cancelled as 1/k⁶, wrong for q sigma < ~0.1)
    Ck = -24.0 * fp * (alpha * _kf(1, k) + beta * _kf(2, k) + gamma * _kf(3, k)
                       - e * (lam**3 * _kf(1, lk) - _kf(1, k)))  # fmt: skip
    return 1.0 / (1.0 - Ck)


def _sph_jinc(x):
    xs = np.where(np.abs(x) < 1e-4, 1.0, x)
    # C: 1/3 was an integer division (0) for |x| < 1e-4 (fixed 2026-11-27)
    return np.where(np.abs(x) < 1e-4, 1.0 / 3 - x**2 / 30.0 + x**4 / 840.0 - x**6 / 45360.0,
                    (np.sin(xs) / xs**2 - np.cos(xs) / xs) / xs)


def _sq_square_well2(q, p, psi=None):
    """Narrow square well, first-order (Mayer-function) approximation."""
    p = _p(p, 4)
    R, fp, e, D = p[0], p[1], p[2], p[3]
    if R < 0 or fp < 0 or e < 0 or D < 0:
        raise ValueError("RHS, fp, epsi/kT and Delta must be >= 0")
    q = np.asarray(q, float)
    sigma = 2.0 * R
    rho = fp * 6.0 / math.pi / sigma**3
    k = sigma * q
    ks = np.where(k == 0, 1.0, k)
    j0 = np.where(k == 0, 1.0, np.sin(ks) / ks)
    return 1.0 - 4.0 * math.pi * rho * sigma**3 * _sph_jinc(k) + 4.0 * math.pi * rho * sigma**2 * math.expm1(e) * j0 * D


def _f1(x):
    return _kf(0, x)


def _f2(x):
    return _kf(1, x)


def _f3(x):
    return _kf(2, x)


def _f5(x):
    return _kf(3, x)


def _sq_thin_square_well(q, p, psi=None):
    """Thin square well (Menon, Manohar & Rao 1991) with the depth U/kT and the relative width epsilon."""
    p = _p(p, 4)
    R, EKT, PHI, EPS = p[0], p[1], p[2], p[3]
    if R < 0 or PHI < 0 or EPS < 0:
        raise ValueError("RHS, fp and epsilon must be >= 0")
    q = np.asarray(q, float)
    sigma = 2.0 * R / (1.0 - EPS)
    k = q * sigma
    Gamma = PHI * (1.0 + PHI / 2.0) / (3.0 * (1.0 - PHI) ** 2)
    tau = math.exp(-EKT) / (12.0 * EPS)
    Delta = tau + PHI / (1.0 - PHI)
    lam = 6.0 * (Delta - math.sqrt(Delta * Delta - Gamma)) / PHI
    mu = lam * PHI * (1.0 - PHI)
    alpha = (1.0 + 2.0 * PHI - mu) ** 2 / (1.0 - PHI) ** 4
    beta = -(3.0 * PHI * (2.0 + PHI) ** 2 - 2.0 * mu * (1.0 + 7.0 * PHI + PHI * PHI) + mu * mu * (2.0 + PHI)) / (2.0 * (1.0 - PHI) ** 4)
    Ck = (24.0 * PHI * (alpha * _f2(k) + beta * _f3(k) + 0.5 * PHI * alpha * _f5(k))
          + (2.0 * PHI * lam * EPS) ** 2 * (_f2(EPS * k) - 0.5 * _f3(EPS * k))
          + 2.0 * (PHI * lam) ** 2 * (_f1(k) - EPS**2 * _f1(EPS * k))
          - 2.0 * PHI * lam / EPS * (_f1(k) - (1.0 - EPS) ** 2 * _f1((1.0 - EPS) * k))
          - 24.0 * PHI * (_f2(k) - (1.0 - EPS) ** 3 * _f2((1.0 - EPS) * k)))  # fmt: skip
    return 1.0 / (1.0 + Ck)


def _sw_c0_hat(k, phi):
    d = (1 - phi) ** 4
    k = np.asarray(k, float)
    small = np.abs(k) < 0.05
    k2 = k * k
    c0 = math.pi * (phi**3 - 4 * phi * phi + 2 * phi - 8) / (6.0 * d)
    c2 = math.pi * (4 * phi * phi - 11 * phi + 16) / (120.0 * d)
    c4 = math.pi * (-7 * phi**3 - 12 * phi * phi + 72 * phi - 80) / (16800.0 * d)
    c6 = math.pi * (6 * phi**3 + 4 * phi * phi - 41 * phi + 40) / (453600.0 * d)
    ser = c0 + c2 * k2 + c4 * k2 * k2 + c6 * k2**3
    kb = np.where(small, 1.0, k)
    p1, p2, p3 = phi, phi * phi, phi**3
    K2, K3, K4 = kb * kb, kb**3, kb**4
    c, s = np.cos(kb), np.sin(kb)
    num = (K4 * p3 * c - 3 * K4 * p1 * c + 2 * K4 * c - 10 * K3 * p3 * s + 12 * K3 * p1 * s - 2 * K3 * s
           - 42 * K2 * p3 * c - 6 * K2 * p3 - 24 * K2 * p2 * c - 24 * K2 * p2 + 12 * K2 * p1 * c - 24 * K2 * p1
           + 96 * kb * p3 * s + 96 * kb * p2 * s + 24 * kb * p1 * s + 96 * p3 * c - 96 * p3 + 96 * p2 * c - 96 * p2
           + 24 * p1 * c - 24 * p1)  # fmt: skip
    return np.where(small, ser, 2.0 * math.pi * num / (kb**6 * d))


def _sw_fhat_mayer(k, x, lam):
    k = np.asarray(k, float)
    small = np.abs(k) < 1e-4
    k2 = k * k
    ser = 4 * math.pi * x * ((lam**3 - 1) / 3.0 - k2 * (lam**5 - 1) / 30.0 + k2 * k2 * (lam**7 - 1) / 840.0)
    kb = np.where(small, 1.0, k)
    f = (kb * (np.cos(kb) - lam * np.cos(lam * kb)) + (np.sin(lam * kb) - np.sin(kb))) / kb**3
    return np.where(small, ser, 4 * math.pi * x * f)


def _sq_sw_zepeda_lopez(q, p, psi=None):
    """Square well: Verlet-Weis hard-sphere reference plus Mayer-function perturbation (Zepeda-Lopez et al.)."""
    p = _p(p, 4)
    R, eta, e, lam = p[0], p[1], p[2], p[3]
    if R < 0 or eta < 0 or eta >= 1 or lam <= 1:
        raise ValueError("RHS >= 0, 0 <= fp < 1, lambda > 1 required")
    q = np.asarray(q, float)
    if eta == 0.0:
        return np.ones_like(q)
    sigma = 2 * R
    rho = 6.0 * eta / math.pi
    phi_vw = eta * (1.0 - eta / 16.0)
    # Verlet-Weis keep the number density (phi_VW/sigma_VW^3 = phi/sigma^3), so the hard-sphere term, in units of
    # sigma_VW, has the reduced density 6 phi_VW/pi (C and port 2026-12-13; was 6 phi/pi)
    rho_vw = 6.0 * phi_vw / math.pi
    sigma_vw = sigma * np.cbrt(phi_vw / eta)
    c0 = _sw_c0_hat(q * sigma_vw, phi_vw)
    pert = _sw_fhat_mayer(q * sigma, math.expm1(e), lam)
    return 1.0 / (1.0 - rho_vw * c0 - rho * pert)


_RS = (1.0, 50.0, "log")
_add("sq_sticky_hard_sphere", _sq_sticky_hs, ["RHS", "fp", "tau"],
     {0: _RS, 1: (0.01, 0.4, "lin"), 2: (0.2, 5.0, "log")}, source=_HW + "sticky_hard_sphere.c",
     notes="Baxter sticky hard spheres (PY); C 2026-12-12: wrong small-k series replaced by kernels with series")
_add("sq_sticky_hard_sphere_2", _sq_sticky_hs2, ["RHS", "fp", "tau", "Delta"],
     {0: _RS, 1: (0.01, 0.3, "lin"), 2: (0.2, 5.0, "log"), 3: (0.0, 0.5, "lin")}, rtol=1e-9,
     source=_HW + "sticky_hard_sphere_2.c")
_add("sq_square_well_potential", _sq_square_well, ["RHS", "fp", "epsi/kT", "lambda"],
     {0: _RS, 1: (0.01, 0.4, "lin"), 2: (-1.0, 1.0, "lin"), 3: (1.05, 1.8, "lin")}, rtol=1e-8,
     source=_HW + "square_well_potential.c", notes="Sharma & Sharma MSA; kernels with small-q series (C 2026-12-12)")
_add("sq_square_well_potential_2", _sq_square_well2, ["RHS", "fp", "epsi/kT", "Delta"],
     {0: _RS, 1: (0.01, 0.4, "lin"), 2: (0.0, 2.0, "lin"), 3: (0.0, 0.5, "lin")},
     source=_HW + "square_well_potential_2.c", notes="C fix 2026-11-27: 1/3 (integer 0) in the small-x series")
_add("sq_thin_square_well_potential", _sq_thin_square_well, ["RHS", "U/kT", "fp", "epsilon"],
     {0: _RS, 1: (-1.0, 2.0, "lin"), 2: (0.01, 0.3, "lin"), 3: (0.01, 0.1, "lin")}, rtol=1e-8,
     source=_HW + "thin_square_well_potential.c")
_add("sq_square_well_zepeda_lopez", _sq_sw_zepeda_lopez, ["RHS", "fp", "epsi/kT", "lambda"],
     {0: _RS, 1: (0.01, 0.4, "lin"), 2: (0.0, 1.0, "lin"), 3: (1.05, 1.8, "lin")}, rtol=1e-9,
     source=_HW + "squarewell_zepeda_lopez.c")


# nonlinear ORPA (Pini, Parola & Reatto 2002) on the grid of the C code: k in [1e-4, 60], 6000 points, trapezoid
_ORPA_PHAT0 = (4.0 * math.pi / 3.0, math.pi, 4.0 * math.pi / 5.0, 2.0 * math.pi / 3.0)


def _sw_phat(j, k):
    k = np.asarray(k, float)
    small = np.abs(k) < 0.05
    k2 = k * k
    k4, k6 = k2 * k2, k2**3
    ser = {0: 4 * math.pi / 3.0 - 2 * math.pi / 15.0 * k2 + math.pi / 210.0 * k4 - math.pi / 11340.0 * k6,
           1: math.pi - math.pi / 9.0 * k2 + math.pi / 240.0 * k4 - math.pi / 12600.0 * k6,
           2: 4 * math.pi / 5.0 - 2 * math.pi / 21.0 * k2 + math.pi / 270.0 * k4 - math.pi / 13860.0 * k6,
           3: 2 * math.pi / 3.0 - math.pi / 12.0 * k2 + math.pi / 300.0 * k4 - math.pi / 15120.0 * k6}[j]  # fmt: skip
    kb = np.where(small, 1.0, k)
    c, s = np.cos(kb), np.sin(kb)
    big = {0: 4 * math.pi * (-kb * c + s) / kb**3,
           1: 4 * math.pi * (-kb**2 * c + 2 * kb * s + 2 * c - 2) / kb**4,
           2: 4 * math.pi * (-kb**3 * c + 3 * kb**2 * s + 6 * kb * c - 6 * s) / kb**5,
           3: 4 * math.pi * (-kb**4 * c + 4 * kb**3 * s + 12 * kb**2 * c - 24 * kb * s - 24 * c + 24) / kb**6}[j]  # fmt: skip
    return np.where(small, ser, big)


_ORPA_CACHE = {}
_ORPA_LOCK = threading.Lock()  # 2026-12-13: the cache is shared between threads (port is reentrant)


def _orpa_solve(phi, lam, eps, k_max=60.0, n_k=6000, nsteps=15, eps_start=0.05):
    """(u, ok) of sw_nonlinear_orpa_solve: continuation in the well depth from eps_start to eps in nsteps steps.

    On failure u holds the last converged step, as in C (whose sw_nonlinear_orpa_S then still evaluates S)."""
    nsteps = max(int(nsteps), 2)
    key = (phi, lam, eps, k_max, n_k, nsteps, eps_start)
    with _ORPA_LOCK:
        hit = _ORPA_CACHE.get(key)
    if hit is not None:
        return hit
    from scipy import optimize

    rho = 6.0 * phi / math.pi
    k = 1e-4 + (k_max - 1e-4) * np.arange(n_k) / (n_k - 1)
    chs = _sw_c0_hat(k, phi)
    P = np.array([_sw_phat(j, k) for j in range(4)])
    w = np.empty_like(k)  # trapezoid weights
    dk = np.diff(k)
    w[0], w[-1] = dk[0] / 2, dk[-1] / 2
    w[1:-1] = (dk[:-1] + dk[1:]) / 2
    u = np.zeros(4)
    ok = True
    for i in range(nsteps):
        e = eps_start + (eps - eps_start) * i / (nsteps - 1)
        x = math.expm1(e)
        base = chs + _sw_fhat_mayer(k, x, lam)

        def res(u):
            c = base + u @ P
            X = c / (1.0 - rho * c)
            return (P * (k * k * X * w)).sum(axis=1) / (2.0 * math.pi**2) + _ORPA_PHAT0

        sol = optimize.root(res, u, method="hybr", options={"xtol": 1e-13})
        if np.max(np.abs(res(sol.x))) > 1e-8:  # (hybr may report "no progress" at the root)
            ok = False
            break
        u = sol.x
    out = (u, ok)
    with _ORPA_LOCK:
        if len(_ORPA_CACHE) > 64:
            _ORPA_CACHE.clear()
        _ORPA_CACHE[key] = out
    return out


def _sq_sw_orpa(q, p, psi=None):
    p = _p(p, 4)
    R, phi, eps, lam = p[0], p[1], p[2], p[3]
    if R < 0 or phi < 0 or phi >= 1 or lam <= 1:
        raise ValueError("RHS >= 0, 0 <= fp < 1, lambda > 1 required")
    u, ok = _orpa_solve(phi, lam, eps)
    if not ok:
        raise ValueError("nonlinear ORPA did not converge")
    return orpa_sq(np.asarray(q, float) * 2 * R, phi, lam, eps, u)


def orpa_solve(phi, lam, eps, k_max=60.0, n_k=6000, nsteps=15, eps_start=0.05):
    """Public form of the ORPA solve (used by pysasfit.oz.orpaWrapper): returns (u, ok)."""
    return _orpa_solve(phi, lam, eps, k_max, n_k, nsteps, eps_start)


def orpa_sq(k, phi, lam, eps, u):
    """S(k) of sw_nonlinear_orpa_S, k = q sigma, for the basis coefficients u of orpa_solve."""
    k = np.asarray(k, float)
    c = _sw_c0_hat(k, phi) + _sw_fhat_mayer(k, math.expm1(eps), lam) + sum(u[j] * _sw_phat(j, k) for j in range(4))
    return 1.0 / (1.0 - 6.0 * phi / math.pi * c)


_add("sq_square_well_nonlin_orpa", _sq_sw_orpa, ["RHS", "fp", "epsi/kT", "lambda"],
     {0: _RS, 1: (0.05, 0.35, "lin"), 2: (0.0, 0.6, "lin"), 3: (1.05, 1.5, "lin")}, rtol=1e-6,
     source=_HW + "squarewell_nonlinear_orpa.c", reentrant=True,
     notes="Pini-Parola-Reatto nonlinear ORPA; the self-consistency equations are solved with MINPACK hybr "
           "(C: GSL hybrids, residual 1e-8), hence rtol 1e-6. C fix 2026-11-27: the convergence flag was an "
           "uninitialised local variable for cached parameters (now static)")


# ---- RMSA (Hayter-Penfold-Hansen rescaled MSA), port of plugins/RMSA/rmsa.c -----------------------------------------
_E_CHARGE, _K_B, _EPS0, _N_A = 1.602189e-19, 1.380662e-23, 8.85418782e-12, 6.022e23  # constants of rmsa_physical.c
_GR_N, _GR_DR, _GR_IC = 8192, 0.05, 19
_GR_R = np.arange(_GR_N) * _GR_DR
_GR_SIN, _GR_COS, _GR_W = np.sin(_GR_R), np.cos(_GR_R), np.sin(_GR_IC * _GR_DR * _GR_R)


def _rmsa_dci(K, sK, cK, eta, k, gek, a, b, c, f, sh, ch):
    """Direct correlation integral of the MSA closure (generalStructureFactor of rmsa.c)."""
    K2 = K * K
    K3, K4 = K2 * K, K2 * K2
    inv = 1.0 / K / (K2 + k * k)
    return (a * (sK - K * cK) / K3 + b * ((2.0 / K2 - 1.0) * K * cK + 2.0 * sK - 2.0 / K) / K3
            + a * eta * (24.0 / K3 + 4.0 * (1.0 - 6.0 / K2) * sK - (1.0 - 12.0 / K2 + 24.0 / K4) * K * cK) / 2.0 / K3
            + c * (k * ch * sK - K * sh * cK) * inv + f * (k * sh * sK - K * (ch * cK - 1.0)) * inv + f * (cK - 1.0) / K2
            - gek * (k * sK + K * cK) * inv)  # fmt: skip


def _rmsa_coeffs(eta, gek, ak):
    """The coefficients of sqfun (rmsa.c) that do not depend on the mode."""
    e2, e3 = eta * eta, eta**3
    e12, e24 = 12.0 * eta, 24.0 * eta
    ak2 = ak * ak
    ak1 = 1.0 + ak
    d = 1.0 / ak2
    dd = d * d
    e1 = 1.0 - eta
    e1s = e1 * e1
    ere = e1 / ak
    p = {}
    p["d1"] = 1.0 / e1s
    p["d2"] = p["d1"] * p["d1"]
    d2 = p["d2"]
    d4 = d2 * 0.2
    eta3, eta6 = 3.0 * eta, 6.0 * eta
    et2 = eta + 2.0
    et22 = et2 * et2
    t2e1 = 2.0 * eta + 1.0
    t2e12 = t2e1 * t2e1
    a1 = -t2e1 * ere
    a2 = (14.0 * e2 - 4.0 * eta - 1.0) * d
    a3 = 36.0 * e2 * dd
    b1 = -(e2 + 7.0 * eta + 1.0) * ere
    b2 = 9.0 * eta * (e2 + 4.0 * eta - 2.0) * d
    b3 = 12.0 * eta * (2.0 * e2 + 8.0 * eta - 1.0) * dd
    v1 = -(e3 + 3.0 * e2 + 45.0 * eta + 5.0) * ere
    v2 = (2 * e3 + 3.0 * e2 + 42.0 * eta - 20.0) * d
    v3 = (2 * e3 + 30.0 * eta - 5.0) * dd
    v4 = v1 + 24.0 * eta * ak * v3
    v5 = eta6 * (v2 + 4.0 * v3)
    p1 = eta6 / ak
    p2 = e1 - 12.0 * eta * d
    t1 = (eta + 5.0) / (5.0 * ak)
    t2 = et2 * d
    t3 = -12.0 * eta * gek * (t1 + t2)
    t4 = eta3 * ak2 * (t1 * t1 - t2 * t2)
    t5 = eta3 * (eta + 8.0) * 0.1 - 2.0 * t2e12 * d
    p.update(e12=e12, e24=e24, ak2=ak2, e1s=e1s, d4=d4, d1=p["d1"], a1=a1, a2=a2, a3=a3, b1=b1, b2=b2, b3=b3, v3=v3,
             v4=v4, v5=v5, p1=p1, p2=p2, t1=t1, t2=t2, t4=t4, t5=t5, e3=e3, e2=e2, eta3=eta3, eta6=eta6, et2=et2,
             et22=et22, t2e12=t2e12)  # fmt: skip
    p["ab"] = (e24 * gek * (a1 + a2 + ak1 * a3) - t2e12) * d2
    p["bb"] = (1.5 * eta * et22 - 12.0 * eta * gek * (b1 + b2 + ak1 * b3)) * d2
    p["vb"] = (t2e1 * (e2 - 2.0 * eta + 10.0) * 0.25 - gek * (v4 + v5)) * d4
    p["gb"] = (gek * (p1 * p1 + p2 * p2 - 2.0 * p1 * p2) - 0.5 * et2) * p["d1"]
    p["tb"] = t3 + t4 * p["ab"] + t5 * p["bb"]
    return p


def _rmsa_trig(p, eta, ak):
    sh, ch = math.sinh(ak), math.cosh(ak)
    e24, e12, d2, d4, d1 = p["e24"], p["e12"], p["d2"], p["d4"], p["d1"]
    a1, a2, a3, b1, b2, b3 = p["a1"], p["a2"], p["a3"], p["b1"], p["b2"], p["b3"]
    v3, v4, v5, p1, p2 = p["v3"], p["v4"], p["v5"], p["p1"], p["p2"]
    d = 1.0 / p["ak2"]
    c1 = ch - 1.0 - ak * sh
    s1 = sh - ak * ch
    q = {"sh": sh, "ch": ch}
    q["ac"] = e24 * (a3 * s1 + a2 * sh - a1 * ch) * d2
    q["af"] = e24 * (p["t2e12"] * d - 0.5 * p["e1s"] + a3 * c1 - a1 * sh + a2 * ch) * d2
    q["bc"] = e12 * (-b3 * s1 - b2 * sh + b1 * ch) * d2
    q["bf"] = e12 * (0.5 * p["e1s"] * p["et2"] - p["eta3"] * p["et22"] * d - b3 * c1 + b1 * sh - b2 * ch) * d2
    q["vc"] = (v4 * ch - v5 * sh) * d4
    e2, e3 = p["e2"], p["e3"]
    q["vf"] = ((e3 - 6.0 * e2 + 5.0) * (1.0 - eta) - p["eta6"] * (2.0 * e3 - 3.0 * e2 + 18.0 * eta + 10.0) * d
               + e24 * v3 + v4 * sh - v5 * ch) * d4  # fmt: skip
    q["gc"] = ((p1 * p1 + p2 * p2) * sh + 2.0 * p1 * p2 * ch) * d1
    q["gf"] = ((p1 * p1 + p2 * p2) * ch + 2.0 * p1 * p2 * sh + p1 * p1 - p2 * p2) * d1
    t1, t2, t4, t5 = p["t1"], p["t2"], p["t4"], p["t5"]
    q["tc"] = t4 * q["ac"] + t5 * q["bc"] + e12 * (t1 * ch - t2 * sh)
    q["tf"] = t4 * q["af"] + t5 * q["bf"] + e12 * (t1 * sh - t2 * (ch - 1.0)) - 0.4 * eta * (eta + 10.0) - 1.0
    ab, vb, tb = p["ab"], p["vb"], p["tb"]
    q["m1"] = q["tc"] * q["ac"] - e12 * q["vc"] ** 2
    q["m2"] = tb * q["ac"] + q["tc"] * ab - e24 * vb * q["vc"]
    q["m3"] = q["tc"] * q["af"] + q["tf"] * q["ac"] - e24 * q["vc"] * q["vf"]
    q["m4"] = tb * ab - e12 * vb * vb
    q["m5"] = tb * q["af"] + q["tf"] * ab - e24 * vb * q["vf"]
    q["m6"] = q["tf"] * q["af"] - e12 * q["vf"] ** 2
    return q


def _rmsa_sqfun(mode, eta_t, eta, gek0, ak0):
    """Port of sqfun (rmsa.c); mode 'full', 'newton' or 'final'. Returns (status, residual, solution dict)."""
    s = cbrt = (eta / eta_t) ** (1.0 / 3.0)
    ak = ak0 / s
    gek_nz = gek0 if abs(gek0) > 1e-9 else 1e-9
    gek = gek_nz * s * math.exp(ak0 - ak)
    p = _rmsa_coeffs(eta_t, gek, ak)
    sol = {"scal": cbrt, "eta": eta_t, "gek": gek, "ak": ak}
    e12, e24, ak2 = p["e12"], p["e24"], p["ak2"]
    if ak > 15.0 and mode == "full":
        d = 1.0 / ak2
        d2, d4, d1 = p["d2"], p["d4"], p["d1"]
        e2, e3 = p["e2"], p["e3"]
        af = e24 * (p["t2e12"] * d - 0.5 * p["e1s"] - p["a3"]) * d2
        bf = e12 * (0.5 * p["e1s"] * p["et2"] - p["eta3"] * p["et22"] * d + p["b3"]) * d2
        vf = ((e3 - 6.0 * e2 + 5.0) * (1.0 - eta_t) - p["eta6"] * (2.0 * e3 - 3.0 * e2 + 18.0 * eta_t + 10.0) * d
              + e24 * p["v3"]) * d4  # fmt: skip
        gf = (p["p1"] ** 2 - p["p2"] ** 2) * d1
        tf = p["t4"] * af + p["t5"] * bf + e12 * p["t2"] - 0.4 * eta_t * (eta_t + 10.0) - 1.0
        m6 = tf * af - e12 * vf * vf
        m5 = p["tb"] * af + p["ab"] * tf - e24 * p["vb"] * vf
        m4 = p["tb"] * p["ab"] - e12 * p["vb"] ** 2
        l6 = e12 * gf * gf
        l5 = e24 * p["gb"] * gf - 2.0 * bf - ak2
        l4 = e12 * p["gb"] ** 2 - 2.0 * p["bb"]
        w56 = m5 * l6 - l5 * m6  # eliminates F^2 (Hayter-Penfold, sasmodels); rmsa.c had l5*l6
        w46 = m4 * l6 - l4 * m6
        f = -w46 / w56
        c = -f
        g1 = -(p["gb"] + gf * f)
        sol.update(f=f, c=c, b=p["bb"] + bf * f, a=p["ab"] + af * f, g1=g1)
        return 0, (g1 if g1 > 1e-3 else 0.0), sol
    q = _rmsa_trig(p, eta_t, ak)
    sh, ch = q["sh"], q["ch"]
    m1, m2, m3, m4, m5, m6 = (q[k] for k in ("m1", "m2", "m3", "m4", "m5", "m6"))
    gb, gc, gf = p["gb"], q["gc"], q["gf"]
    if mode == "full":
        l1 = e12 * gc * gc
        l2 = e24 * gb * gc - 2.0 * q["bc"]
        l3 = e24 * gc * gf
        l4 = e12 * gb * gb - 2.0 * p["bb"]
        l5 = e24 * gb * gf - 2.0 * q["bf"] - ak2
        l6 = e12 * gf * gf
        w16 = m1 * l6 - l1 * m6
        w15 = m1 * l5 - l1 * m5
        w14 = m1 * l4 - l1 * m4
        w13 = m1 * l3 - l1 * m3
        w12 = m1 * l2 - l1 * m2
        w26 = m2 * l6 - l2 * m6
        w25 = m2 * l5 - l2 * m5
        w24 = m2 * l4 - l2 * m4
        w36 = m3 * l6 - l3 * m6
        w35 = m3 * l5 - l3 * m5
        w34 = m3 * l4 - l3 * m4
        c4 = w16 * w16 - w13 * w36
        c3 = 2.0 * w16 * w15 - w13 * (w35 + w26) - w12 * w36
        c2 = w15 * w15 + 2.0 * w16 * w14 - w13 * (w34 + w25) - w12 * (w35 + w26)
        c1 = 2.0 * w15 * w14 - w13 * w24 - w12 * (w34 + w25)
        c0 = w14 * w14 - w12 * w24
        if c4 == 0.0:
            return -4, None, sol
        roots = np.roots([c4, c3, c2, c1, c0])
        with np.errstate(divide="ignore", invalid="ignore"):
            nearly = np.all(roots.imag / roots.real < 1e-3)
        if nearly:
            cand = roots.real
        else:
            cand = np.array([r.real for r in roots if abs(r.imag) < 1e-9 * max(1.0, abs(r))])
        cand = np.sort(cand)
        if cand.size == 0:
            return -4, None, sol
        best = (math.inf, None)
        for fa in cand:
            ca = -(w16 * fa * fa + w15 * fa + w14) / (w13 * fa + w12)
            bt = p["bb"] + q["bc"] * ca + q["bf"] * fa
            at = p["ab"] + q["ac"] * ca + q["af"] * fa
            n = np.arange(1, _GR_N)
            Sm1 = 1.0 / (1.0 - 24.0 * eta_t * _rmsa_dci(_GR_R[n], _GR_SIN[n], _GR_COS[n], eta_t, ak, gek, at, bt, ca, fa,
                                                          sh, ch)) - 1.0  # fmt: skip
            gnc = 1.0 + np.sum(Sm1 * _GR_R[n] * _GR_W[n]) * _GR_DR / (12.0 * math.pi * eta_t * _GR_IC * _GR_DR)
            if abs(gnc) < abs(best[0]):
                best = (gnc, (fa, ca))
        if best[0] > 0.1:
            return -4, None, sol
        fa, ca = best[1]
        g1 = -(gb + gc * ca + gf * fa)
        a = p["ab"] + q["ac"] * ca + q["af"] * fa
        sol.update(f=fa, c=ca, b=p["bb"] + q["bc"] * ca + q["bf"] * fa, a=a, g1=g1)
        return 0, (g1 if abs(g1) > 1e-3 else 0.0), sol
    ca = ak2 * gb + 2.0 * (q["bf"] * gb - p["bb"] * gf)
    ca = -ca / (ak2 * gc + 2.0 * (q["bf"] * gc - q["bc"] * gf))
    fa = -(gb + gc * ca) / gf
    res = (m1 * ca * ca + (m2 + m3 * fa) * ca + m4 + m5 * fa + m6 * fa * fa) if mode == "newton" else -(gb + gc * ca + gf * fa)
    sol.update(f=fa, c=ca, b=p["bb"] + q["bc"] * ca + q["bf"] * fa, a=p["ab"] + q["ac"] * ca + q["af"] * fa)
    return 0, res, sol


class RMSAError(ValueError):
    """Failure of rmsa_solve; ``code`` is the negative status of rmsa.c (see rmsa_error_string there)."""

    def __init__(self, message, code):
        super().__init__(message)
        self.code = code


def rmsa_solve(eta, gek, ak):
    """rmsa_solve of rmsa.c: MSA, rescaled (Hansen-Hayter) when the contact value g(1+) comes out negative.

    The returned dict also carries ``rescale_iterations`` (0 without rescaling) and ``g1`` (the contact value at
    the final, possibly rescaled, volume fraction), like the status and contactValue of the C RMSASolution."""
    st, res, sol = _rmsa_sqfun("full", eta, eta, gek, ak)
    if st == -4:
        raise RMSAError("RMSA: no physical root of the quartic", -4)
    if sol["g1"] >= 0.0:
        sol["rescale_iterations"] = 0
        return sol
    et = min(eta, 0.2)
    it = 0
    while True:
        it += 1
        if it > 80:
            raise RMSAError("RMSA: rescaling did not converge", -1)
        if et <= 0.0:
            et = eta / it
        if et > 0.6:
            et = 0.35 / it
        cur = et
        _, r0, _ = _rmsa_sqfun("newton", cur, eta, gek, ak)
        per = et * 1.01
        _, r1, _ = _rmsa_sqfun("newton", per, eta, gek, ak)
        new = cur - (per - cur) * r0 / (r1 - r0)
        et = new
        if abs((new - cur) / cur) < 5e-6:
            break
    _, res, sol = _rmsa_sqfun("final", new, eta, gek, ak)
    if new > 0.64 or new < eta:
        raise RMSAError("RMSA: rescaled volume fraction out of range", -3)
    sol["rescale_iterations"] = it
    sol["g1"] = res
    return sol


def _rmsa_small_k(K, eta, k, gek, a, b, c, f, sh, ch):
    k2 = k * k
    k4, k6, k8 = k2 * k2, k2**3, k2**4
    K2 = K * K
    c0 = (a * k2 * (eta + 4.0) + 3.0 * b * k2 + 12.0 * c * (k * ch - sh) + 6.0 * f * (2.0 - k2 - 2.0 * ch + 2.0 * k * sh)
          - 12.0 * gek * (k + 1.0)) / (12.0 * k2)
    c2 = (-a * k4 * (15.0 * eta + 48.0) - 40.0 * b * k4 - 240.0 * c * (k2 * k * ch - 3.0 * k2 * sh + 6.0 * k * ch - 6.0 * sh)
          + 60.0 * f * (k4 - 4.0 * k2 * k * sh + 12.0 * k2 * ch - 24.0 * k * sh + 24.0 * ch - 24.0)
          + 240.0 * gek * (k2 * k + 3.0 * k2 + 6.0 * k + 6.0)) / (1440.0 * k4)
    c4 = (a * k6 * (42.0 * eta + 120.0) + 105.0 * b * k6
          + 840.0 * c * (k4 * k * ch - 5.0 * k4 * sh + 20.0 * k2 * k * ch - 60.0 * k2 * sh + 120.0 * k * ch - 120.0 * sh)
          - 140.0 * f * (k6 - 6.0 * k4 * k * sh + 30.0 * k4 * ch - 120.0 * k2 * k * sh + 360.0 * k2 * ch - 720.0 * k * sh
                         + 720.0 * ch - 720.0)
          - 840.0 * gek * (k4 * k + 5.0 * k4 + 20.0 * k2 * k + 60.0 * k2 + 120.0 * k + 120.0)) / (100800.0 * k6)
    c6 = (a * k8 * (-15.0 * eta - 40.0) - 36.0 * b * k8
          - 360.0 * c * (k6 * k * ch - 7.0 * k6 * sh + 42.0 * k4 * k * ch - 210.0 * k4 * sh + 840.0 * k2 * k * ch
                         - 2520.0 * k2 * sh + 5040.0 * k * ch - 5040.0 * sh)
          + 45.0 * f * (k8 - 8.0 * k6 * k * sh + 56.0 * k6 * ch - 336.0 * k4 * k * sh + 1680.0 * k4 * ch
                        - 6720.0 * k2 * k * sh + 20160.0 * k2 * ch - 40320.0 * k * sh + 40320.0 * ch - 40320.0)
          + 360.0 * gek * (k6 * k + 7.0 * k6 + 42.0 * k4 * k + 210.0 * k4 + 840.0 * k2 * k + 2520.0 * k2 + 5040.0 * k
                           + 5040.0)) / (1814400.0 * k8)  # fmt: skip
    return 1.0 / (1.0 - 24.0 * eta * (c0 + c2 * K2 + c4 * K2 * K2 + c6 * K2**3))


def rmsa_sq(qsig, sol):
    """S(q sigma) from the solution (structureFactorFromCoefficients of rmsa.c)."""
    qsig = np.asarray(qsig, float)
    eta, k, gek, a, b, c, f = sol["eta"], sol["ak"], sol["gek"], sol["a"], sol["b"], sol["c"], sol["f"]
    s0 = -1.0 / a
    sh, ch = (0.0, 0.0) if k > 25.0 else (math.sinh(k), math.cosh(k))
    K = qsig / sol["scal"]
    Ks = np.where(np.abs(K) <= 0.02, 1.0, K)
    gen = 1.0 / (1.0 - 24.0 * eta * _rmsa_dci(Ks, np.sin(Ks), np.cos(Ks), eta, k, gek, a, b, c, f, sh, ch))
    out = gen.copy()
    sm = np.abs(K) <= 0.02
    if np.any(sm):
        tv = _rmsa_small_k(K[sm], eta, k, gek, a, b, c, f, sh, ch)
        Kg = np.where(K[sm] == 0, 1e-300, K[sm])
        with np.errstate(all="ignore"):
            gv = 1.0 / (1.0 - 24.0 * eta * _rmsa_dci(Kg, np.sin(Kg), np.cos(Kg), eta, k, gek, a, b, c, f, sh, ch))
            ok_t = np.isfinite(tv) & (tv >= 0) & (np.abs(tv - s0) <= 0.05 * abs(s0))
            ok_g = np.isfinite(gv) & (gv >= 0) & (np.abs(gv - s0) <= 0.05 * abs(s0))
        out[sm] = np.where(ok_t, tv, np.where(ok_g, gv, s0))
    return np.where(qsig == 0.0, s0, out)


def _rmsa_phys(R, Z, phi, T, cs, epsr):
    dm = 2.0 * R * 1e-10
    vol = 4.0 / 3.0 * math.pi * (dm / 2.0) ** 3
    beta = 1.0 / (_K_B * T)
    perm = epsr * _EPS0
    qc = Z * _E_CHARGE
    n = phi / vol
    ns = cs * _N_A * 1.0e3
    ion = 0.5 * _E_CHARGE * _E_CHARGE * (abs(Z) * n + 2.0 * ns)
    kap = math.sqrt(2.0 * beta * ion / perm)
    kd = kap * dm
    contact = beta * qc * qc / (math.pi * perm * dm * (2.0 + kd) ** 2)  # beta u(sigma+) = Hayter-Penfold gamma e^-k
    # Hayter-Penfold gamma = contact e^k (C fixed 2026-12-13: the factor e^k was missing, the coupling was e^-k too
    # weak); k capped at 200 as in rmsa_compute
    gamma = contact * math.exp(min(kd, 200.0))
    return gamma, (1.0 / kap) / 1e-10


_RMSA_CACHE = {}


def _sq_rmsa(q, p, psi=None):
    """Rescaled MSA (Hayter-Penfold 1981, Hansen-Hayter 1982) for charged spheres; R in Å, T in K, salt in mol/L."""
    p = _p(p, 6)
    R, Z, phi, T, cs, epsr = p[:6]
    if R <= 0 or phi <= 0 or phi >= 1 or T <= 0 or cs < 0 or epsr <= 0:
        raise ValueError("RMSA: RADIUS, VOLFRACTION in (0,1), TEMPERATURE, DIELECTRIC_CONST > 0, SALT_MOLARITY >= 0")
    key = tuple(p[:6])
    if key not in _RMSA_CACHE:
        gamma, lscr = _rmsa_phys(R, Z, phi, T, cs, epsr)
        ak = 1e20 if lscr <= 0 else 2.0 * R / lscr
        ak = min(ak, 200.0)
        if len(_RMSA_CACHE) > 64:
            _RMSA_CACHE.clear()
        _RMSA_CACHE[key] = rmsa_solve(phi, gamma * math.exp(-ak), ak)
    return rmsa_sq(2.0 * R * np.asarray(q, float), _RMSA_CACHE[key])


_add("sq_RMSA", _sq_rmsa, ["RADIUS", "CHARGE", "VOLFRACTION", "TEMPERATURE", "SALT_MOLARITY", "DIELECTRIC_CONST"],
     {0: (10.0, 60.0, "log"), 1: (5.0, 40.0, "lin"), 2: (0.005, 0.3, "log"), 3: (280.0, 330.0, "lin"),
      4: (1e-4, 0.05, "log"), 5: (70.0, 80.0, "lin")}, rtol=1e-7, source="plugins/RMSA/rmsa.c",
     notes="Hayter-Penfold MSA with Hansen-Hayter rescaling (port of rmsa.c, cold solve: the C warm start from the "
           "previous parameters converges to the same root within ~1e-10). Large-screening branch (k > 15): "
           "w56 = m5 l6 - l5 m6 (the jscatter-derived C code had l5 l6, which made S(q) jump by up to 3% at k = 15). "
           "C and port fixed 2026-12-13: gamma lacked the factor exp(k) (contact potential exp(-k) too small); now "
           "identical to SasView hayter_msa")


# ---- twoyukawa: one-Yukawa (Cummings-Smith / Liu-Chen-Chen) MSA, port of 2Y_OneYukawa.c ---------------------------
_N_A_GSL = 6.02214199e23  # GSL_CONST_NUM_AVOGADRO


def _y_sigma(s, Z, a, b, c, d):
    return -(a / 2.0 + b + c * np.exp(-Z)) / s + a * s**-3 + b * s**-2 + (c + d) / (s + Z)


def _y_tau(s, Z, a, b, c):
    return b * s**-2 + a * (s**-3 + s**-2) - c * Z * np.exp(-Z) / (s * (s + Z))


def _y_q(s, Z, a, b, c, d):
    return _y_sigma(s, Z, a, b, c, d) - np.exp(-s) * _y_tau(s, Z, a, b, c)


def _y_g(s, phi, Z, a, b, c, d):
    return s * _y_tau(s, Z, a, b, c) * np.exp(-s) / (1 - 12 * phi * _y_q(s, Z, a, b, c, d))


def _y_hq(q, Z, K, v):
    q = np.asarray(q, float)
    q0 = (np.exp(-2 * Z) * (v + (v * (-1 + Z) - 2 * K * Z) * np.exp(Z)) * (-(v * (1 + Z)) + (v + 2 * K * Z * (1 + Z))
          * np.exp(Z)) / K / Z**4) / 4.0  # fmt: skip
    qs = np.where(q == 0, 1.0, q)
    c, s = np.cos(qs), np.sin(qs)
    t1 = (1 - v / (2 * K * Z * np.exp(Z))) * ((1 - c) / qs**2 - 1 / (Z * Z + qs**2))
    t2 = (v * v * (qs * c - Z * s)) / (4 * K * Z * Z * qs * (Z * Z + qs**2))
    t3 = (qs * c + Z * s) / (qs * (Z * Z + qs**2))
    t4 = v / (Z * np.exp(Z)) - v * v / (4 * K * Z * Z * np.exp(2 * Z)) - K
    return np.where(q == 0, q0, v / Z * t1 - t2 + t3 * t4)


def _sinc_moments(x):
    """(J2, J3, J5) with J_n(x) = integral_0^1 r^n sin(xr)/(xr) dr, the hard-sphere part of the MSA c(q).

    The closed forms, e.g. J5 = ((x^2-6) 4x sin x - (x^4-12x^2+24) cos x + 24)/x^6, lose all digits for small x
    (J5 by 7e-15/x^6: 7e-3 at q sigma = 0.01); below x = 0.5 the series sum_k (-1)^k x^2k/((2k+1)! (n+2k+1)) is
    used instead (13 terms: < 1e-16 relative)."""
    x = np.asarray(x, float)
    small = np.abs(x) < 0.5
    xs = np.where(small, 1.0, x)
    s, c = np.sin(xs), np.cos(xs)
    closed = ((s - xs * c) / xs**3, (2 * xs * s - (xs * xs - 2) * c - 2) / xs**4,
              ((xs * xs - 6) * 4 * xs * s - (xs**4 - 12 * xs * xs + 24) * c + 24) / xs**6)  # fmt: skip
    x2 = np.where(small, x * x, 0.0)
    out = []
    for n, cf in zip((2, 3, 5), closed):
        term, ser = np.ones_like(x2), np.zeros_like(x2)
        for k in range(13):
            ser = ser + term / (n + 2 * k + 1)
            term = -term * x2 / ((2 * k + 2) * (2 * k + 3))
        out.append(np.where(small, ser, cf))
    return tuple(out)


def sq_one_yukawa_coeffs(q, Z, K, phi, a, b, c, d):
    """S(q) of SqOneYukawa (q in units of 1/sigma)."""
    q = np.asarray(q, float)
    v = 24 * phi * K * math.exp(Z) * _y_g(Z, phi, Z, a, b, c, d)
    a0 = a * a
    b0 = -12 * phi * ((a + b) ** 2 / 2 + a * c * math.exp(-Z))
    j2, j3, j5 = _sinc_moments(q)
    t1, t2, t3 = a0 * j2, b0 * j3, a0 * phi / 2 * j5
    pc = -24 * phi * (t1 + t2 + t3 + _y_hq(q, Z, K, v))
    return 1.0 / (1.0 - pc)


def _pair_correlation(phi, dq, sq):
    """g(r) from S(q) as PairCorrelation (2Y_PairCorrelation.c, Numerical Recipes four1 with isign = +1)."""
    N = sq.size
    data = np.arange(N) * (sq - 1)
    F = np.fft.ifft(data) * N  # sum x_j exp(+2 pi i j k / N)
    alpha = N * dq**3 / (24 * math.pi**2 * phi)
    dr = 2 * math.pi / (N * dq)
    k = np.arange(N)
    imag = np.where(2 * k == N, 0.0, np.where(2 * k < N, F.imag, -F.imag))
    imag[0] = 0.0
    gr = np.where(k == 0, 0.0, 1.0 + alpha / np.where(k == 0, 1, k) * imag)
    return dr, gr


def _y_solve(Z, K, phi):
    e = math.exp
    m11 = (3 * phi) / 2.0
    m13 = 6 * phi * e(-Z) * (2 + Z * (2 + Z) - 2 * e(Z)) / Z**2
    m23 = -12 * phi * e(-Z) * (-1 - Z + e(Z)) / Z
    m31 = -6 * phi * e(-Z) / Z**2 * (2 * (1 + Z) + e(Z) * (-2 + Z**2))
    m32 = -12 * phi * (-1 + Z + e(-Z)) / Z
    m33 = 6 * phi * e(-2 * Z) * (-1 + e(Z)) ** 2
    delta = (m23 * m31 - m13 * m32 + m11 * (-4 * m13 * m31 + (4 * m23 * m31) / 3.0 + (8 * m13 * m32) / 3.0 - m23 * m32) + m33
             + (4 * (-3 + m11) * m11 * m33) / 9.0)  # fmt: skip
    a1 = -(K * (m23 + (4 * m11 * (-3 * m13 + m23)) / 3.0) * e(Z))
    a2 = -(m13 * (m32 + 4 * m11 * Z)) + ((3 + 4 * m11) * (m33 + m23 * Z)) / 3.0
    a3 = -2 * phi / Z**2 * (6 * m23 * m32 - 24 * m11 * m33 + 2 * Z * ((3 + 4 * m11) * m33 - 3 * m13 * (m32 + 2 * m11 * Z))
                            + (3 + 4 * m11) * m23 * Z**2)  # fmt: skip
    b1 = -(K * ((-3 + 8 * m11) * m13 - 3 * m11 * m23) * e(Z)) / 3.0
    b2 = m13 * (m31 - Z + (8 * m11 * Z) / 3.0) - m11 * (m33 + m23 * Z)
    b3 = 2 * phi / Z**2 * (m13 * Z * (-6 * m31 + 3 * Z - 8 * m11 * Z) + 2 * m33 * (3 - 8 * m11 + 3 * m11 * Z)
                           + 3 * m23 * (2 * m31 + m11 * Z**2))  # fmt: skip
    c1 = -(K * e(Z) * (3 - 2 * m11) ** 2) / 9.0
    c2 = -((3 + 4 * m11) * m31) / 3.0 + m11 * m32 + Z + (4 * (-3 + m11) * m11 * Z) / 9.0
    c3 = (-2 * phi / Z**2 * (6 * (12 * m11 * m31 + 3 * m32 - 8 * m11 * m32) - 6 * ((3 + 4 * m11) * m31 - 3 * m11 * m32) * Z
                             + (3 - 2 * m11) ** 2 * Z**2)) / 3.0  # fmt: skip
    zeta = 24 * phi * (-6 * phi * Z * math.cosh(Z / 2.0) + (12 * phi + (-1 + phi) * Z**2) * math.sinh(Z / 2.0)) ** 2
    A0 = -(e(3 * Z) * K**2 * (-1 + phi) ** 2 * Z**3 / zeta)
    A1 = K * Z * e(Z) * (6 * phi * (2 + 4 * phi + (2 + phi) * Z) + e(Z) * ((-24 + Z * (18 + (-6 + Z) * Z)) * phi**2
                                                                       - 2 * phi * (6 + (-3 + Z) * Z**2) + Z**3)) / zeta  # fmt: skip
    A2 = -12 * K * phi * e(Z) * (-1 + phi) ** 2 * Z**3 / zeta
    A3 = 6 * phi * Z * e(-Z) * (-12 * phi * (1 + 2 * phi) * (-1 + e(Z)) + 6 * phi * Z * (3 * phi + (2 + phi) * e(Z))
                                + 6 * (-1 + phi) * phi * Z**2 + (-1 + phi) ** 2 * Z**3) / zeta  # fmt: skip
    A4 = -36 * e(-Z) * (-1 + phi) ** 2 * phi**2 * Z**3 / zeta
    roots = np.roots([A4, A3, A2, A1, A0])
    sols = [((a1 + a2 * x + a3 * x * x) / (delta * x), (b1 + b2 * x + b3 * x * x) / (delta * x),
             (c1 + c2 * x + c3 * x * x) / (delta * x), x) for x in roots.real[np.abs(roots.imag) < 1e-6]]  # fmt: skip
    if not sols:
        raise ValueError("one Yukawa: could not solve the equations for this set of parameters")
    if len(sols) == 1:
        return sols[0]
    n = 1 << 14
    dq = 1000.0 / (n - 1)
    qq = dq * np.arange(n)

    def core(sq):  # sum |g(r)| for 0 <= r < sigma
        dr, gr = _pair_correlation(phi, dq, sq)
        return float(np.sum(np.abs(gr[: int(math.floor(1.0 / dr))])))

    crit = [core(sq_one_yukawa_coeffs(qq, Z, K, phi, *s)) for s in sols]
    return sols[_select_root(crit, core(_sq_hs_py_reduced(qq, phi)), [abs(s[3]) for s in sols])]


_Y_TIE = 1.5  # g(r) criteria below 1.5 x that of the hard-sphere S(q) cannot be told apart (transform noise)


def _sq_hs_py_reduced(x, phi):
    """Percus-Yevick hard-sphere S(x), x = q sigma, with the J_n of the MSA S(q) (TY_SqHardSpherePY in 2Y_utility.c):
    the reference for the truncation noise of the g(r) criterion of the root selection."""
    alpha = (1 + 2 * phi) ** 2 / (1 - phi) ** 4
    beta = -6 * phi * (1 + phi / 2) ** 2 / (1 - phi) ** 4
    j2, j3, j5 = _sinc_moments(x)
    return 1.0 / (1.0 + 24 * phi * (alpha * j2 + beta * j3 + alpha * phi / 2 * j5))


def _select_root(crit, noise, size):
    """Index of the physical MSA root (C and port, 2026-12-23): the candidate with the smallest g(r) criterion
    (|g| inside the core, zero for the exact g(r)), except that among the candidates whose criterion is below
    _Y_TIE x that of the hard-sphere S(q) (noise of the transformed S(q), the same for all candidates near the
    hard-sphere solution) the one with the smallest size |d| (one Yukawa) or |d1| + |d2| (two Yukawa) is taken:
    the branch that ends in the hard-sphere solution (d = 0) for K -> 0. For small K the plain minimum picked a
    spurious root with large d about as often as not (e.g. phi = 0.3, lambda = 0.1, K = 1e-4: S(q) 4.5e-3 off the
    numerical OZ/MSA solution instead of < 1e-6); see sasfit_bugs.md."""
    best = int(np.argmin(crit))
    tied = [j for j, c in enumerate(crit) if c <= _Y_TIE * noise]
    if not tied:
        return best
    return min(tied, key=lambda j: size[j])


def one_yukawa_solve(Z, K, phi):
    """(a, b, c, d) of Y_SolveEquations (2Y_OneYukawa.c); raises ValueError without a real root.

    Use with sq_one_yukawa_coeffs(q sigma, Z, K, phi, a, b, c, d) (used by pysasfit.oz.oneYukawaWrapper)."""
    return _y_solve(Z, K, phi)


def one_yukawa_equations(Z, K, phi, a, b, c, d):
    """Residuals of the three linear and the nonlinear equation (Y_LinearEquation_1..3, Y_NonlinearEquation)."""
    e = math.exp(-Z)
    return (b - 12 * phi * (-a / 8.0 - b / 6.0 + d / Z**2 + c * (1 / Z**2 - e * (0.5 + (1 + Z) / Z**2))),
            1 - a - 12 * phi * (-a / 3.0 - b / 2.0 + d / Z + c * (1 / Z - (1 + Z) * e / Z)),
            K / e - Z * d * (1 - 12 * phi * _y_q(Z, Z, a, b, c, d)),
            c + d - 12 * phi * ((c + d) * _y_sigma(Z, Z, a, b, c, d) - c * e * _y_tau(Z, Z, a, b, c)))


def _yukawa_phi(R, phi, molarity):
    if molarity < 0:
        raise ValueError("molarity >= 0 required")
    if molarity > 0:
        return 4.0 / 3.0 * math.pi * R**3 * _N_A_GSL * molarity * 1e-24
    return abs(phi)


_Y1_CACHE = {}
_K_MIN = 1e-4  # |K| < K_MIN is set to +-K_MIN (C 2026-12-23, was 1e-3: two Yukawa with K2 -> 0 then differed from
# one Yukawa by 2 %, now 0.2 %; sasmodels uses 1e-4 too)


def _sq_one_yukawa(q, p, psi=None):
    """One-Yukawa MSA S(q): U(r)/kT = -K exp(-(r/sigma - 1)/lambda) sigma/r; phi = p[5] or from the molarity p[6]."""
    p = _p(p, 7)
    R, K, lam = p[0], p[1], p[2]
    if R < 0 or lam <= 0:
        raise ValueError("R >= 0 and lambda > 0 required")
    phi = _yukawa_phi(R, p[5], p[6])
    q = np.asarray(q, float)
    if phi == 0:
        return np.ones_like(q)
    Z = 1.0 / lam
    if abs(Z) < 0.001:
        Z = 0.001
    if abs(K) < _K_MIN:
        K = math.copysign(_K_MIN, K)  # C 2026-12-13: keeps the sign (was +0.001)
    key = (Z, K, phi)
    if key not in _Y1_CACHE:
        if len(_Y1_CACHE) > 64:
            _Y1_CACHE.clear()
        _Y1_CACHE[key] = _y_solve(Z, K, phi)
    return sq_one_yukawa_coeffs(q * R * 2.0, Z, K, phi, *_Y1_CACHE[key])


def _sq_two_yukawa_potential(r, p, psi=None):
    """The two-Yukawa pair potential U(r)/kT = -(K1 e^{-Z1(x-1)} + K2 e^{-Z2(x-1)})/x, x = r/(2R) (argument r, 1e42
    inside the hard core; C fixed 2026-12-13: the factor 1/x was missing)."""
    p = _p(p, 7)
    R, K1, l1, K2, l2 = p[:5]
    if R <= 0 or l1 <= 0 or l2 <= 0:
        raise ValueError("R > 0, lambda1 > 0 and lambda2 > 0 required")
    Z1, Z2 = 1.0 / l1, 1.0 / l2
    Z1 = 0.001 if abs(Z1) < 0.001 else Z1
    Z2 = 0.001 if abs(Z2) < 0.001 else Z2
    K1 = math.copysign(_K_MIN, K1) if abs(K1) < _K_MIN else K1
    K2 = math.copysign(_K_MIN, K2) if abs(K2) < _K_MIN else K2
    x = np.abs(np.asarray(r, float)) / (2 * R)
    xs = np.where(x < 1, 1.0, x)
    return np.where(x < 1, 1e42, (-K1 * np.exp(-Z1 * (xs - 1)) - K2 * np.exp(-Z2 * (xs - 1))) / xs)


_TY = "plugins/twoyukawa/sasfit_sq_"
_add("sq_one_yukawa", _sq_one_yukawa, ["R", "K", "lambda", "dummy", "dummy", "phi", "molarity"],
     {0: (5.0, 50.0, "log"), 1: (-2.0, 3.0, "lin"), 2: (0.2, 2.0, "log"), 5: (0.01, 0.3, "lin")}, rtol=1e-8,
     source=_TY + "one_yukawa.c", reentrant=True,
     notes="Like the C code: p[5] is the volume fraction, p[6] the molarity (used if > 0; the header listed only 6 "
           "parameters with p[5] = molarity). Roots of the quartic with numpy (C: cpoly), root selection by g(r) in the "
           "core; candidates within the transform noise of the hard-sphere S(q) are decided by the smallest |d| (the "
           "branch that ends in hard spheres for K -> 0; C and port 2026-12-23). |K| < 1e-4 is set to +-1e-4")
_add("sq_two_yukawa_potential", _sq_two_yukawa_potential, ["R", "K1", "lambda1", "K2", "lambda2", "phi", "molarity"],
     {0: (5.0, 50.0, "log"), 1: (-3.0, 6.0, "lin"), 2: (0.2, 2.0, "log"), 3: (-3.0, 3.0, "lin"), 4: (0.2, 2.0, "log")},
     source=_TY + "two_yukawa_potential.c", notes="argument: r (same length unit as R)")


# ---- twoyukawa: two-Yukawa MSA (Liu, Chen & Chen 2005), port of 2Y_TwoYukawa.c ----------------------------------------
# fmt: off
def _ty_reduce(Z1, Z2, K1, K2, phi):
    """TY_ReduceNonlinearSystem of 2Y_TwoYukawa.c (generated code, transpiled mechanically).

    2026-12-23: TY_A22 had -2*phi*TY_qc112*TY_qc122*(Z1 + Z2)*Z1^2 instead of -12*phi*... (C and port fixed): with
    it the polynomial missed the physical root for many parameters (fitted against TY_NonlinearEquation_1)."""
    exp, pow = math.exp, math.pow
    w = [0.0] * 23
    m11 = (3*phi)/2.
    m13 = 6*phi*exp(-Z1)*(2 + Z1*(2 + Z1) - 2*exp(Z1))*pow(Z1,-2)
    m14 = 6*phi*exp(-Z2)*(2 + Z2*(2 + Z2) - 2*exp(Z2))*pow(Z2,-2)
    m23 = -12*phi*exp(-Z1)*(-1 - Z1 + exp(Z1))*pow(Z1,-1)
    m24 = -12*phi*exp(-Z2)*(-1 - Z2 + exp(Z2))*pow(Z2,-1)
    m31 = -6*phi*exp(-Z1)*pow(Z1,-2)*(2*(1 + Z1) + exp(Z1)*(-2 + pow(Z1,2)))
    m32 = -12*phi*(-1 + Z1 + exp(-Z1))*pow(Z1,-1)
    m33 = 6*phi*exp(-2*Z1)*pow(-1 + exp(Z1),2)
    m34 = 12*phi*exp(-Z1 - Z2)*(Z2 - (Z1 + Z2)*exp(Z1) + Z1*exp(Z1 + Z2))*pow(Z1 + Z2,-1)
    m41 = -6*phi*exp(-Z2)*pow(Z2,-2)*(2*(1 + Z2) + exp(Z2)*(-2 + pow(Z2,2)))
    m42 = -12*phi*(-1 + Z2 + exp(-Z2))*pow(Z2,-1)
    m43 = 12*phi*exp(-Z1 - Z2)*(Z1 - (Z1 + Z2 - Z2*exp(Z1))*exp(Z2))*pow(Z1 + Z2,-1)
    m44 = 6*phi*exp(-2*Z2)*pow(-1 + exp(Z2),2)
    TY_q22 = m14*(-(m33*m42) + m23*(m32*m41 - m31*m42) + m32*m43 + (4*m11*(-3*m33*m41 + 2*m33*m42 + 3*m31*m43 - 2*m32*m43))/3.) + m13*(m34*m42 + m24*(-(m32*m41) + m31*m42) - m32*m44 + (4*m11*(3*m34*m41 - 2*m34*m42 - 3*m31*m44 + 2*m32*m44))/3.) + (3*m24* (m33*(3*m41 + 4*m11*m41 - 3*m11*m42) + (-3*m31 - 4*m11*m31 + 3*m11*m32)*m43) + 3*m23*(-3*m34*m41 - 4*m11*m34*m41 + 3*m11*m34*m42 + 3*m31*m44 + 4*m11*m31*m44 - 3*m11*m32*m44) - (m34*m43 - m33*m44)*pow(3 - 2*m11,2))/9.
    TY_qa12 = (K1*(3*m14*(m23*m42 - 4*m11*m43) - 3*m13*(m24*m42 - 4*m11*m44) + (3 + 4*m11)*(m24*m43 - m23*m44))*exp(Z1))/3.
    TY_qa21 = -(K2*(3*m14*(m23*m32 - 4*m11*m33) - 3*m13*(m24*m32 - 4*m11*m34) + (3 + 4*m11)*(m24*m33 - m23*m34))*exp(Z2))/3.
    TY_qa22 = m14*(-(m23*m42*Z1) + 4*m11*m43*Z1 - m33*(m42 + 4*m11*Z2) + m32*(m43 + m23*Z2)) + (3*m13*(m24*m42*Z1 - 4*m11*m44*Z1 + m34*(m42 + 4*m11*Z2) - m32*(m44 + m24*Z2)) + (3 + 4*m11)*(-(m24*m43*Z1) + m23*m44*Z1 - m34*(m43 + m23*Z2) + m33*(m44 + m24*Z2)))/3.
    TY_qa23 = 2*phi*pow(Z2,-2)*(m24*(2*(-3*m13*m42 + 3*m43 + 4*m11*m43)*Z1*pow(Z2,2) - m33*(Z1 + Z2)*(6*m42 + (3 + 4*m11)*pow(Z2,2)) + 3*m32*(Z1 + Z2)*(2*m43 + m13*pow(Z2,2))) + m23*(2*(3*m14*m42 - 3*m44 - 4*m11*m44)*Z1*pow(Z2,2) + m34*(Z1 + Z2)*(6*m42 + (3 + 4*m11)*pow(Z2,2)) - 3*m32*(Z1 + Z2)*(2*m44 + m14*pow(Z2,2))) + 2*(3*(m14*m33*m42 - m13*m34*m42 - m14*m32*m43 + m34*m43 + m13*m32*m44 - m33*m44)*Z2*(Z1 + Z2) + 2*m11*(6*(-(m14*m43) + m13*m44)*Z1*pow(Z2,2) + m34*(Z1 + Z2)*(2*m43*(-3 + Z2) - 3*m13*pow(Z2,2)) + m33*(Z1 + Z2)*(6*m44 - 2*m44*Z2 + 3*m14*pow(Z2,2)))))*pow(Z1 + Z2,-1)
    TY_qa32 = 2*phi*pow(Z1,-2)*(m24*((-3*m13*m42 + (3 + 4*m11)*m43)*(Z1 + Z2)*pow(Z1,2) - 2*m33*(3*m42*(Z1 + Z2) + (3 + 4*m11)*Z2*pow(Z1,2)) + 6*m32*(m43*(Z1 + Z2) + m13*Z2*pow(Z1,2))) + m23*((3*m14*m42 - (3 + 4*m11)*m44)*(Z1 + Z2)*pow(Z1,2) + m34*(6*m42*(Z1 + Z2) + 2*(3 + 4*m11)*Z2*pow(Z1,2)) - 6*m32*(m44*(Z1 + Z2) + m14*Z2*pow(Z1,2))) + 2*(3*(m14*m33*m42 - m13*m34*m42 - m14*m32*m43 + m34*m43 + m13*m32*m44 - m33*m44)*Z1*(Z1 + Z2) + 2*m11*(-3*(m14*m43 - m13*m44)*(Z1 + Z2)*pow(Z1,2) + 2*m34*(m43*(-3 + Z1)*(Z1 + Z2) - 3*m13*Z2*pow(Z1,2)) + m33*(-2*m44*(-3 + Z1)*(Z1 + Z2) + 6*m14*Z2*pow(Z1,2)))))*pow(Z1 + Z2,-1)
    TY_qb12 = (K1*(-3*m11*m24*m43 + m14*(-3*m23*m41 + (-3 + 8*m11)*m43) + 3*m11*m23*m44 + m13*(3*m24*m41 + 3*m44 - 8*m11*m44))*exp(Z1))/3.
    TY_qb21 = (K2*(-3*m13*m24*m31 + 3*m11*m24*m33 + m14*(3*m23*m31 + (3 - 8*m11)*m33) - 3*m13*m34 + 8*m11*m13*m34 - 3*m11*m23*m34)* exp(Z2))/3.
    TY_qb22 = m13*(m31*m44 - m24*m41*Z1 - m44*Z1 + (8*m11*m44*Z1)/3. + m24*m31*Z2 + m34*(-m41 + Z2 - (8*m11*Z2)/3.)) + m14*(m23*m41*Z1 + m43*Z1 - (8*m11*m43*Z1)/3. + m33*(m41 - Z2 + (8*m11*Z2)/3.) - m31*(m43 + m23*Z2)) + m11*(m24*m43*Z1 - m23*m44*Z1 + m34*(m43 + m23*Z2) - m33*(m44 + m24*Z2))
    TY_qb23 = 2*phi*(3*m14*m23*m31 - 3*m13*m24*m31 + 3*m14*m33 - 8*m11*m14*m33 + 3*m11*m24*m33 - 3*m13*m34 + 8*m11*m13*m34 - 3*m11*m23*m34 + 2*(3*m24*(m33*m41 - m31*m43) + m23*(-3*m34*m41 + 3*m31*m44) + (-3 + 8*m11)*(m34*m43 - m33*m44))* pow(Z2,-2) + 6*(-(m14*m33*m41) + m13*m34*m41 + m14*m31*m43 - m11*m34*m43 - m13*m31*m44 + m11*m33*m44)*pow(Z2,-1) + 2*(-3*m11*m24*m43 + m14*(-3*m23*m41 + (-3 + 8*m11)*m43) + 3*m11*m23*m44 + m13*(3*m24*m41 + 3*m44 - 8*m11*m44))*Z1* pow(Z1 + Z2,-1))
    TY_qb32 = 2*phi*pow(Z1,-2)*(6*(-(m34*(m23*m41 + m43)) + m24*(m33*m41 - m31*m43) + (m23*m31 + m33)*m44) + 6*(-(m14*m33*m41) + m13*m34*m41 + m14*m31*m43 - m13*m31*m44)*Z1 + 3*(m14*(2*m23*m31 + 2*m33 - m23*m41 - m43) + m13*(-2*m34 + m24*(-2*m31 + m41) + m44))*pow(Z1,2) + (m11*Z2*(16*m34*m43 - 16*m33*m44 - 6*m34*m43*Z1 + 6*m33*m44*Z1 + (6*m24*m33 - 3*m24*m43 + 8*m14*(-2*m33 + m43) + (8*m13 - 3*m23)*(2*m34 - m44))*pow(Z1,2)) + m11*Z1*(2*m34*m43*(8 - 3*Z1) + 2*m33*m44*(-8 + 3*Z1) + (8*m14*m43 - 3*m24*m43 - 8*m13*m44 + 3*m23*m44)*pow(Z1,2)))* pow(Z1 + Z2,-1) + 6*(-(m14*(m23*m31 + m33)) + m13*(m24*m31 + m34))*pow(Z1,3)*pow(Z1 + Z2,-1))
    TY_qc112 = -(K1*exp(Z1)*(9*m24*m41 - 9*m14*m42 + 3*m11*(-12*m14*m41 + 4*m24*m41 + 8*m14*m42 - 3*m24*m42) + m44*pow(3 - 2*m11,2)))/9.
    TY_qc121 = (K2*exp(Z2)*(9*m24*m31 - 9*m14*m32 + 3*m11*(-12*m14*m31 + 4*m24*m31 + 8*m14*m32 - 3*m24*m32) + m34*pow(3 - 2*m11,2)))/9.
    TY_qc122 = m14*(-4*m11*m41*Z1 - m42*Z1 + (8*m11*m42*Z1)/3. + m32*(-m41 + Z2 - (8*m11*Z2)/3.) + m31*(m42 + 4*m11*Z2)) + (3*m34*((3 + 4*m11)*m41 - 3*m11*m42) + 9*m11*m32*m44 + 9*m24*m41*Z1 + 12*m11*m24*m41*Z1 - 9*m11*m24*m42*Z1 + 9*m44*Z1 - 12*m11*m44*Z1 + 9*m11*m24*m32*Z2 - 3*(3 + 4*m11)*m31*(m44 + m24*Z2) - m34*Z2*pow(3 - 2*m11,2) + 4*m44*Z1*pow(m11,2))/9.
    TY_qc123 = (2*phi*pow(Z2,-2)*(9*(m34*(Z1 + Z2)*(2*m42 + Z2*(-2*m41 + Z2)) - m32*(Z1 + Z2)*(2*m44 + m14*Z2*(-2*m41 + Z2)) - 2*(m14*m42 - m44)*Z2*(-(Z1*Z2) + m31*(Z1 + Z2))) + 4*(-2*m44*Z1 + m34*(Z1 + Z2))*pow(m11,2)*pow(Z2,2) - 3*m24*(2*(3*m41 + 4*m11*m41 - 3*m11*m42)*Z1*pow(Z2,2) + 3*m32*(Z1 + Z2)*(2*m41 + m11*pow(Z2,2)) - m31*(Z1 + Z2)*(6*m42 + (3 + 4*m11)*pow(Z2,2))) - 6*m11*(-8*m32*m44*Z1 + m32*m44*(-8 + 3*Z1)*Z2 + (3*m32*m44 - 4*(m14*(m32 + 3*m41 - 2*m42) + m44)*Z1)*pow(Z2,2) + m34*(Z1 + Z2)*(8*m42 + 4*m41*(-3 + Z2) - 3*m42*Z2 + 2*pow(Z2,2)) + 2*m31*(Z1 + Z2)*(6*m44 - 2*m44*Z2 + 3*m14*pow(Z2,2)) - 4*m14*m32*pow(Z2,3)))*pow(Z1 + Z2,-1))/3.
    TY_qc132 = (-2*phi*pow(Z1,-2)*(9*((m14*m42 - m44)*(2*m31 - Z1)*Z1*(Z1 + Z2) - 2*m34*(m42*(Z1 + Z2) - Z1*(-(Z1*Z2) + m41*(Z1 + Z2))) + 2*m32*(m44*(Z1 + Z2) - m14*Z1*(-(Z1*Z2) + m41*(Z1 + Z2)))) + 4*(-2*m34*Z2 + m44*(Z1 + Z2))*pow(m11,2)*pow(Z1,2) + 3*m24*(((3 + 4*m11)*m41 - 3*m11*m42)*(Z1 + Z2)*pow(Z1,2) + 6*m32*(m41*(Z1 + Z2) + m11*Z2*pow(Z1,2)) - 2*m31*(3*m42*(Z1 + Z2) + (3 + 4*m11)*Z2*pow(Z1,2))) + 6*m11*(Z1*(-8*m32*m44 + m34*(m42*(8 - 3*Z1) + 4*m41*(-3 + Z1)) - 4*m31*m44*(-3 + Z1) + 3*m32*m44*Z1 - 2*(3*m14*m41 - 2*m14*m42 + m44)*pow(Z1,2)) + Z2*(4*(3*m31 - 2*m32)*m44 + Z1*(-4*m31*m44 + 3*m32*m44 - 2*(m14*(-6*m31 + 4*m32 + 3*m41 - 2*m42) + m44)*Z1) + m34*(m42*(8 - 3*Z1) + 4*m41*(-3 + Z1) + 4*pow(Z1,2)))))*pow(Z1 + Z2,-1))/3.
    TY_qc212 = (K1*exp(Z1)*(9*m23*m41 - 9*m13*m42 + 3*m11*(-12*m13*m41 + 4*m23*m41 + 8*m13*m42 - 3*m23*m42) + m43*pow(3 - 2*m11,2)))/9.
    TY_qc221 = -(K2*exp(Z2)*(9*m23*m31 - 9*m13*m32 + 3*m11*(-12*m13*m31 + 4*m23*m31 + 8*m13*m32 - 3*m23*m32) + m33*pow(3 - 2*m11,2)))/9.
    TY_qc222 = m13*(4*m11*m41*Z1 + m42*Z1 - (8*m11*m42*Z1)/3. + m32*(m41 - Z2 + (8*m11*Z2)/3.) - m31*(m42 + 4*m11*Z2)) + (9*m31*m43 - 9*(m23*m41 + m43)*Z1 + 9*m23*m31*Z2 + 3*m11* ((-4*m23*m41 + 3*m23*m42 + 4*m43)*Z1 + 4*m31*(m43 + m23*Z2) - 3*m32*(m43 + m23*Z2)) + m33*(-3*(3 + 4*m11)*m41 + 9*m11*m42 + Z2*pow(3 - 2*m11,2)) - 4*m43*Z1*pow(m11,2))/9.
    TY_qc223 = (2*phi*pow(Z2,-2)*(9*(-(m33*(Z1 + Z2)*(2*m42 + Z2*(-2*m41 + Z2))) + m32*(Z1 + Z2)*(2*m43 + m13*Z2*(-2*m41 + Z2)) + 2*(m13*m42 - m43)*Z2*(-(Z1*Z2) + m31*(Z1 + Z2))) - 4*(-2*m43*Z1 + m33*(Z1 + Z2))*pow(m11,2)*pow(Z2,2) + 3*m23*(2*(3*m41 + 4*m11*m41 - 3*m11*m42)*Z1*pow(Z2,2) + 3*m32*(Z1 + Z2)*(2*m41 + m11*pow(Z2,2)) - m31*(Z1 + Z2)*(6*m42 + (3 + 4*m11)*pow(Z2,2))) + 6*m11*(-8*m32*m43*Z1 + m32*m43*(-8 + 3*Z1)*Z2 + (3*m32*m43 - 4*(m13*(m32 + 3*m41 - 2*m42) + m43)*Z1)*pow(Z2,2) + m33*(Z1 + Z2)*(8*m42 + 4*m41*(-3 + Z2) - 3*m42*Z2 + 2*pow(Z2,2)) + 2*m31*(Z1 + Z2)*(6*m43 - 2*m43*Z2 + 3*m13*pow(Z2,2)) - 4*m13*m32*pow(Z2,3)))*pow(Z1 + Z2,-1))/3.
    TY_qc232 = (2*phi*pow(Z1,-2)*(9*((m13*m42 - m43)*(2*m31 - Z1)*Z1*(Z1 + Z2) - 2*m33*(m42*(Z1 + Z2) - Z1*(-(Z1*Z2) + m41*(Z1 + Z2))) + 2*m32*(m43*(Z1 + Z2) - m13*Z1*(-(Z1*Z2) + m41*(Z1 + Z2)))) + 4*(-2*m33*Z2 + m43*(Z1 + Z2))*pow(m11,2)*pow(Z1,2) + 3*m23*(((3 + 4*m11)*m41 - 3*m11*m42)*(Z1 + Z2)*pow(Z1,2) + 6*m32*(m41*(Z1 + Z2) + m11*Z2*pow(Z1,2)) - 2*m31*(3*m42*(Z1 + Z2) + (3 + 4*m11)*Z2*pow(Z1,2))) + 6*m11*(Z1*(-8*m32*m43 + m33*(m42*(8 - 3*Z1) + 4*m41*(-3 + Z1)) - 4*m31*m43*(-3 + Z1) + 3*m32*m43*Z1 - 2*(3*m13*m41 - 2*m13*m42 + m43)*pow(Z1,2)) + Z2*(4*(3*m31 - 2*m32)*m43 + Z1*(-4*m31*m43 + 3*m32*m43 - 2*(m13*(-6*m31 + 4*m32 + 3*m41 - 2*m42) + m43)*Z1) + m33*(m42*(8 - 3*Z1) + 4*m41*(-3 + Z1) + 4*pow(Z1,2)))))*pow(Z1 + Z2,-1))/3.
    TY_A12 = 6*phi*TY_qc112*exp(-2*Z1 - Z2)*pow(TY_q22,-2)*pow(Z1,-3)*(2*TY_qc212*exp(Z1)*(-Z2 + (Z1 + Z2)*exp(Z1))*pow(Z1,2) + exp(Z2)*(exp(2*Z1)*(Z1*(2*TY_qb12*(-1 + Z1)*(Z1 + Z2) - Z1*(2*TY_qc212*Z1 + TY_qc112*(Z1 + Z2))) + TY_qa12*(Z1 + Z2)*(-2 + pow(Z1,2))) - TY_qc112*(Z1 + Z2)*pow(Z1,2) + 2*(Z1 + Z2)*exp(Z1)*(TY_qa12 + (TY_qa12 + TY_qb12)*Z1 + TY_qc112*pow(Z1,2))))*pow(Z1 + Z2,-1)
    TY_A21 = 6*phi*exp(-2*Z1 - Z2)*pow(TY_q22,-2)*pow(Z1,-3)*(2*(TY_qc121*TY_qc212 + TY_qc112*TY_qc221)*exp(Z1)*(-Z2 + (Z1 + Z2)*exp(Z1))*pow(Z1,2) + exp(Z2)*(2*(TY_qa12*TY_qc121 + TY_qa21*TY_qc112*(1 + Z1) + Z1*(TY_qb21*TY_qc112 + TY_qc121*(TY_qa12 + TY_qb12 + 2*TY_qc112*Z1)))*(Z1 + Z2)*exp(Z1) + exp(2*Z1)*(2*Z1*(TY_qb21*TY_qc112*(-1 + Z1)*(Z1 + Z2) + TY_qb12*TY_qc121*(-1 + Z1)*(Z1 + Z2) - Z1*(TY_qc121*TY_qc212*Z1 + TY_qc112*(TY_qc121 + TY_qc221)*Z1 + TY_qc112*TY_qc121*Z2)) + TY_qa21*TY_qc112*(Z1 + Z2)*(-2 + pow(Z1,2)) + TY_qa12*TY_qc121*(Z1 + Z2)*(-2 + pow(Z1,2))) - 2*TY_qc112*TY_qc121*(Z1 + Z2)*pow(Z1,2)))*pow(Z1 + Z2,-1)
    TY_A22 = exp(-2*Z1 - Z2)*pow(TY_q22,-2)*pow(Z1,-3)*(12*phi*(TY_qc122*TY_qc212 + TY_qc112*TY_qc222)*exp(Z1)*(-Z2 + (Z1 + Z2)*exp(Z1))*pow(Z1,2) + exp(Z2)*(12*phi*(TY_qa12*TY_qc122 + TY_qa22*TY_qc112*(1 + Z1) + Z1*(TY_qb22*TY_qc112 + TY_qc122*(TY_qa12 + TY_qb12 + 2*TY_qc112*Z1)))*(Z1 + Z2)*exp(Z1) - 12*phi*TY_qc112*TY_qc122*(Z1 + Z2)*pow(Z1,2) + exp(2*Z1)* (6*phi*(2*Z1*(TY_qb22*TY_qc112*(-1 + Z1)*(Z1 + Z2) + TY_qb12*TY_qc122*(-1 + Z1)*(Z1 + Z2) - Z1*(TY_qc122*TY_qc212*Z1 + TY_qc112*(TY_qc122 + TY_qc222)*Z1 + TY_qc112*TY_qc122*Z2)) + TY_qa22*TY_qc112*(Z1 + Z2)*(-2 + pow(Z1,2)) + TY_qa12*TY_qc122*(Z1 + Z2)*(-2 + pow(Z1,2))) + TY_q22*TY_qc112*(Z1 + Z2)*pow(Z1,3))))*pow(Z1 + Z2,-1)
    TY_A23 = 6*phi*exp(-2*Z1 - Z2)*pow(TY_q22,-2)*pow(Z1,-3)*(2*(TY_qc123*TY_qc212 + TY_qc112*TY_qc223)*exp(Z1)*(-Z2 + (Z1 + Z2)*exp(Z1))*pow(Z1,2) + exp(Z2)*(2*(TY_qa12*TY_qc123 + TY_qa23*TY_qc112*(1 + Z1) + Z1*(TY_qb23*TY_qc112 + TY_qc123*(TY_qa12 + TY_qb12 + 2*TY_qc112*Z1)))*(Z1 + Z2)*exp(Z1) + exp(2*Z1)*(2*Z1*(TY_qb23*TY_qc112*(-1 + Z1)*(Z1 + Z2) + TY_qb12*TY_qc123*(-1 + Z1)*(Z1 + Z2) - Z1*((TY_q22*TY_qc112 + TY_qc123*(TY_qc112 + TY_qc212) + TY_qc112*TY_qc223)*Z1 + TY_qc112*TY_qc123*Z2)) + TY_qa23*TY_qc112*(Z1 + Z2)*(-2 + pow(Z1,2)) + TY_qa12*TY_qc123*(Z1 + Z2)*(-2 + pow(Z1,2))) - 2*TY_qc112*TY_qc123*(Z1 + Z2)*pow(Z1,2)))*pow(Z1 + Z2,-1)
    TY_A32 = exp(-2*Z1 - Z2)*pow(TY_q22,-2)*pow(Z1,-3)*(12*phi*(TY_qa23*TY_qc121 + TY_qa22*TY_qc122 + TY_qa21*TY_qc123 + TY_qa12*TY_qc132 + TY_qa32*TY_qc112*(1 + Z1) + Z1*(TY_qb32*TY_qc112 + (TY_qa23 + TY_qb23)*TY_qc121 + (TY_qa21 + TY_qb21)*TY_qc123 + (TY_qa12 + TY_qb12)*TY_qc132 + TY_q22*TY_qc112*Z1 + 2*(TY_qc121*TY_qc123 + TY_qc112*TY_qc132)*Z1 + TY_qc122*(TY_qa22 + TY_qb22 + TY_qc122*Z1)))*(Z1 + Z2)*exp(Z1 + Z2) - 12*phi*(TY_qc132*TY_qc212 + TY_qc123*TY_qc221 + TY_qc122*TY_qc222 + TY_qc121*TY_qc223 + TY_qc112*TY_qc232)*Z2*exp(Z1)*pow(Z1,2) + 12*phi*((TY_q22 + TY_qc132)*TY_qc212 + TY_qc123*TY_qc221 + TY_qc122*TY_qc222 + TY_qc121*TY_qc223 + TY_qc112*TY_qc232)*(Z1 + Z2)*exp(2*Z1)*pow(Z1,2) - 6*phi*(Z1 + Z2)*exp(Z2)*(2*TY_qc121*TY_qc123 + 2*TY_qc112*TY_qc132 + pow(TY_qc122,2))*pow(Z1,2) + exp(2*Z1 + Z2)*(TY_q22*(6*phi*(2*Z1*(TY_qb12*(-1 + Z1)*(Z1 + Z2) - Z1*((TY_qc112 + TY_qc121 + TY_qc212)*Z1 + TY_qc112*Z2)) + TY_qa12*(Z1 + Z2)*(-2 + pow(Z1,2))) + TY_qc122*(Z1 + Z2)*pow(Z1,3)) + 6*phi*(-2*TY_qa22*TY_qc122*Z1 - 2*TY_qa21*TY_qc123*Z1 - 2*TY_qa12*TY_qc132*Z1 + TY_qa32*TY_qc112*(Z1 + Z2)*(-2 + pow(Z1,2)) + TY_qa23*TY_qc121*(Z1 + Z2)*(-2 + pow(Z1,2)) - 2*TY_qb32*TY_qc112*pow(Z1,2) - 2*TY_qb23*TY_qc121*pow(Z1,2) - 2*TY_qb22*TY_qc122*pow(Z1,2) - 2*TY_qb21*TY_qc123*pow(Z1,2) - 2*TY_qb12*TY_qc132*pow(Z1,2) + Z2*(-2*(TY_qa22*TY_qc122 + TY_qa21*TY_qc123 + TY_qa12*TY_qc132) - 2*(TY_qb32*TY_qc112 + TY_qb23*TY_qc121 + TY_qb22*TY_qc122 + TY_qb21*TY_qc123 + TY_qb12*TY_qc132)*Z1 + (2*TY_qb32*TY_qc112 + 2*TY_qb23*TY_qc121 + (TY_qa22 + 2*TY_qb22 - TY_qc122)*TY_qc122 + (TY_qa21 + 2*TY_qb21 - 2*TY_qc121)*TY_qc123 + (TY_qa12 + 2*TY_qb12 - 2*TY_qc112)*TY_qc132)*pow(Z1,2)) + 2*TY_qb32*TY_qc112*pow(Z1,3) + 2*TY_qb23*TY_qc121*pow(Z1,3) + TY_qa22*TY_qc122*pow(Z1,3) + 2*TY_qb22*TY_qc122*pow(Z1,3) + TY_qa21*TY_qc123*pow(Z1,3) + 2*TY_qb21*TY_qc123*pow(Z1,3) - 2*TY_qc121*TY_qc123*pow(Z1,3) + TY_qa12*TY_qc132*pow(Z1,3) + 2*TY_qb12*TY_qc132*pow(Z1,3) - 2*TY_qc112*TY_qc132*pow(Z1,3) - 2*TY_qc132*TY_qc212*pow(Z1,3) - 2*TY_qc123*TY_qc221*pow(Z1,3) - 2*TY_qc122*TY_qc222*pow(Z1,3) - 2*TY_qc121*TY_qc223*pow(Z1,3) - 2*TY_qc112*TY_qc232*pow(Z1,3) - pow(TY_qc122,2)*pow(Z1,3))))*pow(Z1 + Z2,-1)
    TY_A41 = 6*phi*exp(-2*Z1 - Z2)*pow(TY_q22,-2)*pow(Z1,-3)*(2*exp(Z1)* ((-(TY_qc132*TY_qc221) - TY_qc121*TY_qc232)*Z2 + ((TY_q22 + TY_qc132)*TY_qc221 + TY_qc121*TY_qc232)*(Z1 + Z2)*exp(Z1))*pow(Z1,2) + exp(Z2)*(2*(TY_qa21*TY_qc132 + TY_qa32*TY_qc121*(1 + Z1) + Z1*(TY_qb32*TY_qc121 + (TY_qa21 + TY_qb21)*TY_qc132 + TY_qc121*(TY_q22 + 2*TY_qc132)*Z1))*(Z1 + Z2)* exp(Z1) - 2*TY_qc121*TY_qc132*(Z1 + Z2)*pow(Z1,2) + exp(2*Z1)*(Z2*(-2*(TY_qa32*TY_qc121 + TY_qa21*(TY_q22 + TY_qc132)) - 2*(TY_qb32*TY_qc121 + TY_qb21*(TY_q22 + TY_qc132))*Z1 + (TY_q22*(TY_qa21 + 2*TY_qb21 - 2*TY_qc121) + TY_qc121*(TY_qa32 + 2*TY_qb32 - 2*TY_qc132) + (TY_qa21 + 2*TY_qb21)*TY_qc132)*pow(Z1,2)) + Z1*(-2*(TY_qa32*TY_qc121 + TY_qa21*(TY_q22 + TY_qc132)) - 2*(TY_qb32*TY_qc121 + TY_qb21*(TY_q22 + TY_qc132))*Z1 + (TY_qa32*TY_qc121 + 2*TY_qb32*TY_qc121 + TY_qa21*TY_qc132 + 2*TY_qb21*TY_qc132 - 2*TY_qc121*TY_qc132 + TY_q22*(TY_qa21 + 2*TY_qb21 - 2*TY_qc121 - 2*TY_qc221) - 2*TY_qc132*TY_qc221 - 2*TY_qc121*TY_qc232)*pow(Z1,2)))))*pow(Z1 + Z2,-1)
    TY_A42 = exp(-2*Z1 - Z2)*pow(TY_q22,-2)*pow(Z1,-3)*(12*phi*(TY_qa22*TY_qc132 + TY_qa32*TY_qc122*(1 + Z1) + Z1*(TY_qb32*TY_qc122 + (TY_qa22 + TY_qb22)*TY_qc132 + TY_qc122*(TY_q22 + 2*TY_qc132)*Z1))*(Z1 + Z2)*exp(Z1 + Z2) - 12*phi*(TY_qc132*TY_qc222 + TY_qc122*TY_qc232)*Z2*exp(Z1)*pow(Z1,2) + 12*phi*((TY_q22 + TY_qc132)*TY_qc222 + TY_qc122*TY_qc232)*(Z1 + Z2)*exp(2*Z1)*pow(Z1,2) - 12*phi*TY_qc122*TY_qc132*(Z1 + Z2)*exp(Z2)*pow(Z1,2) + exp(2*Z1 + Z2)*(6*phi*(2*Z1*(TY_qb32*TY_qc122*(-1 + Z1)*(Z1 + Z2) + TY_qb22*TY_qc132*(-1 + Z1)*(Z1 + Z2) - Z1*(TY_qc132*TY_qc222*Z1 + TY_qc122*(TY_qc132 + TY_qc232)*Z1 + TY_qc122*TY_qc132*Z2)) + TY_qa32*TY_qc122*(Z1 + Z2)*(-2 + pow(Z1,2)) + TY_qa22*TY_qc132*(Z1 + Z2)*(-2 + pow(Z1,2))) + (Z1 + Z2)*pow(TY_q22,2)*pow(Z1,3) + TY_q22*(6*phi*(2*Z1*(TY_qb22*(-1 + Z1)*(Z1 + Z2) - Z1*((TY_qc122 + TY_qc222)*Z1 + TY_qc122*Z2)) + TY_qa22*(Z1 + Z2)*(-2 + pow(Z1,2))) + TY_qc132*(Z1 + Z2)*pow(Z1,3))))*pow(Z1 + Z2,-1)
    TY_A43 = -6*phi*exp(-2*Z1 - Z2)*pow(TY_q22,-2)*pow(Z1,-3)*(2*exp(Z1)* ((TY_qc132*TY_qc223 + TY_qc123*TY_qc232)*Z2 - ((TY_q22 + TY_qc132)*TY_qc223 + TY_qc123*TY_qc232)*(Z1 + Z2)*exp(Z1))*pow(Z1,2) + exp(Z2)*(-2*(TY_qa23*TY_qc132 + TY_qa32*TY_qc123*(1 + Z1) + Z1*(TY_qb32*TY_qc123 + (TY_qa23 + TY_qb23)*TY_qc132 + TY_qc123*(TY_q22 + 2*TY_qc132)*Z1))*(Z1 + Z2)* exp(Z1) + 2*TY_qc123*TY_qc132*(Z1 + Z2)*pow(Z1,2) + exp(2*Z1)*(Z2*(2*TY_qa32*TY_qc123 + 2*TY_qa23*(TY_q22 + TY_qc132) + 2*(TY_qb32*TY_qc123 + TY_qb23*(TY_q22 + TY_qc132))*Z1 - (TY_q22*(TY_qa23 + 2*TY_qb23 - 2*TY_qc123) + TY_qc123*(TY_qa32 + 2*TY_qb32 - 2*TY_qc132) + (TY_qa23 + 2*TY_qb23)*TY_qc132)*pow(Z1,2)) + Z1*(2*TY_qa32*TY_qc123 + 2*TY_qa23*(TY_q22 + TY_qc132) + 2*(TY_qb32*TY_qc123 + TY_qb23*(TY_q22 + TY_qc132))*Z1 + (-(TY_qa32*TY_qc123) - (TY_qa23 + 2*TY_qb23)*TY_qc132 + TY_q22*(-TY_qa23 + 2*(-TY_qb23 + TY_qc123 + TY_qc132 + TY_qc223)) + 2*(-(TY_qb32*TY_qc123) + TY_qc132*(TY_qc123 + TY_qc223) + TY_qc123*TY_qc232) + 2*pow(TY_q22,2))*pow(Z1,2)))))*pow(Z1 + Z2,-1)
    TY_A52 = -6*phi*exp(-2*Z1 - Z2)*pow(TY_q22,-2)*pow(Z1,-3)*(2*TY_qc232*exp(Z1)*(TY_qc132*Z2 - (TY_q22 + TY_qc132)*(Z1 + Z2)*exp(Z1))*pow(Z1,2) + exp(Z2)*((TY_q22 + TY_qc132)*exp(2*Z1)*(Z1*(-2*TY_qb32*(-1 + Z1)*(Z1 + Z2) + Z1*((TY_q22 + TY_qc132 + 2*TY_qc232)*Z1 + (TY_q22 + TY_qc132)*Z2)) - TY_qa32*(Z1 + Z2)*(-2 + pow(Z1,2))) + (Z1 + Z2)*pow(TY_qc132,2)*pow(Z1,2) - 2*TY_qc132*(Z1 + Z2)*exp(Z1)*(TY_qa32 + (TY_qa32 + TY_qb32)*Z1 + (TY_q22 + TY_qc132)*pow(Z1,2))))*pow(Z1 + Z2,-1)
    TY_B12 = 6*phi*exp(-Z1 - 2*Z2)*pow(TY_q22,-2)*pow(Z2,-3)*(-2*TY_qc212*TY_qc221*(Z1 + Z2)*exp(Z1)*pow(Z2,2) + 2*exp(Z2)*((Z1 + Z2)*(TY_qa12*TY_qc221 + TY_qa21*TY_qc212*(1 + Z2) + Z2*(TY_qb21*TY_qc212 + TY_qc221*(TY_qa12 + TY_qb12 + 2*TY_qc212*Z2)))*exp(Z1) + (-(TY_qc121*TY_qc212) - TY_qc112*TY_qc221)*Z1*pow(Z2,2)) + exp(2*Z2)*(exp(Z1)*(2*Z2*(TY_qb21*TY_qc212*(-1 + Z2)*(Z1 + Z2) + TY_qb12*TY_qc221*(-1 + Z2)*(Z1 + Z2) - Z2*(TY_qc212*TY_qc221*Z1 + TY_qc112*TY_qc221*Z2 + TY_qc212*(TY_qc121 + TY_qc221)*Z2)) + TY_qa21*TY_qc212*(Z1 + Z2)*(-2 + pow(Z2,2)) + TY_qa12*TY_qc221*(Z1 + Z2)*(-2 + pow(Z2,2))) + 2*(TY_qc121*TY_qc212 + TY_qc112*TY_qc221)*(Z1 + Z2)*pow(Z2,2)))*pow(Z1 + Z2,-1)
    TY_B14 = 6*phi*exp(-Z1 - 2*Z2)*pow(TY_q22,-2)*pow(Z2,-3)*(-2*TY_qc212*TY_qc223*(Z1 + Z2)*exp(Z1)*pow(Z2,2) + 2*exp(Z2)*((Z1 + Z2)*(TY_qa12*TY_qc223 + TY_qa23*TY_qc212*(1 + Z2) + Z2*(TY_qb23*TY_qc212 + (TY_qa12 + TY_qb12)*TY_qc223 + TY_qc212*(TY_q22 + 2*TY_qc223)*Z2))* exp(Z1) + (-(TY_qc123*TY_qc212) - TY_qc112*TY_qc223)*Z1*pow(Z2,2)) + exp(2*Z2)*(2*(TY_qc123*TY_qc212 + TY_qc112*(TY_q22 + TY_qc223))*(Z1 + Z2)*pow(Z2,2) + exp(Z1)*(-2*(TY_qa23*TY_qc212 + TY_qa12*(TY_q22 + TY_qc223))*Z1 - 2*(TY_qa23*TY_qc212 + TY_qa12*(TY_q22 + TY_qc223) + (TY_qb23*TY_qc212 + TY_qb12*(TY_q22 + TY_qc223))*Z1)*Z2 + (-2*(TY_qb23*TY_qc212 + TY_qb12*(TY_q22 + TY_qc223)) + (TY_q22*(TY_qa12 + 2*TY_qb12 - 2*TY_qc212) + TY_qc212*(TY_qa23 + 2*TY_qb23 - 2*TY_qc223) + (TY_qa12 + 2*TY_qb12)*TY_qc223)*Z1)*pow(Z2,2) + (TY_q22*(TY_qa12 + 2*TY_qb12 - 2*TY_qc112 - 2*TY_qc212) + TY_qc212*(TY_qa23 + 2*TY_qb23 - 2*TY_qc123 - 2*TY_qc223) + (TY_qa12 + 2*TY_qb12 - 2*TY_qc112)*TY_qc223)* pow(Z2,3))))*pow(Z1 + Z2,-1)
    TY_B21 = 6*phi*TY_qc221*exp(-Z1 - 2*Z2)*pow(TY_q22,-2)*pow(Z2,-3)*(-(TY_qc221*(Z1 + Z2)*exp(Z1)*pow(Z2,2)) + exp(2*Z2)*(exp(Z1)*(Z2*(2*TY_qb21*(-1 + Z2)*(Z1 + Z2) - Z2*(2*TY_qc121*Z2 + TY_qc221*(Z1 + Z2))) + TY_qa21*(Z1 + Z2)*(-2 + pow(Z2,2))) + 2*TY_qc121*(Z1 + Z2)*pow(Z2,2)) + 2*exp(Z2)*(-(TY_qc121*Z1*pow(Z2,2)) + (Z1 + Z2)*exp(Z1)*(TY_qa21 + (TY_qa21 + TY_qb21)*Z2 + TY_qc221*pow(Z2,2))) )*pow(Z1 + Z2,-1)
    TY_B22 = exp(-Z1 - 2*Z2)*pow(TY_q22,-2)*pow(Z2,-3)*(-12*phi*TY_qc221*TY_qc222*(Z1 + Z2)*exp(Z1)*pow(Z2,2) + 12*phi*exp(Z2)*((Z1 + Z2)*(TY_qa21*TY_qc222 + TY_qa22*TY_qc221*(1 + Z2) + Z2*(TY_qb22*TY_qc221 + TY_qc222*(TY_qa21 + TY_qb21 + 2*TY_qc221*Z2)))*exp(Z1) + (-(TY_qc122*TY_qc221) - TY_qc121*TY_qc222)*Z1*pow(Z2,2)) + exp(2*Z2)*(12*phi*(TY_qc122*TY_qc221 + TY_qc121*TY_qc222)*(Z1 + Z2)*pow(Z2,2) + exp(Z1)*(6*phi*(2*Z2*(TY_qb22*TY_qc221*(-1 + Z2)*(Z1 + Z2) + TY_qb21*TY_qc222*(-1 + Z2)*(Z1 + Z2) - Z2*(TY_qc221*TY_qc222*Z1 + TY_qc121*TY_qc222*Z2 + TY_qc221*(TY_qc122 + TY_qc222)*Z2)) + TY_qa22*TY_qc221*(Z1 + Z2)*(-2 + pow(Z2,2)) + TY_qa21*TY_qc222*(Z1 + Z2)*(-2 + pow(Z2,2))) + TY_q22*TY_qc221*(Z1 + Z2)*pow(Z2,3))))*pow(Z1 + Z2,-1)
    TY_B23 = exp(-Z1 - 2*Z2)*pow(TY_q22,-2)*pow(Z2,-3)*(-6*phi*(Z1 + Z2)*exp(Z1)*(2*TY_qc221*TY_qc223 + 2*TY_qc212*TY_qc232 + pow(TY_qc222,2))*pow(Z2,2) + 12*phi*exp(Z2)*((Z1 + Z2)*exp(Z1)*(TY_qa23*TY_qc221 + TY_qa22*TY_qc222 + TY_qa21*TY_qc223 + TY_qa12*TY_qc232 + TY_qa32*TY_qc212*(1 + Z2) + Z2*(TY_qb32*TY_qc212 + (TY_qa23 + TY_qb23)*TY_qc221 + (TY_qa22 + TY_qb22)*TY_qc222 + (TY_qa21 + TY_qb21)*TY_qc223 + (TY_qa12 + TY_qb12)*TY_qc232 + Z2*(TY_q22*TY_qc221 + 2*TY_qc221*TY_qc223 + 2*TY_qc212*TY_qc232 + pow(TY_qc222,2)))) + (-(TY_qc132*TY_qc212) - TY_qc123*TY_qc221 - TY_qc122*TY_qc222 - TY_qc121*TY_qc223 - TY_qc112*TY_qc232)*Z1*pow(Z2,2)) + exp(2*Z2)*(12*phi*(TY_qc132*TY_qc212 + TY_qc123*TY_qc221 + TY_qc122*TY_qc222 + TY_qc121*(TY_q22 + TY_qc223) + TY_qc112*TY_qc232)*(Z1 + Z2)*pow(Z2,2) + exp(Z1)*(TY_q22*TY_qc222*(Z1 + Z2)*pow(Z2,3) - 6*phi* (2*(TY_qa32*TY_qc212 + TY_qa23*TY_qc221 + TY_qa22*TY_qc222 + TY_qa21*(TY_q22 + TY_qc223) + TY_qa12*TY_qc232)*Z1 + 2*(TY_qa32*TY_qc212 + TY_qa23*TY_qc221 + TY_qa22*TY_qc222 + TY_qa21*(TY_q22 + TY_qc223) + TY_qa12*TY_qc232 + (TY_qb32*TY_qc212 + TY_qb23*TY_qc221 + TY_qb22*TY_qc222 + TY_qb21*(TY_q22 + TY_qc223) + TY_qb12*TY_qc232)*Z1)*Z2 - (-2*(TY_qb32*TY_qc212 + TY_qb23*TY_qc221 + TY_qb22*TY_qc222 + TY_qb21*(TY_q22 + TY_qc223) + TY_qb12*TY_qc232) + (TY_q22*(TY_qa21 + 2*TY_qb21 - 2*TY_qc221) + (TY_qa22 + 2*TY_qb22 - TY_qc222)*TY_qc222 + TY_qc221*(TY_qa23 + 2*TY_qb23 - 2*TY_qc223) + TY_qa21*TY_qc223 + 2*TY_qb21*TY_qc223 + TY_qc212*(TY_qa32 + 2*TY_qb32 - 2*TY_qc232) + TY_qa12*TY_qc232 + 2*TY_qb12*TY_qc232)*Z1)*pow(Z2,2) - (TY_q22*(TY_qa21 + 2*TY_qb21 - 2*TY_qc121 - 2*TY_qc212 - 2*TY_qc221) + (TY_qa22 + 2*TY_qb22 - 2*TY_qc122 - TY_qc222)*TY_qc222 + TY_qc221*(TY_qa23 + 2*TY_qb23 - 2*TY_qc123 - 2*TY_qc223) + (TY_qa21 + 2*TY_qb21 - 2*TY_qc121)*TY_qc223 + TY_qc212*(TY_qa32 + 2*TY_qb32 - 2*TY_qc132 - 2*TY_qc232) + (TY_qa12 + 2*TY_qb12 - 2*TY_qc112)*TY_qc232)*pow(Z2,3)))))*pow(Z1 + Z2,-1)
    TY_B24 = exp(-Z1 - 2*Z2)*pow(TY_q22,-2)*pow(Z2,-3)*(12*phi*(Z1 + Z2)* (TY_qa22*TY_qc223 + TY_qa23*TY_qc222*(1 + Z2) + Z2*(TY_qb23*TY_qc222 + (TY_qa22 + TY_qb22)*TY_qc223 + TY_qc222*(TY_q22 + 2*TY_qc223)*Z2))*exp(Z1 + Z2) - 12*phi*TY_qc222*TY_qc223*(Z1 + Z2)*exp(Z1)*pow(Z2,2) - 12*phi*(TY_qc123*TY_qc222 + TY_qc122*TY_qc223)*Z1*exp(Z2)*pow(Z2,2) + 12*phi*(TY_qc123*TY_qc222 + TY_qc122*(TY_q22 + TY_qc223))*(Z1 + Z2)*exp(2*Z2)*pow(Z2,2) + exp(Z1 + 2*Z2)*(6*phi*(2*Z2*(TY_qb23*TY_qc222*(-1 + Z2)*(Z1 + Z2) + TY_qb22*TY_qc223*(-1 + Z2)*(Z1 + Z2) - Z2*(TY_qc222*TY_qc223*Z1 + TY_qc122*TY_qc223*Z2 + TY_qc222*(TY_qc123 + TY_qc223)*Z2)) + TY_qa23*TY_qc222*(Z1 + Z2)*(-2 + pow(Z2,2)) + TY_qa22*TY_qc223*(Z1 + Z2)*(-2 + pow(Z2,2))) + (Z1 + Z2)*pow(TY_q22,2)*pow(Z2,3) + TY_q22*(6*phi*(2*Z2*(TY_qb22*(-1 + Z2)*(Z1 + Z2) - Z2*(TY_qc222*Z1 + (TY_qc122 + TY_qc222)*Z2)) + TY_qa22*(Z1 + Z2)*(-2 + pow(Z2,2))) + TY_qc223*(Z1 + Z2)*pow(Z2,3))))*pow(Z1 + Z2,-1)
    TY_B25 = -6*phi*exp(-Z1 - 2*Z2)*pow(TY_q22,-2)*pow(Z2,-3)*((Z1 + Z2)*exp(Z1)*pow(TY_qc223,2)*pow(Z2,2) + (TY_q22 + TY_qc223)*exp(2*Z2)*(exp(Z1)*(Z2*(-2*TY_qb23*(-1 + Z2)*(Z1 + Z2) + Z2*((TY_q22 + TY_qc223)*Z1 + (TY_q22 + 2*TY_qc123 + TY_qc223)*Z2)) - TY_qa23*(Z1 + Z2)*(-2 + pow(Z2,2))) - 2*TY_qc123*(Z1 + Z2)*pow(Z2,2)) + 2*TY_qc223*exp(Z2)*(TY_qc123*Z1*pow(Z2,2) - (Z1 + Z2)*exp(Z1)*(TY_qa23 + (TY_qa23 + TY_qb23)*Z2 + (TY_q22 + TY_qc223)*pow(Z2,2))))*pow(Z1 + Z2,-1)
    TY_B32 = 6*phi*exp(-Z1 - 2*Z2)*pow(TY_q22,-2)*pow(Z2,-3)*(-2*TY_qc221*TY_qc232*(Z1 + Z2)*exp(Z1)*pow(Z2,2) + 2*exp(Z2)*((Z1 + Z2)*(TY_qa21*TY_qc232 + TY_qa32*TY_qc221*(1 + Z2) + Z2*(TY_qb32*TY_qc221 + TY_qc232*(TY_qa21 + TY_qb21 + 2*TY_qc221*Z2)))*exp(Z1) + (-(TY_qc132*TY_qc221) - TY_qc121*TY_qc232)*Z1*pow(Z2,2)) + exp(2*Z2)*(exp(Z1)*(2*Z2*(TY_qb32*TY_qc221*(-1 + Z2)*(Z1 + Z2) + TY_qb21*TY_qc232*(-1 + Z2)*(Z1 + Z2) - Z2*(TY_qc221*TY_qc232*Z1 + TY_qc121*TY_qc232*Z2 + TY_qc221*(TY_q22 + TY_qc132 + TY_qc232)*Z2)) + TY_qa32*TY_qc221*(Z1 + Z2)*(-2 + pow(Z2,2)) + TY_qa21*TY_qc232*(Z1 + Z2)*(-2 + pow(Z2,2))) + 2*(TY_qc132*TY_qc221 + TY_qc121*TY_qc232)*(Z1 + Z2)*pow(Z2,2)))*pow(Z1 + Z2,-1)
    TY_B34 = -6*phi*exp(-Z1 - 2*Z2)*pow(TY_q22,-2)*pow(Z2,-3)*(2*TY_qc223*TY_qc232*(Z1 + Z2)*exp(Z1)*pow(Z2,2) + 2*exp(Z2)*(-((Z1 + Z2)*(TY_qa23*TY_qc232 + TY_qa32*TY_qc223*(1 + Z2) + Z2*(TY_qb32*TY_qc223 + TY_qc232*(TY_qa23 + TY_qb23 + TY_q22*Z2 + 2*TY_qc223*Z2)))*exp(Z1)) + (TY_qc132*TY_qc223 + TY_qc123*TY_qc232)*Z1*pow(Z2,2)) + exp(2*Z2)* (-2*(TY_qc132*(TY_q22 + TY_qc223) + TY_qc123*TY_qc232)*(Z1 + Z2)*pow(Z2,2) + exp(Z1)*(2*(TY_qa32*(TY_q22 + TY_qc223) + TY_qa23*TY_qc232)*Z1 + 2*(TY_qa32*(TY_q22 + TY_qc223) + TY_qa23*TY_qc232 + (TY_qb32*(TY_q22 + TY_qc223) + TY_qb23*TY_qc232)*Z1)*Z2 - (-2*(TY_qb32*(TY_q22 + TY_qc223) + TY_qb23*TY_qc232) + ((TY_qa32 + 2*TY_qb32)*(TY_q22 + TY_qc223) + (-2*TY_q22 + TY_qa23 + 2*TY_qb23 - 2*TY_qc223)*TY_qc232)*Z1)* pow(Z2,2) + ((2*TY_q22 - TY_qa32 - 2*TY_qb32 + 2*TY_qc132)*(TY_q22 + TY_qc223) + (2*TY_q22 - TY_qa23 + 2*(-TY_qb23 + TY_qc123 + TY_qc223))*TY_qc232)*pow(Z2,3))))*pow(Z1 + Z2,-1)
    TY_F14 = -(TY_A32*TY_B12*TY_B32) + TY_A52*pow(TY_B12,2) + TY_A12*pow(TY_B32,2)
    TY_F16 = 2*TY_A52*TY_B12*TY_B14 - TY_A32*TY_B14*TY_B32 - TY_A32*TY_B12*TY_B34 + 2*TY_A12*TY_B32*TY_B34
    TY_F18 = -(TY_A32*TY_B14*TY_B34) + TY_A52*pow(TY_B14,2) + TY_A12*pow(TY_B34,2)
    TY_F23 = 2*TY_A52*TY_B12*TY_B21 - TY_A41*TY_B12*TY_B32 - TY_A32*TY_B21*TY_B32 + TY_A21*pow(TY_B32,2)
    TY_F24 = 2*TY_A52*TY_B12*TY_B22 - TY_A42*TY_B12*TY_B32 - TY_A32*TY_B22*TY_B32 + TY_A22*pow(TY_B32,2)
    TY_F25 = 2*TY_A52*TY_B14*TY_B21 + 2*TY_A52*TY_B12*TY_B23 - TY_A43*TY_B12*TY_B32 - TY_A41*TY_B14*TY_B32 - TY_A32*TY_B23*TY_B32 - TY_A41*TY_B12*TY_B34 - TY_A32*TY_B21*TY_B34 + 2*TY_A21*TY_B32*TY_B34 + TY_A23*pow(TY_B32,2)
    TY_F26 = 2*TY_A52*TY_B14*TY_B22 + 2*TY_A52*TY_B12*TY_B24 - TY_A42*TY_B14*TY_B32 - TY_A32*TY_B24*TY_B32 - TY_A42*TY_B12*TY_B34 - TY_A32*TY_B22*TY_B34 + 2*TY_A22*TY_B32*TY_B34
    TY_F27 = 2*TY_A52*TY_B14*TY_B23 + 2*TY_A52*TY_B12*TY_B25 - TY_A43*TY_B14*TY_B32 - TY_A32*TY_B25*TY_B32 - TY_A43*TY_B12*TY_B34 - TY_A41*TY_B14*TY_B34 - TY_A32*TY_B23*TY_B34 + 2*TY_A23*TY_B32*TY_B34 + TY_A21*pow(TY_B34,2)
    TY_F28 = 2*TY_A52*TY_B14*TY_B24 - TY_A42*TY_B14*TY_B34 - TY_A32*TY_B24*TY_B34 + TY_A22*pow(TY_B34,2)
    TY_F29 = 2*TY_A52*TY_B14*TY_B25 - TY_A43*TY_B14*TY_B34 - TY_A32*TY_B25*TY_B34 + TY_A23*pow(TY_B34,2)
    TY_F32 = -(TY_A41*TY_B21*TY_B32) + TY_A52*pow(TY_B21,2)
    TY_F33 = 2*TY_A52*TY_B21*TY_B22 - TY_A42*TY_B21*TY_B32 - TY_A41*TY_B22*TY_B32
    TY_F34 = 2*TY_A52*TY_B21*TY_B23 - TY_A43*TY_B21*TY_B32 - TY_A42*TY_B22*TY_B32 - TY_A41*TY_B23*TY_B32 - TY_A41*TY_B21*TY_B34 + TY_A52*pow(TY_B22,2)
    TY_F35 = 2*TY_A52*TY_B22*TY_B23 + 2*TY_A52*TY_B21*TY_B24 - TY_A43*TY_B22*TY_B32 - TY_A42*TY_B23*TY_B32 - TY_A41*TY_B24*TY_B32 - TY_A42*TY_B21*TY_B34 - TY_A41*TY_B22*TY_B34
    TY_F36 = 2*TY_A52*TY_B22*TY_B24 + 2*TY_A52*TY_B21*TY_B25 - TY_A43*TY_B23*TY_B32 - TY_A42*TY_B24*TY_B32 - TY_A41*TY_B25*TY_B32 - TY_A43*TY_B21*TY_B34 - TY_A42*TY_B22*TY_B34 - TY_A41*TY_B23*TY_B34 + TY_A52*pow(TY_B23,2)
    TY_F37 = 2*TY_A52*TY_B23*TY_B24 + 2*TY_A52*TY_B22*TY_B25 - TY_A43*TY_B24*TY_B32 - TY_A42*TY_B25*TY_B32 - TY_A43*TY_B22*TY_B34 - TY_A42*TY_B23*TY_B34 - TY_A41*TY_B24*TY_B34
    TY_F38 = 2*TY_A52*TY_B23*TY_B25 - TY_A43*TY_B25*TY_B32 - TY_A43*TY_B23*TY_B34 - TY_A42*TY_B24*TY_B34 - TY_A41*TY_B25*TY_B34 + TY_A52*pow(TY_B24,2)
    TY_F39 = 2*TY_A52*TY_B24*TY_B25 - TY_A43*TY_B24*TY_B34 - TY_A42*TY_B25*TY_B34
    TY_F310 = -(TY_A43*TY_B25*TY_B34) + TY_A52*pow(TY_B25,2)
    TY_G13 = -(TY_B12*TY_F32)
    TY_G14 = -(TY_B12*TY_F33)
    TY_G15 = TY_B32*TY_F14 - TY_B14*TY_F32 - TY_B12*TY_F34
    TY_G16 = -(TY_B14*TY_F33) - TY_B12*TY_F35
    TY_G17 = TY_B34*TY_F14 + TY_B32*TY_F16 - TY_B14*TY_F34 - TY_B12*TY_F36
    TY_G18 = -(TY_B14*TY_F35) - TY_B12*TY_F37
    TY_G19 = TY_B34*TY_F16 + TY_B32*TY_F18 - TY_B14*TY_F36 - TY_B12*TY_F38
    TY_G110 = -(TY_B14*TY_F37) - TY_B12*TY_F39
    TY_G111 = TY_B34*TY_F18 - TY_B12*TY_F310 - TY_B14*TY_F38
    TY_G112 = -(TY_B14*TY_F39)
    TY_G113 = -(TY_B14*TY_F310)
    TY_G22 = -(TY_B21*TY_F32)
    TY_G23 = -(TY_B22*TY_F32) - TY_B21*TY_F33
    TY_G24 = TY_B32*TY_F23 - TY_B23*TY_F32 - TY_B22*TY_F33 - TY_B21*TY_F34
    TY_G25 = TY_B32*TY_F24 - TY_B24*TY_F32 - TY_B23*TY_F33 - TY_B22*TY_F34 - TY_B21*TY_F35
    TY_G26 = TY_B34*TY_F23 + TY_B32*TY_F25 - TY_B25*TY_F32 - TY_B24*TY_F33 - TY_B23*TY_F34 - TY_B22*TY_F35 - TY_B21*TY_F36
    TY_G27 = TY_B34*TY_F24 + TY_B32*TY_F26 - TY_B25*TY_F33 - TY_B24*TY_F34 - TY_B23*TY_F35 - TY_B22*TY_F36 - TY_B21*TY_F37
    TY_G28 = TY_B34*TY_F25 + TY_B32*TY_F27 - TY_B25*TY_F34 - TY_B24*TY_F35 - TY_B23*TY_F36 - TY_B22*TY_F37 - TY_B21*TY_F38
    TY_G29 = TY_B34*TY_F26 + TY_B32*TY_F28 - TY_B25*TY_F35 - TY_B24*TY_F36 - TY_B23*TY_F37 - TY_B22*TY_F38 - TY_B21*TY_F39
    TY_G210 = TY_B34*TY_F27 + TY_B32*TY_F29 - TY_B21*TY_F310 - TY_B25*TY_F36 - TY_B24*TY_F37 - TY_B23*TY_F38 - TY_B22*TY_F39
    TY_G211 = TY_B34*TY_F28 - TY_B22*TY_F310 - TY_B25*TY_F37 - TY_B24*TY_F38 - TY_B23*TY_F39
    TY_G212 = TY_B34*TY_F29 - TY_B23*TY_F310 - TY_B25*TY_F38 - TY_B24*TY_F39
    TY_G213 = -(TY_B24*TY_F310) - TY_B25*TY_F39
    TY_G214 = -(TY_B25*TY_F310)
    w[0] = (-(TY_A21*TY_B12) + TY_A12*TY_B21)*(TY_A52*TY_B21 - TY_A41*TY_B32)*pow(TY_B21,2)*pow(TY_B32,3)
    w[1] = 2*TY_B32*TY_G13*TY_G14 - TY_B24*TY_G13*TY_G22 - TY_B23*TY_G14*TY_G22 - TY_B22*TY_G15*TY_G22 - TY_B21*TY_G16*TY_G22 - TY_B23*TY_G13*TY_G23 - TY_B22*TY_G14*TY_G23 - TY_B21*TY_G15*TY_G23 + 2*TY_B14*TY_G22*TY_G23 - TY_B22*TY_G13*TY_G24 - TY_B21*TY_G14*TY_G24 + 2*TY_B12*TY_G23*TY_G24 - TY_B21*TY_G13*TY_G25 + 2*TY_B12*TY_G22*TY_G25
    w[2] = -(TY_B25*TY_G13*TY_G22) - TY_B24*TY_G14*TY_G22 - TY_B23*TY_G15*TY_G22 - TY_B22*TY_G16*TY_G22 - TY_B21*TY_G17*TY_G22 - TY_B24*TY_G13*TY_G23 - TY_B23*TY_G14*TY_G23 - TY_B22*TY_G15*TY_G23 - TY_B21*TY_G16*TY_G23 - TY_B23*TY_G13*TY_G24 - TY_B22*TY_G14*TY_G24 - TY_B21*TY_G15*TY_G24 + 2*TY_B14*TY_G22*TY_G24 - TY_B22*TY_G13*TY_G25 - TY_B21*TY_G14*TY_G25 + 2*TY_B12*TY_G23*TY_G25 - TY_B21*TY_G13*TY_G26 + 2*TY_B12*TY_G22*TY_G26 + TY_B34*pow(TY_G13,2) + TY_B32*(2*TY_G13*TY_G15 + pow(TY_G14,2)) + TY_B14*pow(TY_G23,2) + TY_B12*pow(TY_G24,2)
    w[3] = 2*TY_B34*TY_G13*TY_G14 + 2*TY_B32*(TY_G14*TY_G15 + TY_G13*TY_G16) - TY_B25*TY_G14*TY_G22 - TY_B24*TY_G15*TY_G22 - TY_B23*TY_G16*TY_G22 - TY_B22*TY_G17*TY_G22 - TY_B21*TY_G18*TY_G22 - TY_B25*TY_G13*TY_G23 - TY_B24*TY_G14*TY_G23 - TY_B23*TY_G15*TY_G23 - TY_B22*TY_G16*TY_G23 - TY_B21*TY_G17*TY_G23 - TY_B24*TY_G13*TY_G24 - TY_B23*TY_G14*TY_G24 - TY_B22*TY_G15*TY_G24 - TY_B21*TY_G16*TY_G24 + 2*TY_B14*TY_G23*TY_G24 - TY_B23*TY_G13*TY_G25 - TY_B22*TY_G14*TY_G25 - TY_B21*TY_G15*TY_G25 + 2*TY_B14*TY_G22*TY_G25 + 2*TY_B12*TY_G24*TY_G25 - TY_B22*TY_G13*TY_G26 - TY_B21*TY_G14*TY_G26 + 2*TY_B12*TY_G23*TY_G26 - TY_B21*TY_G13*TY_G27 + 2*TY_B12*TY_G22*TY_G27
    w[4] = -(TY_B25*TY_G15*TY_G22) - TY_B24*TY_G16*TY_G22 - TY_B23*TY_G17*TY_G22 - TY_B22*TY_G18*TY_G22 - TY_B21*TY_G19*TY_G22 - TY_B25*TY_G14*TY_G23 - TY_B24*TY_G15*TY_G23 - TY_B23*TY_G16*TY_G23 - TY_B22*TY_G17*TY_G23 - TY_B21*TY_G18*TY_G23 - TY_B25*TY_G13*TY_G24 - TY_B24*TY_G14*TY_G24 - TY_B23*TY_G15*TY_G24 - TY_B22*TY_G16*TY_G24 - TY_B21*TY_G17*TY_G24 - TY_B24*TY_G13*TY_G25 - TY_B23*TY_G14*TY_G25 - TY_B22*TY_G15*TY_G25 - TY_B21*TY_G16*TY_G25 + 2*TY_B14*TY_G23*TY_G25 - TY_B23*TY_G13*TY_G26 - TY_B22*TY_G14*TY_G26 - TY_B21*TY_G15*TY_G26 + 2*TY_B14*TY_G22*TY_G26 + 2*TY_B12*TY_G24*TY_G26 - TY_B22*TY_G13*TY_G27 - TY_B21*TY_G14*TY_G27 + 2*TY_B12*TY_G23*TY_G27 - TY_B21*TY_G13*TY_G28 + 2*TY_B12*TY_G22*TY_G28 + TY_B34*(2*TY_G13*TY_G15 + pow(TY_G14,2)) + TY_B32*(2*TY_G14*TY_G16 + 2*TY_G13*TY_G17 + pow(TY_G15,2)) + TY_B14*pow(TY_G24,2) + TY_B12*pow(TY_G25,2)
    w[5] = 2*TY_B34*(TY_G14*TY_G15 + TY_G13*TY_G16) + 2*TY_B32*(TY_G15*TY_G16 + TY_G14*TY_G17 + TY_G13*TY_G18) - TY_B21*TY_G110*TY_G22 - TY_B25*TY_G16*TY_G22 - TY_B24*TY_G17*TY_G22 - TY_B23*TY_G18*TY_G22 - TY_B22*TY_G19*TY_G22 - TY_B25*TY_G15*TY_G23 - TY_B24*TY_G16*TY_G23 - TY_B23*TY_G17*TY_G23 - TY_B22*TY_G18*TY_G23 - TY_B21*TY_G19*TY_G23 - TY_B25*TY_G14*TY_G24 - TY_B24*TY_G15*TY_G24 - TY_B23*TY_G16*TY_G24 - TY_B22*TY_G17*TY_G24 - TY_B21*TY_G18*TY_G24 - TY_B25*TY_G13*TY_G25 - TY_B24*TY_G14*TY_G25 - TY_B23*TY_G15*TY_G25 - TY_B22*TY_G16*TY_G25 - TY_B21*TY_G17*TY_G25 + 2*TY_B14*TY_G24*TY_G25 - TY_B24*TY_G13*TY_G26 - TY_B23*TY_G14*TY_G26 - TY_B22*TY_G15*TY_G26 - TY_B21*TY_G16*TY_G26 + 2*TY_B14*TY_G23*TY_G26 + 2*TY_B12*TY_G25*TY_G26 - TY_B23*TY_G13*TY_G27 - TY_B22*TY_G14*TY_G27 - TY_B21*TY_G15*TY_G27 + 2*TY_B14*TY_G22*TY_G27 + 2*TY_B12*TY_G24*TY_G27 - TY_B22*TY_G13*TY_G28 - TY_B21*TY_G14*TY_G28 + 2*TY_B12*TY_G23*TY_G28 - TY_B21*TY_G13*TY_G29 + 2*TY_B12*TY_G22*TY_G29
    w[6] = -(TY_B22*TY_G110*TY_G22) - TY_B21*TY_G111*TY_G22 - TY_B25*TY_G17*TY_G22 - TY_B24*TY_G18*TY_G22 - TY_B23*TY_G19*TY_G22 + TY_G210*(-(TY_B21*TY_G13) + 2*TY_B12*TY_G22) - TY_B21*TY_G110*TY_G23 - TY_B25*TY_G16*TY_G23 - TY_B24*TY_G17*TY_G23 - TY_B23*TY_G18*TY_G23 - TY_B22*TY_G19*TY_G23 - TY_B25*TY_G15*TY_G24 - TY_B24*TY_G16*TY_G24 - TY_B23*TY_G17*TY_G24 - TY_B22*TY_G18*TY_G24 - TY_B21*TY_G19*TY_G24 - TY_B25*TY_G14*TY_G25 - TY_B24*TY_G15*TY_G25 - TY_B23*TY_G16*TY_G25 - TY_B22*TY_G17*TY_G25 - TY_B21*TY_G18*TY_G25 - TY_B25*TY_G13*TY_G26 - TY_B24*TY_G14*TY_G26 - TY_B23*TY_G15*TY_G26 - TY_B22*TY_G16*TY_G26 - TY_B21*TY_G17*TY_G26 + 2*TY_B14*TY_G24*TY_G26 - TY_B24*TY_G13*TY_G27 - TY_B23*TY_G14*TY_G27 - TY_B22*TY_G15*TY_G27 - TY_B21*TY_G16*TY_G27 + 2*TY_B14*TY_G23*TY_G27 + 2*TY_B12*TY_G25*TY_G27 - TY_B23*TY_G13*TY_G28 - TY_B22*TY_G14*TY_G28 - TY_B21*TY_G15*TY_G28 + 2*TY_B14*TY_G22*TY_G28 + 2*TY_B12*TY_G24*TY_G28 - TY_B22*TY_G13*TY_G29 - TY_B21*TY_G14*TY_G29 + 2*TY_B12*TY_G23*TY_G29 + TY_B34*(2*TY_G14*TY_G16 + 2*TY_G13*TY_G17 + pow(TY_G15,2)) + TY_B32*(2*(TY_G15*TY_G17 + TY_G14*TY_G18 + TY_G13*TY_G19) + pow(TY_G16,2)) + TY_B14*pow(TY_G25,2) + TY_B12*pow(TY_G26,2)
    w[7] = 2*TY_B34*(TY_G15*TY_G16 + TY_G14*TY_G17 + TY_G13*TY_G18) + 2*TY_B32*(TY_G110*TY_G13 + TY_G16*TY_G17 + TY_G15*TY_G18 + TY_G14*TY_G19) - TY_B22*TY_G13*TY_G210 - TY_B21*TY_G14*TY_G210 - TY_B23*TY_G110*TY_G22 - TY_B22*TY_G111*TY_G22 - TY_B21*TY_G112*TY_G22 - TY_B25*TY_G18*TY_G22 - TY_B24*TY_G19*TY_G22 + TY_G211*(-(TY_B21*TY_G13) + 2*TY_B12*TY_G22) - TY_B22*TY_G110*TY_G23 - TY_B21*TY_G111*TY_G23 - TY_B25*TY_G17*TY_G23 - TY_B24*TY_G18*TY_G23 - TY_B23*TY_G19*TY_G23 + 2*TY_B12*TY_G210*TY_G23 - TY_B21*TY_G110*TY_G24 - TY_B25*TY_G16*TY_G24 - TY_B24*TY_G17*TY_G24 - TY_B23*TY_G18*TY_G24 - TY_B22*TY_G19*TY_G24 - TY_B25*TY_G15*TY_G25 - TY_B24*TY_G16*TY_G25 - TY_B23*TY_G17*TY_G25 - TY_B22*TY_G18*TY_G25 - TY_B21*TY_G19*TY_G25 - TY_B25*TY_G14*TY_G26 - TY_B24*TY_G15*TY_G26 - TY_B23*TY_G16*TY_G26 - TY_B22*TY_G17*TY_G26 - TY_B21*TY_G18*TY_G26 + 2*TY_B14*TY_G25*TY_G26 - TY_B25*TY_G13*TY_G27 - TY_B24*TY_G14*TY_G27 - TY_B23*TY_G15*TY_G27 - TY_B22*TY_G16*TY_G27 - TY_B21*TY_G17*TY_G27 + 2*TY_B14*TY_G24*TY_G27 + 2*TY_B12*TY_G26*TY_G27 - TY_B24*TY_G13*TY_G28 - TY_B23*TY_G14*TY_G28 - TY_B22*TY_G15*TY_G28 - TY_B21*TY_G16*TY_G28 + 2*TY_B14*TY_G23*TY_G28 + 2*TY_B12*TY_G25*TY_G28 - TY_B23*TY_G13*TY_G29 - TY_B22*TY_G14*TY_G29 - TY_B21*TY_G15*TY_G29 + 2*TY_B14*TY_G22*TY_G29 + 2*TY_B12*TY_G24*TY_G29
    w[8] = -(TY_B23*TY_G13*TY_G210) - TY_B22*TY_G14*TY_G210 - TY_B21*TY_G15*TY_G210 - TY_B22*TY_G13*TY_G211 - TY_B21*TY_G14*TY_G211 - TY_B21*TY_G13*TY_G212 - TY_B24*TY_G110*TY_G22 - TY_B23*TY_G111*TY_G22 - TY_B22*TY_G112*TY_G22 - TY_B21*TY_G113*TY_G22 - TY_B25*TY_G19*TY_G22 + 2*TY_B14*TY_G210*TY_G22 + 2*TY_B12*TY_G212*TY_G22 - TY_B23*TY_G110*TY_G23 - TY_B22*TY_G111*TY_G23 - TY_B21*TY_G112*TY_G23 - TY_B25*TY_G18*TY_G23 - TY_B24*TY_G19*TY_G23 + 2*TY_B12*TY_G211*TY_G23 - TY_B22*TY_G110*TY_G24 - TY_B21*TY_G111*TY_G24 - TY_B25*TY_G17*TY_G24 - TY_B24*TY_G18*TY_G24 - TY_B23*TY_G19*TY_G24 + 2*TY_B12*TY_G210*TY_G24 - TY_B21*TY_G110*TY_G25 - TY_B25*TY_G16*TY_G25 - TY_B24*TY_G17*TY_G25 - TY_B23*TY_G18*TY_G25 - TY_B22*TY_G19*TY_G25 - TY_B25*TY_G15*TY_G26 - TY_B24*TY_G16*TY_G26 - TY_B23*TY_G17*TY_G26 - TY_B22*TY_G18*TY_G26 - TY_B21*TY_G19*TY_G26 - TY_B25*TY_G14*TY_G27 - TY_B24*TY_G15*TY_G27 - TY_B23*TY_G16*TY_G27 - TY_B22*TY_G17*TY_G27 - TY_B21*TY_G18*TY_G27 + 2*TY_B14*TY_G25*TY_G27 - TY_B25*TY_G13*TY_G28 - TY_B24*TY_G14*TY_G28 - TY_B23*TY_G15*TY_G28 - TY_B22*TY_G16*TY_G28 - TY_B21*TY_G17*TY_G28 + 2*TY_B14*TY_G24*TY_G28 + 2*TY_B12*TY_G26*TY_G28 - TY_B24*TY_G13*TY_G29 - TY_B23*TY_G14*TY_G29 - TY_B22*TY_G15*TY_G29 - TY_B21*TY_G16*TY_G29 + 2*TY_B14*TY_G23*TY_G29 + 2*TY_B12*TY_G25*TY_G29 + TY_B34*(2*(TY_G15*TY_G17 + TY_G14*TY_G18 + TY_G13*TY_G19) + pow(TY_G16,2)) + TY_B32*(2*(TY_G111*TY_G13 + TY_G110*TY_G14 + TY_G16*TY_G18 + TY_G15*TY_G19) + pow(TY_G17,2)) + TY_B14*pow(TY_G26,2) + TY_B12*pow(TY_G27,2)
    w[9] = 2*TY_B34*(TY_G110*TY_G13 + TY_G16*TY_G17 + TY_G15*TY_G18 + TY_G14*TY_G19) + 2*TY_B32*(TY_G112*TY_G13 + TY_G111*TY_G14 + TY_G110*TY_G15 + TY_G17*TY_G18 + TY_G16*TY_G19) - TY_B24*TY_G13*TY_G210 - TY_B23*TY_G14*TY_G210 - TY_B22*TY_G15*TY_G210 - TY_B21*TY_G16*TY_G210 - TY_B23*TY_G13*TY_G211 - TY_B22*TY_G14*TY_G211 - TY_B21*TY_G15*TY_G211 - TY_B22*TY_G13*TY_G212 - TY_B21*TY_G14*TY_G212 - TY_B25*TY_G110*TY_G22 - TY_B24*TY_G111*TY_G22 - TY_B23*TY_G112*TY_G22 - TY_B22*TY_G113*TY_G22 + 2*TY_B14*TY_G211*TY_G22 + TY_G213*(-(TY_B21*TY_G13) + 2*TY_B12*TY_G22) - TY_B24*TY_G110*TY_G23 - TY_B23*TY_G111*TY_G23 - TY_B22*TY_G112*TY_G23 - TY_B21*TY_G113*TY_G23 - TY_B25*TY_G19*TY_G23 + 2*TY_B14*TY_G210*TY_G23 + 2*TY_B12*TY_G212*TY_G23 - TY_B23*TY_G110*TY_G24 - TY_B22*TY_G111*TY_G24 - TY_B21*TY_G112*TY_G24 - TY_B25*TY_G18*TY_G24 - TY_B24*TY_G19*TY_G24 + 2*TY_B12*TY_G211*TY_G24 - TY_B22*TY_G110*TY_G25 - TY_B21*TY_G111*TY_G25 - TY_B25*TY_G17*TY_G25 - TY_B24*TY_G18*TY_G25 - TY_B23*TY_G19*TY_G25 + 2*TY_B12*TY_G210*TY_G25 - TY_B21*TY_G110*TY_G26 - TY_B25*TY_G16*TY_G26 - TY_B24*TY_G17*TY_G26 - TY_B23*TY_G18*TY_G26 - TY_B22*TY_G19*TY_G26 - TY_B25*TY_G15*TY_G27 - TY_B24*TY_G16*TY_G27 - TY_B23*TY_G17*TY_G27 - TY_B22*TY_G18*TY_G27 - TY_B21*TY_G19*TY_G27 + 2*TY_B14*TY_G26*TY_G27 - TY_B25*TY_G14*TY_G28 - TY_B24*TY_G15*TY_G28 - TY_B23*TY_G16*TY_G28 - TY_B22*TY_G17*TY_G28 - TY_B21*TY_G18*TY_G28 + 2*TY_B14*TY_G25*TY_G28 + 2*TY_B12*TY_G27*TY_G28 - TY_B25*TY_G13*TY_G29 - TY_B24*TY_G14*TY_G29 - TY_B23*TY_G15*TY_G29 - TY_B22*TY_G16*TY_G29 - TY_B21*TY_G17*TY_G29 + 2*TY_B14*TY_G24*TY_G29 + 2*TY_B12*TY_G26*TY_G29
    w[10] = -(TY_B25*TY_G13*TY_G210) - TY_B24*TY_G14*TY_G210 - TY_B23*TY_G15*TY_G210 - TY_B22*TY_G16*TY_G210 - TY_B21*TY_G17*TY_G210 - TY_B24*TY_G13*TY_G211 - TY_B23*TY_G14*TY_G211 - TY_B22*TY_G15*TY_G211 - TY_B21*TY_G16*TY_G211 - TY_B23*TY_G13*TY_G212 - TY_B22*TY_G14*TY_G212 - TY_B21*TY_G15*TY_G212 - TY_B22*TY_G13*TY_G213 - TY_B21*TY_G14*TY_G213 - TY_B21*TY_G13*TY_G214 - TY_B25*TY_G111*TY_G22 - TY_B24*TY_G112*TY_G22 - TY_B23*TY_G113*TY_G22 + 2*TY_B14*TY_G212*TY_G22 + 2*TY_B12*TY_G214*TY_G22 - TY_B25*TY_G110*TY_G23 - TY_B24*TY_G111*TY_G23 - TY_B23*TY_G112*TY_G23 - TY_B22*TY_G113*TY_G23 + 2*TY_B14*TY_G211*TY_G23 + 2*TY_B12*TY_G213*TY_G23 - TY_B24*TY_G110*TY_G24 - TY_B23*TY_G111*TY_G24 - TY_B22*TY_G112*TY_G24 - TY_B21*TY_G113*TY_G24 - TY_B25*TY_G19*TY_G24 + 2*TY_B14*TY_G210*TY_G24 + 2*TY_B12*TY_G212*TY_G24 - TY_B23*TY_G110*TY_G25 - TY_B22*TY_G111*TY_G25 - TY_B21*TY_G112*TY_G25 - TY_B25*TY_G18*TY_G25 - TY_B24*TY_G19*TY_G25 + 2*TY_B12*TY_G211*TY_G25 - TY_B22*TY_G110*TY_G26 - TY_B21*TY_G111*TY_G26 - TY_B25*TY_G17*TY_G26 - TY_B24*TY_G18*TY_G26 - TY_B23*TY_G19*TY_G26 + 2*TY_B12*TY_G210*TY_G26 - TY_B21*TY_G110*TY_G27 - TY_B25*TY_G16*TY_G27 - TY_B24*TY_G17*TY_G27 - TY_B23*TY_G18*TY_G27 - TY_B22*TY_G19*TY_G27 - TY_B25*TY_G15*TY_G28 - TY_B24*TY_G16*TY_G28 - TY_B23*TY_G17*TY_G28 - TY_B22*TY_G18*TY_G28 - TY_B21*TY_G19*TY_G28 + 2*TY_B14*TY_G26*TY_G28 - TY_B25*TY_G14*TY_G29 - TY_B24*TY_G15*TY_G29 - TY_B23*TY_G16*TY_G29 - TY_B22*TY_G17*TY_G29 - TY_B21*TY_G18*TY_G29 + 2*TY_B14*TY_G25*TY_G29 + 2*TY_B12*TY_G27*TY_G29 + TY_B34*(2*(TY_G111*TY_G13 + TY_G110*TY_G14 + TY_G16*TY_G18 + TY_G15*TY_G19) + pow(TY_G17,2)) + TY_B32*(2*(TY_G113*TY_G13 + TY_G112*TY_G14 + TY_G111*TY_G15 + TY_G110*TY_G16 + TY_G17*TY_G19) + pow(TY_G18,2)) + TY_B14*pow(TY_G27,2) + TY_B12*pow(TY_G28,2)
    w[11] = 2*TY_B34*(TY_G112*TY_G13 + TY_G111*TY_G14 + TY_G110*TY_G15 + TY_G17*TY_G18 + TY_G16*TY_G19) + 2*TY_B32*(TY_G113*TY_G14 + TY_G112*TY_G15 + TY_G111*TY_G16 + TY_G110*TY_G17 + TY_G18*TY_G19) - TY_B25*TY_G14*TY_G210 - TY_B24*TY_G15*TY_G210 - TY_B23*TY_G16*TY_G210 - TY_B22*TY_G17*TY_G210 - TY_B21*TY_G18*TY_G210 - TY_B25*TY_G13*TY_G211 - TY_B24*TY_G14*TY_G211 - TY_B23*TY_G15*TY_G211 - TY_B22*TY_G16*TY_G211 - TY_B21*TY_G17*TY_G211 - TY_B24*TY_G13*TY_G212 - TY_B23*TY_G14*TY_G212 - TY_B22*TY_G15*TY_G212 - TY_B21*TY_G16*TY_G212 - TY_B23*TY_G13*TY_G213 - TY_B22*TY_G14*TY_G213 - TY_B21*TY_G15*TY_G213 - TY_B25*TY_G112*TY_G22 - TY_B24*TY_G113*TY_G22 + 2*TY_B14*TY_G213*TY_G22 - TY_B25*TY_G111*TY_G23 - TY_B24*TY_G112*TY_G23 - TY_B23*TY_G113*TY_G23 + 2*TY_B14*TY_G212*TY_G23 - TY_G214*(TY_B22*TY_G13 + TY_B21*TY_G14 - 2*TY_B12*TY_G23) - TY_B25*TY_G110*TY_G24 - TY_B24*TY_G111*TY_G24 - TY_B23*TY_G112*TY_G24 - TY_B22*TY_G113*TY_G24 + 2*TY_B14*TY_G211*TY_G24 + 2*TY_B12*TY_G213*TY_G24 - TY_B24*TY_G110*TY_G25 - TY_B23*TY_G111*TY_G25 - TY_B22*TY_G112*TY_G25 - TY_B21*TY_G113*TY_G25 - TY_B25*TY_G19*TY_G25 + 2*TY_B14*TY_G210*TY_G25 + 2*TY_B12*TY_G212*TY_G25 - TY_B23*TY_G110*TY_G26 - TY_B22*TY_G111*TY_G26 - TY_B21*TY_G112*TY_G26 - TY_B25*TY_G18*TY_G26 - TY_B24*TY_G19*TY_G26 + 2*TY_B12*TY_G211*TY_G26 - TY_B22*TY_G110*TY_G27 - TY_B21*TY_G111*TY_G27 - TY_B25*TY_G17*TY_G27 - TY_B24*TY_G18*TY_G27 - TY_B23*TY_G19*TY_G27 + 2*TY_B12*TY_G210*TY_G27 - TY_B21*TY_G110*TY_G28 - TY_B25*TY_G16*TY_G28 - TY_B24*TY_G17*TY_G28 - TY_B23*TY_G18*TY_G28 - TY_B22*TY_G19*TY_G28 + 2*TY_B14*TY_G27*TY_G28 - TY_B25*TY_G15*TY_G29 - TY_B24*TY_G16*TY_G29 - TY_B23*TY_G17*TY_G29 - TY_B22*TY_G18*TY_G29 - TY_B21*TY_G19*TY_G29 + 2*TY_B14*TY_G26*TY_G29 + 2*TY_B12*TY_G28*TY_G29
    w[12] = -(TY_B25*TY_G15*TY_G210) - TY_B24*TY_G16*TY_G210 - TY_B23*TY_G17*TY_G210 - TY_B22*TY_G18*TY_G210 - TY_B21*TY_G19*TY_G210 - TY_B25*TY_G14*TY_G211 - TY_B24*TY_G15*TY_G211 - TY_B23*TY_G16*TY_G211 - TY_B22*TY_G17*TY_G211 - TY_B21*TY_G18*TY_G211 - TY_B25*TY_G13*TY_G212 - TY_B24*TY_G14*TY_G212 - TY_B23*TY_G15*TY_G212 - TY_B22*TY_G16*TY_G212 - TY_B21*TY_G17*TY_G212 - TY_B24*TY_G13*TY_G213 - TY_B23*TY_G14*TY_G213 - TY_B22*TY_G15*TY_G213 - TY_B21*TY_G16*TY_G213 - TY_B25*TY_G113*TY_G22 - TY_B25*TY_G112*TY_G23 - TY_B24*TY_G113*TY_G23 + 2*TY_B14*TY_G213*TY_G23 - TY_B25*TY_G111*TY_G24 - TY_B24*TY_G112*TY_G24 - TY_B23*TY_G113*TY_G24 + 2*TY_B14*TY_G212*TY_G24 - TY_G214*(TY_B23*TY_G13 + TY_B22*TY_G14 + TY_B21*TY_G15 - 2*TY_B14*TY_G22 - 2*TY_B12*TY_G24) - TY_B25*TY_G110*TY_G25 - TY_B24*TY_G111*TY_G25 - TY_B23*TY_G112*TY_G25 - TY_B22*TY_G113*TY_G25 + 2*TY_B14*TY_G211*TY_G25 + 2*TY_B12*TY_G213*TY_G25 - TY_B24*TY_G110*TY_G26 - TY_B23*TY_G111*TY_G26 - TY_B22*TY_G112*TY_G26 - TY_B21*TY_G113*TY_G26 - TY_B25*TY_G19*TY_G26 + 2*TY_B14*TY_G210*TY_G26 + 2*TY_B12*TY_G212*TY_G26 - TY_B23*TY_G110*TY_G27 - TY_B22*TY_G111*TY_G27 - TY_B21*TY_G112*TY_G27 - TY_B25*TY_G18*TY_G27 - TY_B24*TY_G19*TY_G27 + 2*TY_B12*TY_G211*TY_G27 - TY_B22*TY_G110*TY_G28 - TY_B21*TY_G111*TY_G28 - TY_B25*TY_G17*TY_G28 - TY_B24*TY_G18*TY_G28 - TY_B23*TY_G19*TY_G28 + 2*TY_B12*TY_G210*TY_G28 - TY_B21*TY_G110*TY_G29 - TY_B25*TY_G16*TY_G29 - TY_B24*TY_G17*TY_G29 - TY_B23*TY_G18*TY_G29 - TY_B22*TY_G19*TY_G29 + 2*TY_B14*TY_G27*TY_G29 + TY_B34*(2*(TY_G113*TY_G13 + TY_G112*TY_G14 + TY_G111*TY_G15 + TY_G110*TY_G16 + TY_G17*TY_G19) + pow(TY_G18,2)) + TY_B32*(2*(TY_G113*TY_G15 + TY_G112*TY_G16 + TY_G111*TY_G17 + TY_G110*TY_G18) + pow(TY_G19,2)) + TY_B14*pow(TY_G28,2) + TY_B12*pow(TY_G29,2)
    w[13] = 2*TY_B32*(TY_G113*TY_G16 + TY_G112*TY_G17 + TY_G111*TY_G18 + TY_G110*TY_G19) + 2*TY_B34*(TY_G113*TY_G14 + TY_G112*TY_G15 + TY_G111*TY_G16 + TY_G110*TY_G17 + TY_G18*TY_G19) - TY_B21*TY_G110*TY_G210 - TY_B25*TY_G16*TY_G210 - TY_B24*TY_G17*TY_G210 - TY_B23*TY_G18*TY_G210 - TY_B22*TY_G19*TY_G210 - TY_B25*TY_G15*TY_G211 - TY_B24*TY_G16*TY_G211 - TY_B23*TY_G17*TY_G211 - TY_B22*TY_G18*TY_G211 - TY_B21*TY_G19*TY_G211 - TY_B25*TY_G14*TY_G212 - TY_B24*TY_G15*TY_G212 - TY_B23*TY_G16*TY_G212 - TY_B22*TY_G17*TY_G212 - TY_B21*TY_G18*TY_G212 - TY_B25*TY_G13*TY_G213 - TY_B24*TY_G14*TY_G213 - TY_B23*TY_G15*TY_G213 - TY_B22*TY_G16*TY_G213 - TY_B21*TY_G17*TY_G213 - TY_B25*TY_G113*TY_G23 - TY_B25*TY_G112*TY_G24 - TY_B24*TY_G113*TY_G24 + 2*TY_B14*TY_G213*TY_G24 - TY_B25*TY_G111*TY_G25 - TY_B24*TY_G112*TY_G25 - TY_B23*TY_G113*TY_G25 + 2*TY_B14*TY_G212*TY_G25 - TY_G214*(TY_B24*TY_G13 + TY_B23*TY_G14 + TY_B22*TY_G15 + TY_B21*TY_G16 - 2*TY_B14*TY_G23 - 2*TY_B12*TY_G25) - TY_B25*TY_G110*TY_G26 - TY_B24*TY_G111*TY_G26 - TY_B23*TY_G112*TY_G26 - TY_B22*TY_G113*TY_G26 + 2*TY_B14*TY_G211*TY_G26 + 2*TY_B12*TY_G213*TY_G26 - TY_B24*TY_G110*TY_G27 - TY_B23*TY_G111*TY_G27 - TY_B22*TY_G112*TY_G27 - TY_B21*TY_G113*TY_G27 - TY_B25*TY_G19*TY_G27 + 2*TY_B14*TY_G210*TY_G27 + 2*TY_B12*TY_G212*TY_G27 - TY_B23*TY_G110*TY_G28 - TY_B22*TY_G111*TY_G28 - TY_B21*TY_G112*TY_G28 - TY_B25*TY_G18*TY_G28 - TY_B24*TY_G19*TY_G28 + 2*TY_B12*TY_G211*TY_G28 - TY_B22*TY_G110*TY_G29 - TY_B21*TY_G111*TY_G29 - TY_B25*TY_G17*TY_G29 - TY_B24*TY_G18*TY_G29 - TY_B23*TY_G19*TY_G29 + 2*TY_B12*TY_G210*TY_G29 + 2*TY_B14*TY_G28*TY_G29
    w[14] = -(TY_B22*TY_G110*TY_G210) - TY_B21*TY_G111*TY_G210 - TY_B25*TY_G17*TY_G210 - TY_B24*TY_G18*TY_G210 - TY_B23*TY_G19*TY_G210 - TY_B21*TY_G110*TY_G211 - TY_B25*TY_G16*TY_G211 - TY_B24*TY_G17*TY_G211 - TY_B23*TY_G18*TY_G211 - TY_B22*TY_G19*TY_G211 - TY_B25*TY_G15*TY_G212 - TY_B24*TY_G16*TY_G212 - TY_B23*TY_G17*TY_G212 - TY_B22*TY_G18*TY_G212 - TY_B21*TY_G19*TY_G212 - TY_B25*TY_G14*TY_G213 - TY_B24*TY_G15*TY_G213 - TY_B23*TY_G16*TY_G213 - TY_B22*TY_G17*TY_G213 - TY_B21*TY_G18*TY_G213 - TY_B25*TY_G113*TY_G24 - TY_B25*TY_G112*TY_G25 - TY_B24*TY_G113*TY_G25 + 2*TY_B14*TY_G213*TY_G25 - TY_B25*TY_G111*TY_G26 - TY_B24*TY_G112*TY_G26 - TY_B23*TY_G113*TY_G26 + 2*TY_B14*TY_G212*TY_G26 - TY_G214*(TY_B25*TY_G13 + TY_B24*TY_G14 + TY_B23*TY_G15 + TY_B22*TY_G16 + TY_B21*TY_G17 - 2*TY_B14*TY_G24 - 2*TY_B12*TY_G26) - TY_B25*TY_G110*TY_G27 - TY_B24*TY_G111*TY_G27 - TY_B23*TY_G112*TY_G27 - TY_B22*TY_G113*TY_G27 + 2*TY_B14*TY_G211*TY_G27 + 2*TY_B12*TY_G213*TY_G27 - TY_B24*TY_G110*TY_G28 - TY_B23*TY_G111*TY_G28 - TY_B22*TY_G112*TY_G28 - TY_B21*TY_G113*TY_G28 - TY_B25*TY_G19*TY_G28 + 2*TY_B14*TY_G210*TY_G28 + 2*TY_B12*TY_G212*TY_G28 - TY_B23*TY_G110*TY_G29 - TY_B22*TY_G111*TY_G29 - TY_B21*TY_G112*TY_G29 - TY_B25*TY_G18*TY_G29 - TY_B24*TY_G19*TY_G29 + 2*TY_B12*TY_G211*TY_G29 + TY_B32*(2*(TY_G113*TY_G17 + TY_G112*TY_G18 + TY_G111*TY_G19) + pow(TY_G110,2)) + TY_B34*(2*(TY_G113*TY_G15 + TY_G112*TY_G16 + TY_G111*TY_G17 + TY_G110*TY_G18) + pow(TY_G19,2)) + TY_B12*pow(TY_G210,2) + TY_B14*pow(TY_G29,2)
    w[15] = 2*TY_B34*(TY_G113*TY_G16 + TY_G112*TY_G17 + TY_G111*TY_G18 + TY_G110*TY_G19) + 2*TY_B32*(TY_G110*TY_G111 + TY_G113*TY_G18 + TY_G112*TY_G19) - TY_B23*TY_G110*TY_G210 - TY_B22*TY_G111*TY_G210 - TY_B21*TY_G112*TY_G210 - TY_B25*TY_G18*TY_G210 - TY_B24*TY_G19*TY_G210 - TY_B22*TY_G110*TY_G211 - TY_B21*TY_G111*TY_G211 - TY_B25*TY_G17*TY_G211 - TY_B24*TY_G18*TY_G211 - TY_B23*TY_G19*TY_G211 + 2*TY_B12*TY_G210*TY_G211 - TY_B21*TY_G110*TY_G212 - TY_B25*TY_G16*TY_G212 - TY_B24*TY_G17*TY_G212 - TY_B23*TY_G18*TY_G212 - TY_B22*TY_G19*TY_G212 - TY_B25*TY_G15*TY_G213 - TY_B24*TY_G16*TY_G213 - TY_B23*TY_G17*TY_G213 - TY_B22*TY_G18*TY_G213 - TY_B21*TY_G19*TY_G213 - TY_B25*TY_G113*TY_G25 - TY_B25*TY_G112*TY_G26 - TY_B24*TY_G113*TY_G26 + 2*TY_B14*TY_G213*TY_G26 - TY_B25*TY_G111*TY_G27 - TY_B24*TY_G112*TY_G27 - TY_B23*TY_G113*TY_G27 + 2*TY_B14*TY_G212*TY_G27 - TY_G214*(TY_B25*TY_G14 + TY_B24*TY_G15 + TY_B23*TY_G16 + TY_B22*TY_G17 + TY_B21*TY_G18 - 2*TY_B14*TY_G25 - 2*TY_B12*TY_G27) - TY_B25*TY_G110*TY_G28 - TY_B24*TY_G111*TY_G28 - TY_B23*TY_G112*TY_G28 - TY_B22*TY_G113*TY_G28 + 2*TY_B14*TY_G211*TY_G28 + 2*TY_B12*TY_G213*TY_G28 - TY_B24*TY_G110*TY_G29 - TY_B23*TY_G111*TY_G29 - TY_B22*TY_G112*TY_G29 - TY_B21*TY_G113*TY_G29 - TY_B25*TY_G19*TY_G29 + 2*TY_B14*TY_G210*TY_G29 + 2*TY_B12*TY_G212*TY_G29
    w[16] = -(TY_B24*TY_G110*TY_G210) - TY_B23*TY_G111*TY_G210 - TY_B22*TY_G112*TY_G210 - TY_B21*TY_G113*TY_G210 - TY_B25*TY_G19*TY_G210 - TY_B23*TY_G110*TY_G211 - TY_B22*TY_G111*TY_G211 - TY_B21*TY_G112*TY_G211 - TY_B25*TY_G18*TY_G211 - TY_B24*TY_G19*TY_G211 - TY_B22*TY_G110*TY_G212 - TY_B21*TY_G111*TY_G212 - TY_B25*TY_G17*TY_G212 - TY_B24*TY_G18*TY_G212 - TY_B23*TY_G19*TY_G212 + 2*TY_B12*TY_G210*TY_G212 - TY_B21*TY_G110*TY_G213 - TY_B25*TY_G16*TY_G213 - TY_B24*TY_G17*TY_G213 - TY_B23*TY_G18*TY_G213 - TY_B22*TY_G19*TY_G213 - TY_B25*TY_G113*TY_G26 - TY_B25*TY_G112*TY_G27 - TY_B24*TY_G113*TY_G27 + 2*TY_B14*TY_G213*TY_G27 - TY_B25*TY_G111*TY_G28 - TY_B24*TY_G112*TY_G28 - TY_B23*TY_G113*TY_G28 + 2*TY_B14*TY_G212*TY_G28 - TY_G214*(TY_B25*TY_G15 + TY_B24*TY_G16 + TY_B23*TY_G17 + TY_B22*TY_G18 + TY_B21*TY_G19 - 2*TY_B14*TY_G26 - 2*TY_B12*TY_G28) - TY_B25*TY_G110*TY_G29 - TY_B24*TY_G111*TY_G29 - TY_B23*TY_G112*TY_G29 - TY_B22*TY_G113*TY_G29 + 2*TY_B14*TY_G211*TY_G29 + 2*TY_B12*TY_G213*TY_G29 + TY_B34*(2*(TY_G113*TY_G17 + TY_G112*TY_G18 + TY_G111*TY_G19) + pow(TY_G110,2)) + TY_B32*(2*TY_G110*TY_G112 + 2*TY_G113*TY_G19 + pow(TY_G111,2)) + TY_B14*pow(TY_G210,2) + TY_B12*pow(TY_G211,2)
    w[17] = 2*TY_B32*(TY_G111*TY_G112 + TY_G110*TY_G113) + 2*TY_B34*(TY_G110*TY_G111 + TY_G113*TY_G18 + TY_G112*TY_G19) - TY_B25*TY_G110*TY_G210 - TY_B24*TY_G111*TY_G210 - TY_B23*TY_G112*TY_G210 - TY_B22*TY_G113*TY_G210 - TY_B24*TY_G110*TY_G211 - TY_B23*TY_G111*TY_G211 - TY_B22*TY_G112*TY_G211 - TY_B21*TY_G113*TY_G211 - TY_B25*TY_G19*TY_G211 + 2*TY_B14*TY_G210*TY_G211 - TY_B23*TY_G110*TY_G212 - TY_B22*TY_G111*TY_G212 - TY_B21*TY_G112*TY_G212 - TY_B25*TY_G18*TY_G212 - TY_B24*TY_G19*TY_G212 + 2*TY_B12*TY_G211*TY_G212 - TY_B22*TY_G110*TY_G213 - TY_B21*TY_G111*TY_G213 - TY_B25*TY_G17*TY_G213 - TY_B24*TY_G18*TY_G213 - TY_B23*TY_G19*TY_G213 + 2*TY_B12*TY_G210*TY_G213 - TY_B25*TY_G113*TY_G27 - TY_B25*TY_G112*TY_G28 - TY_B24*TY_G113*TY_G28 + 2*TY_B14*TY_G213*TY_G28 - TY_B25*TY_G111*TY_G29 - TY_B24*TY_G112*TY_G29 - TY_B23*TY_G113*TY_G29 + 2*TY_B14*TY_G212*TY_G29 - TY_G214*(TY_B21*TY_G110 + TY_B25*TY_G16 + TY_B24*TY_G17 + TY_B23*TY_G18 + TY_B22*TY_G19 - 2*TY_B14*TY_G27 - 2*TY_B12*TY_G29)
    w[18] = -(TY_B25*TY_G111*TY_G210) - TY_B24*TY_G112*TY_G210 - TY_B23*TY_G113*TY_G210 - TY_B25*TY_G110*TY_G211 - TY_B24*TY_G111*TY_G211 - TY_B23*TY_G112*TY_G211 - TY_B22*TY_G113*TY_G211 - TY_B24*TY_G110*TY_G212 - TY_B23*TY_G111*TY_G212 - TY_B22*TY_G112*TY_G212 - TY_B21*TY_G113*TY_G212 - TY_B25*TY_G19*TY_G212 + 2*TY_B14*TY_G210*TY_G212 - TY_B23*TY_G110*TY_G213 - TY_B22*TY_G111*TY_G213 - TY_B21*TY_G112*TY_G213 - TY_B25*TY_G18*TY_G213 - TY_B24*TY_G19*TY_G213 + 2*TY_B12*TY_G211*TY_G213 - TY_B25*TY_G113*TY_G28 - TY_G214*(TY_B22*TY_G110 + TY_B21*TY_G111 + TY_B25*TY_G17 + TY_B24*TY_G18 + TY_B23*TY_G19 - 2*TY_B12*TY_G210 - 2*TY_B14*TY_G28) - TY_B25*TY_G112*TY_G29 - TY_B24*TY_G113*TY_G29 + 2*TY_B14*TY_G213*TY_G29 + TY_B34*(2*TY_G110*TY_G112 + 2*TY_G113*TY_G19 + pow(TY_G111,2)) + TY_B32*(2*TY_G111*TY_G113 + pow(TY_G112,2)) + TY_B14*pow(TY_G211,2) + TY_B12*pow(TY_G212,2)
    w[19] = 2*TY_B32*TY_G112*TY_G113 + 2*TY_B34*(TY_G111*TY_G112 + TY_G110*TY_G113) - TY_B25*TY_G112*TY_G210 - TY_B24*TY_G113*TY_G210 - TY_B25*TY_G111*TY_G211 - TY_B24*TY_G112*TY_G211 - TY_B23*TY_G113*TY_G211 - TY_B25*TY_G110*TY_G212 - TY_B24*TY_G111*TY_G212 - TY_B23*TY_G112*TY_G212 - TY_B22*TY_G113*TY_G212 + 2*TY_B14*TY_G211*TY_G212 - TY_B24*TY_G110*TY_G213 - TY_B23*TY_G111*TY_G213 - TY_B22*TY_G112*TY_G213 - TY_B21*TY_G113*TY_G213 - TY_B25*TY_G19*TY_G213 + 2*TY_B14*TY_G210*TY_G213 + 2*TY_B12*TY_G212*TY_G213 - TY_B25*TY_G113*TY_G29 - TY_G214*(TY_B23*TY_G110 + TY_B22*TY_G111 + TY_B21*TY_G112 + TY_B25*TY_G18 + TY_B24*TY_G19 - 2*TY_B12*TY_G211 - 2*TY_B14*TY_G29)
    w[20] = -(TY_B25*TY_G113*TY_G210) - TY_B25*TY_G112*TY_G211 - TY_B24*TY_G113*TY_G211 - TY_B25*TY_G111*TY_G212 - TY_B24*TY_G112*TY_G212 - TY_B23*TY_G113*TY_G212 - TY_B25*TY_G110*TY_G213 - TY_B24*TY_G111*TY_G213 - TY_B23*TY_G112*TY_G213 - TY_B22*TY_G113*TY_G213 + 2*TY_B14*TY_G211*TY_G213 - (TY_B24*TY_G110 + TY_B23*TY_G111 + TY_B22*TY_G112 + TY_B21*TY_G113 + TY_B25*TY_G19 - 2*TY_B14*TY_G210 - 2*TY_B12*TY_G212)*TY_G214 + TY_B34*(2*TY_G111*TY_G113 + pow(TY_G112,2)) + TY_B32*pow(TY_G113,2) + TY_B14*pow(TY_G212,2) + TY_B12*pow(TY_G213,2)
    w[21] = TY_B25*(TY_A23*TY_B14*(-3*TY_A52*TY_B24*TY_B25 + (2*TY_A43*TY_B24 + TY_A42*TY_B25)*TY_B34) + TY_B25*(TY_A22*TY_B14*(-(TY_A52*TY_B25) + TY_A43*TY_B34) + TY_A12*(4*TY_A52*TY_B24*TY_B25 - (3*TY_A43*TY_B24 + TY_A42*TY_B25)*TY_B34)))*pow(TY_B34,3)
    w[22] = (-(TY_A23*TY_B14) + TY_A12*TY_B25)*(TY_A52*TY_B25 - TY_A43*TY_B34)*pow(TY_B25,2)*pow(TY_B34,3)
    return {k: v for k, v in locals().items() if k.startswith("TY_")}, w
# fmt: on


def _ty_sigma(s, Z1, Z2, a, b, c1, c2, d1, d2):
    return (-(a / 2.0 + b + c1 * np.exp(-Z1) + c2 * np.exp(-Z2)) / s + a * s**-3 + b * s**-2 + (c1 + d1) / (s + Z1)
            + (c2 + d2) / (s + Z2))  # fmt: skip


def _ty_tau(s, Z1, Z2, a, b, c1, c2):
    return b * s**-2 + a * (s**-3 + s**-2) - (c1 * Z1 * np.exp(-Z1) / (s + Z1) + c2 * Z2 * np.exp(-Z2) / (s + Z2)) / s


def _ty_g(s, phi, Z1, Z2, a, b, c1, c2, d1, d2):
    q = _ty_sigma(s, Z1, Z2, a, b, c1, c2, d1, d2) - np.exp(-s) * _ty_tau(s, Z1, Z2, a, b, c1, c2)
    return s * _ty_tau(s, Z1, Z2, a, b, c1, c2) * np.exp(-s) / (1 - 12 * phi * q)


def sq_two_yukawa_coeffs(q, Z1, Z2, K1, K2, phi, a, b, c1, c2, d1, d2):
    """SqTwoYukawa (q in units of 1/sigma)."""
    q = np.asarray(q, float)
    if Z1 == Z2:
        return np.zeros_like(q)
    v1 = 24 * phi * K1 * math.exp(Z1) * _ty_g(Z1, phi, Z1, Z2, a, b, c1, c2, d1, d2)
    v2 = 24 * phi * K2 * math.exp(Z2) * _ty_g(Z2, phi, Z1, Z2, a, b, c1, c2, d1, d2)
    a0 = a * a
    b0 = -12 * phi * ((a + b) ** 2 / 2 + a * (c1 * math.exp(-Z1) + c2 * math.exp(-Z2)))
    j2, j3, j5 = _sinc_moments(q)
    t1, t2, t3 = a0 * j2, b0 * j3, a0 * phi / 2 * j5
    pc = -24 * phi * (t1 + t2 + t3 + _y_hq(q, Z1, K1, v1) + _y_hq(q, Z2, K2, v2))
    return 1.0 / (1.0 - pc)


def _ty_linear(T, d1, d2):
    """a, b, c1, c2 of the linear part (Cramer's rule, TY_SolveLinearEquations)."""
    det = T["TY_q22"] * d1 * d2

    def lin(p):
        return (T[f"TY_{p}12"] * d2 + T[f"TY_{p}21"] * d1 + T[f"TY_{p}22"] * d1 * d2 + T[f"TY_{p}23"] * d1 * d2**2
                + T[f"TY_{p}32"] * d1**2 * d2) / det  # fmt: skip

    return lin("qa"), lin("qb"), lin("qc1"), lin("qc2")


def _ty_residuals(T, Z1, Z2, phi, d1, d2):
    a, b, c1, c2 = _ty_linear(T, d1, d2)
    r = []
    for Z, c, d in ((Z1, c1, d1), (Z2, c2, d2)):
        sg = _ty_sigma(Z, Z1, Z2, a, b, c1, c2, d1, d2)
        ta = _ty_tau(Z, Z1, Z2, a, b, c1, c2)
        r.append(c + d - 12 * phi * ((c + d) * sg - c * ta * math.exp(-Z)))
    return r


def _ty_polish(T, Z1, Z2, phi, d1, d2):
    """Newton iteration on the two nonlinear equations in (d1, d2) from a root of the polynomial (as the C code since
    2026-12-23): the polynomial coefficients span many decades, its roots are accurate to ~1e-6 only."""
    try:
        return _ty_newton(T, Z1, Z2, phi, d1, d2)
    except ZeroDivisionError:
        return d1, d2


def _ty_newton(T, Z1, Z2, phi, d1, d2):
    f = _ty_residuals(T, Z1, Z2, phi, d1, d2)
    r = math.hypot(*f)
    if not math.isfinite(r):
        return d1, d2
    for _ in range(40):
        if r == 0:
            break
        h1, h2 = 1e-6 * (1 + abs(d1)), 1e-6 * (1 + abs(d2))
        fa, fb = _ty_residuals(T, Z1, Z2, phi, d1 + h1, d2)
        fc, fd = _ty_residuals(T, Z1, Z2, phi, d1 - h1, d2)
        j11, j21 = (fa - fc) / (2 * h1), (fb - fd) / (2 * h1)
        fa, fb = _ty_residuals(T, Z1, Z2, phi, d1, d2 + h2)
        fc, fd = _ty_residuals(T, Z1, Z2, phi, d1, d2 - h2)
        j12, j22 = (fa - fc) / (2 * h2), (fb - fd) / (2 * h2)
        det = j11 * j22 - j12 * j21
        if det == 0 or not math.isfinite(det):
            break
        s1 = (f[0] * j22 - f[1] * j12) / det
        s2 = (f[1] * j11 - f[0] * j21) / det
        lam = 1.0
        for _k in range(20):
            g = _ty_residuals(T, Z1, Z2, phi, d1 - lam * s1, d2 - lam * s2)
            rn = math.hypot(*g)
            if math.isfinite(rn) and rn < r:
                break
            lam /= 2
        else:
            break
        d1, d2, f, r = d1 - lam * s1, d2 - lam * s2, g, rn
        if abs(lam * s1) <= 1e-15 * (1 + abs(d1)) and abs(lam * s2) <= 1e-15 * (1 + abs(d2)):
            break
    return d1, d2


def _ty_solve(Z1, Z2, K1, K2, phi):
    T, w = _ty_reduce(Z1, Z2, K1, K2, phi)

    def Q(x):
        return x * T["TY_B32"] + x**3 * T["TY_B34"]

    def V(x):
        return -sum(x ** (k + 2) * T[f"TY_G1{k + 3}"] for k in range(11))

    def W(x):
        return sum(x ** (k + 1) * T[f"TY_G2{k + 2}"] for k in range(13))

    roots = np.roots(w[::-1])  # w[22] x^22 + ... + w[0]
    sols = []
    for r in roots:
        x, y = r.real, r.imag
        # 2026-12-23 (C and port): imaginary part relative to |x|, Newton polishing of (d1, d2), and no filter
        # g(Z_i) > 0: for repulsive short-ranged terms g(Z_i) of the physical root is ~0 and came out slightly negative
        if abs(y) <= 1e-6 * (1 + abs(x)) and W(x) != 0 and Q(x) != 0:
            try:
                d1, d2 = _ty_polish(T, Z1, Z2, phi, V(x) / W(x), x)
                a, b, c1, c2 = _ty_linear(T, d1, d2)
            except ZeroDivisionError:  # d1 = 0: no solution of the linear system
                continue
            if a > 0 and all(math.isfinite(v) for v in (a, b, c1, c2, d1, d2)):
                sols.append((a, b, c1, c2, d1, d2))
    liu = _ty_solve_liu(Z1, Z2, K1, K2, phi)
    if liu is not None:
        try:
            d1, d2 = _ty_polish(T, Z1, Z2, phi, liu[4], liu[5])
            cand = (*_ty_linear(T, d1, d2), d1, d2)
            liu = cand if all(math.isfinite(v) for v in cand) else liu
        except ZeroDivisionError:
            pass
        sols.append(liu)
    if not sols:
        raise ValueError("two Yukawa: could not solve the equations for this set of parameters")
    if len(sols) == 1 and liu is None:
        return sols[0]
    g = [_ty_core_g(Z1, Z2, K1, K2, phi, s) for s in sols]
    sel = _select_root(g, _ty_core_mean(phi, _sq_hs_py_reduced), [abs(s[4]) + abs(s[5]) for s in sols])
    best = g[sel]
    if best > _TY_UNPHYSICAL:
        warnings.warn(f"two Yukawa: no physical MSA solution found (mean |g(r)| = {best:.2f} inside the hard core); "
                      "S(q) is unreliable",
                      RuntimeWarning, stacklevel=3)
    return sols[sel]


_TY_UNPHYSICAL = 0.05  # mean |g(r)| inside the core above which a solution is not physical (physical ones: ~0.005)


def _ty_core_g(Z1, Z2, K1, K2, phi, s):
    """Mean |g(r)| for 0 < r < sigma of the MSA solution s (zero for the exact g(r)); the selection criterion of the
    C code (sum |g| over the core) normalised by the number of points."""
    return _ty_core_mean(phi, lambda x, phi_: sq_two_yukawa_coeffs(x, Z1, Z2, K1, K2, phi_, *s))


def _ty_core_mean(phi, sq):
    """Mean |g(r)| for 0 < r < sigma of the S(x) given as function sq(x, phi), x = q sigma (grid of TY_SolveEquations)."""
    n = 1 << 14
    dq = 16 * 10 * 2 * math.pi / (n - 1)
    dr, gr = _pair_correlation(phi, dq, sq(dq * np.arange(n), phi))
    m = int(math.floor(1.0 / dr))
    return float(np.mean(np.abs(gr[1:m])))


def _ty_solve_liu(Z1, Z2, K1, K2, phi):
    """(a, b, c1, c2, d1, d2) of the two-Yukawa MSA from Liu, Chen & Chen's algorithm as implemented in sasmodels
    (TwoYukawa.CalTYSk, public domain; sign convention K > 0 repulsive there), or None if sasmodels is not installed
    or finds no solution. Until 2026-12-23 the reduced polynomial of 2Y_TwoYukawa.c (_ty_reduce) had no real root at the
    physical solution for some parameters (e.g. phi = 0.2, K1 = 1, lambda1 = 1/3, K2 = -0.5, lambda2 = 1; a wrong
    coefficient TY_A22, fixed since); Liu's solution is kept as a further candidate, selected by g(r) in the core."""
    try:
        from sasmodels.TwoYukawa.CalTYSk import CalTYSk
    except Exception:  # noqa: BLE001 -- optional
        return None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _sk, count, _r, _g, _err, c = CalTYSk(Z1, Z2, -K1, -K2, phi, np.array([1.0]), warnFlag=False)
    except Exception:  # noqa: BLE001 -- no solution
        return None
    if count < 1:
        return None
    _a00, _b00, _v1, _v2, a, b, c1, d1, c2, d2 = (float(x) for x in c)
    return a, b, c1, c2, d1, d2


_Y2_CACHE = {}


def _ty_params(p):
    R, K1, l1, K2, l2 = p[:5]
    if R < 0 or l1 <= 0 or l2 <= 0:
        raise ValueError("R >= 0, lambda1 > 0 and lambda2 > 0 required")
    phi = _yukawa_phi(R, p[5], p[6])
    Z1, Z2 = 1.0 / l1, 1.0 / l2
    Z1 = 0.001 if abs(Z1) < 0.001 else Z1
    Z2 = 0.001 if abs(Z2) < 0.001 else Z2
    K1 = math.copysign(_K_MIN, K1) if abs(K1) < _K_MIN else K1  # C 2026-12-13: keeps the sign; 2026-12-23: 1e-4
    K2 = math.copysign(_K_MIN, K2) if abs(K2) < _K_MIN else K2
    if Z2 > Z1:
        Z1, Z2, K1, K2 = Z2, Z1, K2, K1
    if abs(Z1 - Z2) < 0.001:
        K2 = K1 + K2
        K1 = 0.001 * K2
        Z1 = 2 * Z2
    return R, phi, Z1, Z2, K1, K2


def _sq_two_yukawa(q, p, psi=None):
    """Two-Yukawa MSA S(q): U/kT = -K1 exp(-(r/sigma-1)/lambda1) sigma/r - K2 exp(-(r/sigma-1)/lambda2) sigma/r."""
    p = _p(p, 7)
    R, phi, Z1, Z2, K1, K2 = _ty_params(p)
    q = np.asarray(q, float)
    if phi == 0:
        return np.ones_like(q)
    key = (Z1, Z2, K1, K2, phi)
    if key not in _Y2_CACHE:
        if len(_Y2_CACHE) > 64:
            _Y2_CACHE.clear()
        _Y2_CACHE[key] = _ty_solve(Z1, Z2, K1, K2, phi)
    return sq_two_yukawa_coeffs(q * R * 2.0, Z1, Z2, K1, K2, phi, *_Y2_CACHE[key])


_add("sq_two_yukawa", _sq_two_yukawa, ["R", "K1", "lambda1", "K2", "lambda2", "phi", "molarity"],
     {0: (5.0, 50.0, "log"), 1: (3.0, 8.0, "lin"), 2: (0.08, 0.15, "log"), 3: (-1.5, -0.5, "lin"), 4: (0.4, 0.7, "log"),
      5: (0.05, 0.25, "lin")}, rtol=1e-6, source=_TY + "two_yukawa.c",
     notes="Polynomial of degree 22 solved with numpy.roots (C: Jenkins-Traub cpoly), roots polished by Newton "
           "iteration on the two nonlinear equations (C and port, 2026-12-23): the coefficients a..d2 agree to "
           "~1e-10. All real roots with a > 0 are candidates, the most physical one (smallest mean |g(r)| inside the "
           "core; within the transform noise of the hard-sphere S(q) the smallest |d1| + |d2|, C and port "
           "2026-12-23) is used; |K| < 1e-4 is set to +-1e-4 (was 1e-3); Liu's algorithm (sasmodels TwoYukawa, if installed) adds a candidate. Until 2026-12-23 a "
           "wrong coefficient (TY_A22) made C and port miss the physical root for some parameters (see sasfit_bugs.md)")


# ---- clusteryukawa, extended_cluster_structure_factor, pickering --------------------------------------------------
def _sq_clusteryukawa(q, p, psi=None):
    """One-Yukawa S(q) times the 1D paracrystal S(q) of clusters (port of sq_paracrystal_1d_random, sub-batch sqother)."""
    p = _p(p, 8)
    R, K, lam, phi, mol, D, n, Dl = p[:8]
    if R < 0 or lam < 0 or phi <= 0 or mol < 0 or D < 0 or n < 0 or Dl < 0:
        raise ValueError("clusteryukawa: R, lambda, molarity, D, n, Delta >= 0 and phi > 0 required")
    from . import get

    s1 = _sq_one_yukawa(q, [R, K, lam, 0.0, 0.0, phi, mol])
    s2 = get("sq_paracrystal_1d_random").intensity(np.asarray(q, float), np.array([D, Dl, n, 0.0, 0.0, 0.0]))
    return s1 * s2


def _sq_extended_cluster(q, p, psi=None):
    """Hard-sphere PY S(q) plus the DAB-type cluster term: S = S_HS + (N - S_HS) P_c(q)."""
    p = _p(p, 4)
    R, phi, xi, eps = p[:4]
    if R <= 0 or phi < 0 or phi > 1 or xi < 0 or eps <= 0:
        raise ValueError("extended cluster: R > 0, xi >= 0, 0 <= phi <= 1, epsilon > 0 required")
    from .aniso import ff_dab_epsilon

    q = np.asarray(q, float)
    if xi == 0:  # no clusters (C 2026-12-13: was 0/0)
        return hs_py(q, R, phi)
    VC = xi**3 * 8 * math.pi * eps
    N = VC / (4.0 / 3.0 * math.pi * R**3)
    PC = ff_dab_epsilon(q, np.array([xi, eps, 1.0, 1.0])) / (VC * VC)
    SHS = hs_py(q, R, phi)
    return SHS + (N - SHS) * PC


def _sq_pickering(q, p, psi=None):
    """Particles on the surface of a droplet (Pickering emulsion): 1 + (n-1) j0(q (R_o + delta R_p))^2."""
    p = _p(p, 4)
    Ro, Rp, d, n = p[:4]
    if Ro < 0 or Rp < 0 or d < 0 or n < 1:
        raise ValueError("Pickering: R_o, R_p, delta >= 0 and n >= 1 required")
    u = np.asarray(q, float) * (Ro + d * Rp)
    us = np.where(u == 0, 1.0, u)
    j0 = np.where(u == 0, 1.0, np.sin(us) / us)
    return j0**2 * (math.floor(n + 0.5) - 1.0) + 1.0  # C: lround(n), n >= 1


_add("sq_clusteryukawa", _sq_clusteryukawa, ["R", "K", "lambda", "phi", "molarity", "D", "n", "Delta"],
     {0: (5.0, 30.0, "log"), 1: (-2.0, 2.0, "lin"), 2: (0.3, 2.0, "log"), 3: (0.01, 0.2, "lin"), 5: (20.0, 80.0, "lin"),
      6: (1.0, 6.0, "lin"), 7: (1.0, 10.0, "lin")}, rtol=1e-6, source="plugins/clusteryukawa/sasfit_sq_clusteryukawa.c",
     notes="needs the port of sq_paracrystal_1d_random (sq_1d, sub-batch sqother)")
_add("sq_extended_cluster_sq", _sq_extended_cluster, ["R", "phi", "xi", "epsilon"],
     {0: (5.0, 50.0, "log"), 1: (0.01, 0.4, "lin"), 2: (10.0, 200.0, "log"), 3: (0.5, 2.0, "lin")}, rtol=1e-9,
     source="plugins/extended_cluster_structure_factor/sasfit_sq_extended_cluster_sq.c")
_add("sq_s_pp_pickering", _sq_pickering, ["R_o", "R_p", "delta", "n"],
     {0: (100.0, 1000.0, "log"), 1: (5.0, 50.0, "log"), 2: (0.0, 1.0, "lin"), 3: (1.0, 100.0, "log")},
     source="plugins/pickering/sasfit_sq_s_pp_pickering.c")


# ---- baba_ahmed: PY hard spheres plus screened Coulomb tail (Baba-Ahmed et al.), lengths in nm, q in 1/nm ----------
def _ba_c0(x, eta):
    a = -24.0 * eta * (1.0 + 2.0 * eta) ** 2 / (1.0 - eta) ** 4
    b = 36.0 * eta * eta * (2.0 + eta) ** 2 / (1.0 - eta) ** 4
    s, c = np.sin(x), np.cos(x)
    return (a * (s - x * c) + b * ((2.0 / x**2 - 1.0) * x * c + 2.0 * s - 2.0 / x)
            - eta * a / 2.0 * (24.0 / x**3 + 4.0 * (1.0 - 6.0 / x**2) * s - (1.0 - 12.0 / x**2 + 24.0 / x**4) * x * c)) / x**3


def _sq_baba_ahmed_1(q, p, psi=None):
    p = _p(p, 6)
    D, psi0, eps, eta, kD, T = p[:6]
    kb = 1.3806503e-23
    beta = 1.0 / (kb * T)
    s = kD * 1e9 * D * 1e-9
    gamm = beta * math.pi * eps * D * 1e-9 * psi0 * psi0
    x = np.asarray(q, float) * D
    ncq = _ba_c0(x, eta) - 24.0 * eta * gamm * (x * np.cos(x) + s * np.sin(x)) / (x * (x * x + s * s))
    return 1.0 / (1.0 - ncq)


_KB2, _E0, _EPS02, _NA2 = 1.3806504e-23, 1.602176487e-19, 8.854187817e-12, 6.02214179e23


def _ba2(q, r_eff, zp, epsr, mB, zB, eta, T):
    d = 2.0 * r_eff
    vp = 4.0 / 3.0 * math.pi * (r_eff * 1e-9) ** 3
    eps = epsr * _EPS02
    im = 0.5 * (2.0 * mB * 1e3 * zB * zB + zp * eta / (vp * _NA2))
    beta = 1.0 / (_KB2 * T)
    kd = math.sqrt(2.0 * _NA2 * _E0**2 * im * beta / eps)
    s = kd * d * 1e-9
    psi0 = zp * _E0 / (math.pi * eps * d * 1e-9 * (2.0 + s))
    x = np.asarray(q, float) * d
    ncq = _ba_c0(x, eta) - (24.0 * math.pi * eta * eps * psi0 * psi0 * d * 1e-9 * (x * np.cos(x) + s * np.sin(x))
                            / (x * (x * x + s * s) * _KB2 * T))  # fmt: skip
    return 1.0 / (1.0 - ncq)


def _sq_baba_ahmed_2(q, p, psi=None):
    p = _p(p, 7)
    return _ba2(q, *p[:7])


def _sq_baba_ahmed_syl(q, p, psi=None):
    p = _p(p, 8)
    r_ref, alpha, zp, epsr, mB, zB, eta_ref, T = p[:8]
    if r_ref < 0:
        raise ValueError(f"r_ref({r_ref}) < 0")
    return _ba2(q, r_ref * alpha, zp, epsr, mB, zB, eta_ref * alpha**3, T)


_BA = "plugins/baba_ahmed/sasfit_sq_baba_ahmed_"
_add("sq_baba_ahmed_1", _sq_baba_ahmed_1, ["D_eff", "psi0_eff", "epsilon", "eta", "kD", "T"],
     {0: (5.0, 50.0, "log"), 1: (0.005, 0.05, "lin"), 2: (6e-10, 7.1e-10, "lin"), 3: (0.01, 0.3, "lin"),
      4: (0.1, 2.0, "log"), 5: (280.0, 330.0, "lin")}, rtol=1e-9, source=_BA + "1.c",
     notes="D_eff in nm, q in 1/nm, kD in 1/nm, psi0 in V, epsilon in F/m")
_add("sq_baba_ahmed_2", _sq_baba_ahmed_2, ["r_eff", "z_p", "epsilon_r", "mB", "zB", "eta", "T"],
     {0: (2.0, 25.0, "log"), 1: (1.0, 50.0, "lin"), 2: (70.0, 80.0, "lin"), 3: (1e-4, 0.1, "log"), 4: (1.0, 2.0, "lin"),
      5: (0.01, 0.3, "lin"), 6: (280.0, 330.0, "lin")}, rtol=1e-9, source=_BA + "2.c", notes="r_eff in nm, q in 1/nm")
_add("sq_baba_ahmed_syl", _sq_baba_ahmed_syl, ["r_ref", "alpha", "z_p", "epsilon_r", "mB", "zB", "eta_ref", "T"],
     {0: (2.0, 25.0, "log"), 1: (0.8, 1.2, "lin"), 2: (1.0, 50.0, "lin"), 3: (70.0, 80.0, "lin"), 4: (1e-4, 0.1, "log"),
      5: (1.0, 2.0, "lin"), 6: (0.01, 0.2, "lin"), 7: (280.0, 330.0, "lin")}, rtol=1e-9, source=_BA + "syl.c",
     notes="r_eff = alpha r_ref, eta = eta_ref alpha^3 (swelling)")


# ---- triax_ellip_shell x baba_ahmed_syl (form factor times structure factor in one function) ------------------------
def _triax_ba(variant):
    def f(q, p, psi=None):
        from .triax_ellip_shell import syl

        p = _p(p, 15)
        a, db, dc, t, phi, alpha = p[0], abs(p[1]), abs(p[2]), p[3], p[7], p[9]
        b = a + db
        c = b + dc
        P = syl(q, np.concatenate([[a, db, dc], p[3:9]]))
        if variant == 1:  # as in C: r_ref = c alpha, eta_ref = phi r_ref^3/(a b c) (baba_ahmed_syl scales once more)
            r_ref = c * alpha
            eta_ref = phi * r_ref**3 / (a * b * c)
        else:
            r_ref = alpha * (a * b * c) ** (1.0 / 3.0)
            eta_ref = phi * alpha**3
        return P * _sq_baba_ahmed_syl(q, [r_ref, alpha, p[10], p[11], p[12], p[13], eta_ref, p[14]])

    return f


def _triax_ba_v(x, p, dist=0):
    from .triax_ellip_shell import syl_v

    p = np.asarray(p, float)
    return syl_v(x, np.concatenate([[p[0], abs(p[1]), abs(p[2])], p[3:9]]), dist)


_TBP = ["a", "delta_b", "delta_c", "t", "eta_c", "eta_sh_dry", "eta_sol", "phi", "v_pol_ap", "alpha", "z_p",
        "epsilon_r", "mB", "zB", "T"]
_TBS = {0: (2.0, 15.0, "log"), 1: (0.0, 5.0, "lin"), 2: (0.0, 5.0, "lin"), 3: (2.0, 6.0, "lin"), 4: (-1.0, 3.0, "lin"),
        5: (0.0, 2.0, "lin"), 6: (-0.5, 0.5, "lin"), 7: (0.01, 0.2, "lin"), 8: (0.0, 0.5, "lin"), 9: (0.9, 1.1, "lin"),
        10: (1.0, 30.0, "lin"), 11: (70.0, 80.0, "lin"), 12: (1e-3, 0.1, "log"), 13: (1.0, 2.0, "lin"),
        14: (280.0, 330.0, "lin")}
for _k in (1, 2):
    _add(f"ff_triax_ellip_shell_sq_baba_ahmed_{_k}", _triax_ba(_k), _TBP, _TBS, rtol=1e-8, volume=_triax_ba_v,
         source=f"plugins/triax_ellip_shell/sasfit_ff_triax_ellip_shell_sq_baba_ahmed_{_k}.c", c_integrates=True,
         group="ff_plugins_triax_ellshells",
         notes="ff_triax_ellip_shell_syl times sq_baba_ahmed_syl; "
               + ("r_ref = c alpha" if _k == 1 else "r_ref = alpha (a b c)^(1/3), eta_ref = phi alpha^3"))


# ---- sq_of_oz_solver: S(q) tables of the OZ solver, Akima interpolation in q sigma ----------------------------------
# In SASfit the Tcl OZ solver fills six tables through sq_sq_oz_<n>_v(dist = number of points, xarr = q sigma,
# yarr = S); sq_sq_oz_<n>(q) interpolates at q 2R (Akima) and returns 1 without a table or outside its range.
# Here set_oz_table(n, qsigma, S) fills the table (e.g. from pyOZsolver results).
_OZ_TABLES = {}


def set_oz_table(n, qsigma, S):
    """Store the S(q sigma) table n (1..6) used by sq_sq_oz_<n>; qsigma strictly increasing, >= 5 points."""
    from scipy.interpolate import Akima1DInterpolator

    x = np.asarray(qsigma, float)
    y = np.asarray(S, float)
    if x.size < 5 or np.any(np.diff(x) <= 0):
        raise ValueError("the OZ table needs >= 5 points with strictly increasing q sigma")
    _OZ_TABLES[int(n)] = (x[0], x[-1], Akima1DInterpolator(x, y))


def clear_oz_table(n=None):
    if n is None:
        _OZ_TABLES.clear()
    else:
        _OZ_TABLES.pop(int(n), None)


def _sq_oz(n):
    def f(q, p, psi=None):
        p = _p(p, 1)
        if p[0] < 0:
            raise ValueError(f"R({p[0]}) < 0")
        x = np.asarray(q, float) * 2 * p[0]
        if n not in _OZ_TABLES:
            return np.ones_like(x)
        lo, hi, spl = _OZ_TABLES[n]
        inside = (x >= lo) & (x <= hi)
        return np.where(inside, spl(np.clip(x, lo, hi)), 1.0)

    return f


for _n in range(1, 7):
    _add(f"sq_sq_oz_{_n}", _sq_oz(_n), ["R"], {0: (1.0, 50.0, "log")}, reentrant=False,
         source=f"plugins/sq_of_oz_solver/sasfit_sq_sq_oz_{_n}.c",
         notes="S(q) table set with ports.sqliquid.set_oz_table (C: filled by the SASfit OZ solver); Akima interpolation "
               "in q 2R, 1 outside the table")


# ---- RFA: rational-function approximation for piecewise-constant potentials (port of RFA/rfa_piecewise.c) ----------
def _rfa_derived(n, eta, lam, A, B):
    C = [0.0, 0.0, 0.0, 0.0]
    for j in range(1, n + 1):
        dj = lam[j] - 1.0
        for k in range(1, 5):
            C[k - 1] += A[j] * dj**k - k * B[j] * dj ** (k - 1)
    C1, C2, C3, C4 = C
    B0 = (1.0 + C1 + 0.5 * eta * (1.0 + 4.0 * C1 + 6.0 * C2 + 4.0 * C3 + C4)) / (1.0 + 2.0 * eta)
    S1 = B0 - (1.0 + C1)
    S2 = 0.5 * (1.0 + 2.0 * C1 + C2) - B0
    S3 = 0.5 * B0 - 1.0 / (12.0 * eta) - (1.0 / 6.0) * (1.0 + 3.0 * C1 + 3.0 * C2 + C3)
    A0 = 1.0 - sum(A[1 : n + 1])
    s = np.roots([S3, S2, S1, 1.0])
    if s.size != 3 or not np.all(np.isfinite(s)):
        return None
    Sp = S1 + 2.0 * S2 * s + 3.0 * S3 * s * s
    return {"A0": A0, "B0": B0, "S1": S1, "S2": S2, "S3": S3, "s": s, "Sp": Sp}


def _rfa_residual(n, eta, lam, beps, A, B, d, with40):
    s, Sp = d["s"], d["Sp"]
    running = np.zeros(3, complex)
    r39, r40 = [], []
    for j in range(1, n + 1):
        running = running + (A[j - 1] + B[j - 1] * s) * np.exp(-lam[j - 1] * s)
        factor = np.exp(lam[j] * s) / Sp * running
        mult = math.exp(beps[j] - beps[j + 1]) - 1.0
        r39.append(B[j] / d["S3"] - mult * np.sum(s * factor).real)
        if with40:
            r40.append(A[j] / d["S3"] - B[j] * d["S2"] / d["S3"] ** 2 - mult * np.sum(s * s * factor).real)
    return r39 + r40


def _rfa_solve(variant, eta, lam_steps, beps_steps, check_gr=True):
    """Solve RFA1/RFA2; beps_steps are the step energies beta u_j (> 0 shoulder, < 0 well) as in rfa_piecewise.c.

    check_gr: also require g(r) >= 0 in the first shell, as the SASfit plugin does (rfa1_solve itself does not)."""
    try:
        return _rfa_solve1(variant, eta, lam_steps, beps_steps, check_gr=check_gr)
    except ValueError:
        pass
    # continuation in the well depths (the C plugin warm-starts from the previous parameters)
    x = None
    for f in np.linspace(0.1, 1.0, 10):
        x = _rfa_solve1(variant, eta, lam_steps, [f * b for b in beps_steps], x0_in=x, raw=True)
    return _rfa_solve1(variant, eta, lam_steps, beps_steps, x0_in=x, check_gr=check_gr)


def _rfa_solve1(variant, eta, lam_steps, beps_steps, x0_in=None, raw=False, check_gr=True):
    from scipy import optimize

    n = len(lam_steps)
    lam = [1.0] + list(lam_steps)
    if any(lam[j] <= lam[j - 1] for j in range(1, n + 1)):
        raise ValueError("RFA: the step positions lambda must increase")
    beps = [0.0] + list(beps_steps) + [0.0]
    a = [math.exp(-beps[j + 1]) - math.exp(-beps[j]) for j in range(1, n + 1)]

    def unpack(x):
        if variant == 1:
            return [0.0] + a, [0.0] + list(x)
        return [0.0] + list(x[:n]), [0.0] + list(x[n:])

    def F(x):
        A, B = unpack(x)
        d = _rfa_derived(n, eta, lam, A, B)
        if d is None:
            return np.full(len(x), 1e10)
        A[0], B[0] = d["A0"], d["B0"]
        return np.array(_rfa_residual(n, eta, lam, beps, A, B, d, variant == 2))

    x0 = np.array([lam[j] * a[j - 1] for j in range(1, n + 1)]) if variant == 1 else \
        np.array(a + [lam[j] * a[j - 1] for j in range(1, n + 1)])
    if x0_in is not None:
        x0 = np.asarray(x0_in, float)
    best = None
    for method, opts in (("hybr", {"xtol": 1e-14, "maxfev": 20000}), ("lm", {"xtol": 1e-15, "ftol": 1e-15, "maxiter": 20000})):
        sol = optimize.root(F, x0, method=method, options=opts)
        if np.all(np.abs(F(sol.x)) < 1e-9):
            best = sol.x
            break
    if best is None:
        raise ValueError("RFA: did not converge (no solution in this region of the parameters)")
    if raw:
        return best
    A, B = unpack(best)
    d = _rfa_derived(n, eta, lam, A, B)
    A[0], B[0] = d["A0"], d["B0"]
    res = {"n": n, "eta": eta, "lam": lam, "A": A, "B": B, "d": d}
    # physical check of the C plugin: g(r) >= 0 in the first coordination shell
    if check_gr:
        for r in np.arange(1.0, 2.0, 0.005):
            if _rfa_rdf(res, r) < 0.0:
                raise ValueError("RFA: converged, but g(r) < 0 in the first shell (no physical solution)")
    return res


def _rfa_rdf(sol, r):
    d = sol["d"]
    tot = 0.0
    for j in range(sol["n"] + 1):
        rr = r - sol["lam"][j]
        if rr >= 0.0:
            num = sol["A"][j] + sol["B"][j] * d["s"]
            tot += (-np.sum(num / d["Sp"] * d["s"] * np.exp(d["s"] * rr)) / (12.0 * sol["eta"])).real
    return tot / r


def _rfa_poly_taylor(d, order):
    p = np.zeros(order + 1)
    p[0] = 1.0
    for k in range(1, order + 1):
        p[k] = -(d["S1"] * p[k - 1] + (d["S2"] * p[k - 2] if k >= 2 else 0.0) + (d["S3"] * p[k - 3] if k >= 3 else 0.0))
    return p


def _rfa_hs_taylor(sol, order, shift):
    d = sol["d"]
    p = _rfa_poly_taylor(d, order)
    out = np.zeros(order + 1)
    for j in range(sol["n"] + 1):
        pk1 = np.concatenate([[0.0], p[:-1]])
        r = -(sol["A"][j] * p + sol["B"][j] * pk1) / (12.0 * sol["eta"])
        c = -(sol["lam"][j] - shift)
        e = np.array([c**k / math.factorial(k) for k in range(order + 1)])
        out += np.array([np.dot(r[: k + 1], e[k::-1]) for k in range(order + 1)])
    return out


def _rfa_sq(sol, q):
    """rfa_structure_factor: series in q below half the smallest root modulus, else the closed form."""
    q = np.asarray(q, float)
    d, eta = sol["d"], sol["eta"]
    rho = 6.0 * eta / math.pi
    qsw = 0.5 * np.min(np.abs(d["s"]))
    h = _rfa_hs_taylor(sol, 16, 0.0)
    k = h[3:]
    l = np.zeros(14)
    for m in range(14):
        l[m] = (h[m] - sum(12.0 * eta * k[i] * l[m - i] for i in range(1, m + 1))) / (12.0 * eta * k[0])
    ser = np.zeros_like(q)
    sign, qp = 1.0, np.ones_like(q)
    for kk in range(6):
        idx = 3 + 2 * kk
        if idx > 13:
            break
        ser = ser + sign * l[idx] * qp
        sign, qp = -sign, qp * q * q
    ser = 1.0 - 4.0 * math.pi * rho * ser

    def G(s):
        den = 1.0 + d["S1"] * s + d["S2"] * s * s + d["S3"] * s**3
        Ft = sum(-(sol["A"][j] + sol["B"][j] * s) / (12.0 * eta * den) * np.exp(-(sol["lam"][j] - 1.0) * s)
                 for j in range(sol["n"] + 1))  # fmt: skip
        es = np.exp(-s)
        return s * Ft * es / (1.0 + 12.0 * eta * Ft * es)

    qs = np.where(np.abs(q) < qsw, 1.0, q)
    s = 1j * qs
    full = (1.0 - 2.0 * math.pi * rho * (G(s) - G(-s)) / s).real
    return np.where(np.abs(q) < qsw, ser, full)


_RFA_CACHE = {}


def _sq_rfa_pw(variant, nsteps):
    def f(q, p, psi=None):
        p = _p(p, 2 + 2 * nsteps)
        R = p[0]
        lam = list(p[1 : 1 + nsteps])
        beps = list(p[1 + nsteps : 1 + 2 * nsteps])
        eta = p[1 + 2 * nsteps]
        if R <= 0 or lam[0] <= 1 or eta <= 0 or eta >= 1:
            raise ValueError("RFA: RADIUS > 0, LAMBDA > 1 and 0 < VOLFRACTION < 1 required")
        key = (variant, eta, *lam, *beps)
        if key not in _RFA_CACHE:
            if len(_RFA_CACHE) > 64:
                _RFA_CACHE.clear()
            _RFA_CACHE[key] = _rfa_solve(variant, eta, lam, beps)
        return _rfa_sq(_RFA_CACHE[key], np.asarray(q, float) * 2.0 * R)

    return f


def rfa_solve(variant, eta, lam_steps, beps_steps, check_gr=True):
    """Public form of the RFA solve (used by pysasfit.oz.rfaWrapper); raises ValueError without a solution."""
    return _rfa_solve(variant, eta, lam_steps, beps_steps, check_gr=check_gr)


def rfa_sq(sol, k):
    """S(k) of rfa_structure_factor, k = q sigma, for a solution of rfa_solve."""
    return _rfa_sq(sol, k)


_RFAS = "plugins/RFA/sasfit_sq_"
for _v in (1, 2):
    _add(f"sq_RFA{_v}", _sq_rfa_pw(_v, 1), ["RADIUS", "LAMBDA", "EPSILON_OVER_KT", "VOLFRACTION"],
         {0: (5.0, 50.0, "log"), 1: (1.05, 1.5, "lin"), 2: (0.0, 1.0, "lin"), 3: (0.05, 0.3, "lin")}, rtol=1e-7,
         source=_RFAS + f"RFA{_v}.c",
         notes=f"RFA{_v} (Santos, Yuste, Lopez de Haro) for a square well/shoulder; MINPACK hybr instead of GSL hybrids "
               "(residual 1e-11 in C); the C plugin returns 1 (with a message) where the port raises: no convergence "
               "or g(r) < 0 in the first shell")
    _add(f"sq_RFA{_v}_3step", _sq_rfa_pw(_v, 3),
         ["RADIUS", "LAMBDA1", "LAMBDA2", "LAMBDA3", "EPS1_OVER_KT", "EPS2_OVER_KT", "EPS3_OVER_KT", "VOLFRACTION"],
         {0: (5.0, 50.0, "log"), 1: (1.05, 1.15, "lin"), 2: (1.2, 1.3, "lin"), 3: (1.35, 1.5, "lin"),
          4: (0.0, 1.0, "lin"), 5: (0.0, 0.6, "lin"), 6: (0.0, 0.3, "lin"), 7: (0.05, 0.3, "lin")}, rtol=1e-7,
         source=_RFAS + f"RFA{_v}_3step.c", notes=f"RFA{_v} with three potential steps")


# ---- sq_two_yukawa_gr: g(r) of the two-Yukawa MSA (port of sasfit_sq_two_yukawa_gr.c, argument r) -------------------
def _steffen(x, y, xi):
    """GSL steffen interpolation (monotone cubic Hermite, end slopes = first/last secant)."""
    h = np.diff(x)
    s = np.diff(y) / h
    yp = np.empty_like(y)
    yp[0], yp[-1] = s[0], s[-1]
    p = (s[:-1] * h[1:] + s[1:] * h[:-1]) / (h[:-1] + h[1:])
    yp[1:-1] = (np.sign(s[:-1]) + np.sign(s[1:])) * np.minimum(np.minimum(np.abs(s[:-1]), np.abs(s[1:])), 0.5 * np.abs(p))
    i = np.clip(np.searchsorted(x, xi, side="right") - 1, 0, x.size - 2)
    dx = xi - x[i]
    c = (3.0 * s[i] - 2.0 * yp[i] - yp[i + 1]) / h[i]
    d = (yp[i] + yp[i + 1] - 2.0 * s[i]) / h[i] ** 2
    return y[i] + dx * (yp[i] + dx * (c + dx * d))


_GR_CACHE = {}


def _sq_two_yukawa_gr(r, p, psi=None):
    """g(r) from the Fourier transform of the two-Yukawa S(q) on 65536 points (q sigma = 0.004 i), Steffen
    interpolation as in the C code (C fixed 2026-11-27: reduced units in the transform and no index offset)."""
    p = _p(p, 7)
    R, phi, Z1, Z2, K1, K2 = _ty_params(p)
    key = (R, phi, Z1, Z2, K1, K2)
    if key not in _GR_CACHE:
        coef = _ty_solve(Z1, Z2, K1, K2, phi)
        N = 65536
        dq = 2e-3 / R
        Sq = sq_two_yukawa_coeffs(np.arange(N) * dq * R * 2.0, Z1, Z2, K1, K2, phi, *coef)
        dr, gr = _pair_correlation(phi, dq * R * 2.0, Sq)
        dr *= 2.0 * R
        if len(_GR_CACHE) > 8:
            _GR_CACHE.clear()
        _GR_CACHE[key] = (dr, np.arange(N) * dr, gr)
    dr, rV, gr = _GR_CACHE[key]
    r = np.abs(np.asarray(r, float))
    out = _steffen(rV, gr, np.clip(r, rV[0], rV[-1]))
    return np.where(r < dr, 0.0, np.where(r > rV.size * dr, 1.0, out))


_add("sq_two_yukawa_gr", _sq_two_yukawa_gr, ["R", "K1", "lambda1", "K2", "lambda2", "phi", "molarity"],
     {0: (5.0, 50.0, "log"), 1: (3.0, 8.0, "lin"), 2: (0.08, 0.15, "log"), 3: (-1.5, -0.5, "lin"), 4: (0.4, 0.7, "log"),
      5: (0.05, 0.25, "lin")}, rtol=1e-6, source=_TY + "two_yukawa_gr.c",
     notes="argument r. C fixed 2026-11-27: the transform used the dimensional dq (g(r) ~ 1 inside the core) and "
           "shifted S(q) and g(r) by one grid point; R_old was never updated")
