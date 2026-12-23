"""Python ports of the last SASfit plugin functions (batch 10 / leftovers, 2026-11-28).

sq_two_piecewise_constant (hs_plus_shoulder_or_well): rational-function approximation (RFA) for hard spheres with
a two-step piecewise-constant potential (Santos, Yuste, Lopez de Haro et al., PRE 98, 012138 (2018)). Further
ports of this sub-batch are appended below. Details in BATCH_NOTES.md of the sub-batch.
"""

from __future__ import annotations

import os

import numpy as np
from scipy import optimize

SPECS = []
_SRC = "plugins/"

# SASfit's eps "robertus_p" selects the variant of sq_two_piecewise_constant: 1 = RFA1 (A_j fixed by the contact
# values, B_j solved), 2 = RFA2 (A_j and B_j solved), else the mean of both. SASfit's default robertus_p is 13
# (it is also the Gauss-Legendre order of the opo integrals), i.e. the mean of RFA1 and RFA2. The C reference
# build reads it from PORTREF_ROBERTUS_P (default 13); the port uses the same default.
ROBERTUS_P = float(os.environ.get("PORTREF_ROBERTUS_P", "13"))


def _p(p, n):
    p = np.asarray(p, float)
    if p.size < n:
        p = np.concatenate([p, np.zeros(n - p.size)])
    return p


def _add(name, f, pars, sample, rtol=1e-10, source="", notes="", **kw):
    SPECS.append({"name": name, "intensity": f, "parameters": pars, "sample": sample, "rtol": rtol,
                  "source": source, "notes": notes, **kw})  # fmt: skip


_K_SERIES = 0.25


# ---- two-step piecewise-constant potential (RFA) -----------------------------------------------------------------
class _TPC:
    def __init__(self, eta, L1, L2, e1, e2):
        self.eta, self.L1, self.L2, self.e1, self.e2 = eta, L1, L2, e1, e2

    def S(self, B1, A1, B2, A2):
        eta, d1, d2 = self.eta, self.L1 - 1.0, self.L2 - 1.0

        def C(k):
            return A1 * d1**k - k * B1 * d1 ** (k - 1) + A2 * d2**k - k * B2 * d2 ** (k - 1)

        C1, C2, C3, C4 = C(1), C(2), C(3), C(4)
        B0 = C1 + 0.5 * eta / (1 + 2 * eta) * (6 * C2 + 4 * C3 + C4) + (1 + 0.5 * eta) / (1 + 2 * eta)
        S1 = -1 + B0 - C1
        S2 = 0.5 - B0 + C1 + 0.5 * C2
        S3 = 0.5 * B0 - 0.5 * C1 - 0.5 * C2 - C3 / 6.0 - (1 + 2 * eta) / (12 * eta)
        return B0, S1, S2, S3

    def residuals(self, B1, A1, B2, A2, with_a):
        B0, S1, S2, S3 = self.S(B1, A1, B2, A2)
        A0 = 1 - A1 - A2
        r = np.roots([S3, S2, S1, 1.0]).astype(complex)  # roots of 1 + S1 s + S2 s^2 + S3 s^3
        z = S1 + 2 * S2 * r + 3 * S3 * r * r
        L1, L2 = self.L1, self.L2
        t0 = (A0 + B0 * r) * np.exp(-r)
        t1 = (A1 + B1 * r) * np.exp(-L1 * r)
        f1 = np.exp(self.e1 - self.e2) - 1
        f2 = np.exp(self.e2) - 1
        yB1 = np.sum(r * np.exp(L1 * r) / z * t0) * f1 * S3 - B1
        yB2 = np.sum(r * np.exp(L2 * r) / z * (t0 + t1)) * f2 * S3 - B2
        if not with_a:
            return yB1, yB2
        yA1 = np.sum(r * r * np.exp((L1 - 1) * r) / z * (A0 + B0 * r)) * f1 * S3 * S3 - A1 * S3 + B1 * S2
        yA2 = np.sum(r * r * np.exp(L2 * r) / z * (t0 + t1)) * f2 * S3 * S3 - A2 * S3 + B2 * S2
        return yB1, yA1, yB2, yA2

    def a_contact(self):
        return np.exp(-self.e2) - np.exp(-self.e1), 1 - np.exp(-self.e2)

    def solve1(self):
        A1, A2 = self.a_contact()

        def f(x):
            yb1, yb2 = self.residuals(x[0] + 1j * x[1], A1, x[2] + 1j * x[3], A2, False)
            return [yb1.real, yb1.imag, yb2.real, yb2.imag]

        s = optimize.root(f, [10.0, 0.0, 0.0, 0.0], method="hybr", options={"xtol": 1e-13})
        if not s.success or np.max(np.abs(f(s.x))) > 1e-8:
            # continuation in the well depths from the hard-sphere solution B = 0 (C: warm start from the
            # previous call, which only works if that one converged)
            x = np.zeros(4)
            e1, e2 = self.e1, self.e2
            try:
                for fac in np.linspace(0.05, 1.0, 20):
                    self.e1, self.e2 = fac * e1, fac * e2
                    A1, A2 = self.a_contact()
                    s = optimize.root(f, x, method="hybr", options={"xtol": 1e-13})
                    x = s.x
            finally:
                self.e1, self.e2 = e1, e2
            A1, A2 = self.a_contact()
            if not s.success or np.max(np.abs(f(s.x))) > 1e-8:
                raise ValueError("sq_two_piecewise_constant: no solution of the RFA1 conditions")
        return s.x[0] + 1j * s.x[1], A1, s.x[2] + 1j * s.x[3], A2

    def solve2(self):
        B1, A1, B2, A2 = self.solve1()

        def f(x):
            y = self.residuals(x[0] + 1j * x[1], x[2] + 1j * x[3], x[4] + 1j * x[5], x[6] + 1j * x[7], True)
            return [v for c in y for v in (c.real, c.imag)]

        x0 = [B1.real, B1.imag, np.real(A1), 0.0, B2.real, B2.imag, np.real(A2), 0.0]
        s = optimize.root(f, x0, method="hybr", options={"xtol": 1e-13})
        if not s.success or np.max(np.abs(f(s.x))) > 1e-8:
            raise ValueError("sq_two_piecewise_constant: no solution of the RFA2 conditions")
        x = s.x
        return x[0] + 1j * x[1], x[2] + 1j * x[3], x[4] + 1j * x[5], x[6] + 1j * x[7]

    def sq(self, q, R, B1, A1, B2, A2):
        eta = self.eta
        B0, S1, S2, S3 = self.S(B1, A1, B2, A2)
        A0 = 1 - A1 - A2

        def G(s):
            den = 1 + S1 * s + S2 * s * s + S3 * s**3
            F = -1 / (12 * eta) * ((A0 + B0 * s) + (A1 + B1 * s) * np.exp(-(self.L1 - 1) * s)
                                   + (A2 + B2 * s) * np.exp(-(self.L2 - 1) * s)) / den  # fmt: skip
            return s * F * np.exp(-s) / (1 + 12 * eta * F * np.exp(-s))

        def h(k):  # S as an analytic function of the reduced wave vector k = 2 R q
            s = 1j * k
            return 1 - 12 * eta * (G(s) - G(-s)) / s

        k = np.asarray(q * 2 * R, float)
        out = np.empty(k.shape, complex)
        small = np.abs(k) < _K_SERIES
        if np.any(~small):
            out[~small] = h(k[~small])
        if np.any(small):
            # the RFA denominator vanishes to third order at s = 0: (G(s) - G(-s))/s cancels badly for small k
            # (the C code loses all digits below 2qR ~ 1e-2). Taylor series from a Cauchy integral on |k| = rho.
            n, rho = 64, 0.5
            w = rho * np.exp(2j * np.pi * np.arange(n) / n)
            c = np.fft.fft(h(w)) / n / rho ** np.arange(n)
            out[small] = np.polyval(c[: n // 2][::-1], k[small])
        return out


def _sq_two_piecewise_constant(q, p, psi=None):
    p = _p(p, 7)
    R, eta, D1, e1, D2, e2 = p[0], p[2], p[3], p[4], p[5], p[6]
    L1 = (abs(D1) + abs(2 * R)) / abs(2 * R)
    L2 = (abs(D1) + abs(D2) + abs(2 * R)) / abs(2 * R)
    m = _TPC(eta, L1, L2, e1, e2)
    q = np.asarray(q, float)
    v = round(ROBERTUS_P)
    if v == 1:
        out = m.sq(q, R, *m.solve1())
    elif v == 2:
        out = m.sq(q, R, *m.solve2())
    else:
        out = (m.sq(q, R, *m.solve1()) + m.sq(q, R, *m.solve2())) / 2
    return np.real(out)


_add("sq_two_piecewise_constant", _sq_two_piecewise_constant,
     ["RHS", "dummy", "eta", "delta1", "E1/kBT", "delta2", "E2/kBT"],
     {0: (1.0, 50.0, "log"), 2: (0.05, 0.35, "lin"), 3: (0.1, 0.5, "lin"), 4: (-1.0, 1.0, "lin"),
      5: (0.1, 0.5, "lin"), 6: (-1.0, 1.0, "lin")}, rtol=1e-7,
     source=_SRC + "hs_plus_shoulder_or_well/sasfit_sq_two_piecewise_constant.c",
     notes="RFA for a two-step potential (Delta in units of the length of R; lambda_j = 1 + sum Delta/(2R)); "
           "variant from SASfit's eps robertus_p (ROBERTUS_P, SASfit default 13 = mean of RFA1 and RFA2); scipy hybr from (10,0,0,0) as the C "
           "start value (C warm-starts from the previous call)")


# ---- robertus_shs: multicomponent Percus-Yevick sticky hard spheres ----------------------------------------------
# Robertus, Philipse, Joosten & Levine, J. Chem. Phys. 90, 4482 (1989) (Perram & Smith 1975): the size
# distribution is discretised into nclass classes (log-spaced grid over the range where D^0 ... D^6 p(D) exceeds
# 1e-6 of its peak, as in robertus_shs_core.c), the quadratic PY equations for lambda(i,j) are solved and the
# intensity is sum_ij sqrt(x_i x_j) F_i F_j S_ij = |Q^-T a|^2 with a_i = sqrt(x_i) F_i (Eq. 14).
from functools import lru_cache  # noqa: E402

from scipy import special  # noqa: E402

_RSHS_MOMENT, _RSHS_NPERCENT = 6.0, 1e-4


def _pdf_sz(D, Dm, s):
    D = np.asarray(D, float)
    z = 1.0 / (s * s) - 1.0
    zp = z + 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        rf = D / Dm
        lf = zp * np.log(zp) - zp - np.log(Dm) - special.gammaln(zp) + z * np.log(rf) + zp * (1.0 - rf)
        return np.where(D > 0, np.exp(lf), 0.0)


def _pdf_ln(D, Dm, s):
    D = np.asarray(D, float)
    s2 = np.log1p(s * s)
    mu = np.log(Dm) - 0.5 * s2
    with np.errstate(divide="ignore", invalid="ignore"):
        u = np.log(D) - mu
        return np.where(D > 0, 1.0 / (D * np.sqrt(2 * np.pi * s2)) * np.exp(-0.5 * u * u / s2), 0.0)


def _pdf_ga(D, Dm, s):
    D = np.asarray(D, float)
    sg = s * Dm
    return np.where(D >= 0, 1.0 / (sg * np.sqrt(2 * np.pi)) * np.exp(-0.5 * (D - Dm) ** 2 / sg**2), 0.0)


def _weibull_cv(k):
    g1, g2 = special.gamma(1 + 1 / k), special.gamma(1 + 2 / k)
    r = g2 / (g1 * g1) - 1
    return np.sqrt(r) if r > 0 else 0.0


def _weibull_k(s):  # bisection as in C (stops at |f| < 1e-10 or 100 halvings)
    lo, hi = 0.05, 100.0
    flo, fhi = _weibull_cv(lo) - s, _weibull_cv(hi) - s
    if flo * fhi > 0:
        return lo if abs(flo) < abs(fhi) else hi
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        fm = _weibull_cv(mid) - s
        if abs(fm) < 1e-10:
            break
        if (flo < 0) == (fm < 0):
            lo, flo = mid, fm
        else:
            hi, fhi = mid, fm
    return 0.5 * (lo + hi)


def _pdf_wb(D, Dm, s):
    D = np.asarray(D, float)
    k = _weibull_k(s)
    lam = Dm / special.gamma(1 + 1 / k)
    with np.errstate(divide="ignore", invalid="ignore"):
        u = D / lam
        return np.where(D > 0, k / lam * u ** (k - 1) * np.exp(-(u**k)), 0.0)


def _ln_range(Dm, s, moment):
    s2 = np.log1p(s * s)
    mu = Dm / np.sqrt(1 + s * s)
    delta = np.sqrt(2 * s2 * np.log(100.0 / _RSHS_NPERCENT))
    Dp = mu * np.exp((moment - 1) * s2)
    return Dp * np.exp(-delta), Dp * np.exp(delta)


def _scan_tail(pdf, Rp, moment, direction):
    if not Rp > 0:
        Rp = 1.0
    pv = Rp**moment * pdf(Rp)
    if not pv > 0:
        return 10 * Rp if direction > 0 else 0.1 * Rp
    n = 1
    while True:
        R = (n + 1) * Rp if direction > 0 else Rp / (n + 1)
        v = R**moment * pdf(R)
        n += 1
        if not (v > _RSHS_NPERCENT / 100 * pv and n < 10000 and R > 1e-300):
            return R


def _classes_log(p, Rs, Re, phi, pdf):
    if not Rs > 0:
        Rs = 1e-9 * Re
    dl = np.log(Re / Rs) / (p - 1)
    D = Rs * np.exp(np.arange(p) * dl)
    w = pdf(D) * D * dl
    M3 = np.sum(w * D**3)
    if not M3 > 0:
        raise ValueError("RobertusSHS: distribution produced zero mass (check Dmean/sigma)")
    return D, phi / (np.pi / 6 * M3) * w


def _rshs_classes(p, Dm, s, phi, dist, Dm2=0.0, s2=0.0, w1=1.0):
    if not 0 < phi < 1:
        raise ValueError("RobertusSHS: phi out of (0,1)")
    if dist == 5:
        if not 0 <= w1 <= 1:
            raise ValueError("RobertusSHS: w1 out of [0,1]")
        if Dm <= 0 or Dm2 <= 0 or s < 0 or s2 < 0:
            raise ValueError("RobertusSHS: mean diameters must be > 0, relative sigmas >= 0")
        r1, _ = _ln_range(Dm, s, 0.0)
        _, r2 = _ln_range(Dm, s, _RSHS_MOMENT)
        r3, _ = _ln_range(Dm2, s2, 0.0)
        _, r4 = _ln_range(Dm2, s2, _RSHS_MOMENT)
        pdf = lambda D: w1 * _pdf_ln(D, Dm, s) + (1 - w1) * _pdf_ln(D, Dm2, s2)  # noqa: E731
        Rs, Re = min(r1, r3), max(r2, r4)
    else:
        if Dm <= 0:
            raise ValueError("RobertusSHS: mean diameter must be > 0")
        if s < 0:
            raise ValueError("RobertusSHS: relative sigma must be >= 0")
        if p == 1 or s == 0:
            return np.full(p, Dm), np.full(p, phi / (p * np.pi / 6 * Dm**3))
        if dist == 2:
            pdf = lambda D: _pdf_ln(D, Dm, s)  # noqa: E731
            Rs, _ = _ln_range(Dm, s, 0.0)
            _, Re = _ln_range(Dm, s, _RSHS_MOMENT)
        else:
            if dist == 1:
                pdf = lambda D: _pdf_sz(D, Dm, s)  # noqa: E731
                lo, hi = Dm * (1 - s * s), Dm * (1 + s * s * (_RSHS_MOMENT - 1))
                lo, hi = (lo if lo > 0 else Dm), (hi if hi > 0 else Dm)
            elif dist == 3:
                pdf = lambda D: _pdf_ga(D, Dm, s)  # noqa: E731
                sg = s * Dm
                lo = 0.5 * Dm + 0.5 * np.sqrt(Dm * Dm)
                hi = 0.5 * Dm + 0.5 * np.sqrt(Dm * Dm + 4 * _RSHS_MOMENT * sg * sg)
            elif dist == 4:
                pdf = lambda D: _pdf_wb(D, Dm, s)  # noqa: E731
                k = _weibull_k(s)
                lam = Dm / special.gamma(1 + 1 / k)

                def pk(m):
                    v = (k + m - 1) / k
                    return lam * v ** (1 / k) if v > 0 else Dm

                lo, hi = pk(0.0), pk(_RSHS_MOMENT)
            else:
                raise ValueError("RobertusSHS: unknown distribution type")
            pdf1 = lambda D: float(pdf(D))  # noqa: E731
            Rs = _scan_tail(pdf1, lo, 0.0, -1)
            Re = _scan_tail(pdf1, hi, _RSHS_MOMENT, +1)
    if p == 1:
        Dmean = w1 * Dm + (1 - w1) * Dm2 if dist == 5 else Dm
        return np.array([Dmean]), np.array([phi / (np.pi / 6 * Dmean**3)])
    return _classes_log(p, Rs, Re, phi, pdf)


def _rshs_generic_classes(p, Dm, s, phi):  # rshs_make_classes_generic: linear grid over Dmean +- 3 sigma
    if Dm <= 0 or s < 0 or not 0 < phi < 1:
        raise ValueError("RobertusSHS: invalid Dmean/sigma/phi")
    if p == 1 or s == 0:
        return np.full(p, Dm), np.full(p, phi / (p * np.pi / 6 * Dm**3))
    sg = s * Dm
    dr = 6.0 * sg / (p - 1)
    D0 = Dm - 3.0 * sg
    if D0 < 0:
        D0 = dr / 2
    D = D0 + np.arange(p) * dr
    w = _pdf_ln(D, Dm, s) * dr
    M3 = np.sum(w * D**3)
    if not M3 > 0:
        raise ValueError("RobertusSHS: distribution produced zero mass (check Dmean/sigma)")
    return D, phi / (np.pi / 6 * M3) * w


def _rshs_solve(D, x, tau):
    p = D.size
    k2 = np.pi / 6 * np.sum(x * D * D)
    k3 = np.pi / 6 * np.sum(x * D**3)
    h = 1 - k3
    if h <= 0:
        raise ValueError("RobertusSHS: volume fraction >= 1")
    r1 = 0.5 * (D[:, None] + D[None, :])
    r2 = r1 * r1
    rr = D[:, None] * D[None, :]
    il, jl = np.tril_indices(p)

    def ab(L):
        som = (L * r2 * (x * D)[None, :]).sum(axis=1)
        b0 = 3 * D * k2 / (h * h) - som * np.pi / 6 / h
        return 1 / h + b0, -0.5 * b0 * D

    def unpack(v):
        L = np.empty((p, p))
        L[il, jl] = v
        L[jl, il] = v
        return L

    def res(v):
        L = unpack(v)
        a, b = ab(L)
        T = -0.5 * a[:, None] * rr - b[:, None] * D[None, :] + L * r2 / 12
        M = x[None, :] * L * r2
        som = T @ M.T
        R = som / r1 * np.pi / 6 + b[:, None] / r1 + a[:, None] - tau * L
        return R[il, jl]

    bla = k3 / h + tau
    dla = bla * bla - k3 / 3 * (1 + 0.5 * k3) / (h * h)
    alab = 6 / k3 * (bla - np.sqrt(dla)) if dla >= 0 else 6 / k3 * bla
    v0 = np.full(il.size, alab)
    if il.size <= 1200:
        s = optimize.root(res, v0, method="hybr", options={"xtol": 1e-14})
        v, ok = s.x, True  # convergence judged by the residual below ("xtol too small" is fine)
    else:  # large nclass: Newton-Krylov (C: SUNDIALS KINSOL with GMRES)
        try:
            v = optimize.newton_krylov(res, v0, f_tol=1e-12, maxiter=500)
            ok = True
        except Exception:  # noqa: BLE001
            v, ok = v0, False
    if not ok or np.max(np.abs(res(v))) > 1e-9:
        raise ValueError("RobertusSHS: no real solution found for lambda(i,j) (try larger tau, or note tau may be "
                         "below tau_c at this density)")  # fmt: skip
    L = unpack(v)
    return L, ab(L)[1], h


@lru_cache(maxsize=16)
def _rshs_system(kind, args, tau):
    D, x = _rshs_generic_classes(*args) if kind == "generic" else _rshs_classes(*args)
    L, b, h = _rshs_solve(D, x, tau)
    return D, x, L, b, h


def _phipsi(v):
    v = np.asarray(v, float)
    small = np.abs(v) < 0.5
    with np.errstate(divide="ignore", invalid="ignore"):
        phi = np.where(small, 1 - v**2 / 10 + v**4 / 280 - v**6 / 15120, 3 / v**3 * (np.sin(v) - v * np.cos(v)))
        psi = np.where(small, 1 - v**2 / 6 + v**4 / 120 - v**6 / 5040, np.sin(v) / v)
    return phi, psi


def _f_sphere(q, R, drho):
    q, R = np.broadcast_arrays(np.asarray(q, float), np.asarray(R, float))
    qR = q * R
    with np.errstate(divide="ignore", invalid="ignore"):
        ser = 1 / 3 - qR**2 / 30 + qR**4 / 840 - qR**6 / 45360
        out = np.where(np.abs(qR) < 0.5, 4 * np.pi * drho * R**3 * ser,
                       4 * np.pi * drho * (np.sin(qR) - qR * np.cos(qR)) / q**3)  # fmt: skip
    return np.where(R <= 0, 0.0, out)


def _rshs_intensity(q, sysd, amp):
    D, x, L, b, h = sysd
    q = np.asarray(q, float)
    sx = np.sqrt(x)
    out = np.empty(q.shape)
    for n, qq in enumerate(q.ravel()):
        v = 0.5 * D * qq
        ph, ps = _phipsi(v)
        re = (-0.25 * L * D[None, :] * (D[:, None] + D[None, :]) ** 2 * ps[None, :] + (D**3 / h * ph)[None, :] + (D * D / h * 3 * ps)[None, :] * D[:, None]
              - 2 * (D**3 * ph)[None, :] * (b / D)[:, None])  # fmt: skip
        im = -(D[:, None] * (D * D / h * v * ph)[None, :])
        Q = np.pi / 6 * np.outer(sx, sx) * (re + 1j * im) * np.exp(1j * v)[:, None] + np.eye(D.size)
        a = sx * amp(qq, 0.5 * D)
        w = np.linalg.solve(Q.T, a.astype(complex))
        out.flat[n] = np.sum(np.abs(w) ** 2)
    return out


def _nclass(v):
    n = int(v + 0.5)
    return min(max(n, 3), 300)


def _rshs_args(p, i2):
    dist = int(p[4] + 0.5)
    args = (_nclass(p[5]), 2 * p[0], p[1], p[2], dist)
    if dist == 5:
        args = args + (2 * p[i2], p[i2 + 1], p[i2 + 2])
    return args


def _ff_robertus_coreshell(q, p, psi=None):
    p = _p(p, 13)
    sysd = _rshs_system("dist", _rshs_args(p, 10), p[3])
    t, rc, rsh, rsv = p[6], p[7], p[8], p[9]

    def amp(qq, R):
        Rc = np.maximum(R - t, 0.0)
        return _f_sphere(qq, Rc, rc - rsh) + _f_sphere(qq, R, rsh - rsv)

    return _rshs_intensity(q, sysd, amp)


def _ff_robertus_fuzzy(q, p, psi=None):
    p = _p(p, 12)
    sysd = _rshs_system("dist", _rshs_args(p, 9), p[3])
    sf, rp, rsv = p[6], p[7], p[8]
    return _rshs_intensity(q, sysd, lambda qq, R: _f_sphere(qq, R, rp - rsv) * np.exp(-0.5 * qq * qq * sf * sf))


def _ff_robertus_demo(q, p, psi=None):
    p = _p(p, 6)
    sysd = _rshs_system("generic", (_nclass(p[4]), 2 * p[0], p[1], p[2]), p[3])
    drho = p[5]

    def amp(qq, R):  # demo_ff_sphere_amplitude: (4/3) pi drho R^3 for q < 1e-7
        if qq < 1e-7:
            return 4 / 3 * np.pi * drho * R**3
        qR = qq * R
        return 4 * np.pi * drho * (np.sin(qR) - qR * np.cos(qR)) / qq**3

    return _rshs_intensity(q, sysd, amp)


_RS_SRC = _SRC + "robertus_shs/"
_RS_SAMPLE = {0: (20.0, 60.0, "lin"), 1: (0.05, 0.25, "lin"), 2: (0.05, 0.35, "lin"), 3: (0.3, 3.0, "log")}
_add("ff_RobertusSHS_CoreShell", _ff_robertus_coreshell,
     ["R", "sigma_rel", "phi", "tau", "dist", "nclass", "t_shell", "rho_core", "rho_shell", "rho_solv",
      "Rmean2", "sigma_rel2", "w1"],
     {**_RS_SAMPLE, 6: (1.0, 10.0, "lin"), 7: (1e-6, 6e-6, "lin"), 8: (0.0, 3e-6, "lin"), 9: (-1e-6, 1e-6, "lin")},
     rtol=1e-7, source=_RS_SRC + "sasfit_ff_RobertusSHS_CoreShell.c",
     notes="multicomponent PY sticky hard spheres (Robertus et al. 1989); dist 1 Schulz-Zimm, 2 lognormal, "
           "3 Gaussian, 4 Weibull, 5 bi-lognormal (p[10..12]); PY system by scipy hybr (nclass <= 48) or "
           "Newton-Krylov (C: SUNDIALS KINSOL, GSL hybrids fallback); solution cached per parameter set")
_add("ff_RobertusSHS_Fuzzy", _ff_robertus_fuzzy,
     ["R", "sigma_rel", "phi", "tau", "dist", "nclass", "sigma_fuzzy", "rho_particle", "rho_solv",
      "Rmean2", "sigma_rel2", "w1"],
     {**_RS_SAMPLE, 6: (0.5, 5.0, "lin"), 7: (1e-6, 6e-6, "lin"), 8: (-1e-6, 1e-6, "lin")},
     rtol=1e-7, source=_RS_SRC + "sasfit_ff_RobertusSHS_Fuzzy.c",
     notes="as ff_RobertusSHS_CoreShell with a fuzzy sphere F(q) = F_sphere exp(-q^2 sigma_fuzzy^2/2)")
_add("ff_RobertusSHS_GenericDemo", _ff_robertus_demo, ["R", "sigma_rel", "phi", "tau", "nclass", "drho"],
     {**_RS_SAMPLE, 5: (1e-6, 5e-6, "lin")}, rtol=1e-7, source=_RS_SRC + "sasfit_ff_RobertusSHS_GenericDemo.c",
     notes="demo of the generic interface: lognormal classes on a linear grid over Dmean +- 3 sigma, homogeneous "
           "spheres")


# ---- ry_polydisperse_yukawa: polydisperse charged spheres, Rogers-Young closure ----------------------------------
# Port of ry_polydisperse_core.c: Schulz distribution -> p classes (generalized Gauss-Laguerre moment matching),
# DLVO pair potential with the factorised amplitude of D'Aguanno & Klein, multicomponent OZ with the RY closure on
# N = 4095 radial points (100 per mean diameter, DST-I), measurable structure factor S^M(q) (Catmull-Rom
# interpolated on the q grid as in C). Lengths in units of the mean diameter sigma.
from scipy import fft as _sfft  # noqa: E402

_RYP_N, _RYP_PPS = 4095, 100.0


def _ryp_classes(p, srel):
    if srel <= 0 or p == 1:
        return np.array([1.0]), np.array([1.0])
    t = 1.0 / (srel * srel) - 1.0
    xs, ws = special.roots_genlaguerre(p, t)
    sig = xs / (t + 1.0)
    x = ws / special.gamma(t + 1.0)
    return sig, x / x.sum()


@lru_cache(maxsize=8)
def _ryp_solve(p, srel, phi, Z, LB, alpha, cexp):
    N, dr = _RYP_N, 1.0 / _RYP_PPS
    dq = np.pi / ((N + 1.0) * dr)
    r = dr * np.arange(1, N + 1)
    qg = dq * np.arange(1, N + 1)
    sig, x = _ryp_classes(p, srel)
    p = sig.size
    n = phi / (np.pi / 6 * np.sum(x * sig**3))
    rho = n * x
    Zi = Z * sig**cexp
    s = np.sum(rho * Zi)
    if s <= 0:
        raise ValueError("RYPolydisperseYukawa: invalid parameter (sum rho_i Z_i <= 0)")
    kap = np.sqrt(4 * np.pi * LB * s)
    A = Zi * np.sqrt(LB) * np.exp(kap * sig / 2) / (1 + kap * sig / 2)
    sij = 0.5 * (sig[:, None] + sig[None, :])
    u = (A[:, None] * A[None, :])[:, :, None] * np.exp(-kap * r) / r
    EN = np.where(r[None, None, :] < sij[:, :, None], 0.0, np.exp(-u))
    f = 1 - np.exp(-alpha * r)
    kk = np.arange(1, N + 1)
    cf = 2 * np.pi * dr * dr / dq / kk
    cb = dq**3 / (8 * np.pi**3 * dr**3)

    def fwd(g):
        return _sfft.dst(g * kk, type=1, axis=-1) * cf

    def closure(g):
        xa = np.clip(f * g, -700.0, 500.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            term = np.where(f < 1e-8, g * (1 + 0.5 * xa), np.expm1(xa) / f)
        return EN * (1 + term) - g - 1

    eye = np.eye(p)

    def G(g):
        ch = fwd(closure(g))  # (p, p, N)
        Ak = eye[:, :, None] - ch * rho[None, :, None]
        B = np.linalg.solve(np.moveaxis(Ak, -1, 0), np.moveaxis(ch, -1, 0))
        gh = np.moveaxis(B, 0, -1) - ch
        gh = 0.5 * (gh + np.swapaxes(gh, 0, 1))
        return fwd(gh) * cb

    # Anderson acceleration (depth 5) of the Picard map, then damped Picard as a fallback
    g = np.zeros((p, p, N))
    ok = False
    for depth, beta in ((5, 1.0), (0, 0.5), (0, 0.2)):
        g = np.zeros((p, p, N))
        Fs, Gs = [], []
        for _ in range(20000):
            gn = G(g)
            res = gn - g
            if not np.all(np.isfinite(gn)):
                break
            if np.max(np.abs(res)) < 1e-11:
                g, ok = gn, True
                break
            if depth:
                Fs.append(res.ravel())
                Gs.append(gn.ravel())
                Fs, Gs = Fs[-(depth + 1):], Gs[-(depth + 1):]
                if len(Fs) > 1:
                    dF = np.array([Fs[i + 1] - Fs[i] for i in range(len(Fs) - 1)]).T
                    dG = np.array([Gs[i + 1] - Gs[i] for i in range(len(Gs) - 1)]).T
                    gam = np.linalg.lstsq(dF, Fs[-1], rcond=None)[0]
                    g = (Gs[-1] - dG @ gam).reshape(g.shape)
                else:
                    g = gn
            else:
                g = (1 - beta) * g + beta * gn
        if ok:
            break
    if not ok:
        raise ValueError("RYPolydisperseYukawa: OZ solver did not converge")
    h = g + closure(g)
    hh = fwd(h)
    with np.errstate(divide="ignore", invalid="ignore"):
        b = sig[:, None] ** 2 * special.spherical_jn(1, qg[None, :] * sig[:, None] / 2) / qg[None, :]
    Sij = np.diag(x)[:, :, None] + n * (x[:, None] * x[None, :])[:, :, None] * hh
    num = np.einsum("ik,jk,ijk->k", b, b, Sij)
    den = np.sum(x[:, None] * b * b, axis=0)
    SM = np.where(den > 0, num / den, 1.0)
    return qg, dq, SM


def _ryp_interp(qs, qg, dq, SM):
    N = SM.size
    out = np.empty(qs.shape)
    for n, q in enumerate(qs.ravel()):
        if q <= qg[0]:
            v = SM[0]
        elif q >= qg[-1]:
            v = 1.0
        else:
            k = min(max(int(np.floor(q / dq)) - 1, 0), N - 2)
            t = (q - qg[k]) / (qg[k + 1] - qg[k])
            if k < 1 or k > N - 3:
                v = (1 - t) * SM[k] + t * SM[k + 1]
            else:
                p0, p1, p2, p3 = SM[k - 1], SM[k], SM[k + 1], SM[k + 2]
                v = p1 + 0.5 * t * ((p2 - p0) + t * ((2 * p0 - 5 * p1 + 4 * p2 - p3) + t * (3 * (p1 - p2) + p3 - p0)))
        out.flat[n] = v
    return out


def _ff_ry_polydisperse_yukawa(q, p, psi=None):
    p = _p(p, 8)
    sigma, srel, phi, Z, LB, alpha, ncl, cexp = p[:8]
    if sigma <= 0 or not 0 <= srel < 1 or not 0 < phi < 1 or LB <= 0 or alpha <= 0:
        raise ValueError("RYPolydisperseYukawa: parameter out of range")
    nclass = min(max(int(ncl + 0.5), 1), 12)
    if srel <= 0:
        nclass = 1
    qg, dq, SM = _ryp_solve(nclass, float(srel), float(phi), float(Z), float(LB / sigma), float(alpha), float(cexp))
    return _ryp_interp(np.asarray(q, float) * sigma, qg, dq, SM)


_add("ff_RYPolydisperseYukawa", _ff_ry_polydisperse_yukawa,
     ["sigma", "s_rel", "phi", "Z", "L_B", "alpha", "nclass", "chargeExp"],
     {0: (50.0, 200.0, "log"), 1: (0.05, 0.25, "lin"), 2: (0.01, 0.1, "lin"), 3: (10.0, 60.0, "lin")},
     rtol=1e-5, source=_SRC + "ry_polydisperse_yukawa/sasfit_ff_RYPolydisperseYukawa.c",
     notes="returns the measurable structure factor S^M(q) of polydisperse charged spheres (multicomponent OZ, "
           "Rogers-Young closure with a given alpha); the port converges the OZ fixed point to 1e-11, C stops "
           "at 1e-8 (KINSOL Anderson / Newton-Krylov / Picard) and warm-starts from the previous solve, hence "
           "rtol 1e-5")


# ---- vesicle_peg: PEGylated vesicle with exponential ("Laplace") interfaces ---------------------------------------
# Port of sasfit_ff_vesicle_peg_laplace.c. The bilayer is built from three shells (inner heads, tails, outer heads)
# with exponentially smeared interfaces; volume and form factor of each shell are Maple closed forms
# (ports/_vesicle_peg_laplace_expr.py, transliterated). The head-shell thicknesses follow from the head volume of
# the lipids in each leaflet (root of V_head(H) = n V_head, Brent as zero_rc in C); PEG chains as Gaussian coils
# (Pedersen brush terms). Log-normal distributions of the radius R (weight ~R^4) and the thickness t.
from . import _vesicle_peg_laplace_expr as _vpe  # noqa: E402
from .opo import _ln_range as _opo_ln_range, _ln_weights as _opo_ln_weights  # noqa: E402


def _debye(q, Rg):
    u = (q * Rg) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(u < 1e-3, 1 - u / 3 + u * u / 12 - u**3 / 60, 2 * (np.expm1(-u) + u) / (u * u))


def _rwbrush_w(q, Rg):
    u = (q * Rg) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(np.abs(u) <= 1e-4, (1 - u / 10 + u * u / 60) / (1 + 2 * u / 5 + u * u / 20), -np.expm1(-u) / u)


def _sinc(x):
    return np.sinc(np.asarray(x, float) / np.pi)


def _vpl_heads(Rint, Tint, p):
    sih, soh, Vh, Vt = p[4], p[5], p[11], p[13]
    rit, rot = Rint - Tint / 2, Rint + Tint / 2
    Vtail = _vpe.vbilayer(rit, rot, sih, soh)
    no = ni = 0.5 * Vtail / Vt
    Vho, Vhi = no * Vh, ni * Vh
    # inner heads: H in [0, HiU]
    HiU = Tint * Vh / Vt * 5
    with np.errstate(all="ignore"):
        if rit - HiU < 0 or not np.isfinite(_vpe.vbilayer(rit - HiU, rit, sih, sih)):
            HiU = Tint * Vh / Vt * 2
    if rit - HiU < 0:
        return None

    def fi(H):
        with np.errstate(all="ignore"):
            return _vpe.vbilayer(rit - H, rit, sih, sih) - Vhi

    HoU = Tint * Vh / Vt * 10
    for fac in (5.0, 2.0, 1.0):
        with np.errstate(all="ignore"):
            if np.isfinite(_vpe.vbilayer(rot + HoU, rot, soh, soh)):
                break
        HoU = Tint * Vh / Vt * fac

    def fo(H):
        with np.errstate(all="ignore"):
            return _vpe.vbilayer(rot, rot + H, soh, soh) - Vho

    try:
        if not (np.sign(fi(0.0)) * np.sign(fi(HiU)) <= 0 and np.sign(fo(0.0)) * np.sign(fo(HoU)) <= 0):
            return None  # zero_rc: no change of sign -> C returns 0
        HI = optimize.brentq(fi, 0.0, HiU, xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)
        HO = optimize.brentq(fo, 0.0, HoU, xtol=1e-300, rtol=4 * np.finfo(float).eps, maxiter=500)
    except (ValueError, RuntimeError):
        return None
    return HI, HO, ni, no


def _vpl_single(q, Rint, Tint, p):
    h = _vpl_heads(Rint, Tint, p)
    if h is None:
        return np.zeros_like(q)
    HI, HO, ni, no = h
    sih, soh, Rg = p[4], p[5], p[6]
    fpi, fpo, Vp, ep, eh, et, es = p[7], p[8], p[9], p[10], p[12], p[14], p[15]
    rit, rot = Rint - Tint / 2, Rint + Tint / 2
    rih, roh = rit - HI, rot + HO
    no, ni = no * fpo, ni * fpi
    F = np.array([(eh - es) * _vpe.fbilayer(x, rih, rit, sih, sih) + (et - es) * _vpe.fbilayer(x, rit, rot, sih, soh)
                  + (eh - es) * _vpe.fbilayer(x, rot, roh, soh, soh) for x in q])  # fmt: skip
    N = ni + no
    bp = (ep - es) * Vp
    w = _rwbrush_w(q, Rg)
    so, si = _sinc(q * (roh + Rg)), _sinc(q * (rih - Rg))
    return (F * F + N * bp**2 * _debye(q, Rg) + no * (no - 1) * (bp * w * so) ** 2 + ni * (ni - 1) * (bp * w * si) ** 2
            + 2 * ni * no * (bp * w) ** 2 * so * si + 2 * ni * bp * w * F * si + 2 * no * bp * w * F * so)  # fmt: skip


def _ff_vesicle_peg_laplace(q, p, psi=None, c_compat=False):
    p = _p(p, 16)
    p = p.copy()
    for i in (1, 3, 4, 5, 7, 8):
        p[i] = abs(p[i])
    R, sR, T, sT = p[0], p[1], p[2], p[3]
    if R < 0 or T < 0 or p[6] < 0 or p[7] > 1 or p[8] > 1 or p[9] < 0 or p[11] < 0 or p[13] <= 0:
        raise ValueError("vesicle_peg_laplace: parameter out of range (V_tail > 0 required)")  # C hung at V_tail = 0
    q = np.atleast_1d(np.asarray(q, float))
    if sR == 0:
        nr, wr = np.array([1.0]), np.array([1.0])
    else:
        nr, wr = _opo_ln_weights(sR, _opo_ln_range(4, sR) if c_compat else None)
    if sT == 0:
        nt, wt = np.array([1.0]), np.array([1.0])
    else:
        nt, wt = _opo_ln_weights(sT, _opo_ln_range(2, sT) if c_compat else None)
    out = np.zeros(q.shape)
    for a, wa in zip(nr, wr):
        for b, wb in zip(nt, wt):
            out += wa * wb * _vpl_single(q, R * a, T * b, p)
    return out


_add("ff_vesicle_peg_laplace", _ff_vesicle_peg_laplace,
     ["R", "sigma_R", "T", "sigma_T", "sigma_i", "sigma_o", "Rg", "f_PEG_i", "f_PEG_o", "V_PEG", "eta_PEG",
      "V_head", "eta_head", "V_tail", "eta_tail", "eta_sol"],
     {0: (200.0, 600.0, "log"), 1: (0.0, 0.3, "lin"), 2: (3.0, 5.0, "lin"), 3: (0.0, 0.2, "lin"), 4: (0.2, 0.5, "lin"),
      5: (0.25, 0.6, "lin"), 6: (1.0, 4.0, "lin"), 7: (0.0, 0.1, "lin"), 8: (0.0, 0.1, "lin"), 9: (1.0, 5.0, "lin"),
      10: (0.0, 1.0, "lin"), 11: (0.2, 0.5, "lin"), 12: (2.0, 5.0, "lin"), 13: (0.5, 1.2, "lin"), 14: (-0.5, 0.0, "lin"),
      15: (5.0, 6.5, "lin")},
     rtol=1e-7, source=_SRC + "vesicle_peg/sasfit_ff_vesicle_peg_laplace.c",
     notes="closed-form shell volumes / amplitudes transliterated from C; log-normal R and t by Gauss-Hermite in "
           "ln (C fixed 2026-12-23: the same rule, before integrals over the truncated ranges of "
           "find_LogNorm_int_range; c_compat=True reproduces those ranges)")
