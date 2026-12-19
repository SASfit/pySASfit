"""Python ports of the vesicles of the plugin sphericalshells implemented 2026-12-11 (plugin versions of
BiLayeredVesicle, RNDMultiLamellarVesicle and RNDMultiLamellarVesicle2 of libsasfit):

* ``ff_bilayered_vesicle``: p = [R_c, t_h, t_t, eta_sol, eta_h, eta_t], symmetric bilayer (head t_h, inner part
  t_t, head t_h) around a solvent core;
* ``ff_rnd_multilamellar_vesicle``: p = [R_c, t_sh, t_sol, Dt_sol, eta_sh, eta_sol, n, sigma_Rc, sigma_tsol],
  N = (int) n shells with centres displaced by a random walk (steps uniform in [0, |Dt_sol| t]); exact average over
  the displacements, I = Σ F_i F_j D^|i-j|, D = Si(qa)/(qa), and Gauss-Hermite average over R and t;
* ``ff_rnd_multilamellar_vesicle_2``: p = [t_sh, sigma_tsh, R_c, sigma_Rc, n, sigma_n, t_sol, sigma_tsol, Dt_sol,
  Delta_eta], lognormal N and R_0, Gaussian shell and solvent thicknesses; deterministic for sigma_tsh =
  sigma_tsol = 0, otherwise Monte Carlo (numpy PCG64, seed MC_SEED, MC_NAV configurations; C uses GSL's mt19937
  with its own fixed seed, so the two agree only statistically).
"""

from __future__ import annotations

import math

import numpy as np
from scipy import special

from .common import make_spec

__all__ = ["SPECS"]

MC_NAV = 1000
MC_SEED = 20261211
NMAX = 200
_GH_X, _GH_W = np.polynomial.hermite.hermgauss(24)


def _k(q, r, eta):
    """4/3 π R³ eta Φ(qR) (sphere amplitude, rational approximation below qR = 0.1 as SASfit)."""
    x = np.asarray(q, float) * r
    x2 = x * x
    small = np.abs(x) < 0.1
    xs = np.where(small, 1.0, x)
    phi = np.where(small, (1.0 - 211.0 * x2 / 2860.0 + 2647.0 * x2 * x2 / 2162160.0)
                   / (1.0 + 15.0 * x2 / 572.0 + 17.0 * x2 * x2 / 61776.0),
                   3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3)  # fmt: skip
    return 4.0 / 3.0 * math.pi * r**3 * eta * phi


def _step(q, a, fixed):
    """<j0(q s)>: s uniform in [0, |a|] (Si(x)/x) or fixed s = |a| (sin x/x)."""
    x = np.asarray(q, float) * abs(a)
    small = x < 1e-4
    xs = np.where(small, 1.0, x)
    v = np.sin(xs) / xs if fixed else special.sici(xs)[0] / xs
    return np.where(small, 1.0 - x * x / (6.0 if fixed else 18.0), v)


def _gauss_nodes(m, s):
    if s == 0:
        return np.array([m]), np.array([1.0])
    return m + math.sqrt(2.0) * s * _GH_X, _GH_W / math.sqrt(math.pi)


# ---------------------------------------------------------------------------------------------- bilayered vesicle
def bilayered_vesicle_f(q, p):
    Rc, th, tt, es, eh, et = (float(v) for v in p[:6])
    q = np.asarray(q, float)
    return (_k(q, Rc + 2 * th + tt, eh - es) + _k(q, Rc + th + tt, et - eh) + _k(q, Rc + th, eh - et)
            + _k(q, Rc, es - eh))  # fmt: skip


def bilayered_vesicle(q, p):
    if p[0] < 0 or p[1] < 0 or p[2] < 0:
        raise ValueError("R_c, t_h and t_t must not be negative")
    return bilayered_vesicle_f(q, p) ** 2


def bilayered_vesicle_v(x, p, dist=0):
    x = np.asarray(x, float)
    Rc, th, tt = (np.full(x.shape, float(v)) for v in p[:3])
    if dist == 0:
        Rc = x
    elif dist == 1:
        th = x
    elif dist == 2:
        tt = x
    return 4.0 / 3.0 * math.pi * (Rc + 2 * th + tt) ** 3


# ---------------------------------------------------------------------------------------------- random MLV
def _cumulative(q, Ri, tsh, dr, dt_sol, deta):
    """Cumulative Σ_ij F_i F_j Π D_k of the first 1, 2, ... shells (rows) at all q (columns)."""
    n = len(Ri)
    S = np.empty((n, len(q)))
    G = np.zeros(len(q))
    s = np.zeros(len(q))
    Fprev = None
    for i in range(n):
        F = _k(q, Ri[i] + tsh[i], deta) - _k(q, Ri[i], deta)
        if i > 0:
            G = _step(q, dt_sol * dr[i - 1], dt_sol <= 0) * (G + Fprev)
        s = s + F * F + 2.0 * F * G
        S[i] = s
        Fprev = F
    return S


def rnd_mlv(q, p):
    Rc, tsh, tsol, dts, esh, esol, n, sR, st = (float(v) for v in p[:9])
    if Rc < 0 or tsh < 0 or tsol < 0 or sR < 0 or st < 0:
        raise ValueError("R_c, t_sh, t_sol and the widths must not be negative")
    if abs(dts) > 1:
        raise ValueError(f"|Dt_sol|({dts:g}) > 1")
    if not 1.0 <= n <= 1000.0:
        raise ValueError(f"n({n:g}) not in [1, 1000]")
    q = np.atleast_1d(np.asarray(q, float))
    N = int(n)
    xr, wr = _gauss_nodes(Rc, sR)
    xt, wt = _gauss_nodes(tsol, st)
    s = np.zeros(q.shape)
    sw = 0.0
    for R, a in zip(xr, wr):
        for t, b in zip(xt, wt):
            if R < 0 or t < 0:
                continue
            Ri = R + np.arange(N) * (tsh + t)
            S = _cumulative(q, Ri, np.full(N, tsh), np.full(N, t), dts, esh - esol)
            s = s + a * b * S[-1]
            sw += a * b
    return s / sw if sw > 0 else np.zeros(q.shape)


def rnd_mlv_v(x, p, dist=0):
    x = np.asarray(x, float)
    out = np.empty(x.shape)
    for i, xi in np.ndenumerate(x):
        pp = np.array(p, float)
        if 0 <= dist < len(pp):
            pp[dist] = xi
        N = int(pp[6])
        out[i] = 4.0 / 3.0 * math.pi * (pp[0] + N * pp[1] + (N - 1) * pp[2]) ** 3
    return out


def _pn(n, sn):
    N = np.arange(1, NMAX + 1, dtype=float)
    p = special.ndtr((np.log(N + 1.0) - math.log(n)) / sn) - special.ndtr((np.log(N) - math.log(n)) / sn)
    return p / p.sum()


def rnd_mlv2(q, p, nav=None, seed=None):
    tsh, stsh, Rc, sRc, n, sn, tsol, stsol, dts, deta = (float(v) for v in p[:10])
    if Rc <= 0:
        raise ValueError(f"R_c({Rc:g}) <= 0")
    if min(sRc, tsol, stsol, tsh, stsh, sn) < 0:
        raise ValueError("thicknesses and widths must not be negative")
    if not 1.0 <= n <= 100.0:
        raise ValueError(f"n({n:g}) not in [1, 100]")
    if stsh > 0 and tsh <= 0:
        raise ValueError("t_sh > 0 required for sigma_tsh > 0")
    q = np.atleast_1d(np.asarray(q, float))
    if stsh == 0 and stsol == 0:
        if sn == 0:
            nmax = int(n)
            pn = np.zeros(nmax)
            pn[-1] = 1.0
        else:
            nmax = NMAX
            pn = _pn(n, sn)
        xr, wr = _gauss_nodes(math.log(Rc), sRc)
        out = np.zeros(q.shape)
        for lr, w in zip(xr, wr):
            Ri = math.exp(lr) + np.arange(nmax) * (tsh + tsol)
            S = _cumulative(q, Ri, np.full(nmax, tsh), np.full(nmax, tsol), dts, deta)
            out = out + w * (pn @ S)
        return out
    rng = np.random.default_rng(MC_SEED if seed is None else seed)
    nav = int(MC_NAV if nav is None else nav)
    out = np.zeros(q.shape)
    for _ in range(nav):
        if sn == 0:
            N = int(n)
        else:
            while True:
                N = int(rng.lognormal(math.log(n), sn))
                if 1 <= N <= NMAX:
                    break
        R0 = Rc if sRc == 0 else rng.lognormal(math.log(Rc), sRc)
        th = np.full(N, tsh)
        dr = np.full(N, tsol)
        for i in range(N):
            if stsh > 0:
                while True:
                    th[i] = tsh + rng.normal(0.0, stsh)
                    if th[i] > 0:
                        break
            if stsol > 0:
                while True:
                    dr[i] = tsol + rng.normal(0.0, stsol)
                    if dr[i] >= 0:
                        break
        Ri = np.empty(N)
        Ri[0] = R0
        for i in range(1, N):
            Ri[i] = Ri[i - 1] + th[i - 1] + dr[i - 1]
        out = out + _cumulative(q, Ri, th, dr, dts, deta)[-1]
    return out / nav


def rnd_mlv2_v(x, p, dist=0):
    x = np.asarray(x, float)
    out = np.empty(x.shape)
    for i, xi in np.ndenumerate(x):
        pp = np.array(p, float)
        if 0 <= dist < len(pp):
            pp[dist] = xi
        N = int(pp[4])
        out[i] = 4.0 / 3.0 * math.pi * (pp[2] + N * pp[0] + (N - 1) * pp[6]) ** 3
    return out


_SS = "plugins/sphericalshells/sasfit_ff_"
SPECS = [
    make_spec("ff_bilayered_vesicle", bilayered_vesicle, ["R_c", "t_h", "t_t", "eta_sol", "eta_h", "eta_t"],
              {0: (10.0, 300.0, "log"), 1: (0.5, 3.0, "lin"), 2: (1.0, 5.0, "lin"), 3: (-0.5, 6.0, "lin"),
               4: (0.0, 4.0, "lin"), 5: (-0.5, 1.0, "lin")},
              amplitude=bilayered_vesicle_f, volume=bilayered_vesicle_v, source=_SS + "bilayered_vesicle.c",
              rtol=1e-12, group="ff_sphericalshells", label="bilayered vesicle"),
    make_spec("ff_rnd_multilamellar_vesicle", rnd_mlv,
              ["R_c", "t_sh", "t_sol", "Dt_sol", "eta_sh", "eta_sol", "n", "sigma_Rc", "sigma_tsol"],
              {0: (20.0, 200.0, "log"), 1: (2.0, 6.0, "lin"), 2: (2.0, 20.0, "log"), 3: (0.0, 1.0, "lin"),
               4: (0.0, 2.0, "lin"), 5: (-0.5, 6.0, "lin"), 6: (1.0, 12.0, "lin"), 7: (0.0, 10.0, "lin"),
               8: (0.0, 2.0, "lin")},
              volume=rnd_mlv_v, source=_SS + "rnd_multilamellar_vesicle.c", rtol=1e-10,
              group="ff_sphericalshells", label="rnd multilamellar vesicle"),
    make_spec("ff_rnd_multilamellar_vesicle_2", rnd_mlv2,
              ["t_sh", "sigma_tsh", "R_c", "sigma_Rc", "n", "sigma_n", "t_sol", "sigma_tsol", "Dt_sol", "Delta_eta"],
              {0: (2.0, 6.0, "lin"), 1: (0.0, 0.0, "lin"), 2: (20.0, 200.0, "log"), 3: (0.0, 0.3, "lin"),
               4: (1.0, 12.0, "lin"), 5: (0.0, 0.5, "lin"), 6: (2.0, 20.0, "log"), 7: (0.0, 0.0, "lin"),
               8: (-1.0, 1.0, "lin"), 9: (0.5, 2.0, "lin")},
              volume=rnd_mlv2_v, source=_SS + "rnd_multilamellar_vesicle_2.c", rtol=1e-10,
              group="ff_sphericalshells", label="rnd multilamellar vesicle 2",
              notes="sigma_tsh = sigma_tsol = 0: deterministic; otherwise Monte Carlo (numpy PCG64, seed MC_SEED, "
                    "MC_NAV configurations), equal to C only statistically"),
]  # fmt: skip
