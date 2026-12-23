"""Python ports of the last two SASfit plugin functions (batch 10 / last, 2026-12-10).

* ff_mlv_frielinghaus (sphericalshells): multilamellar vesicle of H. Frielinghaus (theory 36 "vesicle4" of the old
  Fortran code, src/sasfit_common/f2c_utils/sasfit_th36.c). The C function fixes phi = 1e20 (p[MAXPAR-2]) and the
  background to 0 (p[MAXPAR-1]); until 2026-12-23 th36 worked in single precision (float q, ln Gamma and result;
  c_compat=True reproduces that rounding), since then in double. Model: H. Frielinghaus,
  Phys. Rev. E 76, 051603 (2007); since 2026-12-10 the shell structure factor is evaluated from eq. (11) by a
  recursion (port and C), not by the 31-term closed form (A1)/(A2), and Rshift is no longer clamped to >= Rmain/2.
* sq_s_pp_mc_pickering (pickering): Monte-Carlo structure factor of N particles on the surface of a sphere of radius
  R_o + delta R_p, optionally without overlap of the particles (exvol != 0). The result depends on the random
  configurations: the port draws them with numpy's PCG64 (seed MC_SEED), C with GSL and a time seed, so the two
  agree only statistically.
"""

from __future__ import annotations

import math

import numpy as np
from scipy import special

SPECS = []
_PI = 3.14159265358979323846264338328

# ---- ff_mlv_frielinghaus (th36) ---------------------------------------------------------------------------------
_PHI = 1.0e20  # set by sasfit_ff_mlv_frielinghaus in p[MAXPAR-2]
_BCKGR = 0.0  # p[MAXPAR-1]


def _sinc3(x):
    """3 (sin x - x cos x) / x^3 with the series for small x."""
    x = np.asarray(x, float)
    small = x < 1e-2
    xs = np.where(small, 1.0, x)
    out = 3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3
    x2 = x * x
    return np.where(small, 1.0 - x2 / 10.0 + x2 * x2 / 280.0, out)


def _shell_sum(qa, k, n):
    """Structure factor of the n shells (Frielinghaus, Phys. Rev. E 76, 051603 (2007), eq. 11) without prefactor:

    sv = sum_{i,j=1..n} a_i a_j K^|i-j| / qa^2,  a_j = j sin(j qa),  qa = q r0 (r0 = shell spacing R/N),
    K = 3 (sin x - x cos x)/x^3 at x = q dR. Evaluated by the recursion G_1 = 0, G_j = K (G_{j-1} + a_{j-1}),
    sv = (sum a_j^2 + 2 sum a_j G_j)/qa^2 (O(n), all terms well conditioned for every K). Replaces (2026-12-10) the
    31-term closed form (A1)/(A2) of th36, which lost all digits for K near 1 (small Rshift: negative intensities,
    spikes at q r0 = 2 pi k); with it the clamp Rshift >= Rmain/2 for zz > -0.99 is no longer needed."""
    nj = int(round(float(n)))
    qa = np.asarray(qa, float)
    k = np.broadcast_to(np.asarray(k, float), np.broadcast(qa, k).shape)
    qa = np.broadcast_to(qa, k.shape)
    g = np.zeros(qa.shape)
    tot = np.zeros(qa.shape)
    a_prev = np.zeros(qa.shape)
    for j in range(1, nj + 1):
        if j > 1:
            g = k * (g + a_prev)
        a = j * np.sin(j * qa)
        tot = tot + a * (a + 2.0 * g)
        a_prev = a
    small = qa < 1e-8
    qs = np.where(small, 1.0, qa)
    # qa -> 0: a_j / qa -> j^2, sv -> sum_ij i^2 j^2 K^|i-j|; same recursion with a_j = j^2
    out = tot / (qs * qs)
    if np.any(small):
        g0 = np.zeros(qa.shape)
        t0 = np.zeros(qa.shape)
        for j in range(1, nj + 1):
            if j > 1:
                g0 = k * (g0 + (j - 1.0) ** 2)
            t0 = t0 + j * j * (j * j + 2.0 * g0)
        out = np.where(small, t0, out)
    return out


def _invesicle4(q, r0, n, P, c_compat):
    """invesicle4_(r0, n): layered-vesicle intensity for a layer distance r0 and n layers (q, r0 broadcast)."""
    drho1, drho2, sig1, sig2, rmain, zz, rshift = P
    n = np.float64(n)
    np_err = np.seterr(divide="ignore", invalid="ignore")
    vorf = _PHI * 4e-24 * _PI * r0 * r0 * 6.0 / (((n * 2.0 + 3.0) * n + 1.0) * n)
    delta = (sig1 + sig2) * 1.177410023
    fv = (drho1 * sig1 * np.exp(-0.5 * q * q * sig1 * sig1)
          + drho2 * sig2 * np.exp(-0.5 * q * q * sig2 * sig2) * 2.0 * np.cos(delta * q))  # fmt: skip
    qa = np.abs(q * r0)
    qa2 = np.abs(q * rshift * (r0 / rmain))
    k = _sinc3(qa2)
    sv = _shell_sum(qa, k, n)
    if zz <= -0.99:
        f_r = 1.0
    else:
        az = zz + 1.0
        if az <= 10.0:
            f_r = (az * r0 / rmain) ** az / r0 * np.exp(-az * r0 / rmain) / math.gamma(az)
        else:
            lg = math.lgamma(az)
            if c_compat:
                lg = float(np.float32(lg))  # s14abf_ returns REAL
            xpn = az * math.log(az) + zz * np.log(r0) - az * math.log(rmain) - lg - az * r0 / rmain
            f_r = np.exp(np.clip(xpn, -37.0, 37.0))
    np.seterr(**np_err)
    return (vorf * 2.0 * _PI * fv * fv * sv + _BCKGR) * f_r


def _invesicle4a(q, r0, nlay, nw, P, c_compat):
    if nw < 0.5:
        n1 = float(int(nlay))
        return (n1 + 1.0 - nlay) * _invesicle4(q, r0, n1, P, c_compat) + (nlay - n1) * _invesicle4(q, r0, n1 + 1.0, P, c_compat)
    n1 = max(int(nlay - nw * 2.0), 1)
    n2 = int(nlay + nw * 2.0 + 1.0)
    out = 0.0
    sw = 0.0
    for n3 in range(n1, n2 + 1):
        wt = math.exp((n3 - nlay) * -0.5 * (n3 - nlay) / (nw * nw))
        out = out + wt * _invesicle4(q, r0, float(n3), P, c_compat)
        sw += wt
    return out / sw


def _mlv_frielinghaus(q, p, psi=None, c_compat=False):
    q = np.asarray(q, float)
    if c_compat:
        q = q.astype(np.float32).astype(float)
    nlay, nw, rhow, rho1, rho2, sig1, sig2, rmain, zz, rshift = (float(v) for v in p[:10])
    nlay = max(1.0, nlay)
    # 2026-12-10: no clamp Rshift >= Rmain/2 any more (only needed by the old closed form, see _shell_sum)
    P = (rho1 - rhow, rho2 - rhow, sig1, sig2, rmain, zz, rshift)
    qq = q[:, None]
    if zz <= -0.99:
        out = _invesicle4a(q, rmain, nlay, nw, P, c_compat)
    else:
        sz = math.sqrt(zz + 1.0)
        out = 0.0
        for lo, hi, m in ((rmain / sz / 3.0, rmain / sz, 100), (rmain * sz, rmain * sz * 3.0, 100), (rmain / sz, rmain * sz, 1000)):
            eps = (hi - lo) / m
            r0 = (np.arange(1, m + 1) - 0.5) * eps + lo
            out = out + np.sum(_invesicle4a(qq, r0[None, :], nlay, nw, P, c_compat), axis=1) * eps
    out = np.broadcast_to(out, q.shape).astype(float)
    if c_compat:
        out = out.astype(np.float32).astype(float)
    return out


SPECS.append({
    "name": "ff_mlv_frielinghaus",
    "intensity": _mlv_frielinghaus,
    "parameters": ["n", "nw", "rhoW", "rho1", "rho2", "sig1", "sig2", "Rmain", "zz", "Rshift"],
    "sample": {0: (2.0, 8.0, "lin"), 1: (0.0, 2.0, "lin"), 2: (-0.5e10, 6.4e10, "lin"), 3: (0.0, 4e10, "lin"),
               4: (0.0, 4e10, "lin"), 5: (5.0, 20.0, "lin"), 6: (5.0, 20.0, "lin"), 7: (100.0, 500.0, "lin"),
               8: (5.0, 50.0, "lin"), 9: (0.0, 50.0, "lin")},
    "rtol": 1e-10,
    "c_compat": False,
    "source": "plugins/sphericalshells/sasfit_ff_mlv_frielinghaus.c + sasfit_common/f2c_utils/sasfit_th36.c",
    "notes": "theory 36 'vesicle4' (H. Frielinghaus, PRE 76, 051603 (2007); S(Q) from eq. 11, stable for all "
             "Rshift); phi = 1e20 and background 0 fixed as in C; C fixed 2026-12-23: double precision (was single: "
             "q, ln Gamma and the result; c_compat=True reproduces that rounding)",
})


# ---- sq_s_pp_mc_pickering ---------------------------------------------------------------------------------------
MC_NAV = 1000  # number of configurations (C: max(20, SASfit eps iter_4_mc), at most 10000)
MC_SEED = 20261210  # seed of the configurations (results are reproducible for a given seed, not equal to C)
_MAXTRY = 1000
_MC_CACHE = {}


def _pickering_distances(Ro, Rp, delta, n, exvol, nav, seed):
    key = (Ro, Rp, delta, n, exvol, nav, seed)
    d = _MC_CACHE.get(key)
    if d is not None:
        return d
    rng = np.random.default_rng(seed)
    rs = Ro + delta * Rp
    iu = np.triu_indices(n, 1)
    out = np.empty((nav, iu[0].size))
    for kk in range(nav):
        pos = np.empty((n, 3))
        for m in range(n):
            for _ in range(_MAXTRY):
                while True:  # Marsaglia (1972): uniform point on the sphere
                    x1, x2 = rng.uniform(-1.0, 1.0, 2)
                    xx = x1 * x1 + x2 * x2
                    if xx < 1.0:
                        break
                r = rs * np.array([2.0 * x1 * math.sqrt(1.0 - xx), 2.0 * x2 * math.sqrt(1.0 - xx), 1.0 - 2.0 * xx])
                if exvol == 0 or m == 0 or np.min(np.linalg.norm(pos[:m] - r, axis=1)) >= 2.0 * Rp:
                    break
            else:
                raise ValueError("reached the maximum number of tries to place a new particle on the surface")
            pos[m] = r
        dd = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
        out[kk] = dd[iu]
    if len(_MC_CACHE) > 8:
        _MC_CACHE.clear()
    _MC_CACHE[key] = out
    return out


def _sq_pickering_mc(q, p, psi=None):
    q = np.asarray(q, float)
    Ro, Rp, delta, nn, exvol = (float(v) for v in p[:5])
    n = int(round(nn))
    if n > 1000:
        raise ValueError(f"n({nn:g}) > MAXN")
    nav = int(min(max(20, MC_NAV), 10000))
    d = _pickering_distances(Ro, Rp, delta, n, exvol, nav, MC_SEED).ravel()
    if d.size == 0:
        return np.ones_like(q)
    # sum over pairs i<j of j0(q d), times 2, averaged over the configurations, divided by n
    qf = q.ravel()
    s = np.empty_like(qf)
    for i in range(0, qf.size, 64):
        qq = qf[i:i + 64, None]
        s[i:i + 64] = np.sum(np.sinc(qq * d[None, :] / np.pi), axis=1)
    return (1.0 + 2.0 * s / (nav * n)).reshape(q.shape)


SPECS.append({
    "name": "sq_s_pp_mc_pickering",
    "intensity": _sq_pickering_mc,
    "parameters": ["R_o", "R_p", "delta", "n", "exvol"],
    "sample": {0: (50.0, 200.0, "lin"), 1: (5.0, 20.0, "lin"), 2: (0.0, 1.0, "lin"), 3: (2.0, 30.0, "lin"),
               4: (0.0, 1.0, "lin")},
    "rtol": 5e-2,
    "reentrant": True,
    "source": "plugins/pickering/sasfit_sq_s_pp_mc_pickering.c",
    "notes": "Monte Carlo: configurations from numpy PCG64 with seed MC_SEED (module attribute), MC_NAV "
             "configurations; agrees with C only statistically (C seeds GSL with the time)",
})
