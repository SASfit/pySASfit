"""Compiled (Numba) kernels of single slow ports (2026-12-22).

* :func:`carved_amplitude` -- amplitude of ``ff_carved_triax_ellip_shell`` (:mod:`.triax_ellip_shell`): the
  spherical Bessel functions j_l(q r) of all orders by Miller's downward recurrence (normalised with j0 or j1)
  instead of ``scipy.special.spherical_jn`` for every order, the Legendre polynomials by their recurrence;
  parallel over the orientation points.
* :func:`sds_sum` -- the double size average of ``ff_spheroid_w_dbl_sz_distr`` (:mod:`.opo`): the sums over the
  equatorial and polar semi-axis nodes and the orientation nodes fused into one loop, parallel over the
  equatorial nodes.

Same nodes and weights as the NumPy code; results agree to rounding (~1e-13 relative). Used when Numba is
installed (:data:`pysasfit.core.accel.HAVE_NUMBA`); ``PYSASFIT_NO_NUMBA=1`` returns to the NumPy code.
"""

from __future__ import annotations

import math

import numpy as np

from pysasfit.core.accel import HAVE_NUMBA

__all__ = ["AVAILABLE", "carved_amplitude", "sds_sum", "sph_jn_all"]

AVAILABLE = HAVE_NUMBA

if HAVE_NUMBA:
    import numba as _nb

    _njit = _nb.njit(cache=True, error_model="numpy")

    @_njit
    def _sph_jn_all(x, L, out):
        """j_0(x) ... j_L(x) into out[0:L+1] (Miller's downward recurrence, normalised with j0 or j1)."""
        if x < 1e-8:
            out[0] = 1.0
            for l in range(1, L + 1):
                out[l] = 0.0
            return
        if L == 0:
            out[0] = math.sin(x) / x
            return
        N = max(L, int(x)) + 16 + int(math.sqrt(40.0 * (max(L, int(x)) + 1)))
        jp1 = 0.0
        j = 1e-300
        for l in range(N, L, -1):                      # down to L + 1 (values above L are not stored)
            jm1 = (2 * l + 1) / x * j - jp1
            jp1 = j
            j = jm1
            if abs(j) > 1e250:
                j *= 1e-250
                jp1 *= 1e-250
        # j holds j_L (unnormalised), jp1 holds j_{L+1}
        out[L] = j
        nxt = jp1
        for l in range(L, 0, -1):
            prev = (2 * l + 1) / x * out[l] - nxt
            nxt = out[l]
            out[l - 1] = prev
            if abs(prev) > 1e250:
                for k in range(l - 1, L + 1):
                    out[k] *= 1e-250
                nxt *= 1e-250
        s, c = math.sin(x), math.cos(x)
        j0 = s / x
        j1 = s / (x * x) - c / x
        if abs(j0) >= abs(j1):
            scale = j0 / out[0]
        else:
            scale = j1 / out[1]
        for l in range(L + 1):
            out[l] *= scale

    @_nb.njit(parallel=True, cache=True, error_model="numpy")
    def _carved_kernel(qp, mu, r, w, L, coef, out):
        M = qp.size
        for m in _nb.prange(M):
            q = qp[m]
            jl = np.empty(L + 1)
            R = np.zeros(L + 1)
            for k in range(r.size):
                _sph_jn_all(q * r[k], L, jl)
                f = w[k] * r[k] * r[k]
                for l in range(0, L + 1, 2):
                    R[l] += f * jl[l]
            x = mu[m]
            p0 = 1.0                                     # Legendre recurrence
            p1 = x
            s = coef[0] * p0 * R[0]
            for l in range(1, L):
                p2 = ((2 * l + 1) * x * p1 - l * p0) / (l + 1)
                p0 = p1
                p1 = p2
                if (l + 1) % 2 == 0:
                    s += coef[l + 1] * p2 * R[l + 1]
            out[m] = 2.0 * math.pi * s

    @_njit
    def _sds_phi(x):
        x2 = x * x
        if abs(x) < 0.1:
            return (1.0 - 211.0 * x2 / 2860.0 + 2647.0 * x2 * x2 / 2162160.0) / (
                1.0 + 15.0 * x2 / 572.0 + 17.0 * x2 * x2 / 61776.0)
        return 3.0 * (math.sin(x) - x * math.cos(x)) / (x * x2)

    @_nb.njit(parallel=True, cache=True, error_model="numpy")
    def _sds_kernel(qq, re, wre, rp, wrp, mu, wmu, amplitude, part):
        for i in _nb.prange(re.size):
            a = re[i]
            s = 0.0
            for j in range(rp.size):
                b = rp[j]
                t = 0.0
                for k in range(mu.size):
                    m2 = mu[k] * mu[k]
                    r = math.sqrt(a * a * (1.0 - m2) + b * b * m2)
                    f = 4.0 / 3.0 * math.pi * a * a * b * _sds_phi(qq * r)
                    t += wmu[k] * (f if amplitude else f * f)
                s += wrp[j] * t
            part[i] = wre[i] * s


def sph_jn_all(x, L):
    """j_0(x) ... j_L(x) (compiled; for tests)."""
    out = np.empty(int(L) + 1)
    _sph_jn_all(float(x), int(L), out)
    return out


def carved_amplitude(qp, mu, r, w, L, coef):
    """2 pi sum_{l even <= L} coef[l] P_l(mu) sum_k w_k r_k^2 j_l(qp r_k) for every point (qp, mu)."""
    f = np.ascontiguousarray
    qp = f(qp, float)
    out = np.empty(qp.size)
    _carved_kernel(qp, f(mu, float), f(r, float), f(w, float), int(L), f(coef, float), out)
    return out


def sds_sum(qq, re, wre, rp, wrp, mu, wmu, amplitude=False):
    """sum_a w_a sum_b w_b sum_mu w_mu F(q; a, b, mu)^(1 or 2) of ff_spheroid_w_dbl_sz_distr."""
    f = np.ascontiguousarray
    re = f(re, float)
    part = np.empty(re.size)
    _sds_kernel(float(qq), re, f(wre, float), f(rp, float), f(wrp, float), f(mu, float), f(wmu, float),
                bool(amplitude), part)
    return float(part.sum())
