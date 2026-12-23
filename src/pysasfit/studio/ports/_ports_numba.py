"""Compiled (Numba) kernels of single slow ports (2026-12-22).

* :func:`carved_amplitude` -- amplitude of ``ff_carved_triax_ellip_shell`` (:mod:`.triax_ellip_shell`): the
  spherical Bessel functions j_l(q r) of all orders by Miller's downward recurrence (normalised with j0 or j1)
  instead of ``scipy.special.spherical_jn`` for every order, the Legendre polynomials by their recurrence;
  parallel over the orientation points.
* :func:`sds_sum` -- the double size average of ``ff_spheroid_w_dbl_sz_distr`` (:mod:`.opo`): the sums over the
  equatorial and polar semi-axis nodes and the orientation nodes fused into one loop, parallel over the
  equatorial nodes.

* :func:`superellipsoid_amp`, :func:`supershape_amp`, :func:`supertoroid_helix_amp` -- the node sums of the
  oriented primitive objects (:mod:`.opo`) for many Q at once (2026-12-23): parallel over Q, no (Q x nodes)
  temporaries, the separable factors per node row (cos(Q_x x), e^{iA}, Q-projections) evaluated once per row,
  J1/J2 from one sin/cos pair. These sums dominate the maps and the orientation averages (``*_opo_random``).

Same nodes and weights as the NumPy code; results agree to rounding (~1e-13 relative). Used when Numba is
installed (:data:`pysasfit.core.accel.HAVE_NUMBA`); ``PYSASFIT_NO_NUMBA=1`` returns to the NumPy code.
"""

from __future__ import annotations

import math

import numpy as np

from pysasfit.core.accel import HAVE_NUMBA

__all__ = ["AVAILABLE", "carved_amplitude", "sds_sum", "sph_jn_all", "superellipsoid_amp", "supershape_amp",
           "supertoroid_helix_amp"]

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


    # ---- oriented primitive objects (opo.py): node sums for many Q
    @_njit
    def _j12(B):
        """(Re, Im) of J1(B) = int_0^1 r e^{iBr} dr and J2(B) = int_0^1 r^2 e^{iBr} dr (series below |B| = 0.5, as
        opo._J1 / opo._J2)."""
        if abs(B) < 0.5:
            r1 = 0.0
            i1 = 0.0
            r2 = 0.0
            i2 = 0.0
            tr = 1.0                                     # (iB)^k / k!
            ti = 0.0
            for k in range(26):
                r1 += tr / (k + 2)
                i1 += ti / (k + 2)
                r2 += tr / (k + 3)
                i2 += ti / (k + 3)
                tr, ti = -ti * B / (k + 1), tr * B / (k + 1)
            return r1, i1, r2, i2
        c = math.cos(B)
        s = math.sin(B)
        u = 1.0 / B
        u2 = u * u
        u3 = u2 * u
        return (c * u2 + s * u - u2, s * u2 - c * u,
                2.0 * c * u2 + s * u - 2.0 * s * u3, 2.0 * s * u2 - c * u + 2.0 * c * u3 - 2.0 * u3)

    @_njit
    def _j2(B):
        if abs(B) < 0.5:
            r2 = 0.0
            i2 = 0.0
            tr = 1.0
            ti = 0.0
            for k in range(26):
                r2 += tr / (k + 3)
                i2 += ti / (k + 3)
                tr, ti = -ti * B / (k + 1), tr * B / (k + 1)
            return r2, i2
        c = math.cos(B)
        s = math.sin(B)
        u = 1.0 / B
        u2 = u * u
        u3 = u2 * u
        return 2.0 * c * u2 + s * u - 2.0 * s * u3, 2.0 * s * u2 - c * u + 2.0 * c * u3 - 2.0 * u3

    @_nb.njit(parallel=True, cache=True, error_model="numpy")
    def _se_kernel(Q, x, Y, w, wW, out):
        """sum_ij cos(Qx x_i) cos(Qy Y_ij) sinc(Qz w_ij) w_ij W_ij (wW = w W), rows i of ns nodes."""
        nx = x.size
        ns = Y.size // nx
        for m in _nb.prange(Q.shape[0]):
            qx = Q[m, 0]
            qy = Q[m, 1]
            qz = Q[m, 2]
            acc = 0.0
            for i in range(nx):
                inner = 0.0
                k0 = i * ns
                if qz == 0.0:
                    for j in range(ns):
                        inner += math.cos(qy * Y[k0 + j]) * wW[k0 + j]
                else:
                    for j in range(ns):
                        z = qz * w[k0 + j]
                        sz = math.sin(z) / z if z != 0.0 else 1.0
                        inner += math.cos(qy * Y[k0 + j]) * wW[k0 + j] * sz
                acc += math.cos(qx * x[i]) * inner
            out[m] = acc

    @_nb.njit(parallel=True, cache=True, error_model="numpy")
    def _ss_kernel(Q, ct1, st1, w1, c2, s2, w2, out_re, out_im):
        """sum_ij w1_i w2_j J2(a_i c2_j + Qz s2_j), a_i = Qx ct1_i + Qy st1_i (ct1 = r1 cos th, st1 = r1 sin th,
        c2 = r2 cos ph, s2 = r2 sin ph)."""
        n1 = ct1.size
        n2 = c2.size
        for m in _nb.prange(Q.shape[0]):
            qx = Q[m, 0]
            qy = Q[m, 1]
            qz = Q[m, 2]
            re = 0.0
            im = 0.0
            for i in range(n1):
                a = qx * ct1[i] + qy * st1[i]
                ri = 0.0
                ii = 0.0
                for j in range(n2):
                    jr, ji = _j2(a * c2[j] + qz * s2[j])
                    ri += w2[j] * jr
                    ii += w2[j] * ji
                re += w1[i] * ri
                im += w1[i] * ii
            out_re[m] = re
            out_im[m] = im

    @_nb.njit(parallel=True, cache=True, error_model="numpy")
    def _sth_kernel(Q, ct, st, r1, th, w1, r2, w2, cp, sp, R, P, out_re, out_im):
        """Super-toroid helix: sum_ij w1_i w2_j e^{iA_i} (R J1(B_ij) + r2_j cp_ij J2(B_ij)), with
        A_i = Qz P th_i / 2pi + R r1_i qxy_i, B_ij = r1_i r2_j cp_ij qxy_i + Qz r2_j sp_ij,
        qxy_i = Qx ct_i + Qy st_i."""
        n1 = ct.size
        n2 = r2.size
        for m in _nb.prange(Q.shape[0]):
            qx = Q[m, 0]
            qy = Q[m, 1]
            qz = Q[m, 2]
            re = 0.0
            im = 0.0
            for i in range(n1):
                qxy = qx * ct[i] + qy * st[i]
                A = qz * P * th[i] / (2.0 * math.pi) + R * r1[i] * qxy
                ri = 0.0
                ii = 0.0
                k0 = i * n2
                for j in range(n2):
                    c = cp[k0 + j]
                    B = r1[i] * r2[j] * c * qxy + qz * r2[j] * sp[k0 + j]
                    j1r, j1i, j2r, j2i = _j12(B)
                    f = r2[j] * c
                    ri += w2[j] * (R * j1r + f * j2r)
                    ii += w2[j] * (R * j1i + f * j2i)
                ca = math.cos(A)
                sa = math.sin(A)
                re += w1[i] * (ca * ri - sa * ii)
                im += w1[i] * (ca * ii + sa * ri)
            out_re[m] = re
            out_im[m] = im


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


def _q3(Q):
    return np.ascontiguousarray(np.asarray(Q, float).reshape(-1, 3))


def superellipsoid_amp(Q, x, Y, w, W):
    """sum_k cos(Q_x X_k) cos(Q_y Y_k) sinc(Q_z w_k) w_k W_k for every row of Q (M, 3); X_k = x[k // ns]."""
    f = np.ascontiguousarray
    Q = _q3(Q)
    out = np.empty(Q.shape[0])
    w = f(w, float)
    _se_kernel(Q, f(x, float), f(Y, float), w, f(w * np.asarray(W, float)), out)
    return out


def supershape_amp(Q, ct1, st1, w1, c2, s2, w2):
    """sum_ij w1_i w2_j J2(Q . x_ij), x_ij = (ct1_i c2_j, st1_i c2_j, s2_j), for every row of Q (M, 3)."""
    f = np.ascontiguousarray
    Q = _q3(Q)
    re = np.empty(Q.shape[0])
    im = np.empty(Q.shape[0])
    _ss_kernel(Q, f(ct1, float), f(st1, float), f(w1, float), f(c2, float), f(s2, float), f(w2, float), re, im)
    return re + 1j * im


def supertoroid_helix_amp(Q, ct, st, r1, th, w1, r2, w2, cp, sp, R, P):
    """Super-toroid helix node sum for every row of Q (M, 3); cp, sp: cos, sin of phi on the (i, j) grid."""
    f = np.ascontiguousarray
    Q = _q3(Q)
    re = np.empty(Q.shape[0])
    im = np.empty(Q.shape[0])
    _sth_kernel(Q, f(ct, float), f(st, float), f(r1, float), f(th, float), f(w1, float), f(r2, float), f(w2, float),
                f(np.asarray(cp, float).ravel()), f(np.asarray(sp, float).ravel()), float(R), float(P), re, im)
    return re + 1j * im
