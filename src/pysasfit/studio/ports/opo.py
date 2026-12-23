"""Python ports of the oriented_primitive_objects plugin (oriented and randomly oriented primitive objects), of
parallel_epiped, capped_cylinder, spheroid_sz and ff_alignedcylshell (batch 10 / opo, 2026-11-28).

Geometry (sasfit_opo_utils.c): the object is a unit shape (sphere, cube [-1,1]³, cylinder of radius 1 and half
length 1, octahedron |x|+|y|+|z| <= 1, frustums, superquadrics, supershapes, ...) mapped by the matrix
D⁻¹ = [a e_a, b e_b, c e_c] (columns, e_i normalised; b = μ a, c = ν a with the parameters μ = b/a, ν = c/a for
all objects since 2026-12-10) and rotated by the yaw-pitch-roll matrix
T = R_z(α) R_y(β) R_x(γ) (convention Z1_Y2_X3). For the scattering vector Q = q (cos ψ, sin ψ, 0) on the detector
the unit shape is evaluated at Q̂_i = s_i (T e_i)·Q (s = a, b, c) and the amplitude is (η_p - η_m) det D⁻¹ F(Q̂).
The ``_random`` functions average |F|² over all directions of Q (Euler angles fixed to 0).

The unit-shape amplitudes are evaluated with exact or robust formulas instead of the case distinctions of the C
code (which switch between closed forms and series at |Q̂| differences of 1e-4):

* octahedron: F = -8 G[s1, s2, s3], the second divided difference of G(s) = √s sin √s at s_i = Q̂_i²
  (equivalent to the C closed form (OH_A(Q2,Q3) - OH_A(Q1,Q3))/(Q1²-Q2²)); confluent cases by Hermite–Genocchi
  quadrature;
* frustums (cone, cone6, pyramid4, tetrahedra): ∫₀^H r(z)² Ŝ(r(z) Q̂∥) e^{i Q̂_z z} dz with the Fourier transform Ŝ of
  the base (circle, regular hexagon of apothem 1, square [-1,1]², equilateral triangle of side 2) and
  r(z) = 1 - k z cot(tilt) (k = √3 for the triangle); the polygon transforms use the edge formula of the divergence
  theorem (triangle-fan quadrature for small |q|);
* superegg, superellipsoid/superquadrics: tanh-sinh quadrature with the end-point singularities resolved;
* supershape, rational supershape, supertoroid helix: the radial integral ∫₀¹ r^k e^{iBr} dr in closed form (series
  for small B), (θ, φ) by tanh-sinh panels between the cusps of the superformula.

C fixes of 2026-11-28 (SASfitGit and port_reference), see BATCH_NOTES of batch 10/opo.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from scipy import special

from .quadrature import tanh_sinh_01

_SQ3 = math.sqrt(3.0)
_SRC = "plugins/oriented_primitive_objects/sasfit_ff_"
_GROUP = "ff_oriented_primitive_objects"


def _p(p, n):
    p = np.asarray(p, float)
    if p.size < n:
        p = np.concatenate([p, np.zeros(n - p.size)])
    return p


def _sinc(x):
    return np.sinc(np.asarray(x, float) / np.pi)


def _j1x_x(x):
    x = np.asarray(x, float)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-4
    xs = x[small]
    out[small] = 0.5 - xs**2 / 16.0 + xs**4 / 384.0
    xl = x[~small]
    out[~small] = special.j1(xl) / xl
    return out


# ================================================================================================= frame
def rotation(alpha, beta, gamma):
    """Yaw-pitch-roll matrix T (radians): rotated vector = T @ v (RotationMatrixT of opo_setRotationMatrix)."""
    s0, s1, s2 = math.sin(alpha), math.sin(beta), math.sin(gamma)
    c0, c1, c2 = math.cos(alpha), math.cos(beta), math.cos(gamma)
    return np.array([[c0 * c1, c0 * s1 * s2 - c2 * s0, s0 * s2 + c0 * c2 * s1],
                     [c1 * s0, c0 * c2 + s0 * s1 * s2, c2 * s0 * s1 - c0 * s2],
                     [-s1, c1 * s2, c1 * c2]])  # fmt: skip


def _unit(v, name):
    v = np.asarray(v, float)
    n = math.sqrt(float(v @ v))
    if n <= 2.220446049250313e-16:
        raise ValueError(f"vector [{name}_x,{name}_y,{name}_z] must have a norm != 0")
    return v / n


class Frame:
    """Scales, axes and rotation of an object; ``qhat(Q)`` maps lab Q (..., 3) to the unit-shape argument."""

    def __init__(self, p, scale="rel", angles=True, a_div=1.0):
        p = _p(p, 18)
        a = p[0] / a_div
        if scale == "abs":
            b, c = p[4], p[8]
        else:  # "rel": b = a mu, c = a nu
            b, c = a * p[4], a * p[8]
        self.s = np.array([a, b, c])
        self.e = np.array([_unit(p[1:4], "EA"), _unit(p[5:8], "EB"), _unit(p[9:12], "EC")])
        dinv = (self.e * self.s[:, None]).T  # columns a e_a, b e_b, c e_c
        self.det = float(np.linalg.det(dinv))
        if self.det == 0.0:
            raise ValueError("vectors ea, eb, ec seem to be not linear independent")
        T = rotation(*np.radians(p[14:17])) if angles else np.eye(3)
        self.rot_e = self.e @ T.T  # rows T e_i
        self.orthonormal = abs(self.e[0] @ self.e[1]) + abs(self.e[0] @ self.e[2]) + abs(self.e[1] @ self.e[2]) <= 2.220446049250313e-16  # fmt: skip

    def qhat(self, Q):
        return (np.asarray(Q, float) @ self.rot_e.T) * self.s


def _lab_q(q, p, psi):
    q = np.asarray(q, float)
    ps = np.radians(_p(p, 18)[17]) if psi is None else np.asarray(psi, float)
    q, ps = np.broadcast_arrays(q, ps)
    return np.stack([q * np.cos(ps), q * np.sin(ps), np.zeros_like(q)], axis=-1), q.shape


# ========================================================================================= unit shapes
def F_ellipsoid(Qh):
    x = np.linalg.norm(Qh, axis=-1)
    out = np.empty_like(x)
    small = x < 0.05
    xs = x[small] ** 2
    out[small] = 4 * np.pi * (1.0 / 3.0 - xs / 30.0 + xs * xs / 840.0 - xs**3 / 45360.0 + xs**4 / 3991680.0)
    xl = x[~small]
    out[~small] = 4 * np.pi * (np.sin(xl) - xl * np.cos(xl)) / xl**3
    return out


def F_parallelepiped(Qh):
    return 8 * _sinc(Qh[..., 0]) * _sinc(Qh[..., 1]) * _sinc(Qh[..., 2])


def F_cylinder(Qh):
    return 4 * np.pi * _sinc(Qh[..., 2]) * _j1x_x(np.hypot(Qh[..., 0], Qh[..., 1]))


# ---- octahedron |x|+|y|+|z| <= 1 by divided differences of G(s) = sqrt(s) sin(sqrt(s))
def _G(s):
    t = np.sqrt(np.maximum(s, 0.0))
    return t * np.sin(t)


def _G1(s):
    s = np.asarray(s, float)
    t = np.sqrt(np.maximum(s, 0.0))
    out = np.empty_like(s)
    sm = s < 1e-2
    ss = s[sm]
    # G = sum (-1)^k s^(k+1)/(2k+1)!, G' = sum (-1)^k (k+1) s^k/(2k+1)!
    out[sm] = 1 - ss / 3.0 + ss**2 / 40.0 - ss**3 / 1260.0 + ss**4 / 72576.0
    tl = t[~sm]
    out[~sm] = (np.sin(tl) + tl * np.cos(tl)) / (2 * tl)
    return out


def _G2(s):
    s = np.asarray(s, float)
    t = np.sqrt(np.maximum(s, 0.0))
    out = np.empty_like(s)
    sm = s < 3e-2
    ss = s[sm]
    # G'' = sum_{k>=1} (-1)^k (k+1) k s^(k-1)/(2k+1)!
    out[sm] = -1.0 / 3.0 + ss / 20.0 - ss**2 / 420.0 + ss**3 / 18144.0 - ss**4 / 1330560.0
    tl = t[~sm]
    out[~sm] = (tl * np.cos(tl) - tl * tl * np.sin(tl) - np.sin(tl)) / (4 * tl**3)
    return out


@lru_cache(maxsize=4)
def _gl01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def _dd1(x, y):
    d = x - y
    close = np.abs(d) <= 0.05 * (1.0 + np.abs(x) + np.abs(y))
    with np.errstate(divide="ignore", invalid="ignore"):
        direct = (_G(x) - _G(y)) / d
    t, w = _gl01(12)
    quad = (_G1(y[..., None] + t * d[..., None]) * w).sum(-1)
    return np.where(close, quad, direct)


def _dd2(s1, s2, s3):
    S = np.sort(np.stack([s1, s2, s3], -1), -1)
    a, b, c = S[..., 0], S[..., 1], S[..., 2]
    span = c - a
    close = span <= 0.05 * (1.0 + np.abs(c))
    with np.errstate(divide="ignore", invalid="ignore"):
        direct = (_dd1(c, b) - _dd1(b, a)) / span
    # Hermite-Genocchi: G[a,b,c] = int_simplex G''(a + u (b-a) + v (c-a)) du dv
    t, w = _gl01(8)
    u = t[:, None]
    v = (1.0 - t[:, None]) * t[None, :]
    wt = (w[:, None] * (1.0 - t[:, None])) * w[None, :]
    arg = a[..., None, None] + u * (b - a)[..., None, None] + v * (c - a)[..., None, None]
    quad = (_G2(arg) * wt).sum((-1, -2))
    return np.where(close, quad, direct)


def F_octahedron(Qh):
    return -8.0 * _dd2(Qh[..., 0] ** 2, Qh[..., 1] ** 2, Qh[..., 2] ** 2)


# ---- polygons and frustums
_HEX = np.array([[2 / _SQ3 * math.cos(k * math.pi / 3), 2 / _SQ3 * math.sin(k * math.pi / 3)] for k in range(6)])
_TRI = np.array([[2 / _SQ3 * math.cos(math.pi / 2 + k * 2 * math.pi / 3),
                  2 / _SQ3 * math.sin(math.pi / 2 + k * 2 * math.pi / 3)] for k in range(3)])  # fmt: skip


def _poly_small(qx, qy, V):
    """∫_P e^{i q·r} by a triangle fan (collapsed Gauss-Legendre 10x10, accurate for |q| R < 1)."""
    t, w = _gl01(10)
    u = t[:, None]
    v = (1.0 - t[:, None]) * t[None, :]
    wt = (w[:, None] * (1.0 - t[:, None])) * w[None, :]
    c = V.mean(0)
    out = 0.0
    for k in range(len(V)):
        A, B = V[k] - c, V[(k + 1) % len(V)] - c
        area = 0.5 * abs(A[0] * B[1] - A[1] * B[0])
        x = c[0] + u * A[0] + v * B[0]
        y = c[1] + u * A[1] + v * B[1]
        ph = qx[..., None, None] * x + qy[..., None, None] * y
        out = out + 2 * area * (np.exp(1j * ph) * wt).sum((-1, -2))
    return out


def poly_ft(qx, qy, V):
    """2D Fourier transform ∫_P e^{i(qx x + qy y)} dA of the convex polygon with vertices V (counter-clockwise)."""
    qx, qy = np.broadcast_arrays(np.asarray(qx, float), np.asarray(qy, float))
    q2 = qx * qx + qy * qy
    F = np.zeros(qx.shape, complex)
    for k in range(len(V)):
        a, b = V[k], V[(k + 1) % len(V)]
        d = b - a
        L = math.hypot(*d)
        t = d / L
        n = np.array([t[1], -t[0]])
        m = 0.5 * (a + b)
        F = F + (qx * n[0] + qy * n[1]) * L * np.exp(1j * (qx * m[0] + qy * m[1])) * _sinc(0.5 * L * (qx * t[0] + qy * t[1]))
    with np.errstate(divide="ignore", invalid="ignore"):
        F = F / (1j * q2)
    R = np.max(np.hypot(V[:, 0], V[:, 1]))
    small = np.sqrt(q2) * R < 1.0
    if np.any(small):
        F[small] = _poly_small(qx[small], qy[small], V)
    return F


def _base_ft(base, qx, qy):
    if base == "circle":
        return 2 * np.pi * _j1x_x(np.hypot(qx, qy)) + 0j
    if base == "square":
        return 4 * _sinc(qx) * _sinc(qy) + 0j
    return poly_ft(qx, qy, _HEX if base == "hexagon" else _TRI)


def F_frustum(Qh, base, tilt_deg, H):
    """∫₀^H r(z)² Ŝ(r Q̂∥) e^{i Q̂_z z} dz, r(z) = 1 - k z cot(tilt) (k = √3 for the triangle)."""
    tilt = math.radians(tilt_deg)
    if math.tan(tilt) == 0 or H == 0:
        return np.zeros(Qh.shape[:-1], complex)
    k = _SQ3 if base == "triangle" else 1.0
    cot = math.cos(tilt) / math.sin(tilt)
    Rb = {"circle": 1.0, "square": math.sqrt(2.0), "hexagon": 2 / _SQ3, "triangle": 2 / _SQ3}[base]
    dr = abs(k * H * cot)
    qmax = float(np.max(np.abs(Qh[..., 2]))) * abs(H) + float(np.max(np.hypot(Qh[..., 0], Qh[..., 1]))) * Rb * (dr + 0.0)
    n = int(min(4000, 32 + 1.5 * qmax))
    t, w = _gl01(n)
    z = t * H
    r = 1.0 - k * z * cot
    qx, qy, qz = (Qh[..., i][..., None] for i in range(3))
    S = _base_ft(base, qx * r, qy * r)
    return (r * r * S * np.exp(1j * qz * z) * (w * H)).sum(-1)


# ---- superegg, superellipsoid
def F_superegg(Qh, eps1, h=1.0 / 24.0):
    """4π ∫₀¹ r w j0(Q̂_z w) J0(Q̂∥ r) dr, w = (1 - r^(2/ε))^(ε/2)."""
    r, rc, wt = tanh_sinh_01(h)
    with np.errstate(divide="ignore"):  # np.where evaluates both branches: log1p(-1) for the nodes with r < 0.5
        lr = np.where(r < 0.5, np.log(r), np.log1p(-rc))
    w = (-np.expm1(2.0 / eps1 * lr)) ** (eps1 / 2.0)
    qz = Qh[..., 2][..., None]
    qp = np.hypot(Qh[..., 0], Qh[..., 1])[..., None]
    return 4 * np.pi * (r * w * _sinc(qz * w) * special.j0(qp * r) * wt).sum(-1)


@lru_cache(maxsize=8)
def _se_nodes(p, q, h):
    x, xc, wx = tanh_sinh_01(h)
    s, sc, ws = tanh_sinh_01(h)
    with np.errstate(divide="ignore"):  # unused np.where branches log1p(-1); uv = 1 gives log1p(-1) = -inf, w = 1
        lx = np.where(x < 0.5, np.log(x), np.log1p(-xc))
        ls = np.where(s < 0.5, np.log(s), np.log1p(-sc))
        u = -np.expm1(2.0 / p * lx)  # 1 - x^(2/p)
        v = -np.expm1(2.0 / p * ls)  # 1 - s^(2/p)
        uv = u[:, None] * v[None, :]
        w = np.maximum(-np.expm1(p / q * np.log1p(-np.minimum(uv, 1.0))), 0.0) ** (q / 2.0)
    ymax = u ** (p / 2.0)
    X = np.broadcast_to(x[:, None], uv.shape).ravel()
    Y = (ymax[:, None] * s[None, :]).ravel()
    W = (8.0 * (wx * ymax)[:, None] * ws[None, :]).ravel()
    return X, Y, w.ravel(), W


def _compiled():
    """The Numba kernels (:mod:`._ports_numba`) or None (Numba missing or PYSASFIT_NO_NUMBA=1)."""
    from . import _ports_numba as _pn

    return _pn if _pn.AVAILABLE else None


def _on_gpu(name, Qh, n_nodes, *args):
    """The node sum ``_ports_gpu.<name>(Qh, *args)`` on the GPU, or None when it runs on the CPU: setting
    ``numerics.gpu.backend`` ("auto": from AUTO_MIN_WORK node terms on), no usable GPU, or a GPU failure (then the
    CPU for the rest of the session, with a warning)."""
    try:
        from . import _ports_gpu as _pg

        if not _pg.use(Qh.size // 3 * n_nodes):
            return None
    except Exception:  # noqa: BLE001 -- no GPU support here
        return None
    try:
        return getattr(_pg, name)(Qh, *args).reshape(Qh.shape[:-1])
    except Exception as exc:  # noqa: BLE001 -- e.g. out of GPU memory: the CPU takes over
        _pg.disable(f"{type(exc).__name__}: {exc}")
        return None


def F_superellipsoid(Qh, p, q, h=1.0 / 24.0, chunk=200000):
    """∫∫ 2 cos(Q̂x x + Q̂y y) w sinc(Q̂z w) dx dy over (x^(2/p) + y^(2/p)) <= 1, w = (1-(..)^(p/q))^(q/2)."""
    X, Y, w, W = _se_nodes(float(p), float(q), float(h))
    g = _on_gpu("superellipsoid_amp", Qh, X.size, tanh_sinh_01(h)[0], Y, w, W)
    if g is not None:  # GPU (2026-12-23)
        return g
    pn = _compiled()
    if pn is not None:  # compiled node sum, parallel over Q (2026-12-23)
        return pn.superellipsoid_amp(Qh, tanh_sinh_01(h)[0], Y, w, W).reshape(Qh.shape[:-1])
    Qf = Qh.reshape(-1, 3)
    out = np.empty(len(Qf))
    step = max(1, chunk // len(X))
    for i in range(0, len(Qf), step):
        qq = Qf[i:i + step]
        out[i:i + step] = (np.cos(qq[:, :1] * X) * np.cos(qq[:, 1:2] * Y) * w * _sinc(qq[:, 2:3] * w) * W).sum(-1)
    return out.reshape(Qh.shape[:-1])


# ---- supershapes
def _J1(B):
    """∫₀¹ r e^{iBr} dr."""
    B = np.asarray(B, float)
    out = np.empty(B.shape, complex)
    sm = np.abs(B) < 0.5
    b = B[sm]
    ib = 1j * b
    acc = np.zeros(b.shape, complex)
    term = np.ones(b.shape, complex)
    for k in range(0, 26):  # sum (iB)^k / (k! (k+2))
        acc = acc + term / (k + 2)
        term = term * ib / (k + 1)
    out[sm] = acc
    bl = B[~sm]
    e = np.exp(1j * bl)
    out[~sm] = e * (1.0 / (1j * bl) + 1.0 / bl**2) - 1.0 / bl**2
    return out


def _J2(B):
    """∫₀¹ r² e^{iBr} dr."""
    B = np.asarray(B, float)
    out = np.empty(B.shape, complex)
    sm = np.abs(B) < 0.5
    b = B[sm]
    ib = 1j * b
    acc = np.zeros(b.shape, complex)
    term = np.ones(b.shape, complex)
    for k in range(0, 26):
        acc = acc + term / (k + 3)
        term = term * ib / (k + 1)
    out[sm] = acc
    bl = B[~sm]
    e = np.exp(1j * bl)
    out[~sm] = e * (1.0 / (1j * bl) + 2.0 / bl**2 - 2.0 / (1j * bl**3)) + 2.0 / (1j * bl**3)
    return out


def ri(theta, alpha, m, n1, n2, n3, a, b):
    """Gielis superformula (|cos(m(θ-α)/4)/a|^n2 + |sin(m(θ-α)/4)/b|^n3)^(-1/n1) (C fixed 2026-11-28: a, b
    divided the argument of cos and sin)."""
    x = m * (theta - alpha) / 4.0
    return (np.abs(np.cos(x) / a) ** n2 + np.abs(np.sin(x) / b) ** n3) ** (-1.0 / n1)


def ratri(theta, alpha, m, n1, n2, n3, a, b):
    """Rational superformula of the plugin."""
    x = m * (theta - alpha) / 4.0
    U = np.abs(np.cos(x) / a)
    V = np.abs(np.sin(x) / b)
    W = U / (n2 + (1 - n2) * U) + V / (n3 + (1 - n3) * V)
    return 2.0 ** (-1.0 / n1) * (1.0 / (W * n1) + 1 - 1.0 / n1)


def _panels(lo, hi, alpha, m, extra):
    """Panel edges on [lo, hi]: the cusps alpha + 2πk/m of the superformula, refined ``extra`` times."""
    edges = {lo, hi}
    if m != 0 and abs(m) < 400:
        step = 2 * np.pi / abs(m)
        k0 = math.ceil((lo - alpha) / step)
        k1 = math.floor((hi - alpha) / step)
        for k in range(k0, k1 + 1):
            edges.add(alpha + k * step)
    e = np.array(sorted(edges))
    e = e[np.concatenate([[True], np.diff(e) > 1e-12])]
    out = [e[0]]
    for a, b in zip(e[:-1], e[1:]):
        for j in range(1, extra + 1):
            out.append(a + (b - a) * j / extra)
    return np.array(out)


def _mixed_nodes(lo, hi, alpha, m, ex, h, ngl=16, smooth=False):
    """Nodes/weights on [lo, hi]: intervals between the superformula cusps alpha + 2πk/m; each split into ``ex``
    sub-panels, tanh-sinh (step h) on the two sub-panels next to the cusps, Gauss-Legendre (ngl) inside."""
    e = _panels(lo, hi, alpha, m, 1)
    t, tc, w = tanh_sinh_01(h)
    xg, wg = np.polynomial.legendre.leggauss(ngl)
    X, W = [], []
    ex = max(1, int(ex))
    for a, b in zip(e[:-1], e[1:]):
        sub = np.linspace(a, b, ex + 1) if ex > 1 else np.array([a, b])
        for j, (c, d) in enumerate(zip(sub[:-1], sub[1:])):
            if not smooth and (j == 0 or j == len(sub) - 2):
                X.append(c + (d - c) * t)
                W.append((d - c) * w)
            else:
                X.append(0.5 * (c + d) + 0.5 * (d - c) * xg)
                W.append(0.5 * (d - c) * wg)
    return np.concatenate(X), np.concatenate(W)


def _smooth(n2, n3):
    """|cos|^n2 and |sin|^n3 are analytic for even integer exponents (no end-point treatment needed)."""
    return all(abs(n - round(n)) < 1e-14 and round(n) % 2 == 0 and n > 0 for n in (n2, n3))


def _ts_panels(edges, h):
    t, tc, w = tanh_sinh_01(h)
    a, b = edges[:-1, None], edges[1:, None]
    return (a + (b - a) * t).ravel(), ((b - a) * w).ravel()


def _ss_params(p):
    p = _p(p, 36)
    return dict(m1=p[18], a1=p[19], n11=p[20], n21=p[21], n31=p[22], A1=p[23], B1=p[24],
                m2=p[25], a2=p[26], n12=p[27], n22=p[28], n32=p[29], A2=p[30], B2=p[31],
                R=p[32], P=p[33], g=p[34], T=p[35])  # fmt: skip


def _ss_rmax(p, rational=False):
    s = _ss_params(p)
    rf = ratri if rational else ri
    probe = np.linspace(-np.pi, np.pi, 1441)
    return float(np.nanmax(rf(probe, s["a1"], s["m1"], s["n11"], s["n21"], s["n31"], s["A1"], s["B1"]))
                 * np.nanmax(rf(probe, s["a2"], s["m2"], s["n12"], s["n22"], s["n32"], s["A2"], s["B2"])))


def _refine(Qh, rmax, span):
    """Sub-panels per cusp interval: about 6 rad of phase per Gauss-Legendre panel."""
    qm = float(np.max(np.linalg.norm(Qh.reshape(-1, 3), axis=-1))) if Qh.size else 0.0
    return int(min(400, 3 + qm * rmax * span / 6.0))


def F_supershape(Qh, p, rational=False, h=1.0 / 6.0, chunk=400000):
    """∫∫ cos φ r1² r2³ J2(Q̂·x̂ r1 r2) dθ dφ, θ ∈ [-π, π], φ ∈ [-π/2, π/2] (complex; |F| is used)."""
    s = _ss_params(p)
    rf = ratri if rational else ri
    probe = np.linspace(-np.pi, np.pi, 721)
    r1p = rf(probe, s["a1"], s["m1"], s["n11"], s["n21"], s["n31"], s["A1"], s["B1"])
    r2p = rf(probe / 2, s["a2"], s["m2"], s["n12"], s["n22"], s["n32"], s["A2"], s["B2"])
    rmax = float(np.nanmax(r1p) * np.nanmax(r2p))
    sm1 = not rational and _smooth(s["n21"], s["n31"])
    sm2 = not rational and _smooth(s["n22"], s["n32"])
    sp1 = 2 * np.pi / abs(s["m1"]) if s["m1"] else np.pi / 2
    th, wth = _mixed_nodes(-np.pi, np.pi, s["a1"], s["m1"] if s["m1"] else 4.0, _refine(Qh, rmax, sp1), h, smooth=sm1)
    sp2 = 2 * np.pi / abs(s["m2"]) if s["m2"] else np.pi / 2
    ph, wph = _mixed_nodes(-np.pi / 2, np.pi / 2, s["a2"], s["m2"] if s["m2"] else 4.0, _refine(Qh, rmax, sp2), h,
                           smooth=sm2)
    r1 = rf(th, s["a1"], s["m1"], s["n11"], s["n21"], s["n31"], s["A1"], s["B1"])
    r2 = rf(ph, s["a2"], s["m2"], s["n12"], s["n22"], s["n32"], s["A2"], s["B2"])
    sep = (r1 * np.cos(th), r1 * np.sin(th), r1**2 * wth, r2 * np.cos(ph), r2 * np.sin(ph), np.cos(ph) * r2**3 * wph)
    g = _on_gpu("supershape_amp", Qh, th.size * ph.size, *sep)
    if g is not None:  # GPU (2026-12-23)
        return g
    pn = _compiled()
    if pn is not None:  # compiled node sum, separable in θ and φ, parallel over Q (2026-12-23)
        return pn.supershape_amp(Qh, *sep).reshape(Qh.shape[:-1])
    X = (r1 * np.cos(th))[:, None] * (r2 * np.cos(ph))[None, :]
    Y = (r1 * np.sin(th))[:, None] * (r2 * np.cos(ph))[None, :]
    Z = np.broadcast_to((r2 * np.sin(ph))[None, :], X.shape)
    DJ = ((r1**2 * wth)[:, None] * (np.cos(ph) * r2**3 * wph)[None, :])
    X, Y, Z, DJ = X.ravel(), Y.ravel(), Z.ravel(), DJ.ravel()
    Qf = Qh.reshape(-1, 3)
    out = np.empty(len(Qf), complex)
    step = max(1, chunk // len(X))
    for i in range(0, len(Qf), step):
        qq = Qf[i:i + step]
        QR = qq[:, :1] * X + qq[:, 1:2] * Y + qq[:, 2:3] * Z
        out[i:i + step] = (DJ * _J2(QR)).sum(-1)
    return out.reshape(Qh.shape[:-1])


def F_supertoroid_helix(Qh, p, h=1.0 / 6.0, chunk=400000):
    """Super-toroid helix: ∫∫ r1² r2² e^{iA} (R J1(B) + r2 cos φ J2(B)) dθ dφ, θ ∈ [-Tπ, Tπ], φ ∈ [-π, π]."""
    s = _ss_params(p)
    T = s["T"]
    probe = np.linspace(-np.pi, np.pi, 721)
    r1max = float(np.nanmax(ri(probe, s["a1"], s["m1"], s["n11"], s["n21"], s["n31"], s["A1"], s["B1"])))
    r2max = float(np.nanmax(ri(probe, s["a2"], s["m2"], s["n12"], s["n22"], s["n32"], s["A2"], s["B2"])))
    rmax = r1max * (abs(s["R"]) + r2max) + abs(s["P"]) * abs(T) / 2
    sp1 = 2 * np.pi / abs(s["m1"]) if s["m1"] else np.pi / 2
    th, wth = _mixed_nodes(-T * np.pi, T * np.pi, s["a1"], s["m1"] if s["m1"] else 4.0, _refine(Qh, rmax, sp1), h,
                           smooth=_smooth(s["n21"], s["n31"]))
    # φ = ψ + γ θ (the integrand is 2π-periodic in φ): r2(φ; α2 + γθ) = r2(ψ; α2) has its cusps at fixed ψ
    sp2 = 2 * np.pi / abs(s["m2"]) if s["m2"] else np.pi / 2
    ps, wps = _mixed_nodes(-np.pi, np.pi, s["a2"], s["m2"] if s["m2"] else 4.0, _refine(Qh, r1max * r2max, sp2), h,
                           smooth=_smooth(s["n22"], s["n32"]))
    r1 = ri(th, s["a1"], s["m1"], s["n11"], s["n21"], s["n31"], s["A1"], s["B1"])
    r2 = ri(ps, s["a2"], s["m2"], s["n12"], s["n22"], s["n32"], s["A2"], s["B2"])
    PH = ps[None, :] + s["g"] * th[:, None]
    sep = (np.cos(th), np.sin(th), r1, th, r1**2 * wth, r2, r2**2 * wps, np.cos(PH), np.sin(PH), s["R"], s["P"])
    g = _on_gpu("supertoroid_helix_amp", Qh, th.size * ps.size, *sep)
    if g is not None:  # GPU (2026-12-23)
        return g
    pn = _compiled()
    if pn is not None:  # compiled node sum, e^{iA} once per θ row, parallel over Q (2026-12-23)
        return pn.supertoroid_helix_amp(Qh, *sep).reshape(Qh.shape[:-1])
    TH, PS = np.meshgrid(th, ps, indexing="ij")
    W = (wth[:, None] * wps[None, :]).ravel()
    TH, PS = TH.ravel(), PS.ravel()
    PH = PS + s["g"] * TH
    r1 = ri(TH, s["a1"], s["m1"], s["n11"], s["n21"], s["n31"], s["A1"], s["B1"])
    r2 = ri(PS, s["a2"], s["m2"], s["n12"], s["n22"], s["n32"], s["A2"], s["B2"])
    ct, st, cp, sp = np.cos(TH), np.sin(TH), np.cos(PH), np.sin(PH)
    pre = r1**2 * r2**2 * W
    Qf = Qh.reshape(-1, 3)
    out = np.empty(len(Qf), complex)
    step = max(1, chunk // len(TH))
    for i in range(0, len(Qf), step):
        qq = Qf[i:i + step]
        qxy = qq[:, :1] * ct + qq[:, 1:2] * st
        A = qq[:, 2:3] * s["P"] * TH / (2 * np.pi) + s["R"] * r1 * qxy
        B = r1 * r2 * cp * qxy + qq[:, 2:3] * r2 * sp
        out[i:i + step] = (pre * np.exp(1j * A) * (s["R"] * _J1(B) + r2 * cp * _J2(B))).sum(-1)
    return out.reshape(Qh.shape[:-1])


def F_rhombic_dodecahedron(Qh):
    """Cube [-1,1]³ with six square pyramids of height 1 on its faces (tilt 45°)."""
    Qx, Qy, Qz = Qh[..., 0], Qh[..., 1], Qh[..., 2]

    def pyr(a, b, c):
        return F_frustum(np.stack([a, b, c], -1), "square", 45.0, 1.0)

    F = (pyr(Qx, Qy, Qz) * np.exp(1j * Qz) + pyr(Qx, Qy, -Qz) * np.exp(-1j * Qz)
         + pyr(Qx, Qz, Qy) * np.exp(1j * Qy) + pyr(Qx, Qz, -Qy) * np.exp(-1j * Qy)
         + pyr(Qz, Qy, Qx) * np.exp(1j * Qx) + pyr(Qz, Qy, -Qx) * np.exp(-1j * Qx)
         + 8 * _sinc(Qx) * _sinc(Qy) * _sinc(Qz))  # fmt: skip
    return F


# ---- regular icosahedron (vertices (0, ±1, ±φ) and cyclic permutations, edge 2) as 20 tetrahedra (centre, face)
_PHI = (1.0 + math.sqrt(5.0)) / 2.0
_ICO_V = np.array([[0, 1, _PHI], [1, _PHI, 0], [_PHI, 0, 1], [0, 1, -_PHI], [1, -_PHI, 0], [-_PHI, 0, 1],
                   [0, -1, _PHI], [-1, _PHI, 0], [_PHI, 0, -1], [0, -1, -_PHI], [-1, -_PHI, 0], [-_PHI, 0, -1]], float)
_ICO_F = np.array([[6, 4, 2], [7, 1, 3], [8, 1, 2], [8, 2, 4], [8, 3, 1], [8, 9, 3], [8, 4, 9], [10, 6, 5],
                   [10, 9, 4], [10, 4, 6], [0, 2, 1], [0, 5, 6], [0, 6, 2], [0, 1, 7], [0, 7, 5], [11, 3, 9],
                   [11, 7, 3], [11, 5, 7], [11, 9, 10], [11, 10, 5]])  # fmt: skip
_ICO_VT = np.abs(np.linalg.det(_ICO_V[_ICO_F])) / 6.0  # volumes of the 20 tetrahedra
ICO_VOLUME = 10.0 * (3.0 + math.sqrt(5.0)) / 3.0


def dd3_expi(x):
    """Third divided difference of exp(iz) at the nodes x[..., 0:4]: element (0, 3) of exp(iJ), J upper bidiagonal
    with the nodes on the diagonal (Opitz), by scaling and squaring (stable for close and distant nodes)."""
    x = np.asarray(x, float)
    shp = x.shape[:-1]
    x = x.reshape(-1, 4)
    amax = np.max(np.abs(x), axis=1)
    s = np.maximum(0, np.ceil(np.log2(np.maximum(amax, 1e-300) / 0.25))).astype(int)
    out = np.empty(len(x), complex)
    for sv in np.unique(s):
        idx = np.nonzero(s == sv)[0]
        sc = 2.0 ** (-sv)
        A = np.zeros((len(idx), 4, 4), complex)
        A[:, np.arange(4), np.arange(4)] = 1j * x[idx] * sc
        A[:, np.arange(3), np.arange(1, 4)] = 1j * sc
        M = np.broadcast_to(np.eye(4, dtype=complex), A.shape).copy()
        T = M.copy()
        for n in range(1, 25):
            T = T @ A / n
            M = M + T
        for _ in range(sv):
            M = M @ M
        out[idx] = M[:, 0, 3]
    return out.reshape(shp)


def F_icosahedron(Qh):
    """Amplitude of the unit icosahedron (edge 2): ∫_T exp(iQ·r) dV = 6 V_T i f[0, Q·v1, Q·v2, Q·v3], f = exp(iz)
    (Hermite-Genocchi: the divided difference of order 3 of i exp(iz), whose third derivative is exp(iz)); the sum
    over the 20 tetrahedra is real (centrosymmetric): Σ_T -6 V_T Im f[...]."""
    Qh = np.asarray(Qh, float)
    a = Qh @ _ICO_V.T  # (..., 12)
    x = np.zeros(Qh.shape[:-1] + (20, 4))
    x[..., 1:] = a[..., _ICO_F]
    return (-np.imag(dd3_expi(x)) * (6.0 * _ICO_VT)).sum(-1)


# ========================================================================================= orientation average
@lru_cache(maxsize=16)
def _sphere_nodes(nt, nph, octant):
    if octant:  # cos θ in [0, 1], φ in [0, π/2]
        u, wu = _gl01(nt)
        ph, wp = _gl01(nph)
        ph = ph * (np.pi / 2)
    else:  # hemisphere cos θ in [0, 1]: |F(-Q)| = |F(Q)| for a real density
        u, wu = _gl01(nt)
        ph = (np.arange(nph) + 0.5) * (2 * np.pi / nph)
        wp = np.full(nph, 1.0 / nph)
    st = np.sqrt(np.maximum(1 - u * u, 0.0))
    n = np.stack([np.outer(st, np.cos(ph)), np.outer(st, np.sin(ph)), np.outer(u, np.ones_like(ph))], -1).reshape(-1, 3)
    w = np.outer(wu, wp).ravel()
    return n, w / w.sum()


def orient_avg(q, frame, kern, octant=False, size=1.0, amplitude=False, nmin=10, coef=0.8):
    """Mean over the directions of Q of |kern(Q̂)|² (or of kern for the amplitude)."""
    q = np.asarray(q, float)
    out = np.empty(q.shape, complex if amplitude else float)
    for idx, qq in np.ndenumerate(q):
        n = int(min(200, nmin + coef * qq * size))
        nodes, w = _sphere_nodes(n if octant else n // 2 + 4, 2 * n if not octant else n, octant)
        Fv = kern(frame.qhat(qq * nodes))
        # amplitude: mean of F over the sphere = mean of Re F over the hemisphere (F(-Q) = conj F(Q))
        out[idx] = (w * np.real(Fv)).sum() if amplitude else (w * np.abs(Fv) ** 2).sum()
    return out


# ========================================================================================= the functions
def _eta(p):
    return p[12] - p[13]


_KERNELS = {
    "cylinder": (F_cylinder, "rel", 1.0, False),
    "ellipsoid": (F_ellipsoid, "rel", 1.0, False),
    "parallelepiped": (F_parallelepiped, "rel", 1.0, False),
    "octahedra": (F_octahedron, "rel", math.sqrt(2.0), False),
    "rhombic_dodecahedra": (F_rhombic_dodecahedron, "rel", 1.0, True),
    "hexahedra": (F_parallelepiped, "rel", 2.0, False),  # cube [-1,1]³ scaled by a/2: a = edge length
    "icosahedra": (F_icosahedron, "rel", 2.0, False),  # icosahedron of edge 2 scaled by a/2
}


def _kernel(kind, p):
    """(F(Q̂), scale mode, a divisor, complex) of a function family for parameters p."""
    p = _p(p, 36)
    if kind in _KERNELS:
        return _KERNELS[kind]
    if kind in ("cone", "cone6", "pyramid4", "tetrahedra"):
        base = {"cone": "circle", "cone6": "hexagon", "pyramid4": "square", "tetrahedra": "triangle"}[kind]
        return (lambda Q: F_frustum(Q, base, p[18], p[19])), "rel", 1.0, True
    if kind == "superegg":
        return (lambda Q: F_superegg(Q, p[18])), "rel", 1.0, False
    if kind in ("superellipsoid", "superquadrics"):
        return (lambda Q: F_superellipsoid(Q, p[18], p[19])), "rel", 1.0, False
    if kind == "supershape":
        return (lambda Q: F_supershape(Q, p)), "rel", 1.0, True
    if kind == "rationalsupershape":
        return (lambda Q: F_supershape(Q, p, rational=True)), "rel", 1.0, True
    if kind == "supertoroid_helix":
        return (lambda Q: F_supertoroid_helix(Q, p)), "rel", 1.0, True
    raise KeyError(kind)


def _check(kind, p):
    p = _p(p, 36)
    if kind in ("cone", "cone6", "tetrahedra", "pyramid4"):
        t = math.tan(math.radians(p[18]))
        lim = t / _SQ3 if kind == "tetrahedra" else t
        if kind == "pyramid4":
            if p[19] < 0:
                raise ValueError(f"H/R({p[19]}) < 0")
            if p[19] > t and t != 0 and not math.isnan(t):
                raise ValueError(f"H/R > tan(TILT) ({t})")
        elif p[19] > lim and t > 0:
            raise ValueError(f"H/R > tan(TILT){'/sqrt(3)' if kind == 'tetrahedra' else ''} ({t})")


def _zero_size(kind, p):
    if kind in ("cone", "cone6", "pyramid4", "tetrahedra"):
        return p[0] * p[4] * p[8] * p[19] == 0
    if kind in ("superegg", "superellipsoid", "superquadrics", "supershape", "rationalsupershape",
                "supertoroid_helix"):  # fmt: skip
        return p[0] * p[4] * p[8] == 0
    return False


def _size(frame):
    return 2.0 * float(np.max(np.abs(frame.s))) * 2.0


def oriented(kind, q, p, psi=None, amplitude=False):
    p = _p(p, 36)
    _check(kind, p)
    Q, shape = _lab_q(q, p, psi)
    if _zero_size(kind, p):
        return np.zeros(shape)
    F, mode, adiv, cplx = _kernel(kind, p)
    fr = Frame(p, mode, True, adiv)
    A = _eta(p) * fr.det * F(fr.qhat(Q))
    if amplitude:
        return np.abs(A) if cplx else np.real(A)
    return np.abs(A) ** 2


def random(kind, q, p, amplitude=False):
    p = _p(p, 36)
    _check(kind, p)
    q = np.asarray(q, float)
    if _zero_size(kind, p):
        return np.zeros(q.shape)
    F, mode, adiv, cplx = _kernel(kind, p)
    fr = Frame(p, mode, False, adiv)
    octant = kind in ("cylinder", "parallelepiped", "superellipsoid")
    size = _size(fr)
    if kind in ("supershape", "rationalsupershape"):
        size = _size(fr) / 2.0 * _ss_rmax(p, kind == "rationalsupershape")
    if kind == "supertoroid_helix":
        s = _ss_params(p)
        size = _size(fr) * (abs(s["R"]) + 2 + abs(s["P"]) * abs(s["T"]))
    if amplitude:
        if cplx:  # C: hypot of the averages of Re and Im
            v = orient_avg(q, fr, F, octant, size, amplitude=True)
            return np.abs(_eta(p) * fr.det * v)
        return np.real(_eta(p) * fr.det * orient_avg(q, fr, F, octant, size, amplitude=True))
    return (_eta(p) * fr.det) ** 2 * orient_avg(q, fr, F, octant, size)


def cylinder_azimuthal_avg(q, p, amplitude=False):
    """Mean over ψ in [-90°, 90°] of the oriented cylinder (Gauss-Legendre in ψ)."""
    p = _p(p, 18)
    q = np.asarray(q, float)
    fr = Frame(p, "rel", True)
    out = np.empty(q.shape)
    for idx, qq in np.ndenumerate(q):
        n = int(min(400, 40 + 2 * qq * _size(fr)))
        x, w = np.polynomial.legendre.leggauss(n)
        ps = 0.5 * np.pi * x
        Q = qq * np.stack([np.cos(ps), np.sin(ps), np.zeros_like(ps)], -1)
        A = _eta(p) * fr.det * F_cylinder(fr.qhat(Q))
        out[idx] = 0.5 * (w * (A if amplitude else A * A)).sum()
    return out


def volume(kind, x, p, dist=0, random_=False):
    """det D⁻¹ times the volume of the unit shape (|F(0)|), p[dist] replaced by x."""
    x = np.asarray(x, float)
    out = np.empty(x.shape)
    for idx, xx in np.ndenumerate(x):
        pp = _p(p, 36).copy()
        if 0 <= dist < pp.size:
            pp[dist] = xx
        if _zero_size(kind, pp):
            out[idx] = 0.0
            continue
        if kind == "cylinder_az":
            F, mode, adiv = F_cylinder, "rel", 1.0
        else:
            F, mode, adiv, _ = _kernel(kind, pp)
        fr = Frame(pp, mode, not random_, adiv)
        out[idx] = abs(fr.det) * float(np.abs(F(np.zeros((1, 3))))[0])
    return out


# ========================================================================================= parallel_epiped
def _pp_avg_amp2(q, A, B, C, n=None):
    """Orientation average of (A B C sinc(qA/2 ..) ...)² (octant, Gauss-Legendre)."""
    q = np.asarray(q, float)
    out = np.empty(q.shape)
    for idx, qq in np.ndenumerate(q):
        m = int(min(200, 24 + 0.8 * qq * max(A, B, C))) if n is None else n
        nodes, w = _sphere_nodes(m, m, True)
        f = A * B * C * _sinc(0.5 * qq * A * nodes[:, 0]) * _sinc(0.5 * qq * B * nodes[:, 1]) * _sinc(0.5 * qq * C * nodes[:, 2])
        out[idx] = (w * f * f).sum()
    return out


def _lognorm_nodes(sigma, n=24):
    z, w = np.polynomial.hermite_e.hermegauss(n)
    return np.exp(sigma * z), w / math.sqrt(2 * math.pi)


def ff_parallelepiped_abc(q, p, psi=None, c_compat=False, ndim=0):
    p = _p(p, 5)
    A, B, C, s, eta = abs(p[0]), abs(p[1]), abs(p[2]), abs(p[3]), p[4]
    if ndim == 0 or s == 0:
        return eta * eta * _pp_avg_amp2(q, A, B, C)
    nu, w = _lognorm_nodes(s)
    out = 0.0
    for x, wx in zip(nu, w):
        f = [x if k < ndim else 1.0 for k in range(3)]
        out = out + wx * _pp_avg_amp2(q, A * f[0], B * f[1], C * f[2])
    return eta * eta * out


# ========================================================================================= specs
SPECS = []
# 2026-12-10 (Joachim): all opo objects take a and the ratios mu = b/a, nu = c/a (b = mu a, c = nu a); the C code of
# cylinder, ellipsoid, cones, pyramid4, tetrahedra and rhombic dodecahedra was changed from absolute b, c accordingly
_OR = _OR_REL = ["a", "ea_x", "ea_y", "ea_z", "mu=b/a", "eb_x", "eb_y", "eb_z", "nu=c/a", "ec_x", "ec_y", "ec_z", "eta_p",
           "eta_m", "alpha", "beta", "gamma", "psi"]  # fmt: skip
_SS = ["m", "theta0", "n1", "n2", "n3", "a_th", "b_th", "sm", "phi0", "N1", "N2", "N3", "A", "B"]
_E = {1: (1.0, 1.0, "lin"), 2: (0.0, 0.0, "lin"), 3: (0.0, 0.0, "lin"), 5: (0.0, 0.0, "lin"), 6: (1.0, 1.0, "lin"),
      7: (0.0, 0.0, "lin"), 9: (0.0, 0.0, "lin"), 10: (0.0, 0.0, "lin"), 11: (1.0, 1.0, "lin"),
      12: (0.5, 2.0, "lin"), 13: (-0.5, 0.5, "lin")}  # fmt: skip
_ANG = {14: (0.0, 90.0, "lin"), 15: (0.0, 90.0, "lin"), 16: (0.0, 90.0, "lin"), 17: (0.0, 180.0, "lin")}


def _red(q, p):
    p = _p(p, 12)
    return np.asarray(q, float) * max(abs(p[0]), abs(p[0] * p[4]), abs(p[0] * p[8]), abs(p[4]), abs(p[8]))


def _add(name, f, pars, sample, rtol=1e-10, source=None, notes="", psi=True, amp=None, vol=None, c_integrates=False,
         c_reference=True, label=""):  # fmt: skip
    d = {"name": name, "intensity": f, "parameters": pars, "sample": sample, "rtol": rtol,
         "source": source or (_SRC + name[3:] + ".c"), "notes": notes, "c_integrates": c_integrates,
         "group": _GROUP, "reduced": _red, "reduced_label": "q a", "label": label, "amplitude": amp, "volume": vol}  # fmt: skip
    if psi:
        d["psi_index"] = 17
        d["psi_unit"] = "deg"
    SPECS.append(d)


def _mk(kind, rand, name):
    if rand:
        def f(q, p, psi=None, c_compat=False):
            return random(kind, q, p)

        def a(q, p, psi=None):
            return random(kind, q, p, amplitude=True)
    else:
        def f(q, p, psi=None, c_compat=False):
            return oriented(kind, q, p, psi)

        def a(q, p, psi=None):
            return oriented(kind, q, p, psi, amplitude=True)

    def v(x, p, dist=0):
        return volume(kind, x, p, dist, random_=rand)

    f.__name__ = name
    f.__doc__ = f"{'Randomly oriented' if rand else 'Oriented'} {kind.replace('_', ' ')} (oriented_primitive_objects)."
    v.vectorized = True
    return f, a, v


_FAM = [
    # kind, C name stem (oriented, random), parameter names (oriented), extra sample, rel?, rtol (or, rnd)
    ("cylinder", "cylinder_opo", "cylinder_opo_random", _OR, {}, "rel", (1e-10, 1e-6)),
    ("parallelepiped", "parallelepiped_opo", "parallelepiped_opo_random", _OR_REL, {}, "rel", (1e-10, 1e-6)),
    ("ellipsoid", "ellipsoid_opo", "ellipsoid_opo_random", _OR, {}, "rel", (1e-10, 1e-6)),
    ("superegg", "superegg_opo", "superegg_opo_random", _OR_REL + ["eps1"],
     {18: (0.3, 3.0, "log")}, "rel", (1e-9, 1e-6)),
    ("superellipsoid", "superellipsoid_opo", "superellipsoid_opo_random", _OR_REL + ["eps_2", "eps_1"],
     {18: (0.3, 2.5, "log"), 19: (0.3, 2.5, "log")}, "rel", (1e-7, 1e-5)),
    ("superquadrics", "superquadrics_opo", "superquadrics_opo_random", _OR + ["p", "q"],
     {18: (0.3, 2.5, "log"), 19: (0.3, 2.5, "log")}, "rel", (1e-7, 1e-5)),
    ("supershape", "supershape_opo", "supershape_opo_random", _OR + _SS,
     {18: (2.0, 6.0, "int"), 20: (2.0, 8.0, "log"), 21: (2.0, 8.0, "log"), 22: (2.0, 8.0, "log"),
      23: (1.0, 1.0, "lin"), 24: (1.0, 1.0, "lin"), 25: (2.0, 6.0, "int"), 27: (2.0, 8.0, "log"),
      28: (2.0, 8.0, "log"), 29: (2.0, 8.0, "log"), 30: (1.0, 1.0, "lin"), 31: (1.0, 1.0, "lin")},
     "rel", (1e-6, 1e-4)),
    ("supertoroid_helix", "supertoroid_helix_opo", "supertoroid_helix_opo_random",
     _OR + _SS + ["R", "P", "gamma_tw", "T"],
     {18: (2.0, 4.0, "int"), 20: (2.0, 6.0, "log"), 21: (2.0, 6.0, "log"), 22: (2.0, 6.0, "log"),
      23: (1.0, 1.0, "lin"), 24: (1.0, 1.0, "lin"), 25: (2.0, 4.0, "int"), 27: (2.0, 6.0, "log"),
      28: (2.0, 6.0, "log"), 29: (2.0, 6.0, "log"), 30: (1.0, 1.0, "lin"), 31: (1.0, 1.0, "lin"),
      32: (2.0, 4.0, "lin"), 33: (0.0, 3.0, "lin"), 34: (0.0, 0.0, "lin"), 35: (0.5, 1.5, "lin")},
     "rel", (1e-6, 1e-4)),
    ("rationalsupershape", "rationalsupershape_opo", "rationalsupershape_opo_random", _OR + _SS,
     {18: (2.0, 6.0, "int"), 20: (1.0, 4.0, "log"), 21: (0.3, 0.9, "lin"), 22: (0.3, 0.9, "lin"),
      23: (1.0, 1.0, "lin"), 24: (1.0, 1.0, "lin"), 25: (2.0, 6.0, "int"), 27: (1.0, 4.0, "log"),
      28: (0.3, 0.9, "lin"), 29: (0.3, 0.9, "lin"), 30: (1.0, 1.0, "lin"), 31: (1.0, 1.0, "lin")},
     "rel", (1e-6, 1e-4)),
    ("tetrahedra", "tetrahedra__opo_", "tetrahedra__opo_random_", _OR + ["tilt", "H_R"],
     {18: (50.0, 80.0, "lin"), 19: (0.1, 0.5, "lin")}, "rel", (1e-9, 1e-6)),
    ("octahedra", "octahedra__opo_", "octahedra__opo_random_", _OR_REL, {}, "rel", (1e-9, 1e-6)),
    ("hexahedra", "hexahedra__opo_", "hexahedra__opo_random_", _OR_REL, {}, "rel", (1e-10, 1e-6)),
    ("icosahedra", "icosahedra__opo_", "icosahedra__opo_random_", _OR_REL, {}, "rel", (1e-9, 1e-6)),
    ("rhombic_dodecahedra", "rhombic_dodecahedra__opo_", "rhombic_dodecahedra__opo_random_", _OR, {}, "rel",
     (1e-8, 1e-6)),
    ("cone", "cone_opo", "cone_opo_random", _OR + ["tilt", "H_R"],
     {18: (50.0, 80.0, "lin"), 19: (0.2, 1.0, "lin")}, "rel", (1e-9, 1e-6)),
    ("pyramid4", "pyramid4_opo", "pyramid4_opo_random", _OR + ["tilt", "H_R"],
     {18: (50.0, 80.0, "lin"), 19: (0.2, 1.0, "lin")}, "rel", (1e-8, 1e-6)),
    ("cone6", "cone6_opo", "cone6_opo_random", _OR + ["tilt", "H_R"],
     {18: (50.0, 80.0, "lin"), 19: (0.2, 1.0, "lin")}, "rel", (1e-8, 1e-6)),
]

for _kind, _on, _rn, _pars, _ex, _mode, (_r1, _r2) in _FAM:
    _sz = {0: (2.0, 20.0, "log"), 4: (2.0, 20.0, "log") if _mode == "abs" else (0.5, 2.0, "log"),
           8: (2.0, 20.0, "log") if _mode == "abs" else (0.5, 2.0, "log")}  # fmt: skip
    _smp = {**_sz, **_E, **_ANG, **_ex}
    _f, _a, _v = _mk(_kind, False, "ff_" + _on)
    _add("ff_" + _on, _f, _pars, _smp, rtol=_r1, amp=_a, vol=_v,
         c_integrates=_kind not in ("cylinder", "parallelepiped", "ellipsoid", "octahedra"))
    _rp = list(_pars)
    for _i in range(14, 18):
        _rp[_i] = "dummy"
    if len(_rp) == 18:
        _rp = _rp[:14]
    _rs = {k: v for k, v in _smp.items() if not 14 <= k <= 17}
    _f, _a, _v = _mk(_kind, True, "ff_" + _rn)
    _add("ff_" + _rn, _f, _rp, _rs, rtol=_r2, psi=False, amp=_a, vol=_v, c_integrates=True,
         notes="orientation average by Gauss-Legendre (cos θ) x trapezoid (φ) nodes")


def _cyl_az(q, p, psi=None, c_compat=False):
    return cylinder_azimuthal_avg(q, p)


def _cyl_az_a(q, p, psi=None):
    return cylinder_azimuthal_avg(q, p, amplitude=True)


def _cyl_az_v(x, p, dist=0):
    return volume("cylinder_az", x, p, dist)


_cyl_az_v.vectorized = True
_add("ff_cylinder_opo_azimuthal_avg", _cyl_az, _OR[:17] + ["dummy"], {**{0: (2.0, 20.0, "log"), 4: (0.5, 2.0, "log"),
     8: (0.5, 2.0, "log")}, **_E, 14: (0.0, 90.0, "lin"), 15: (0.0, 90.0, "lin"), 16: (0.0, 90.0, "lin")},
     rtol=1e-8, psi=False, amp=_cyl_az_a, vol=_cyl_az_v, c_integrates=True,
     notes="mean over ψ in [-90°, 90°] of ff_cylinder_opo (the C code writes ψ into p[17] of the caller)")  # fmt: skip


def _pp(ndim):
    def f(q, p, psi=None, c_compat=False):
        return ff_parallelepiped_abc(q, p, ndim=ndim)

    f.__name__ = f"ff_parallelepiped_abc{ndim or ''}"
    f.__doc__ = "Randomly oriented parallelepiped with edges A, B, C" + (
        f" and a log-normal distribution (median 1, width sigma) of the scale of {ndim} edge(s)." if ndim else ".")
    return f


def _pp_v(ndim):
    def v(x, p, dist=0):
        p = _p(p, 5).copy()
        x = np.asarray(x, float)
        out = np.empty(x.shape)
        for idx, xx in np.ndenumerate(x):
            pp = p.copy()
            if 0 <= dist < 3:
                pp[dist] = xx
            out[idx] = abs(pp[0] * pp[1] * pp[2])
        return out

    v.vectorized = True
    return v


_PPS = {0: (2.0, 50.0, "log"), 1: (2.0, 50.0, "log"), 2: (2.0, 50.0, "log"), 4: (-2.0, 2.0, "lin")}
SPECS.append({"name": "ff_parallelepiped_abc", "intensity": _pp(0), "parameters": ["A", "B", "C", "dummy", "eta"],
              "sample": _PPS, "rtol": 1e-8, "source": "plugins/parallel_epiped/sasfit_ff_parallelepiped_abc.c",
              "c_integrates": True, "group": "ff_parallelepiped", "volume": _pp_v(0),
              "reduced": lambda q, p: np.asarray(q, float) * max(abs(p[0]), abs(p[1]), abs(p[2])),
              "reduced_label": "q A"})  # fmt: skip
for _nd, _nm in ((1, ["nu*a", "B", "C", "sigma", "eta"]), (2, ["nu*a", "nu*b", "C", "sigma", "eta"]),
                 (3, ["nu*a", "nu*b", "nu*c", "sigma", "eta"])):  # fmt: skip
    SPECS.append({"name": f"ff_parallelepiped_abc{_nd}", "intensity": _pp(_nd), "parameters": _nm,
                  "sample": {**_PPS, 3: (0.0, 0.0, "lin")}, "rtol": 1e-8,
                  "source": f"plugins/parallel_epiped/sasfit_ff_parallelepiped_abc{_nd}.c", "c_integrates": True,
                  "group": "ff_parallelepiped", "volume": _pp_v(_nd),
                  "notes": "log-normal by Gauss-Hermite in ln ν (C: sasfit_integrate over find_LogNorm_int_range); "
                           "C comparison at sigma = 0",
                  "reduced": lambda q, p: np.asarray(q, float) * max(abs(p[0]), abs(p[1]), abs(p[2])),
                  "reduced_label": "q A"})  # fmt: skip


# ========================================================================================= ff_alignedcylshell
def ff_alignedcylshell(q, p, psi=None, c_compat=False, amplitude=False):
    """Aligned core-shell cylinder; axis (sin θ cos φ, cos θ, sin θ sin φ), Q = q (cos ψ, sin ψ, 0)."""
    p = _p(p, 10)
    q = np.asarray(q, float)
    ps = np.radians(p[7]) if psi is None else np.asarray(psi, float)
    th, ph = math.radians(p[8]), math.radians(p[9])
    cg = np.clip(math.sin(th) * math.cos(ph) * np.cos(ps) + math.cos(th) * np.sin(ps), -1.0, 1.0)
    sg = np.sqrt(1.0 - cg * cg)
    R, DR, L = p[0], p[1], p[3]
    s = _sinc(q * L * cg / 2.0)
    A = (2 * (p[4] - p[5]) * np.pi * R * R * L * _j1x_x(q * R * sg) * s
         + 2 * (p[5] - p[6]) * np.pi * (R + DR) ** 2 * L * _j1x_x(q * (R + DR) * sg) * s)  # fmt: skip
    return A if amplitude else A * A


def _acs_v(x, p, dist=0):
    x = np.asarray(x, float)
    out = np.empty(x.shape)
    for idx, xx in np.ndenumerate(x):
        pp = _p(p, 10).copy()
        if 0 <= dist < 10:
            pp[dist] = xx
        out[idx] = np.pi * (pp[0] + pp[1]) ** 2 * pp[3]
    return out


_acs_v.vectorized = True
SPECS.append({"name": "ff_alignedcylshell", "intensity": ff_alignedcylshell,
              "amplitude": lambda q, p, psi=None: ff_alignedcylshell(q, p, psi, amplitude=True),
              "volume": _acs_v,
              "parameters": ["R", "t", "dummy", "L", "eta_core", "eta_shell", "eta_solv", "psi", "theta", "phi"],
              "psi_index": 7, "psi_unit": "deg",
              "sample": {0: (2.0, 30.0, "log"), 1: (0.5, 10.0, "log"), 3: (10.0, 200.0, "log"), 4: (-1.0, 2.0, "lin"),
                         5: (-1.0, 2.0, "lin"), 6: (-1.0, 1.0, "lin"), 7: (0.0, 180.0, "lin"), 8: (0.0, 180.0, "lin"),
                         9: (0.0, 360.0, "lin")},
              "rtol": 1e-10, "source": "plugins/cylinders/sasfit_ff_alignedcylshell.c", "group": "ff_cylinders",
              "reduced": lambda q, p: np.asarray(q, float) * (abs(p[0]) + abs(p[1]) + abs(p[3])),
              "reduced_label": "q (R+t+L)"})  # fmt: skip


# ========================================================================================= capped_cylinder
def _ln_range(dim, sigma):
    """find_LogNorm_int_range(dim, 1, sigma) of sasfit_common."""
    a2 = abs(sigma)
    X0 = math.exp(-a2 * a2 * (1.0 - 2.0 * dim))
    Xn = math.exp(-a2 * a2 * (1.0 - 2.0 * dim) + math.sqrt(2.0 * a2 * a2 * math.log(1000.0)))
    if Xn - X0 < X0:
        return 2 * X0 - Xn, Xn
    return 0.0, Xn


def _ln_weights(sigma, rng=None, n=48):
    """Nodes and weights of the normalised log-normal LN(x; σ, median 1): Gauss-Hermite in ln x, or Gauss-Legendre
    on the C range ``rng`` (as sasfit_cubature over find_LogNorm_int_range, without normalisation)."""
    if rng is None:
        return _lognorm_nodes(sigma, n)
    a, b = rng
    x, w = np.polynomial.legendre.leggauss(4 * n)
    lo, hi = math.log(max(a, 1e-300)), math.log(b)
    if a <= 0.0:
        lo = math.log(b) - 40.0 * sigma - 40.0
    t = 0.5 * (hi - lo) * (x + 1.0) + lo
    nu = np.exp(t)
    pdf = np.exp(-(t**2) / (2 * sigma * sigma)) / (math.sqrt(2 * math.pi) * sigma * nu)
    return nu, pdf * nu * w * 0.5 * (hi - lo)


def ff_capped_cylinder(q, p, psi=None, c_compat=False, amplitude=False):
    """Cylinder (radius R, length L) with spherical caps whose centres lie at the distance h beyond the ends
    (cap radius sqrt(h² + R²) with the nominal R); log-normal distributions of R and L (widths σ_R, σ_L > 0),
    orientation average."""
    p = _p(p, 7)
    R, sR, h, L, sL, eta = p[0], p[1], p[2], p[4], p[5], p[6]
    Rc = math.hypot(h, R)
    q = np.asarray(q, float)
    nuR, wR = _ln_weights(sR, _ln_range(4, sR) if c_compat else None)
    nuL, wL = _ln_weights(sL, _ln_range(2, sL) if c_compat else None)
    out = np.empty(q.shape)
    for idx, qq in np.ndenumerate(q):
        na = int(min(400, 40 + 1.5 * qq * (R * float(nuR.max()) + L * float(nuL.max()) + 2 * Rc)))
        a, wa = _gl01(na)
        al = a * (np.pi / 2)
        wa = wa * (np.pi / 2)
        ca, sa = np.cos(al), np.sin(al)
        # cap amplitude (independent of the distributions: uses the nominal R and Rc), depends on L through the phase
        if Rc == 0.0 or -h / Rc == 1.0:
            capf = None
        else:
            nt = int(min(400, 30 + 1.0 * qq * Rc))
            t, wt = _gl01(nt)
            t0 = -h / Rc
            tt = t0 + (1.0 - t0) * t
            wt = wt * (1.0 - t0)
            capf = (tt, wt)
        RR = R * nuR
        LL = L * nuL
        Acyl = (np.pi * RR[:, None, None] ** 2 * LL[None, :, None]
                * _sinc(qq * LL[None, :, None] / 2.0 * ca[None, None, :])
                * 2 * _j1x_x(qq * RR[:, None, None] * sa[None, None, :]))  # fmt: skip
        if capf is None:
            Acap = 0.0
        else:
            tt, wt = capf
            ph = np.cos(qq * ca[None, :, None] * (Rc * tt[None, None, :] + h + LL[:, None, None] / 2.0))
            j = (1 - tt * tt)[None, :] * _j1x_x(qq * Rc * sa[:, None] * np.sqrt(np.maximum(1 - tt * tt, 0.0))[None, :])
            Acap = 4 * np.pi * Rc**3 * (ph * j[None, :, :] * wt).sum(-1)  # (L, alpha)
            Acap = Acap[None, :, :]
        A = eta * (Acyl + Acap)
        val = A if amplitude else A * A
        out[idx] = np.einsum("i,j,ijk,k->", wR, wL, val, wa * sa)
    return out


def _cc_v(x, p, dist=0):
    x = np.asarray(x, float)
    out = np.empty(x.shape)
    for idx, xx in np.ndenumerate(x):
        pp = _p(p, 7).copy()
        if 0 <= dist < 7:
            pp[dist] = xx
        R, h, L = pp[0], pp[2], pp[4]
        Rc = math.hypot(h, R)
        out[idx] = np.pi * R * R * L + (4 * np.pi * Rc**3 * (1 / 3 - (h / Rc) ** 3 / 6 + h / Rc / 2) if Rc else 0.0)
    return out


_cc_v.vectorized = True
SPECS.append({"name": "ff_capped_cylinder", "intensity": ff_capped_cylinder,
              "amplitude": lambda q, p, psi=None: ff_capped_cylinder(q, p, amplitude=True),
              "volume": _cc_v, "parameters": ["r", "sigma_r", "h", "dummy", "L", "sigma_L", "eta"],
              "sample": {0: (2.0, 20.0, "log"), 1: (0.02, 0.15, "lin"), 2: (-3.0, 5.0, "lin"), 4: (5.0, 60.0, "log"),
                         5: (0.02, 0.15, "lin"), 6: (-2.0, 2.0, "lin")},
              "rtol": 1e-7, "c_integrates": False, "c_compat": False,
              "source": "plugins/capped_cylinder/sasfit_ff_capped_cylinder.c", "group": "ff_cylinders",
              "notes": "log-normal of R and L by Gauss-Hermite (C fixed 2026-12-23: the same rules, before cubature "
                       "over find_LogNorm_int_range; c_compat=True reproduces that range)",
              "reduced": lambda q, p: np.asarray(q, float) * (abs(p[0]) + abs(p[4])), "reduced_label": "q (R+L)"})  # fmt: skip


# ========================================================================================= spheroid_sz
def _sz_moments_series(u, K, theta, n, nterms=90, amp=False):
    """Series in u = qθ of E[R⁶ Φ(qR)²] (amp: E[R³ Φ(qR)]) for R ~ Gamma(K, θ) (coefficients in log space)."""
    u = np.asarray(u, float)
    lu = np.log(np.maximum(u, 1e-300))
    acc = np.zeros_like(u)
    lgK = math.lgamma(K)
    if amp:
        # R³Φ(qR) = 3 Σ (-1)^k 2(k+1) q^(2k) R^(2k+3) / (2k+3)!
        for k in range(nterms):
            lc = math.log(6.0 * (k + 1)) - math.lgamma(2 * k + 4) + math.lgamma(K + 2 * k + 3) - lgK
            acc = acc + (-1) ** k * np.exp(lc + 2 * k * lu)
        return theta**3 * acc
    # (sin x - x cos x)² = ½[1 + x² - cos 2x + x² cos 2x - 2x sin 2x] = Σ_{j>=3} d_j x^(2j)
    for j in range(3, 3 + nterms):
        sgn = (-1) ** (j - 1)
        # d_j = ½ (-1)^(j-1) 2^(2j-2)/(2j)! [4 + 2j(2j-1) - 8j]  (from -cos 2x, x² cos 2x, -2x sin 2x)
        br = 4.0 + 2 * j * (2 * j - 1) - 8.0 * j
        lc = math.log(0.5 * 9.0 * br) + (2 * j - 2) * math.log(2.0) - math.lgamma(2 * j + 1) + math.lgamma(K + 2 * j) - lgK
        acc = acc + sgn * np.exp(lc + (2 * j - 6) * lu)
    return theta**6 * acc


def _sz_closed(u, K, theta, amp=False):
    u = np.asarray(u, float)
    if amp:
        A = 1 + u * u
        B = np.arctan(u)
        return 3 * theta**3 * A ** (-0.5 - K / 2) * (-(K * u * np.cos(B * (1 + K))) + np.sqrt(A) * np.sin(B * K)) / u**3
    A = 1 + 4 * u * u
    B = np.arctan(2 * u)
    return theta**6 * 9 * (1 - np.cos(K * B) / A ** (K / 2) + K * (1 + K) * u * u * (1 + A ** (-1 - K / 2) * np.cos((2 + K) * B))
                           - 2 * K * u * A ** (-0.5 - K / 2) * np.sin((1 + K) * B)) / (2 * u**6)  # fmt: skip


def _sz_mean(u, K, theta, amp=False):
    u = np.asarray(u, float)
    out = np.empty_like(u)
    small = u * (K + 10.0) < 1.0
    out[small] = _sz_moments_series(u[small], K, theta, None, amp=amp)
    out[~small] = _sz_closed(u[~small], K, theta, amp=amp)
    return out


def ff_spheroid_w__sz_distr(q, p, psi=None, c_compat=False, amplitude=False):
    """Spheroid R_polar = ν R_eq with a Schulz–Zimm (gamma, shape k, θ = R_eq/(k-1)) distribution of R_eq, random
    orientation: Δη² (4π ν/3)² ∫₀¹ E[R⁶ Φ(qTR)²] dy, T = sqrt(1 + (ν²-1) y²)."""
    p = _p(p, 8)
    nu, Req, K = p[0], p[1], p[4]
    theta = Req / (K - 1)
    q = np.asarray(q, float)
    out = np.empty(q.shape)
    for idx, qq in np.ndenumerate(q):
        n = int(min(400, 48 + 2 * qq * Req * max(1.0, nu)))
        y, w = _gl01(n)
        T = np.sqrt(np.abs(1.0 + (nu * nu - 1.0) * y * y))
        if amplitude:
            out[idx] = (p[5] - p[7]) * 4 * np.pi / 3 * nu * (w * _sz_mean(qq * T * theta, K, theta, amp=True)).sum()
        else:
            out[idx] = (p[5] - p[7]) ** 2 * (4 * np.pi / 3 * nu) ** 2 * (w * _sz_mean(qq * T * theta, K, theta)).sum()
    return out


def _sz_v(r, p, dist=0):
    return 4.0 / 3.0 * np.pi * _p(p, 8)[0] * np.asarray(r, float) ** 3


_sz_v.vectorized = True
SPECS.append({"name": "ff_spheroid_w__sz_distr", "intensity": ff_spheroid_w__sz_distr,
              "amplitude": lambda q, p, psi=None: ff_spheroid_w__sz_distr(q, p, amplitude=True), "volume": _sz_v,
              "parameters": ["nu", "R_equatorial", "dummy", "dummy", "k", "eta_core", "dummy", "eta_solv"],
              "sample": {0: (0.3, 3.0, "log"), 1: (2.0, 30.0, "log"), 4: (2.0, 50.0, "log"), 5: (-1.0, 2.0, "lin"),
                         7: (-1.0, 1.0, "lin")},
              "rtol": 1e-9, "c_integrates": True, "source": "plugins/spheroid_sz/sasfit_ff_spheroid_w__sz_distr.c",
              "group": "ff_spheroid",
              "notes": "series in qθ for small arguments (the closed form cancels); amplitude: C fixed 2026-11-28",
              "reduced": lambda q, p: np.asarray(q, float) * abs(p[1]) * max(1.0, abs(p[0])),
              "reduced_label": "q R_eq"})  # fmt: skip

# spheroid with independent gamma distributions of both semi axes (C draft until 2026-12-11)
_SDS_PTAIL = 1e-14


def _sds_nodes(k, theta, q, ngl=12):
    """Gauss-Legendre nodes and gamma-pdf weights between the quantiles 1e-14 and 1 - 1e-14 (panels of <= 2 rad)."""
    from scipy import stats

    lo = float(stats.gamma.ppf(_SDS_PTAIL, k, scale=theta))
    hi = float(stats.gamma.isf(_SDS_PTAIL, k, scale=theta))
    n = max(8, math.ceil(q * (hi - lo) / 2.0))
    e = np.linspace(lo, hi, n + 1)
    x, w = np.polynomial.legendre.leggauss(ngl)
    c, h = 0.5 * (e[1:] + e[:-1]), 0.5 * (e[1:] - e[:-1])
    r = (c[:, None] + h[:, None] * x).ravel()
    return r, (h[:, None] * w).ravel() * stats.gamma.pdf(r, k, scale=theta)


def _sds_phi(x):
    x = np.asarray(x, float)
    x2 = x * x
    small = np.abs(x) < 0.1
    xs = np.where(small, 1.0, x)
    return np.where(small, (1.0 - 211.0 * x2 / 2860.0 + 2647.0 * x2 * x2 / 2162160.0)
                    / (1.0 + 15.0 * x2 / 572.0 + 17.0 * x2 * x2 / 61776.0),
                    3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3)  # fmt: skip


def ff_spheroid_w_dbl_sz_distr(q, p, psi=None, c_compat=False, amplitude=False):
    """p = [R_polar, k_polar, R_equatorial, k_equatorial, Delta_eta]: randomly oriented spheroids, both semi axes
    with independent gamma distributions (modes R, shapes k > 1, θ = R/(k-1)):
    Δη² <∫₀¹ [4π/3 Re² Rp Φ(q r(μ))]² dμ>, r(μ)² = Re² (1-μ²) + Rp² μ²."""
    p = _p(p, 5)
    Rp, kp, Re, ke, deta = p[0], p[1], p[2], p[3], p[4]
    if Rp <= 0 or Re <= 0 or kp <= 1 or ke <= 1:
        raise ValueError("R_polar, R_equatorial > 0 and k_polar, k_equatorial > 1 required")
    q = np.atleast_1d(np.asarray(q, float))
    out = np.empty(q.shape)
    for idx, qq in np.ndenumerate(q):
        re, wre = _sds_nodes(ke, Re / (ke - 1), qq)
        rp, wrp = _sds_nodes(kp, Rp / (kp - 1), qq)
        nmu = max(4, math.ceil(qq * max(re[-1], rp[-1]) / 2.0))
        em = np.linspace(0.0, 1.0, nmu + 1)
        x, w = np.polynomial.legendre.leggauss(12)
        mu = (0.5 * (em[1:] + em[:-1])[:, None] + 0.5 * (em[1:] - em[:-1])[:, None] * x).ravel()
        wmu = (0.5 * (em[1:] - em[:-1])[:, None] * w).ravel()
        from . import _ports_numba as _pn

        if _pn.AVAILABLE:                   # compiled triple sum (2026-12-22)
            out[idx] = (deta if amplitude else deta * deta) * _pn.sds_sum(qq, re, wre, rp, wrp, mu, wmu, amplitude)
            continue
        tot = 0.0
        for a, wa in zip(re, wre):
            r = np.sqrt(a * a * (1.0 - mu[None, :] ** 2) + rp[:, None] ** 2 * mu[None, :] ** 2)
            f = 4.0 / 3.0 * math.pi * a * a * rp[:, None] * _sds_phi(qq * r)
            g = f if amplitude else f * f
            tot += wa * float(wrp @ (g @ wmu))
        out[idx] = (deta if amplitude else deta * deta) * tot
    return out


def _sds_v(x, p, dist=0):
    p = _p(p, 5)
    x = np.asarray(x, float)
    rp = x if dist == 0 else np.full(x.shape, p[0])
    re = x if dist == 2 else np.full(x.shape, p[2])
    return 4.0 / 3.0 * np.pi * re * re * rp


_sds_v.vectorized = True
SPECS.append({"name": "ff_spheroid_w_dbl_sz_distr", "intensity": ff_spheroid_w_dbl_sz_distr,
              "amplitude": lambda q, p, psi=None: ff_spheroid_w_dbl_sz_distr(q, p, amplitude=True), "volume": _sds_v,
              "parameters": ["R_polar", "k_polar", "R_equatorial", "k_equatorial", "Delta_eta"],
              "sample": {0: (5.0, 30.0, "log"), 1: (5.0, 50.0, "log"), 2: (5.0, 30.0, "log"), 3: (5.0, 50.0, "log"),
                         4: (0.5, 2.0, "lin")},
              "rtol": 1e-8, "c_integrates": True, "source": "plugins/spheroid_sz/sasfit_ff_spheroid_w_dbl_sz_distr.c",
              "group": "ff_spheroid", "label": "spheroid w. double g-size distr",
              "notes": "C draft (returned 1) until 2026-12-11; gamma averages between the quantiles 1e-14 and 1-1e-14",
              "reduced": lambda q, p: np.asarray(q, float) * max(abs(p[0]), abs(p[2])),
              "reduced_label": "q R"})  # fmt: skip

