"""Fourier shape transform of a polyhedron after J. Wuttke.

For a closed polyhedron with outward face normals n_f the divergence theorem gives

    F(q) = int e^{i q.r} dV = -i/q^2  sum_f (q.n_f) F_f(q)

and, applying it once more inside each planar face (edges e_j, mid points c_j),

    F_f(q) = -i/q_par^2  sum_j  q.(e_j x n_f)  sinc(q.e_j/2)  e^{i q.c_j},
    q_par^2 = q^2 - (q.n_f)^2 .

Numerically unstable limits are replaced by their Taylor expansions
(q_par -> 0 on a face; q -> 0 for the whole body), cf.
J. Wuttke, J. Appl. Cryst. 54 (2021), "Numerically stable form factor of any polygon and polyhedron".
The expansions are exact to the order given below, so the result is smooth everywhere.

Several bodies with their own SLDs, voids and overlaps: see :mod:`pysasfit.cad.bodies` and docs/cad/pycadsas_bodies.md.
A single Polyhedron is one homogeneous body.
"""
from __future__ import annotations

import os

import numpy as np

try:                                              # optional accelerator
    if os.environ.get("PYCADSAS_NO_NUMBA"):         # switch numba off (set PYCADSAS_NO_NUMBA=1)
        raise ImportError("numba disabled by PYCADSAS_NO_NUMBA")
    import numba as _nb
    HAVE_NUMBA = True
except Exception:                                 # pragma: no cover
    HAVE_NUMBA = False

QR_SMALL = 1e-3      # |q| * r_max below which the body expansion is used
QPAR_SMALL = 2e-3    # q_par * r_face below which the face expansion is used


# ----------------------------------------------------------------------
# numpy reference implementation (vectorised over q vectors)
# ----------------------------------------------------------------------
def _amplitude_numpy(P, q, chunk_elems=3_000_000):
    q = np.atleast_2d(q).astype(float)
    out = np.empty(len(q), complex)
    G, E = P.n_faces, P.n_edges
    gid = np.repeat(np.arange(G), np.diff(P.goff))
    cross = np.cross(P.ev, P.gn[gid])
    step = max(1, chunk_elems // max(E, G))
    rmax = P.rmax
    for s in range(0, len(q), step):
        qq = q[s:s + step]
        q2 = np.einsum('ij,ij->i', qq, qq)
        nq = qq @ P.gn.T
        qp2 = np.maximum(q2[:, None] - nq ** 2, 0.0)
        x = 0.5 * (qq @ P.ev.T)
        sinc = np.sinc(x / np.pi)
        w = qq @ cross.T
        term = w * sinc * np.exp(1j * (qq @ P.em.T))
        s_f = np.add.reduceat(term, P.goff[:-1], axis=1)
        with np.errstate(divide='ignore', invalid='ignore'):
            Ff = -1j * s_f / qp2
        # small q_parallel: second-order expansion  (A - q.J.q/2) e^{i q.c}
        small = np.sqrt(qp2) * P.gR[None, :] < QPAR_SMALL
        qJq = np.einsum('mi,gij,mj->mg', qq, P.gJ, qq)
        Ff = np.where(small, (P.gA[None, :] - 0.5 * qJq) * np.exp(1j * (qq @ P.gc.T)), Ff)
        with np.errstate(divide='ignore', invalid='ignore'):
            F = -1j * (nq * Ff).sum(1) / q2
        qQq = np.einsum('mi,ij,mj->m', qq, P.Q, qq)
        tiny = np.sqrt(q2) * rmax < QR_SMALL
        F = np.where(tiny, P.volume - 0.5 * qQq, F)
        out[s:s + step] = F
    return out


# ----------------------------------------------------------------------
# numba implementation (parallel over q vectors; also the orientation average)
# ----------------------------------------------------------------------
if HAVE_NUMBA:
    from numba import njit, prange
    import math, cmath

    @njit(cache=True)
    def _cis(x):
        # exp(i x) without a cos(x) next to a sin(x): LLVM would fuse that pair into a call of sincos, which the C
        # runtime of MinGW/MSYS2 builds lacks ("LLVM ERROR: Symbol not found: sincos"); cos(x) = sin(x + pi/2).
        return complex(math.sin(x + 1.5707963267948966), math.sin(x))

    @njit(cache=True, fastmath=False)
    def _F1(qx, qy, qz, gn, gc, gA, gJ, gR, goff, em, ev, volume, Q, rmax):
        q2 = qx * qx + qy * qy + qz * qz
        if math.sqrt(q2) * rmax < QR_SMALL:
            qQq = 0.0
            qv = (qx, qy, qz)
            for i in range(3):
                for j in range(3):
                    qQq += qv[i] * Q[i, j] * qv[j]
            return complex(volume - 0.5 * qQq, 0.0)
        tot = 0j
        for g in range(gn.shape[0]):
            nx, ny, nz = gn[g, 0], gn[g, 1], gn[g, 2]
            nq = qx * nx + qy * ny + qz * nz
            qp2 = q2 - nq * nq
            if qp2 < 0.0:
                qp2 = 0.0
            if math.sqrt(qp2) * gR[g] < QPAR_SMALL:
                qJq = 0.0
                qv = (qx, qy, qz)
                for i in range(3):
                    for j in range(3):
                        qJq += qv[i] * gJ[g, i, j] * qv[j]
                ph = qx * gc[g, 0] + qy * gc[g, 1] + qz * gc[g, 2]
                Ff = (gA[g] - 0.5 * qJq) * _cis(ph)
            else:
                s = 0j
                for e in range(goff[g], goff[g + 1]):
                    ex, ey, ez = ev[e, 0], ev[e, 1], ev[e, 2]
                    x = 0.5 * (qx * ex + qy * ey + qz * ez)
                    sinc = 1.0 - x * x / 6.0 if abs(x) < 1e-4 else math.sin(x) / x
                    cx = ey * nz - ez * ny
                    cy = ez * nx - ex * nz
                    cz = ex * ny - ey * nx
                    w = qx * cx + qy * cy + qz * cz
                    ph = qx * em[e, 0] + qy * em[e, 1] + qz * em[e, 2]
                    s += w * sinc * _cis(ph)
                Ff = -1j * s / qp2
            tot += nq * Ff
        return -1j * tot / q2

    @njit(parallel=True, cache=True)
    def _amplitude_nb(q, gn, gc, gA, gJ, gR, goff, em, ev, volume, Q, rmax):
        out = np.empty(q.shape[0], np.complex128)
        for i in prange(q.shape[0]):
            out[i] = _F1(q[i, 0], q[i, 1], q[i, 2], gn, gc, gA, gJ, gR, goff, em, ev, volume, Q, rmax)
        return out


def _args(P):
    return (P.gn, P.gc, P.gA, P.gJ, P.gR, P.goff, P.em, P.ev, P.volume, P.Q, P.rmax)


# ----------------------------------------------------------------------
# backend: CPU (numba, else numpy) or GPU (CuPy, see :mod:`pysasfit.cad.gpu`)
# ----------------------------------------------------------------------
BACKENDS = ("cpu", "cupy", "auto")
GPU_MIN_Q = 4096     # with "auto", fewer q vectors than this are computed on the CPU (launch and transfer overhead)
_backend = {"name": (os.environ.get("PYCADSAS_BACKEND") or "auto").lower(), "precision": "double"}


def set_backend(name="auto", precision=None):
    """Where amplitudes are computed: "auto" (the default: the GPU if CuPy finds a usable one -- see
    :func:`pysasfit.cad.gpu.available` -- for calculations of at least :data:`GPU_MIN_Q` q vectors, else the CPU;
    a GPU calculation that fails falls back to the CPU with a RuntimeWarning), "cpu" (numba if installed, else
    numpy) or "cupy" (the GPU; an error if CuPy cannot use one). ``precision``: "double" (default) or "single" for
    the GPU edge sums. The environment variable PYCADSAS_BACKEND sets the start value."""
    name = str(name or "auto").lower()
    if name not in BACKENDS:
        raise ValueError(f"unknown backend {name!r}; choose from {', '.join(BACKENDS)}")
    if name == "cupy":
        from . import gpu
        ok, info = gpu.available()
        if not ok:
            raise RuntimeError(info)
    _backend["name"] = name
    if precision is not None:
        if precision not in ("double", "single"):
            raise ValueError("precision must be 'double' or 'single'")
        _backend["precision"] = precision


def get_backend():
    """(backend name as set, GPU precision)."""
    return _backend["name"], _backend["precision"]


def _use_gpu(n):
    name = _backend["name"]
    if name == "cpu":
        return False
    from . import gpu
    if not gpu.available()[0]:
        if name == "cupy":
            raise RuntimeError(gpu.available()[1])
        return False
    return name == "cupy" or n >= GPU_MIN_Q


def backend_info():
    """One line: which backend computes, for the window's status line."""
    name, prec = get_backend()
    cpu = "numba" if HAVE_NUMBA else "numpy"
    if name == "cpu":
        return f"CPU ({cpu})"
    from . import gpu
    ok, info = gpu.available()
    if not ok:
        return f"CPU ({cpu}); GPU not usable: {info}"
    return f"GPU ({info}; {prec} precision)" + (f", CPU ({cpu}) for small calculations" if name == "auto" else "")


def amplitude(P, q, rotation=None, use_numba=True):
    """Complex form factor F(q) [nm^3] for q vectors (N,3) in nm^-1.

    ``rotation`` is an optional 3x3 matrix R rotating the particle (r -> R r).
    ``P`` may also be a :class:`pysasfit.cad.bodies.Model` (several bodies with their own SLDs): the result is then
    the excess-SLD weighted amplitude in nm^3 * 1e-6 A^-2."""
    if hasattr(P, "surfaces"):
        return P.amplitude(q, rotation=rotation, use_numba=use_numba)
    q = np.atleast_2d(np.asarray(q, float))
    if rotation is not None:
        q = q @ np.asarray(rotation, float)          # F_rot(q) = F(R^T q)
    if use_numba and _use_gpu(len(q)):
        from . import gpu
        try:
            return gpu.amplitude(P, q, _backend["precision"])
        except Exception as exc:
            if _backend["name"] != "auto":
                raise
            import warnings
            reason = f"GPU calculation failed ({type(exc).__name__}: {exc}); computing on the CPU from now on"
            gpu.disable(reason)
            warnings.warn(reason, RuntimeWarning)
    if use_numba and HAVE_NUMBA:
        return _amplitude_nb(np.ascontiguousarray(q), *_args(P))
    return _amplitude_numpy(P, q)


_RULES = {}


def _sphere_rule(L):
    """Quadrature on the upper hemisphere, exact for |F|^2 band-limited to spherical-harmonic degree L.

    |F(q n)|^2 is even in n (F(-q) = F(q)*), so half the sphere suffices.  Gauss-Legendre in z = cos(theta)
    times equidistant azimuth angles integrates every harmonic of degree <= L exactly."""
    if L not in _RULES:
        nzh = int(np.ceil((L + 1) / 4.0))
        x, w = np.polynomial.legendre.leggauss(2 * nzh)
        x, w = x[nzh:], w[nzh:]                      # z > 0
        nphi = L + 1
        phi = 2 * np.pi * np.arange(nphi) / nphi
        z, ph = np.meshgrid(x, phi, indexing='ij')
        r = np.sqrt(1 - z * z)
        dirs = np.stack([r * np.cos(ph), r * np.sin(ph), z], -1).reshape(-1, 3)
        wt = np.repeat(w / w.sum() / nphi, nphi)
        _RULES[L] = (np.ascontiguousarray(dirs), wt)
    return _RULES[L]


def quadrature_order(P, q, oversampling=1.0, max_order=300):
    """Spherical-harmonic degree L needed at |q|: |F|^2 is band-limited at ~ 2 q r_max."""
    L = np.ceil(2.0 * oversampling * np.asarray(q, float) * P.rmax) + 8
    return np.minimum(L, max_order).astype(int)


def powder_average(P, q, oversampling=1.0, max_order=300, use_numba=True, progress=None):
    """Orientation-averaged <|F(q)|^2> [nm^6] for |q| values in nm^-1.

    The orientation integral is evaluated by a spherical product quadrature whose order grows with q r_max
    (spectrally accurate).  If ``max_order`` caps the order at large q a RuntimeWarning is issued.
    ``progress(i, n)`` is called before every q value; if it returns False the calculation is stopped
    with InterruptedError."""
    import warnings
    q = np.atleast_1d(np.asarray(q, float))
    L = quadrature_order(P, q, oversampling, max_order)
    if np.any(np.ceil(2.0 * oversampling * q * P.rmax) + 8 > max_order):
        warnings.warn(f"orientation quadrature capped at order {max_order} for q > "
                      f"{(max_order - 8) / (2 * oversampling * P.rmax):.3g} nm^-1; "
                      "increase max_order for converged results", RuntimeWarning)
    out = np.empty_like(q)
    if use_numba and _use_gpu(GPU_MIN_Q):             # GPU: the directions of many |q| per launch
        return _powder_average_batched(P, q, L, use_numba, progress, out)
    for i, (qm, order) in enumerate(zip(q, L)):
        if progress is not None and progress(i, len(q)) is False:
            raise InterruptedError("cancelled")
        dirs, wt = _sphere_rule(int(order))
        F = amplitude(P, qm * dirs, use_numba=use_numba)
        out[i] = np.dot(wt, F.real ** 2 + F.imag ** 2)
    return out


def _powder_average_batched(P, q, L, use_numba, progress, out, batch=262144):
    """powder_average with the directions of several |q| values in one call (GPU: few, large launches)."""
    i, n = 0, len(q)
    while i < n:
        if progress is not None and progress(i, n) is False:
            raise InterruptedError("cancelled")
        idx, vecs, size = [], [], 0
        while i < n and (not idx or size + len(_sphere_rule(int(L[i]))[1]) <= batch):
            dirs, wt = _sphere_rule(int(L[i]))
            idx.append((i, size, len(wt), wt))
            vecs.append(q[i] * dirs)
            size += len(wt)
            i += 1
        F = amplitude(P, np.vstack(vecs), use_numba=use_numba)
        F2 = F.real ** 2 + F.imag ** 2
        for j, s, m, wt in idx:
            out[j] = np.dot(wt, F2[s:s + m])
    return out


# ----------------------------------------------------------------------
# user level: absolute scale, 2D patterns
# ----------------------------------------------------------------------
def to_cm1(P, form2, phi=1.0, drho=1.0):
    """<|F|^2> [nm^6] -> macroscopic cross section I(q) [1/cm] for dilute particles.

    phi: particle volume fraction, drho: contrast in 1e-6 A^-2 (1 A^-2 = 100 nm^-2).
    I = (phi/V) * drho^2 * <|F|^2>, 1/nm = 1e7/cm.
    """
    d = drho * 1e-6 * 100.0
    return 1e7 * phi * d * d * form2 / P.volume


def intensity_1d(P, q, phi=1.0, drho=1.0, **kw):
    """Orientation-averaged I(q) in 1/cm (see :func:`to_cm1`)."""
    return to_cm1(P, powder_average(P, q, **kw), phi, drho)


def intensity_2d(P, qx, qy, rotation=None, phi=1.0, drho=1.0):
    """Detector pattern |F(qx,qy,0)|^2 for a fixed orientation (beam along z, small-angle limit)."""
    qx, qy = np.broadcast_arrays(np.asarray(qx, float), np.asarray(qy, float))
    q = np.stack([qx.ravel(), qy.ravel(), np.zeros(qx.size)], 1)
    F = amplitude(P, q, rotation=rotation)
    return to_cm1(P, (np.abs(F) ** 2).reshape(qx.shape), phi, drho)


def rotation_matrix(alpha=0.0, beta=0.0, gamma=0.0, degrees=True):
    """R = Rz(alpha) Ry(beta) Rx(gamma)."""
    if degrees:
        alpha, beta, gamma = np.radians([alpha, beta, gamma])
    ca, sa, cb, sb, cg, sg = np.cos(alpha), np.sin(alpha), np.cos(beta), np.sin(beta), np.cos(gamma), np.sin(gamma)
    Rz = np.array([[ca, -sa, 0], [sa, ca, 0], [0, 0, 1]])
    Ry = np.array([[cb, 0, sb], [0, 1, 0], [-sb, 0, cb]])
    Rx = np.array([[1, 0, 0], [0, cg, -sg], [0, sg, cg]])
    return Rz @ Ry @ Rx
