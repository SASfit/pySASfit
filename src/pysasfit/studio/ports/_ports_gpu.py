"""GPU kernels (CuPy) of the oriented primitive objects (:mod:`.opo`, 2026-12-23).

The slow OPO ports -- superellipsoid / superquadric, supershape, rational supershape and super-toroid helix --
spend their time in one operation: a sum over 10^4 to 10^6 quadrature nodes for every vector Q, for the detector
maps and, many thousand Q per q point, for the orientation averages of the ``*_opo_random`` functions. Here one
GPU block computes the sum for one Q: its threads take every NT-th node and add their partial sums in shared
memory (a fixed tree, so the result does not depend on timing). Same nodes, weights and formulas as the Numba
kernels (:mod:`._ports_numba`) and the NumPy code, all in double precision; the results agree to rounding.

Which device runs the sums is the setting ``numerics.gpu.backend`` of :mod:`pysasfit.core.gpu` ("auto": the GPU
for sums of at least :data:`pysasfit.core.gpu.AUTO_MIN_WORK` node terms, "cpu", "cupy"). The GPU must pass the
CuPy check of :mod:`pysasfit.core.gpu`; on first use the kernels are compiled and compared with NumPy for small
test sums (:func:`self_test`). A failure there, or later (e.g. out of GPU memory), switches these kernels to the
CPU for the rest of the session with a warning; :func:`available` says why.

CuPy runs on NVIDIA GPUs (CUDA) and on AMD GPUs (ROCm, Linux); the kernel text uses only what both compilers
(NVRTC, hipRTC) accept. Double precision is fast on data-centre GPUs (A100, H100, MI series: 1/2 of single
precision) and 1/32 to 1/64 of it on consumer cards. Large sums are split into launches of at most
:data:`LAUNCH_WORK` node terms, below the display-driver watchdog of Windows (about 2 s).

The kernel text is plain C apart from the ``__global__`` wrappers, so the tests compile it for the CPU and check
the sums without a GPU (tests/studio/test_port_gpu.py).
"""

from __future__ import annotations

import math
import warnings

import numpy as np

__all__ = ["KERNEL_SOURCE", "LAUNCH_WORK", "NT", "available", "disable", "self_test", "superellipsoid_amp",
           "supershape_amp", "supertoroid_helix_amp", "use"]

#: threads per block (one block per Q vector)
NT = 128

#: node terms per kernel launch (weighted by the cost of a term: 1 superellipsoid, 2 supershape, 4 helix)
LAUNCH_WORK = 2.0e8

KERNEL_SOURCE = r"""
#ifndef DEVICE
#define DEVICE __device__ __forceinline__
#endif
#ifndef NT
#define NT 128
#endif

/* J1(B) = int_0^1 r e^{iBr} dr and J2(B) = int_0^1 r^2 e^{iBr} dr: series below |B| = 0.5 (26 terms, as
   opo._J1 / opo._J2), closed forms above */
DEVICE void opo_j12(double B, double* r1, double* i1, double* r2, double* i2)
{
    if (fabs(B) < 0.5) {
        double a1 = 0.0, b1 = 0.0, a2 = 0.0, b2 = 0.0, tr = 1.0, ti = 0.0;
        for (int k = 0; k < 26; k++) {
            a1 += tr / (k + 2);
            b1 += ti / (k + 2);
            a2 += tr / (k + 3);
            b2 += ti / (k + 3);
            const double nr = -ti * B / (k + 1), ni = tr * B / (k + 1);
            tr = nr;
            ti = ni;
        }
        *r1 = a1; *i1 = b1; *r2 = a2; *i2 = b2;
        return;
    }
    const double c = cos(B), s = sin(B), u = 1.0 / B, u2 = u * u, u3 = u2 * u;
    *r1 = c * u2 + s * u - u2;
    *i1 = s * u2 - c * u;
    *r2 = 2.0 * c * u2 + s * u - 2.0 * s * u3;
    *i2 = 2.0 * s * u2 - c * u + 2.0 * c * u3 - 2.0 * u3;
}

DEVICE void opo_j2(double B, double* r2, double* i2)
{
    if (fabs(B) < 0.5) {
        double a2 = 0.0, b2 = 0.0, tr = 1.0, ti = 0.0;
        for (int k = 0; k < 26; k++) {
            a2 += tr / (k + 3);
            b2 += ti / (k + 3);
            const double nr = -ti * B / (k + 1), ni = tr * B / (k + 1);
            tr = nr;
            ti = ni;
        }
        *r2 = a2; *i2 = b2;
        return;
    }
    const double c = cos(B), s = sin(B), u = 1.0 / B, u2 = u * u, u3 = u2 * u;
    *r2 = 2.0 * c * u2 + s * u - 2.0 * s * u3;
    *i2 = 2.0 * s * u2 - c * u + 2.0 * c * u3 - 2.0 * u3;
}

/* partial sums of thread t (of nt) over the nodes k = t, t + nt, ...; rows of ns (n2) nodes */

/* superellipsoid: sum cos(qx x_row) cos(qy Y_k) sinc(qz w_k) wW_k */
DEVICE double opo_se_part(double qx, double qy, double qz, const double* x, const double* Y, const double* w,
                          const double* wW, long long n, int ns, int t, int nt)
{
    double acc = 0.0;
    for (long long k = t; k < n; k += nt) {
        const double z = qz * w[k];
        const double sz = (z != 0.0) ? sin(z) / z : 1.0;
        acc += cos(qx * x[k / ns]) * cos(qy * Y[k]) * wW[k] * sz;
    }
    return acc;
}

/* supershape: sum w1_i w2_j J2((qx ct1_i + qy st1_i) c2_j + qz s2_j) */
DEVICE void opo_ss_part(double qx, double qy, double qz, const double* ct1, const double* st1, const double* w1,
                        const double* c2, const double* s2, const double* w2, long long n, int n2, int t, int nt,
                        double* re, double* im)
{
    double ar = 0.0, ai = 0.0;
    for (long long k = t; k < n; k += nt) {
        const long long i = k / n2;
        const int j = (int)(k - i * n2);
        const double a = qx * ct1[i] + qy * st1[i];
        double jr, ji;
        opo_j2(a * c2[j] + qz * s2[j], &jr, &ji);
        const double f = w1[i] * w2[j];
        ar += f * jr;
        ai += f * ji;
    }
    *re = ar;
    *im = ai;
}

/* super-toroid helix: sum w1_i w2_j e^{iA_i} (R J1(B_ij) + r2_j cp_ij J2(B_ij)),
   A_i = qz P th_i / 2pi + R r1_i qxy_i, B_ij = r1_i r2_j cp_ij qxy_i + qz r2_j sp_ij, qxy_i = qx ct_i + qy st_i */
DEVICE void opo_sth_part(double qx, double qy, double qz, const double* ct, const double* st, const double* r1,
                         const double* th, const double* w1, const double* r2, const double* w2, const double* cp,
                         const double* sp, double R, double P, long long n, int n2, int t, int nt,
                         double* re, double* im)
{
    const double twopi = 6.283185307179586476925286766559;
    double ar = 0.0, ai = 0.0;
    for (long long k = t; k < n; k += nt) {
        const long long i = k / n2;
        const int j = (int)(k - i * n2);
        const double qxy = qx * ct[i] + qy * st[i];
        const double A = qz * P * th[i] / twopi + R * r1[i] * qxy;
        const double c = cp[k];
        const double B = r1[i] * r2[j] * c * qxy + qz * r2[j] * sp[k];
        double j1r, j1i, j2r, j2i;
        opo_j12(B, &j1r, &j1i, &j2r, &j2i);
        const double f = r2[j] * c, vr = R * j1r + f * j2r, vi = R * j1i + f * j2i;
        const double ca = cos(A), sa = sin(A), wt = w1[i] * w2[j];
        ar += wt * (ca * vr - sa * vi);
        ai += wt * (ca * vi + sa * vr);
    }
    *re = ar;
    *im = ai;
}

#if defined(__CUDACC__) || defined(__HIPCC__)
/* one block per Q vector (blockIdx.x), NT threads; shared-memory tree reduction of the partial sums */
DEVICE void opo_reduce(double* sh, int t)
{
    for (int s = NT / 2; s > 0; s >>= 1) {
        if (t < s)
            sh[t] += sh[t + s];
        __syncthreads();
    }
}

extern "C" __global__ void opo_se(const double* Q, const double* x, const double* Y, const double* w,
                                  const double* wW, long long n, int ns, double* out)
{
    __shared__ double sh[NT];
    const int m = blockIdx.x, t = threadIdx.x;
    const double* q = Q + 3 * (long long)m;
    sh[t] = opo_se_part(q[0], q[1], q[2], x, Y, w, wW, n, ns, t, NT);
    __syncthreads();
    opo_reduce(sh, t);
    if (t == 0)
        out[m] = sh[0];
}

extern "C" __global__ void opo_ss(const double* Q, const double* ct1, const double* st1, const double* w1,
                                  const double* c2, const double* s2, const double* w2, long long n, int n2,
                                  double* out)
{
    __shared__ double shr[NT];
    __shared__ double shi[NT];
    const int m = blockIdx.x, t = threadIdx.x;
    const double* q = Q + 3 * (long long)m;
    opo_ss_part(q[0], q[1], q[2], ct1, st1, w1, c2, s2, w2, n, n2, t, NT, &shr[t], &shi[t]);
    __syncthreads();
    opo_reduce(shr, t);
    opo_reduce(shi, t);
    if (t == 0) {
        out[2 * m] = shr[0];
        out[2 * m + 1] = shi[0];
    }
}

extern "C" __global__ void opo_sth(const double* Q, const double* ct, const double* st, const double* r1,
                                   const double* th, const double* w1, const double* r2, const double* w2,
                                   const double* cp, const double* sp, double R, double P, long long n, int n2,
                                   double* out)
{
    __shared__ double shr[NT];
    __shared__ double shi[NT];
    const int m = blockIdx.x, t = threadIdx.x;
    const double* q = Q + 3 * (long long)m;
    opo_sth_part(q[0], q[1], q[2], ct, st, r1, th, w1, r2, w2, cp, sp, R, P, n, n2, t, NT, &shr[t], &shi[t]);
    __syncthreads();
    opo_reduce(shr, t);
    opo_reduce(shi, t);
    if (t == 0) {
        out[2 * m] = shr[0];
        out[2 * m + 1] = shi[0];
    }
}
#endif
"""

_state = {"checked": False, "ok": False, "info": "", "mod": None, "warned": False}

#: True / False: always / never the GPU for the OPO sums (overrides the setting; for :func:`benchmark`), None: setting
FORCE = None


def _cupy():
    from pysasfit.core import gpu

    usable, info = gpu.available()
    if not usable:
        return None, info
    import cupy as cp

    return cp, info


def disable(reason, warn=True):
    """Run the OPO sums on the CPU for the rest of the session (after a GPU failure); ``reason`` for available()."""
    _state.update(checked=True, ok=False, info=str(reason), mod=None)
    if warn and not _state["warned"]:
        _state["warned"] = True
        warnings.warn(f"oriented primitive objects: GPU switched off, continuing on the CPU ({reason})",
                      RuntimeWarning, stacklevel=3)


def _module():
    """(cupy, compiled RawModule); CuPy caches the compiled kernels on disk."""
    cp, info = _cupy()
    if cp is None:
        raise RuntimeError(info)
    if _state["mod"] is None:
        _state["mod"] = cp.RawModule(code=KERNEL_SOURCE, options=(f"-DNT={NT}",))
    return cp, _state["mod"]


def available():
    """(usable, description): whether the GPU kernels can run here (CuPy GPU usable, kernels compiled, self-test
    passed), and the GPU or the reason why not. Checked once."""
    if not _state["checked"]:
        _state["checked"] = True
        cp, info = _cupy()
        if cp is None:
            _state.update(ok=False, info=info)
        else:
            try:
                problem = self_test()
            except Exception as exc:  # noqa: BLE001 -- compiler missing, driver too old, ...
                problem = f"{type(exc).__name__}: {exc}"
            if problem:
                _state.update(ok=False, info=f"{info}: OPO kernels: {problem}", mod=None)
            else:
                _state.update(ok=True, info=info)
    return _state["ok"], _state["info"]


def use(work):
    """Whether a node sum with ``work`` terms (Q vectors x nodes) should run on the GPU (setting
    ``numerics.gpu.backend`` and :func:`available`)."""
    from pysasfit.core import gpu

    if FORCE is not None:
        return bool(FORCE) and available()[0]
    if not gpu.use_gpu(work):
        return False
    return available()[0]


# ---- launches
def _launch(name, Q, arrays, scalars, n_nodes, cost, complex_out):
    cp, mod = _module()
    kern = mod.get_function(name)
    Q = np.ascontiguousarray(np.asarray(Q, float).reshape(-1, 3))
    M = Q.shape[0]
    if M == 0:
        return np.zeros(0, complex if complex_out else float)
    dev = [cp.asarray(np.ascontiguousarray(a, dtype=np.float64).ravel()) for a in arrays]
    per = max(1, int(LAUNCH_WORK / (cost * max(n_nodes, 1))))
    width = 2 if complex_out else 1
    out = np.empty(M * width)
    for s in range(0, M, per):
        m = min(per, M - s)
        qd = cp.asarray(Q[s:s + m].ravel())
        res = cp.empty(m * width, cp.float64)
        kern((m,), (NT,), (qd, *dev, *scalars, res))
        out[s * width:(s + m) * width] = cp.asnumpy(res)  # synchronises: one launch at a time (watchdog)
    return out[0::2] + 1j * out[1::2] if complex_out else out


def superellipsoid_amp(Q, x, Y, w, W):
    """sum_k cos(Q_x x_row(k)) cos(Q_y Y_k) sinc(Q_z w_k) w_k W_k for every row of Q (M, 3); rows of Y.size // x.size
    nodes (as :func:`._ports_numba.superellipsoid_amp`)."""
    x, Y, w = (np.asarray(a, float).ravel() for a in (x, Y, w))
    n = Y.size
    return _launch("opo_se", Q, (x, Y, w, w * np.asarray(W, float).ravel()), (np.int64(n), np.int32(n // x.size)),
                   n, 1.0, False)


def supershape_amp(Q, ct1, st1, w1, c2, s2, w2):
    """sum_ij w1_i w2_j J2(Q . x_ij), x_ij = (ct1_i c2_j, st1_i c2_j, s2_j), for every row of Q (M, 3)."""
    n1, n2 = np.size(ct1), np.size(c2)
    return _launch("opo_ss", Q, (ct1, st1, w1, c2, s2, w2), (np.int64(n1 * n2), np.int32(n2)), n1 * n2, 2.0, True)


def supertoroid_helix_amp(Q, ct, st, r1, th, w1, r2, w2, cp, sp, R, P):
    """Super-toroid helix node sum for every row of Q (M, 3); cp, sp: cos, sin of φ on the (θ_i, ψ_j) grid."""
    n1, n2 = np.size(ct), np.size(r2)
    return _launch("opo_sth", Q, (ct, st, r1, th, w1, r2, w2, cp, sp),
                   (np.float64(R), np.float64(P), np.int64(n1 * n2), np.int32(n2)), n1 * n2, 4.0, True)


# ---- references (NumPy, direct) for the self-test and the tests
def ref_superellipsoid(Q, x, Y, w, W):
    Q = np.asarray(Q, float).reshape(-1, 3)
    X = np.repeat(np.asarray(x, float), np.size(Y) // np.size(x))
    z = Q[:, 2:3] * w
    with np.errstate(invalid="ignore", divide="ignore"):
        sz = np.where(z != 0.0, np.sin(z) / np.where(z != 0.0, z, 1.0), 1.0)
    return (np.cos(Q[:, :1] * X) * np.cos(Q[:, 1:2] * Y) * w * W * sz).sum(-1)


def _j2_ref(B):
    from .opo import _J2

    return _J2(B)


def ref_supershape(Q, ct1, st1, w1, c2, s2, w2):
    Q = np.asarray(Q, float).reshape(-1, 3)
    a = Q[:, :1] * ct1 + Q[:, 1:2] * st1  # (M, n1)
    B = a[:, :, None] * c2[None, None, :] + Q[:, 2:3, None] * s2[None, None, :]
    return (w1[None, :, None] * w2[None, None, :] * _j2_ref(B.ravel()).reshape(B.shape)).sum((1, 2))


def ref_supertoroid_helix(Q, ct, st, r1, th, w1, r2, w2, cp, sp, R, P):
    from .opo import _J1, _J2

    Q = np.asarray(Q, float).reshape(-1, 3)
    cp = np.asarray(cp, float).reshape(len(ct), len(r2))
    sp = np.asarray(sp, float).reshape(len(ct), len(r2))
    qxy = Q[:, :1] * ct + Q[:, 1:2] * st  # (M, n1)
    A = Q[:, 2:3] * P * th / (2 * math.pi) + R * r1 * qxy
    B = r1[None, :, None] * r2[None, None, :] * cp[None] * qxy[:, :, None] + Q[:, 2:3, None] * r2 * sp[None]
    v = R * _J1(B.ravel()).reshape(B.shape) + r2 * cp[None] * _J2(B.ravel()).reshape(B.shape)
    return (w1[None, :, None] * w2[None, None, :] * np.exp(1j * A)[:, :, None] * v).sum((1, 2))


def test_case(seed=4):
    """Small node sets and Q vectors (with Q_z = 0 and |B| < 0.5) for the self-test and the tests."""
    rng = np.random.default_rng(seed)
    Q = np.vstack([rng.normal(size=(40, 3)) * s for s in (0.02, 0.6, 5.0)])
    Q[::7, 2] = 0.0
    nx, ns = 7, 9
    se = (rng.random(nx), rng.random(nx * ns) * 2, rng.random(nx * ns), rng.random(nx * ns))
    n1, n2 = 11, 8
    ss = (rng.normal(size=n1), rng.normal(size=n1), rng.random(n1), rng.normal(size=n2), rng.normal(size=n2),
          rng.random(n2))
    th = rng.uniform(-6, 6, n1)
    ph = rng.uniform(-3, 3, (n1, n2))
    sth = (np.cos(th), np.sin(th), 1 + rng.random(n1), th, rng.random(n1), 0.5 + rng.random(n2), rng.random(n2),
           np.cos(ph), np.sin(ph), 2.5, 4.0)
    return Q, se, ss, sth


def self_test():
    """None if the three GPU sums agree with the NumPy references to 1e-11 of the sum of |terms|, else what is
    wrong."""
    Q, se, ss, sth = test_case()
    for name, fg, fr, args in (("superellipsoid", superellipsoid_amp, ref_superellipsoid, se),
                               ("supershape", supershape_amp, ref_supershape, ss),
                               ("supertoroid helix", supertoroid_helix_amp, ref_supertoroid_helix, sth)):
        got = np.asarray(fg(Q, *args))
        ref = np.asarray(fr(Q, *args))
        scale = float(np.max(np.abs(ref))) or 1.0
        err = float(np.max(np.abs(got - ref))) / scale
        if not np.all(np.isfinite(got)) or err > 1e-11:
            return f"{name}: deviation {err:.1e} from numpy"
    return None


# ---- benchmark:  python -m pysasfit.studio.ports._ports_gpu
_BENCH = [  # (sheet function, parameters as on the sheet, what is timed)
    ("ff_superellipsoid_opo", {18: 0.3, 19: 0.3}, "map"),
    ("ff_superellipsoid_opo_random", {18: 0.3, 19: 0.3}, "random"),
    ("ff_supershape_opo_random", {20: 10.0, 21: 10.0, 22: 10.0, 27: 10.0, 28: 10.0, 29: 10.0}, "random"),
    ("ff_rationalsupershape_opo_random", {}, "random"),
    ("ff_supertoroid_helix_opo_random", {33: 4.0}, "random"),
]


def benchmark(out=print, npix=64, q_random=(0.3, 1.0)):
    """Times of the slow OPO functions on the GPU and on the CPU (Numba if installed, else NumPy) on this computer:
    a ``npix`` x ``npix`` detector map, or the orientation average at the q values ``q_random`` (nm^-1), and the
    largest deviation between the two. Shows whether "auto" (the GPU when usable) is the faster choice here."""
    import time

    from pysasfit.studio import ports

    from . import _ports_numba

    global FORCE
    ok, info = available()
    out(f"GPU: {info if ok else 'not usable: ' + info}")
    out(f"CPU: {'Numba' if _ports_numba.AVAILABLE else 'NumPy (Numba not installed)'}")
    old = FORCE
    try:
        for name, params, what in _BENCH:
            spec = ports.get(name)
            p = np.array(spec.defaults(), float)
            for i, v in params.items():
                if i < p.size:
                    p[i] = v
            if what == "map":
                qx = np.linspace(-1.0, 1.0, npix)
                QX, QY = np.meshgrid(qx, qx)
                args = (np.hypot(QX, QY).ravel(), np.arctan2(QY, QX).ravel())  # ψ in rad (opo._lab_q)
                label = f"{npix} x {npix} map"
            else:
                args = (np.asarray(q_random, float), None)
                label = f"orientation average, {len(q_random)} q"
            res = {}
            for dev, force in (("gpu", True), ("cpu", False)) if ok else (("cpu", False),):
                FORCE = force
                spec.intensity(args[0][:1], p, psi=None if args[1] is None else args[1][:1])  # compile / warm up
                t = time.perf_counter()
                res[dev] = (np.asarray(spec.intensity(args[0], p, psi=args[1]), float), time.perf_counter() - t)
            line = f"{name:34s} {label:28s} CPU {res['cpu'][1]:8.2f} s"
            if "gpu" in res:
                ref = res["cpu"][0]
                d = float(np.max(np.abs(res["gpu"][0] - ref)) / np.max(np.abs(ref)))
                line += f"   GPU {res['gpu'][1]:8.2f} s   CPU/GPU {res['cpu'][1] / res['gpu'][1]:6.1f}   dev {d:.1e}"
            out(line)
    finally:
        FORCE = old


if __name__ == "__main__":  # pragma: no cover
    benchmark()
