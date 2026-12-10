"""Optional GPU backend (CuPy) for the polyhedron form factor of :mod:`pysasfit.cad.formfactor`.

One GPU thread computes F(q) for one q vector, with exactly the algorithm of the numba kernel (Wuttke's face/edge
sums and the same Taylor expansions at small q and small q_parallel). It is used for 2D patterns and for the
orientation average of I(q) when the backend is ``auto`` (the default: the GPU whenever one is usable, for large
calculations) or ``cupy`` (always the GPU)::

    from pysasfit.cad import formfactor as ff
    ff.set_backend("cupy")          # or "auto": CuPy if a CUDA GPU is usable, else numba, else numpy
    I2 = ff.intensity_2d(P, qx, qy)

Whether a GPU is usable is checked once, on first use: CuPy must import, see a CUDA device, compile the kernel and
pass a self-test (the form factor of a small test body on the GPU against numpy, to 1e-9). Anything else -- no
CuPy, no NVIDIA GPU, an old driver, a missing NVRTC -- leaves the CPU in charge, and :func:`available` says why.

Install: ``conda install -c conda-forge cupy`` (brings its own CUDA runtime; needs an NVIDIA GPU and driver).

Double precision is the default. Consumer GPUs (GeForce) compute in double precision 1/32 to 1/64 as fast as in
single precision, data-centre GPUs (A100, H100) 1/2. ``precision="single"`` evaluates the edge terms (sin, cos,
products) in float32 and accumulates them in double, with phases taken relative to the face centroid; below
|q| r_max = :data:`SINGLE_MIN_QR`, where the face sums cancel strongly, it stays in double. In the tests the
intensities deviate by about 2e-6 of the maximum from double precision; relative errors are larger where the
intensity is many decades below its maximum. Faster mainly on GeForce cards.
``python -m pysasfit.cad.gpu`` compares the backends on this computer (time and deviation from numpy).

Large calculations are split into launches of about :data:`LAUNCH_WORK` edge evaluations each, so that a single
kernel does not run long enough for the Windows display-driver watchdog (about 2 s) to reset the GPU.
"""
from __future__ import annotations

import time
import weakref

import numpy as np

from .formfactor import QPAR_SMALL, QR_SMALL

#: single precision: below this |q| r_max the edge sums stay in double (the face sums cancel strongly at small q)
SINGLE_MIN_QR = 3.0

#: edge evaluations (q vectors x edges) per kernel launch
LAUNCH_WORK = 1.5e8

# The kernel is plain C apart from the __global__ wrapper at the end, so the same text is compiled for the CPU in
# the tests (tests/test_cad_gpu.py) and checked against numpy without a GPU.
KERNEL_SOURCE = r"""
#ifndef REAL
#define REAL double
#endif
#ifndef DEVICE
#define DEVICE __device__ __forceinline__
#endif

/* sum over the edges e of a face: sum_e q.(e_e x n) sinc(q.e_e/2) e^{i q.(m_e - c)}, in the type T, accumulated in
   double */
#define EDGE_SUM(NAME, T)                                                                                          \
DEVICE void NAME(double qx, double qy, double qz, double nx, double ny, double nz, const double* er,              \
                 const double* ev, int e0, int e1, double* sr_, double* si_)                                      \
{                                                                                                                 \
    const T rqx = (T)qx, rqy = (T)qy, rqz = (T)qz, rnx = (T)nx, rny = (T)ny, rnz = (T)nz;                          \
    double sr = 0.0, si = 0.0;                                                                                    \
    for (int e = e0; e < e1; e++) {                                                                               \
        const T ex = (T)ev[3 * e], ey = (T)ev[3 * e + 1], ez = (T)ev[3 * e + 2];                                  \
        const T x = (T)0.5 * (rqx * ex + rqy * ey + rqz * ez);                                                    \
        const T sinc = (fabs(x) < (T)1e-4) ? (T)1 - x * x / (T)6 : sin(x) / x;                                   \
        const T cx = ey * rnz - ez * rny;                                                                         \
        const T cy = ez * rnx - ex * rnz;                                                                         \
        const T cz = ex * rny - ey * rnx;                                                                         \
        const T w = (rqx * cx + rqy * cy + rqz * cz) * sinc;                                                      \
        const T ph = rqx * (T)er[3 * e] + rqy * (T)er[3 * e + 1] + rqz * (T)er[3 * e + 2];                        \
        sr += (double)(w * cos(ph));                                                                              \
        si += (double)(w * sin(ph));                                                                              \
    }                                                                                                             \
    *sr_ = sr;                                                                                                    \
    *si_ = si;                                                                                                    \
}
EDGE_SUM(edge_sum_d, double)
EDGE_SUM(edge_sum_r, REAL)

DEVICE void ff_one(int i, const double* q, const double* gn, const double* gc, const double* gA, const double* gJ,
                   const double* gR, const int* goff, int G, const double* er, const double* ev,
                   double volume, const double* Q, double rmax, double* out)
{
    const double qx = q[3 * i], qy = q[3 * i + 1], qz = q[3 * i + 2];
    const double q2 = qx * qx + qy * qy + qz * qz;
    if (sqrt(q2) * rmax < QR_SMALL) {
        const double qv[3] = {qx, qy, qz};
        double qQq = 0.0;
        for (int a = 0; a < 3; a++)
            for (int b = 0; b < 3; b++)
                qQq += qv[a] * Q[3 * a + b] * qv[b];
        out[2 * i] = volume - 0.5 * qQq;
        out[2 * i + 1] = 0.0;
        return;
    }
    double tr = 0.0, ti = 0.0;                          /* sum over faces of nq * Ff */
    for (int g = 0; g < G; g++) {
        const double nx = gn[3 * g], ny = gn[3 * g + 1], nz = gn[3 * g + 2];
        const double nq = qx * nx + qy * ny + qz * nz;
        double qp2 = q2 - nq * nq;
        if (qp2 < 0.0) qp2 = 0.0;
        double fr, fi;                                  /* face amplitude Ff */
        if (sqrt(qp2) * gR[g] < QPAR_SMALL) {
            const double qv[3] = {qx, qy, qz};
            double qJq = 0.0;
            for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++)
                    qJq += qv[a] * gJ[9 * g + 3 * a + b] * qv[b];
            const double ph = qx * gc[3 * g] + qy * gc[3 * g + 1] + qz * gc[3 * g + 2];
            const double amp = gA[g] - 0.5 * qJq;
            fr = amp * cos(ph);
            fi = amp * sin(ph);
        } else {
            /* phases relative to the face centroid: q.m_e = q.c_g + q.(m_e - c_g); the second part is small, so
               it keeps its accuracy also in single precision */
            const double phg = qx * gc[3 * g] + qy * gc[3 * g + 1] + qz * gc[3 * g + 2];
            double sr, si;
            if (sqrt(q2) * rmax > SINGLE_MIN_QR)            /* REAL: float in single precision */
                edge_sum_r(qx, qy, qz, nx, ny, nz, er, ev, goff[g], goff[g + 1], &sr, &si);
            else                                            /* small q r: strong cancellation, always double */
                edge_sum_d(qx, qy, qz, nx, ny, nz, er, ev, goff[g], goff[g + 1], &sr, &si);
            /* s *= e^{i q.c_g};  Ff = -i s / qp2 */
            const double c = cos(phg), sn = sin(phg);
            const double ar = sr * c - si * sn, ai = sr * sn + si * c;
            fr = ai / qp2;
            fi = -ar / qp2;
        }
        tr += nq * fr;
        ti += nq * fi;
    }
    /* F = -i tot / q2 */
    out[2 * i] = ti / q2;
    out[2 * i + 1] = -tr / q2;
}

#ifdef __CUDACC__
extern "C" __global__ void ff_amp(const double* q, int nq, const double* gn, const double* gc, const double* gA,
                                  const double* gJ, const double* gR, const int* goff, int G, const double* er,
                                  const double* ev, double volume, const double* Q, double rmax, double* out)
{
    const int i = blockDim.x * blockIdx.x + threadIdx.x;
    if (i < nq)
        ff_one(i, q, gn, gc, gA, gJ, gR, goff, G, er, ev, volume, Q, rmax, out);
}
#endif
"""


def kernel_defines(precision="double"):
    real = {"double": "double", "single": "float"}[precision]
    return {"REAL": real, "QR_SMALL": repr(float(QR_SMALL)), "QPAR_SMALL": repr(float(QPAR_SMALL)),
            "SINGLE_MIN_QR": repr(float(SINGLE_MIN_QR))}


_state = {"checked": False, "cp": None, "info": "", "kernels": {}}


def _cupy():
    """The cupy module if a CUDA device is usable, else None (checked once)."""
    if not _state["checked"]:
        _state["checked"] = True
        try:
            import cupy as cp
            n = cp.cuda.runtime.getDeviceCount()
            if n < 1:
                raise RuntimeError("no CUDA device")
            dev = cp.cuda.Device()
            props = cp.cuda.runtime.getDeviceProperties(dev.id)
            name = props.get("name", b"")
            name = name.decode(errors="replace") if isinstance(name, bytes) else str(name)
            mem = dev.mem_info[1] / 2 ** 30
            _state["cp"] = cp
            _state["info"] = f"{name}, {mem:.1f} GB, CuPy {cp.__version__}"
        except Exception as exc:                          # no cupy, no driver, no GPU
            _state["cp"] = None
            _state["info"] = f"CuPy not usable: {type(exc).__name__}: {exc}".strip()
        if _state["cp"] is not None:
            problem = self_test(lambda P, q: amplitude(P, q, "double"))
            if problem:
                disable(f"{_state['info']}: self-test failed: {problem}")
    return _state["cp"]


def disable(reason):
    """Mark the GPU as not usable (for the rest of the session), with the reason that available() reports."""
    _state["checked"] = True
    _state["cp"] = None
    _state["info"] = str(reason)
    _state["kernels"].clear()


def _test_body():
    """A small box with a tilted top face, as a Polyhedron (None if it cannot be built, e.g. without trimesh)."""
    try:
        from .polyhedron import Polyhedron
    except Exception:
        return None
    V = np.array([[0, 0, 0], [6, 0, 0], [6, 4, 0], [0, 4, 0],
                  [0, 0, 3], [6, 0, 5], [6, 4, 5], [0, 4, 3]], float) - [3.0, 2.0, 2.0]
    T = np.array([[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7], [0, 1, 5], [0, 5, 4],
                  [1, 2, 6], [1, 6, 5], [2, 3, 7], [2, 7, 6], [3, 0, 4], [3, 4, 7]])
    try:
        return Polyhedron.from_mesh(V, T)
    except Exception:
        return None


def self_test(amp):
    """Compare ``amp(P, q)`` (the GPU amplitude) with the numpy reference for a small test body at small, medium and
    large |q|, including directions along the faces. Returns None if they agree to 1e-9, else what went wrong."""
    from .formfactor import _amplitude_numpy
    P = _test_body()
    if P is None:
        return None                                       # cannot build the body here: nothing to compare
    rng = np.random.default_rng(11)
    d = rng.normal(size=(61, 3))
    d /= np.linalg.norm(d, axis=1)[:, None]
    d = np.vstack([d, np.eye(3), -np.eye(3)])
    q = np.vstack([s * d for s in (1e-4, 0.05, 0.7, 4.0)])
    try:
        got = np.asarray(amp(P, q), complex)
    except Exception as exc:
        return f"{type(exc).__name__}: {exc}"
    ref = _amplitude_numpy(P, q)
    err = float(np.max(np.abs(got - ref)) / P.volume)
    if not np.all(np.isfinite(got)) or err > 1e-9:
        return f"deviation {err:.2e} of the volume from numpy"
    return None


def available():
    """(usable, description): whether the CuPy backend can run here, and the GPU or the reason why not."""
    cp = _cupy()
    return cp is not None, _state["info"]


def _kernel(precision):
    k = _state["kernels"].get(precision)
    if k is None:
        cp = _cupy()
        opts = tuple(f"-D{a}={b}" for a, b in kernel_defines(precision).items())
        k = cp.RawKernel(KERNEL_SOURCE, "ff_amp", options=opts)
        _state["kernels"][precision] = k
    return k


def edge_mid_relative(P):
    """Edge mid points relative to the centroid of their face (E, 3), the kernel's argument ``er``."""
    gid = np.repeat(np.arange(len(P.gA)), np.diff(P.goff))
    return np.asarray(P.em, float) - np.asarray(P.gc, float)[gid]


_DEVICE_ARRAYS = weakref.WeakKeyDictionary()


def _upload(P):
    """Device copies of the polyhedron arrays (kept as long as the Polyhedron lives)."""
    try:
        d = _DEVICE_ARRAYS.get(P)
    except TypeError:                                    # not weak-referenceable
        d = None
    if d is None:
        cp = _cupy()
        f = lambda a: cp.asarray(np.ascontiguousarray(a, dtype=np.float64).ravel())   # noqa: E731
        d = dict(gn=f(P.gn), gc=f(P.gc), gA=f(P.gA), gJ=f(P.gJ), gR=f(P.gR),
                 goff=cp.asarray(np.ascontiguousarray(P.goff, dtype=np.int32)),
                 er=f(edge_mid_relative(P)), ev=f(P.ev), Q=f(P.Q), G=int(len(P.gA)), E=int(len(P.ev)))
        try:
            _DEVICE_ARRAYS[P] = d
        except TypeError:
            pass
    return d


def amplitude(P, q, precision="double", block=128):
    """F(q) [nm^3] of the Polyhedron ``P`` for q vectors (N, 3) in nm^-1, computed on the GPU (numpy result)."""
    cp = _cupy()
    if cp is None:
        raise RuntimeError(_state["info"])
    q = np.ascontiguousarray(np.atleast_2d(np.asarray(q, float)))
    n = len(q)
    if n == 0:
        return np.zeros(0, complex)
    d = _upload(P)
    k = _kernel(precision)
    chunk = int(max(block, min(n, LAUNCH_WORK // max(d["E"], 1))))
    chunk = max(block, (chunk // block) * block)
    out = np.empty(n, complex)
    qd = cp.asarray(q.ravel())
    for s in range(0, n, chunk):
        m = min(chunk, n - s)
        res = cp.empty(2 * m, cp.float64)
        grid = ((m + block - 1) // block,)
        k(grid, (block,), (qd[3 * s:3 * (s + m)], np.int32(m), d["gn"], d["gc"], d["gA"], d["gJ"], d["gR"],
                           d["goff"], np.int32(d["G"]), d["er"], d["ev"], np.float64(P.volume), d["Q"],
                           np.float64(P.rmax), res))
        r = cp.asnumpy(res)                              # synchronises: one launch at a time (watchdog)
        out[s:s + m] = r[0::2] + 1j * r[1::2]
    return out


# ----------------------------------------------------------------------
# benchmark:  python -m pysasfit.cad.gpu [n_pixels] [subdivisions]
# ----------------------------------------------------------------------
def benchmark(n=256, subdivisions=3, qmax=1.0, repeat=2, out=print):
    """Time a 2D pattern (n x n pixels) of a test body with every available backend and compare with numpy.

    The test body is an ellipsoid-like polyhedron (an icosphere with ``subdivisions``, stretched, so that faces
    are not merged) of about 40 nm. Returns a list of dicts (backend, seconds, max. relative deviation)."""
    import trimesh
    from . import formfactor as ff
    from .polyhedron import Polyhedron
    m = trimesh.creation.icosphere(subdivisions=subdivisions, radius=20.0)
    m.apply_scale([1.0, 0.7, 1.3])
    P = Polyhedron.from_mesh(m.vertices, m.faces)
    g = np.linspace(-qmax, qmax, n)
    qx, qy = np.meshgrid(g, g)
    q = np.stack([qx.ravel(), qy.ravel(), np.zeros(qx.size)], 1) @ ff.rotation_matrix(20, 35, 10)
    out(f"test body: {P.n_faces} faces, {P.n_edges} edges, r_max {P.rmax:.1f} nm; pattern {n} x {n}, "
        f"|q| <= {qmax} 1/nm")
    ok, info = available()
    out(f"GPU: {info}")
    ref = None
    rows = []
    cands = [("numpy", lambda: ff._amplitude_numpy(P, q))]
    if ff.HAVE_NUMBA:
        cands.append(("numba (CPU, parallel)", lambda: ff._amplitude_nb(np.ascontiguousarray(q), *ff._args(P))))
    if ok:
        cands.append(("cupy double", lambda: amplitude(P, q, "double")))
        cands.append(("cupy single", lambda: amplitude(P, q, "single")))
    for name, f in cands:
        if name == "numpy" and n * n * P.n_edges > 4e9:
            out(f"{name:24s} skipped (too slow at this size)")
            continue
        f()                                              # compile / warm-up
        t = []
        for _ in range(repeat):
            t0 = time.perf_counter()
            F = f()
            t.append(time.perf_counter() - t0)
        I = np.abs(F) ** 2
        if ref is None:
            ref = I
        dev = float(np.max(np.abs(I - ref)) / np.max(ref))
        rows.append(dict(backend=name, seconds=min(t), deviation=dev))
        out(f"{name:24s} {min(t):9.3f} s   max |I - I_ref| / max I = {dev:.1e}")
    return rows


if __name__ == "__main__":                               # pragma: no cover
    import sys
    a = [int(x) for x in sys.argv[1:3]]
    benchmark(*a)
