"""Faster oriented primitive objects (2026-12-23): the node sums of the superellipsoid, supershape, rational
supershape and super-toroid helix as Numba and GPU (CuPy) kernels, against the NumPy code.

Without a GPU the CUDA kernel text is compiled as C for the CPU and compared with NumPy, and the GPU dispatch of
opo.py (use, fallback after a failure) runs against stand-ins. With CuPy and a GPU the last test runs the real
kernels."""
import ctypes
import shutil
import subprocess
import warnings

import numpy as np
import pytest

from pysasfit.studio import ports
from pysasfit.studio.ports import _ports_gpu as pg
from pysasfit.studio.ports import _ports_numba as pn
from pysasfit.studio.ports import opo

CC = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")
needs_numba = pytest.mark.skipif(not pn.AVAILABLE, reason="Numba not installed")

CASES = [
    ("ff_superellipsoid_opo", {18: 0.3, 19: 0.3}),
    ("ff_superellipsoid_opo", {18: 1.7, 19: 0.6}),
    ("ff_supershape_opo", {20: 10.0, 21: 10.0, 22: 10.0, 27: 10.0, 28: 10.0, 29: 10.0}),
    ("ff_supershape_opo", {18: 6.0, 20: 3.0, 21: 1.5, 22: 2.5}),
    ("ff_rationalsupershape_opo", {}),
    ("ff_supertoroid_helix_opo", {33: 4.0}),
    ("ff_supertoroid_helix_opo", {33: 2.0, 34: 0.3, 35: 2.0}),
]


def _amp(name, params):
    """The unit-shape amplitude F(Q̂) of a case and Q̂ vectors at small, medium and large |Q̂| (some with Q̂_z = 0)."""
    p = opo._p(np.array(ports.get(name).defaults(), float), 36)
    for i, v in params.items():
        p[i] = v
    F = opo._kernel(name[3:-4], p)[0]
    rng = np.random.default_rng(7)
    Qh = np.vstack([rng.normal(size=(8, 3)) * s for s in (0.05, 0.5, 3.0)])
    Qh[::4, 2] = 0.0
    return F, Qh


def _numpy_only(monkeypatch):
    monkeypatch.setattr(pn, "AVAILABLE", False)
    monkeypatch.setattr(pg, "use", lambda work: False)


@needs_numba
@pytest.mark.parametrize("name, params", CASES)
def test_numba_equals_numpy(name, params, monkeypatch):
    F, Qh = _amp(name, params)
    monkeypatch.setattr(pg, "use", lambda work: False)
    fast = np.asarray(F(Qh))
    _numpy_only(monkeypatch)
    slow = np.asarray(F(Qh))
    assert np.max(np.abs(fast - slow)) <= 1e-13 * np.max(np.abs(slow))


# ---- the GPU kernel text, compiled for the CPU
_HARNESS = r"""
static double red(double* sh) { for (int s = NT / 2; s > 0; s >>= 1) for (int t = 0; t < s; t++) sh[t] += sh[t + s];
                                return sh[0]; }
void run_se(int M, const double* Q, const double* x, const double* Y, const double* w, const double* wW,
            long long n, int ns, double* out)
{
    double sh[NT];
    for (int m = 0; m < M; m++) {
        const double* q = Q + 3 * m;
        for (int t = 0; t < NT; t++) sh[t] = opo_se_part(q[0], q[1], q[2], x, Y, w, wW, n, ns, t, NT);
        out[m] = red(sh);
    }
}
void run_ss(int M, const double* Q, const double* a, const double* b, const double* c, const double* d,
            const double* e, const double* f, long long n, int n2, double* out)
{
    double shr[NT], shi[NT];
    for (int m = 0; m < M; m++) {
        const double* q = Q + 3 * m;
        for (int t = 0; t < NT; t++) opo_ss_part(q[0], q[1], q[2], a, b, c, d, e, f, n, n2, t, NT, &shr[t], &shi[t]);
        out[2 * m] = red(shr);
        out[2 * m + 1] = red(shi);
    }
}
void run_sth(int M, const double* Q, const double* ct, const double* st, const double* r1, const double* th,
             const double* w1, const double* r2, const double* w2, const double* cp, const double* sp, double R,
             double P, long long n, int n2, double* out)
{
    double shr[NT], shi[NT];
    for (int m = 0; m < M; m++) {
        const double* q = Q + 3 * m;
        for (int t = 0; t < NT; t++)
            opo_sth_part(q[0], q[1], q[2], ct, st, r1, th, w1, r2, w2, cp, sp, R, P, n, n2, t, NT, &shr[t], &shi[t]);
        out[2 * m] = red(shr);
        out[2 * m + 1] = red(shi);
    }
}
"""


@pytest.fixture(scope="module")
def cpu_kernels(tmp_path_factory):
    """The three sums of _ports_gpu.KERNEL_SOURCE built with the C compiler (block loop and the same reduction tree
    as on the GPU); returns dict name -> f(Q, *args) with the signatures of the _ports_gpu functions."""
    if CC is None:
        pytest.skip("no C compiler")
    d = tmp_path_factory.mktemp("opo_kernel")
    c = d / "k.c"
    c.write_text("#include <math.h>\n#define DEVICE static inline\n" + f"#define NT {pg.NT}\n" + pg.KERNEL_SOURCE
                 + _HARNESS)
    so = d / "k.so"
    subprocess.run([CC, "-O2", "-ffp-contract=off", "-shared", "-fPIC", "-Wall", "-Werror", "-o", str(so), str(c),
                    "-lm"], check=True, capture_output=True)
    lib = ctypes.CDLL(str(so))
    dp = ctypes.POINTER(ctypes.c_double)
    keep = []

    def a(x):
        x = np.ascontiguousarray(x, np.float64).ravel()
        keep.append(x)
        return x.ctypes.data_as(dp)

    def se(Q, x, Y, w, W):
        Q = np.asarray(Q, float).reshape(-1, 3)
        out = np.empty(len(Q))
        lib.run_se(ctypes.c_int(len(Q)), a(Q), a(x), a(Y), a(w), a(np.asarray(w) * W), ctypes.c_longlong(np.size(Y)),
                   ctypes.c_int(np.size(Y) // np.size(x)), out.ctypes.data_as(dp))
        return out

    def ss(Q, ct1, st1, w1, c2, s2, w2):
        Q = np.asarray(Q, float).reshape(-1, 3)
        out = np.empty(2 * len(Q))
        lib.run_ss(ctypes.c_int(len(Q)), a(Q), a(ct1), a(st1), a(w1), a(c2), a(s2), a(w2),
                   ctypes.c_longlong(np.size(ct1) * np.size(c2)), ctypes.c_int(np.size(c2)), out.ctypes.data_as(dp))
        return out[0::2] + 1j * out[1::2]

    def sth(Q, ct, st, r1, th, w1, r2, w2, cp, sp, R, P):
        Q = np.asarray(Q, float).reshape(-1, 3)
        out = np.empty(2 * len(Q))
        lib.run_sth(ctypes.c_int(len(Q)), a(Q), a(ct), a(st), a(r1), a(th), a(w1), a(r2), a(w2), a(cp), a(sp),
                    ctypes.c_double(R), ctypes.c_double(P), ctypes.c_longlong(np.size(ct) * np.size(r2)),
                    ctypes.c_int(np.size(r2)), out.ctypes.data_as(dp))
        return out[0::2] + 1j * out[1::2]

    return {"superellipsoid_amp": se, "supershape_amp": ss, "supertoroid_helix_amp": sth}


def test_kernel_text_equals_numpy(cpu_kernels):
    Q, se, ss, sth = pg.test_case()
    for name, ref, args in (("superellipsoid_amp", pg.ref_superellipsoid, se),
                            ("supershape_amp", pg.ref_supershape, ss),
                            ("supertoroid_helix_amp", pg.ref_supertoroid_helix, sth)):
        r = ref(Q, *args)
        assert np.max(np.abs(cpu_kernels[name](Q, *args) - r)) <= 1e-13 * np.max(np.abs(r)), name


@pytest.mark.parametrize("name, params", CASES)
def test_opo_through_gpu_dispatch(name, params, cpu_kernels, monkeypatch):
    """opo.py sends the node sums to _ports_gpu when use() says so (here: the C build of the kernel text)."""
    F, Qh = _amp(name, params)
    _numpy_only(monkeypatch)
    ref = np.asarray(F(Qh))
    calls = []
    monkeypatch.setattr(pg, "use", lambda work: True)
    for k, f in cpu_kernels.items():
        monkeypatch.setattr(pg, k, lambda *a, f=f, k=k: calls.append(k) or f(*a))
    got = np.asarray(F(Qh))
    assert calls
    assert np.max(np.abs(got - ref)) <= 1e-13 * np.max(np.abs(ref))


def test_gpu_failure_falls_back_to_cpu(monkeypatch):
    F, Qh = _amp(*CASES[0])
    _numpy_only(monkeypatch)
    ref = np.asarray(F(Qh))
    monkeypatch.setattr(pg, "_state", {"checked": True, "ok": True, "info": "test GPU", "mod": None, "warned": False})
    monkeypatch.setattr(pg, "use", lambda work: pg._state["ok"])

    def boom(*a):
        raise MemoryError("out of GPU memory")

    monkeypatch.setattr(pg, "superellipsoid_amp", boom)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        got = np.asarray(F(Qh))
        again = np.asarray(F(Qh))
    assert np.array_equal(got, ref) and np.array_equal(again, ref)
    assert pg.available() == (False, "MemoryError: out of GPU memory")
    assert sum("GPU switched off" in str(x.message) for x in w) == 1


def test_launch_split(monkeypatch):
    """Sums larger than LAUNCH_WORK are split into several launches with the same result (CPU stand-in for CuPy)."""
    Q, se, _ss, _sth = pg.test_case()
    ref = pg.ref_superellipsoid(Q, *se)
    monkeypatch.setattr(pg, "LAUNCH_WORK", float(se[1].size * 7))  # 7 Q vectors per launch

    class FakeCp:
        float64 = np.float64

        @staticmethod
        def asarray(x):
            return np.asarray(x)

        @staticmethod
        def asnumpy(x):
            return np.asarray(x)

        @staticmethod
        def empty(n, dtype):
            return np.empty(n, dtype)

    launches = []

    def kern(grid, block, args):
        qd, x, Y, w, wW, _n, _ns, res = args
        launches.append(grid[0])
        res[:] = pg.ref_superellipsoid(qd.reshape(-1, 3), x, Y, w, wW / w)

    class FakeMod:
        @staticmethod
        def get_function(name):
            return kern

    monkeypatch.setattr(pg, "_module", lambda: (FakeCp, FakeMod))
    got = pg.superellipsoid_amp(Q, *se)
    assert len(launches) == -(-len(Q) // 7) and max(launches) == 7
    assert np.allclose(got, ref, rtol=0, atol=1e-13 * np.max(np.abs(ref)))


def test_force_overrides_setting(monkeypatch):
    """FORCE (used by the benchmark): False never, True only with a usable GPU, None the setting."""
    monkeypatch.setattr(pg, "FORCE", False)
    assert pg.use(1e15) is False
    monkeypatch.setattr(pg, "FORCE", True)
    assert pg.use(1.0) is pg.available()[0]


@pytest.mark.skipif(not pg.available()[0], reason="no usable GPU (CuPy)")
@pytest.mark.parametrize("name, params", CASES)
def test_gpu_equals_numpy(name, params, monkeypatch):
    from pysasfit.core import gpu

    F, Qh = _amp(name, params)
    monkeypatch.setattr(gpu, "setting", lambda: "cupy")
    fast = np.asarray(F(Qh))
    _numpy_only(monkeypatch)
    slow = np.asarray(F(Qh))
    assert np.max(np.abs(fast - slow)) <= 1e-12 * np.max(np.abs(slow))
