"""The CuPy backend of pyCADsas without a GPU: the CUDA kernel text is compiled as C for the CPU and compared with
the numpy reference; the backend switching, batching and launch splitting run against this CPU build. On a computer
with CuPy and a CUDA GPU the last test also runs the real kernel."""
import ctypes
import os
import shutil
import subprocess

import numpy as np
import pytest
import trimesh

from pysasfit.cad import formfactor as ff
from pysasfit.cad import gpu
from pysasfit.cad.polyhedron import Polyhedron

CC = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")


def _bodies():
    box = trimesh.creation.box(extents=[10.0, 6.0, 4.0])
    ico = trimesh.creation.icosphere(subdivisions=2, radius=8.0)
    ico.apply_scale([1.0, 0.6, 1.4])
    cyl = trimesh.creation.cylinder(radius=5.0, height=12.0, sections=24)
    ring = trimesh.creation.annulus(r_min=3.0, r_max=6.0, height=2.0, sections=20)
    return [Polyhedron.from_mesh(m.vertices, m.faces) for m in (box, ico, cyl, ring)]


def _qvectors(P, rng):
    q = rng.normal(size=(400, 3)) * rng.uniform(0.0, 3.0, size=(400, 1))
    special = [np.zeros(3), [1e-6, 0, 0], [0, 0, 0.7], [0.3, 0, 0], [0, 2.0, 0], [1e-5, 2e-5, -1e-5]]
    special += [P.gn[k] * 0.9 for k in range(min(5, P.n_faces))]   # q along face normals: q_par = 0
    return np.vstack([q, special])


@pytest.fixture(scope="module")
def cpu_kernel(tmp_path_factory):
    """ff_one of the CUDA source, built with the C compiler; returns f(P, q, precision) -> complex F."""
    if CC is None:
        pytest.skip("no C compiler")
    d = tmp_path_factory.mktemp("kernel")
    libs = {}
    for prec in ("double", "single"):
        defs = "".join(f"#define {a} {b}\n" for a, b in gpu.kernel_defines(prec).items())
        # tgmath: sin(float) is sinf, as in CUDA
        src = ("#include <tgmath.h>\n#define DEVICE static\n" + defs + gpu.KERNEL_SOURCE + r"""
void run(int nq, const double* q, const double* gn, const double* gc, const double* gA, const double* gJ,
         const double* gR, const int* goff, int G, const double* er, const double* ev, double volume,
         const double* Q, double rmax, double* out)
{ for (int i = 0; i < nq; i++) ff_one(i, q, gn, gc, gA, gJ, gR, goff, G, er, ev, volume, Q, rmax, out); }
""")
        c = d / f"k_{prec}.c"
        c.write_text(src)
        so = d / f"k_{prec}.so"
        subprocess.run([CC, "-O2", "-ffp-contract=off", "-shared", "-fPIC", "-Wall", "-Werror", "-o", str(so),
                        str(c), "-lm"], check=True, capture_output=True)
        libs[prec] = ctypes.CDLL(str(so))

    def f(P, q, precision="double"):
        dp = ctypes.POINTER(ctypes.c_double)
        a = lambda x: np.ascontiguousarray(x, np.float64).ravel()  # noqa: E731
        arrs = [a(q), a(P.gn), a(P.gc), a(P.gA), a(P.gJ), a(P.gR)]
        goff = np.ascontiguousarray(P.goff, np.int32)
        em, ev, Q = a(gpu.edge_mid_relative(P)), a(P.ev), a(P.Q)
        out = np.empty(2 * len(q))
        p = lambda x: x.ctypes.data_as(dp)  # noqa: E731
        libs[precision].run(ctypes.c_int(len(q)), *[p(x) for x in arrs],
                            goff.ctypes.data_as(ctypes.POINTER(ctypes.c_int)), ctypes.c_int(P.n_faces),
                            p(em), p(ev), ctypes.c_double(P.volume), p(Q), ctypes.c_double(P.rmax), p(out))
        return out[0::2] + 1j * out[1::2]
    return f


def test_kernel_equals_numpy(cpu_kernel):
    rng = np.random.default_rng(1)
    for P in _bodies():
        q = _qvectors(P, rng)
        ref = ff._amplitude_numpy(P, q)
        got = cpu_kernel(P, q)
        np.testing.assert_allclose(got, ref, rtol=1e-9, atol=1e-9 * P.volume)


def test_kernel_single_precision_is_close(cpu_kernel):
    rng = np.random.default_rng(2)
    for P in _bodies():
        q = _qvectors(P, rng)
        I_ref = np.abs(ff._amplitude_numpy(P, q)) ** 2
        I = np.abs(cpu_kernel(P, q, "single")) ** 2
        assert np.max(np.abs(I - I_ref)) / I_ref.max() < 2e-5


@pytest.fixture
def fake_gpu(monkeypatch, cpu_kernel):
    """The backend machinery with the CPU build of the kernel standing in for the GPU; counts the launches."""
    calls = []

    def amp(P, q, precision="double", block=128):
        q = np.atleast_2d(q)
        chunk = int(max(block, min(len(q), gpu.LAUNCH_WORK // max(P.n_edges, 1))))
        chunk = max(block, (chunk // block) * block)
        parts = []
        for s in range(0, len(q), chunk):
            calls.append(len(q[s:s + chunk]))
            parts.append(cpu_kernel(P, q[s:s + chunk], precision))
        return np.concatenate(parts)

    monkeypatch.setattr(gpu, "available", lambda: (True, "CPU build of the kernel (test)"))
    monkeypatch.setattr(gpu, "amplitude", amp)
    yield calls
    ff.set_backend("cpu")


def test_backend_switch_2d_and_model(fake_gpu):
    import pysasfit.cad as pc
    P = _bodies()[2]
    g = np.linspace(-1.5, 1.5, 41)
    qx, qy = np.meshgrid(g, g)
    R = ff.rotation_matrix(10, 40, 0)
    ff.set_backend("cpu")
    ref = ff.intensity_2d(P, qx, qy, rotation=R)
    ff.set_backend("cupy")
    assert ff.get_backend() == ("cupy", "double")
    got = ff.intensity_2d(P, qx, qy, rotation=R)
    assert fake_gpu, "the GPU path was not used"
    np.testing.assert_allclose(got, ref, rtol=1e-8, atol=1e-12 * ref.max())
    # a model of two bodies with their own SLDs goes through the same path
    a, b = (trimesh.creation.box(extents=[8, 8, 8]), trimesh.creation.icosphere(subdivisions=1, radius=3))
    b.apply_translation([12, 0, 0])
    V = np.vstack([a.vertices, b.vertices])
    T = np.vstack([a.faces, b.faces + len(a.vertices)])
    M = pc.Model.from_mesh(V, T, body_ids=np.r_[np.zeros(len(a.faces), int), np.ones(len(b.faces), int)])
    M.set_sld([2.0, -1.0])
    q = np.stack([qx.ravel(), qy.ravel(), 0 * qx.ravel()], 1)
    ff.set_backend("cupy")
    Fg = ff.amplitude(M, q)
    ff.set_backend("cpu")
    np.testing.assert_allclose(Fg, ff.amplitude(M, q), rtol=1e-8, atol=1e-10)


def test_auto_keeps_small_calculations_on_the_cpu(fake_gpu):
    P = _bodies()[0]
    ff.set_backend("auto")
    ff.amplitude(P, np.ones((10, 3)))
    assert not fake_gpu
    ff.amplitude(P, np.ones((ff.GPU_MIN_Q, 3)) * 0.3)
    assert fake_gpu


def test_powder_average_batched_equals_cpu(fake_gpu):
    P = _bodies()[1]
    q = np.linspace(0.01, 2.0, 25)
    ff.set_backend("cpu")
    ref = ff.powder_average(P, q)
    ff.set_backend("cupy")
    seen = []
    got = ff.powder_average(P, q, progress=lambda i, n: seen.append(i))
    np.testing.assert_allclose(got, ref, rtol=1e-9)
    assert seen and seen[0] == 0 and len(fake_gpu) < len(q)       # several |q| per launch


def test_launches_are_split(fake_gpu, monkeypatch):
    monkeypatch.setattr(gpu, "LAUNCH_WORK", 128 * 50)
    P = _bodies()[1]                                                # many edges: one block per launch
    ff.set_backend("cupy")
    q = np.random.default_rng(3).normal(size=(1000, 3))
    got = ff.amplitude(P, q)
    assert len(fake_gpu) == int(np.ceil(1000 / 128))
    np.testing.assert_allclose(got, ff._amplitude_numpy(P, q), rtol=1e-9, atol=1e-9 * P.volume)


def test_unknown_or_missing_backend(monkeypatch):
    with pytest.raises(ValueError):
        ff.set_backend("opencl")
    monkeypatch.setattr(gpu, "available", lambda: (False, "CuPy not usable: test"))
    with pytest.raises(RuntimeError, match="not usable"):
        ff.set_backend("cupy")
    ff.set_backend("auto")                       # falls back to the CPU silently
    try:
        P = _bodies()[0]
        np.testing.assert_allclose(ff.amplitude(P, np.full((5000, 3), 0.2)), ff.amplitude(P, np.full((5000, 3), 0.2),
                                                                                         use_numba=False))
        assert "GPU not usable" in ff.backend_info()
    finally:
        ff.set_backend("cpu")


@pytest.mark.skipif(not gpu.available()[0], reason="no CuPy / CUDA GPU here")
def test_real_gpu_equals_numpy():                   # pragma: no cover
    rng = np.random.default_rng(4)
    for P in _bodies():
        q = _qvectors(P, rng)
        np.testing.assert_allclose(gpu.amplitude(P, q), ff._amplitude_numpy(P, q), rtol=1e-9, atol=1e-9 * P.volume)


def _nvrtc():
    try:
        from cupy_backends.cuda.libs import nvrtc
        nvrtc.getVersion()
        return nvrtc
    except Exception:
        return None


@pytest.mark.skipif(_nvrtc() is None, reason="NVRTC (CuPy) not installed")
@pytest.mark.parametrize("precision", ["double", "single"])
def test_kernel_compiles_with_nvrtc(precision):
    """The CUDA compiler accepts the kernel (needs only CuPy's NVRTC, no GPU)."""
    nvrtc = _nvrtc()
    opts = [f"-D{a}={b}" for a, b in gpu.kernel_defines(precision).items()] + ["-arch=compute_60"]
    prog = nvrtc.createProgram(gpu.KERNEL_SOURCE, "ff.cu", [], [])
    nvrtc.compileProgram(prog, opts)
    ptx = nvrtc.getPTX(prog)
    ptx = ptx.decode() if isinstance(ptx, bytes) else ptx
    assert "ff_amp" in ptx
    assert ("f32" in ptx) == (precision == "single")


# ---- automatic use of the GPU -------------------------------------------------------------------------------------
def test_default_backend_is_auto():
    try:
        ff.set_backend()
        assert ff.get_backend()[0] == "auto"
    finally:
        ff.set_backend("cpu")


def test_self_test_accepts_the_kernel_and_rejects_wrong_results(cpu_kernel):
    assert gpu.self_test(lambda P, q: cpu_kernel(P, q, "double")) is None
    assert "deviation" in gpu.self_test(lambda P, q: ff._amplitude_numpy(P, q) * (1 + 1e-6))
    assert gpu.self_test(lambda P, q: ff._amplitude_numpy(P, q) * np.nan) is not None

    def broken(P, q):
        raise RuntimeError("CUDA_ERROR_UNSUPPORTED_PTX_VERSION")
    assert "UNSUPPORTED_PTX" in gpu.self_test(broken)


def test_auto_falls_back_to_the_cpu_when_the_gpu_fails(monkeypatch):
    def boom(P, q, precision="double", block=128):
        raise RuntimeError("out of memory (test)")
    monkeypatch.setattr(gpu, "available", lambda: (True, "pretend GPU (test)"))
    monkeypatch.setattr(gpu, "amplitude", boom)
    for key in ("checked", "cp", "info"):
        monkeypatch.setitem(gpu._state, key, gpu._state[key])
    P = _bodies()[0]
    q = np.full((ff.GPU_MIN_Q, 3), 0.2)
    try:
        ff.set_backend("cupy")
        with pytest.raises(RuntimeError, match="out of memory"):
            ff.amplitude(P, q)                                    # 'GPU' insists
        ff.set_backend("auto")
        with pytest.warns(RuntimeWarning, match="GPU calculation failed"):
            got = ff.amplitude(P, q)
        np.testing.assert_allclose(got, ff.amplitude(P, q, use_numba=False), rtol=1e-12)
        assert gpu._state["cp"] is None and "out of memory" in gpu._state["info"]
    finally:
        ff.set_backend("cpu")
