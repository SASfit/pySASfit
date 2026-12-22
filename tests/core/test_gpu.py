"""Shared GPU layer (2026-12-22): CPU operations, the decision rule, and the array-module code paths of
pyDENSSmulti and SASmorph run with NumPy standing in for CuPy (same results as the CPU code)."""
import numpy as np
import pytest

from pysasfit.core import gpu


def test_cpu_ops_match_scipy():
    from scipy import fft, ndimage

    o = gpu.ops(False)
    assert o.name == "numpy" and not o.gpu
    a = np.random.default_rng(1).random((2, 8, 8, 8))
    assert np.allclose(o.fftn(a, axes=(1, 2, 3)), fft.fftn(a, axes=(1, 2, 3)))
    assert np.allclose(o.irfftn(o.rfftn(a[0]), s=a[0].shape), a[0])
    assert np.allclose(o.gauss(a[0], 1.2), ndimage.gaussian_filter(a[0], 1.2, mode="wrap"))
    assert o.label(a[0] > 0.8)[1] == ndimage.label(a[0] > 0.8)[1]


def test_use_gpu_rules(monkeypatch):
    monkeypatch.setattr(gpu, "_probe", lambda: None)            # no GPU
    assert not gpu.use_gpu(10 ** 9, "cupy")
    monkeypatch.setattr(gpu, "_probe", lambda: object())        # a usable GPU
    assert not gpu.use_gpu(10 ** 9, "cpu")
    assert gpu.use_gpu(10, "cupy")
    assert not gpu.use_gpu(gpu.AUTO_MIN_WORK - 1, "auto")
    assert gpu.use_gpu(gpu.AUTO_MIN_WORK, "auto")


def test_available_reports_reason():
    ok, info = gpu.available()
    assert isinstance(ok, bool) and isinstance(info, str) and info


@pytest.fixture
def fake_gpu(monkeypatch):
    """NumPy in the role of CuPy: the GPU branches of the tools run and must give the CPU result."""
    fake = gpu.Ops(None)
    fake.gpu = True
    cpu = gpu.ops(False)
    monkeypatch.setattr(gpu, "ops", lambda on_gpu=False: fake if on_gpu else cpu)
    monkeypatch.setattr(gpu, "use_gpu", lambda work=None, backend=None: True)
    return fake


def test_densitymulti_gpu_branch_equals_cpu(fake_gpu, monkeypatch):
    from pysasfit.densitymulti import core as dm

    comps, cons = dm.core_shell_curves()
    for scheme in ("components", "average"):
        s = dm.Settings(max_steps=120, min_steps=120, seed=4, scheme=scheme, shrinkwrap_start=20,
                        connectivity_step=60, recentre_until=100)
        a = dm.reconstruct(comps, cons, s)
        monkeypatch.setattr(gpu, "use_gpu", lambda work=None, backend=None: False)
        monkeypatch.setattr(dm, "HAVE_NUMBA", False)
        b = dm.reconstruct(comps, cons, s)
        monkeypatch.setattr(gpu, "use_gpu", lambda work=None, backend=None: True)
        assert np.allclose(a.phi, b.phi, rtol=0, atol=1e-12)
        assert np.allclose(a.chi2, b.chi2, rtol=1e-12)


def test_morph_gpu_branch_equals_cpu(fake_gpu, monkeypatch):
    from pysasfit.morph import grf, scattering, sesans

    r = np.linspace(0, 400, 800)
    g = np.exp(-r / 40)
    f1, _ = grf.field_fft(r, g, 32, 4.0, rng=3)
    q1, I1, _ = scattering.voxel_intensity(f1 > 0.2, 4.0)
    r1, C1 = sesans.voxel_correlation(f1, 4.0)
    monkeypatch.setattr(gpu, "use_gpu", lambda work=None, backend=None: False)
    f2, _ = grf.field_fft(r, g, 32, 4.0, rng=3)
    q2, I2, _ = scattering.voxel_intensity(f2 > 0.2, 4.0)
    r2, C2 = sesans.voxel_correlation(f2, 4.0)
    assert np.array_equal(f1, f2)
    assert np.allclose(I1, I2) and np.allclose(C1, C2)
