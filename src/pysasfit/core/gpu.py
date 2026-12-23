"""Shared optional GPU backend (CuPy) for the array-based tools (pyDENSSmulti, SASmorph, the OPO ports, ...).

The tools write their numerics once against an array module ``xp`` (NumPy on the CPU, CuPy on an NVIDIA GPU) and
ask this module which one to use::

    from pysasfit.core import gpu
    ops = gpu.ops(gpu.use_gpu(work=n ** 3 * K))     # NumPy/SciPy or CuPy/cupyx, the same interface
    F = ops.fftn(a, axes=(1, 2, 3))

Whether a GPU is usable is checked once, on first use: CuPy must import, see a CUDA device and pass a self-test
(FFT, Gaussian filter, labelling and a reduction against NumPy/SciPy). Anything else -- no CuPy, no NVIDIA GPU, an
old driver -- leaves the CPU in charge, and :func:`available` says why.

The choice is the setting ``numerics.gpu.backend`` (Preferences, Shared numerics, "Calculation on the GPU"):
``auto`` (the GPU for large arrays, from :data:`AUTO_MIN_WORK` elements on), ``cpu`` or ``cupy`` (always the GPU
when usable). The environment
variable ``PYSASFIT_NO_GPU=1`` switches the GPU off whatever the setting. pyCADsas keeps its own setting
(``cad.compute.backend``) and kernel (:mod:`pysasfit.cad.gpu`).

All calculations are in double precision (float64 / complex128).

Install: ``conda install -c conda-forge cupy`` (brings its own CUDA runtime; needs an NVIDIA GPU and driver).
"""
from __future__ import annotations

import os

import numpy as np

__all__ = ["AUTO_MIN_WORK", "available", "use_gpu", "ops", "Ops", "disable", "setting"]

#: "auto": arrays with at least this many elements per step go to the GPU (smaller ones are faster on the CPU,
#: where the transfer and launch overheads do not apply)
AUTO_MIN_WORK = 64 ** 3

_state = {"checked": False, "cp": None, "info": ""}


def _probe():
    """The cupy module if a CUDA device is usable and the self-test passes, else None (checked once)."""
    if _state["checked"]:
        return _state["cp"]
    _state["checked"] = True
    if os.environ.get("PYSASFIT_NO_GPU"):
        _state["info"] = "switched off (PYSASFIT_NO_GPU)"
        return None
    try:
        import cupy as cp
        if cp.cuda.runtime.getDeviceCount() < 1:
            raise RuntimeError("no CUDA device")
        dev = cp.cuda.Device()
        props = cp.cuda.runtime.getDeviceProperties(dev.id)
        name = props.get("name", b"")
        name = name.decode(errors="replace") if isinstance(name, bytes) else str(name)
        info = f"{name}, {dev.mem_info[1] / 2 ** 30:.1f} GB, CuPy {cp.__version__}"
    except Exception as exc:  # noqa: BLE001 -- no cupy, no driver, no GPU
        _state["info"] = f"CuPy not usable: {type(exc).__name__}: {exc}".strip()
        return None
    problem = _self_test(cp)
    if problem:
        _state["info"] = f"{info}: self-test failed: {problem}"
        return None
    _state["cp"], _state["info"] = cp, info
    return cp


def _self_test(cp):
    """None if FFT, Gaussian filter, label and bincount on the GPU agree with NumPy/SciPy, else what went wrong."""
    try:
        from scipy import ndimage
        rng = np.random.default_rng(5)
        a = rng.random((3, 12, 12, 12))
        g = Ops(cp)
        c = Ops(None)
        F = g.asnumpy(g.ifftn(g.fftn(g.asarray(a), axes=(1, 2, 3)) * 2.0, axes=(1, 2, 3)).real)
        if np.max(np.abs(F - 2 * a)) > 1e-12:
            return "FFT"
        b = g.asnumpy(g.gauss(g.asarray(a[0]), 1.5))
        if np.max(np.abs(b - ndimage.gaussian_filter(a[0], 1.5, mode="wrap"))) > 1e-12:
            return "gaussian_filter"
        m = a[1] > 0.7
        lg, ng = g.label(g.asarray(m))
        lc, nc = c.label(m)
        if int(ng) != int(nc) or not np.array_equal(g.asnumpy(lg) > 0, lc > 0):
            return "label"
        idx = rng.integers(0, 7, 500)
        w = rng.random(500)
        if np.max(np.abs(g.asnumpy(cp.bincount(cp.asarray(idx), weights=cp.asarray(w), minlength=7))
                         - np.bincount(idx, weights=w, minlength=7))) > 1e-12:
            return "bincount"
    except Exception as exc:  # noqa: BLE001
        return f"{type(exc).__name__}: {exc}"
    return None


def available():
    """(usable, description): whether the GPU can be used here, and the GPU or the reason why not."""
    cp = _probe()
    return cp is not None, _state["info"]


def disable(reason):
    """Mark the GPU as not usable for the rest of the session (e.g. after an out-of-memory error)."""
    _state["checked"] = True
    _state["cp"] = None
    _state["info"] = str(reason)


def setting():
    """The ``numerics.gpu.backend`` setting ("auto", "cpu" or "cupy"); "auto" if the settings cannot be read."""
    try:
        from . import settings
        v = str(settings.get("numerics.gpu.backend"))
        return v if v in ("auto", "cpu", "cupy") else "auto"
    except Exception:  # noqa: BLE001
        return "auto"


def use_gpu(work=None, backend=None):
    """Whether a calculation with ``work`` array elements per step should run on the GPU.

    ``backend``: "auto", "cpu" or "cupy" (None: the setting). "cupy" and "auto" need a usable GPU; "auto" also
    ``work >= AUTO_MIN_WORK``."""
    b = backend or setting()
    if b == "cpu":
        return False
    if _probe() is None:
        return False
    return b == "cupy" or work is None or work >= AUTO_MIN_WORK


class Ops:
    """Array module and the few SciPy functions the tools need, for NumPy/SciPy (``cp=None``) or CuPy/cupyx."""

    def __init__(self, cp=None):
        self.gpu = cp is not None
        if self.gpu:
            import cupyx.scipy.fft as cfft
            import cupyx.scipy.ndimage as cnd
            self.xp, self._fft, self._nd, self._kw = cp, cfft, cnd, {}
        else:
            try:
                from scipy import fft as sfft
                kw = {"workers": -1}
            except ImportError:  # pragma: no cover
                sfft, kw = np.fft, {}
            from scipy import ndimage
            self.xp, self._fft, self._nd, self._kw = np, sfft, ndimage, kw

    @property
    def name(self):
        return "cupy" if self.gpu else "numpy"

    def asarray(self, a, dtype=None):
        return self.xp.asarray(a, dtype=dtype)

    def asnumpy(self, a):
        if self.gpu and not isinstance(a, np.ndarray):
            return self.xp.asnumpy(a)
        return np.asarray(a)

    def fftn(self, a, axes=None, s=None):
        return self._fft.fftn(a, s=s, axes=axes, **self._kw)

    def ifftn(self, a, axes=None, s=None):
        return self._fft.ifftn(a, s=s, axes=axes, **self._kw)

    def rfftn(self, a, axes=None, s=None):
        return self._fft.rfftn(a, s=s, axes=axes, **self._kw)

    def irfftn(self, a, s=None, axes=None):
        return self._fft.irfftn(a, s=s, axes=axes, **self._kw)

    def gauss(self, a, sigma, mode="wrap"):
        return self._nd.gaussian_filter(a, sigma, mode=mode)

    def label(self, mask):
        return self._nd.label(mask)


_OPS = {}


def ops(gpu=False):
    """The :class:`Ops` of the CPU (``gpu`` False) or of the GPU (falls back to the CPU if it is not usable)."""
    cp = _probe() if gpu else None
    key = cp is not None
    o = _OPS.get(key)
    if o is None:
        o = _OPS[key] = Ops(cp)
    return o


if __name__ == "__main__":  # pragma: no cover
    ok, info = available()
    print(("GPU usable: " if ok else "GPU not usable: ") + info)
    if ok:
        try:
            from pysasfit.studio.ports import _ports_gpu

            ok2, info2 = _ports_gpu.available()
            print("OPO port kernels (pySASstudio): " + ("compiled, self-test passed" if ok2 else info2))
        except Exception as exc:  # noqa: BLE001
            print(f"OPO port kernels (pySASstudio): {type(exc).__name__}: {exc}")
