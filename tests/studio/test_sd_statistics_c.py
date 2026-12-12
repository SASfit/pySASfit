"""The statistics function ``_v(u, param, dist)`` of every SASfit size distribution (C, 2026-12-12) against the
Python ports, for all selectors 0 ... 10 (sasfit_sd_stats.h: TYPE, QUANTILE, QUANTILE_DENS, N p, N F, MODE, MEAN,
VARIANCE, MEDIAN, Bowley skewness, Moors kurtosis).

Tolerances: 1e-9 relative for the exact selectors; the mode (maximum of a flat function) to 1e-6 relative or
1e-9 absolute; mean and variance of heavy-tailed distributions (moments close to the order where they cease to
exist) to 1e-5; the skew normal to the accuracy of the Owen T function of the C plugin (~1e-7, quantile-based
measures ~1e-4)."""

from __future__ import annotations

import ctypes
import importlib.util
import os

import numpy as np
import pytest

from pysasfit.studio.ports import distributions as D
from pysasfit.studio.ports import get, sample_parameters
from pysasfit.studio.ports import sdists as S

HERE = os.path.dirname(os.path.abspath(__file__))
SD = [s["name"] for s in S.SPECS + D.SPECS if s["name"].startswith("sd_")]
# skew normal: Owen T of the C plugin (~1e-8 absolute); bounded generalised Johnson (_b): the mass is piled
# against l and u, the density far in the tails loses digits in both implementations
LOOSE = {"sd_skew_normal": 1e-4, "sd_g_n_pdf_b": 1e-5, "sd_g_l_pdf_b": 1e-5, "sd_g_c_pdf_b": 1e-5}
LOOSE_SHAPE = {"sd_skew_normal": 5e-4}  # Bowley / Moors from differences of quantiles
HEAVY = {"sd_g_l_pdf", "sd_g_l_pdf_s", "sd_g_n_pdf_s", "sd_wgb2", "sd_g_c_pdf_b", "sd_g_l_pdf_b"}


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]  # fmt: skip


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_sdv", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_sdv")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _cv(lib, name):
    f = getattr(lib, "sasfit_" + name + "_v")
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param), ctypes.c_int]

    def call(u, p, d):
        s = _Param()
        s.p[: len(p)] = [float(v) for v in p[:50]]
        return f(float(u), ctypes.byref(s), int(d))

    return call


def _close(a, b, rtol, atol=0.0):
    if not (np.isfinite(a) or np.isfinite(b)):
        return True
    return abs(a - b) <= rtol * max(abs(a), abs(b)) + atol


@pytest.mark.parametrize("name", SD)
def test_v_all_selectors_against_python(portref, name):
    spec = get(name)
    c = _cv(portref, name)
    base = LOOSE.get(name, 1e-9)
    for p in sample_parameters(spec, 3, seed=21):
        def py(u, d, p=p):
            return float(np.atleast_1d(spec.volume(np.array([u], float), p, d))[0])

        assert c(0, p, 0) == py(0, 0), name
        for y in (0.07, 0.3, 0.5, 0.82, 0.995):
            assert _close(c(y, p, 1), py(y, 1), base), (name, "Q", y)
            assert _close(c(y, p, 2), py(y, 2), max(base, 1e-8)), (name, "q", y)
            x = py(y, 1)
            assert _close(c(x, p, 3), py(x, 3), max(base, 1e-8)), (name, "N p", y)
            assert _close(c(x, p, 4), py(x, 4), base, 1e-14), (name, "N F", y)
        assert _close(c(0, p, 5), py(0, 5), max(base, 1e-6), 1e-9), (name, "mode")
        mt = 2e-5 if name in HEAVY else max(base, 1e-8)
        assert _close(c(0, p, 6), py(0, 6), mt), (name, "mean")
        assert _close(c(0, p, 7), py(0, 7), max(mt, 1e-7)), (name, "variance")
        for d in (8, 9, 10):
            assert _close(c(0, p, d), py(0, d), LOOSE_SHAPE.get(name, 1e-8), 1e-12), (name, d)
