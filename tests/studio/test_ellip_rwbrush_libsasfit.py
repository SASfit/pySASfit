"""libsasfit ELL+Chains(RW), _Rc, _Nagg (sasfit_ff/ellip_rwbrush, fixed 2026-12-23: spheroid surface with epsilon^2 and
ae/sin(ae); 4.0/3.0 instead of the integer 4/3 in _Nagg) equal the plugin spherical_ellipsoidal_micelles (port).
Since the same day they keep their intermediate values in a local copy of the parameters (p[10..15] of the caller
were overwritten) and pass errors on."""

from __future__ import annotations

import ctypes
import importlib.util
import os

import numpy as np
import pytest

from pysasfit.studio.ports import get
from pysasfit.studio.ports.check import sample_parameters

HERE = os.path.dirname(os.path.abspath(__file__))


class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_ellip", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_ellip")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _c(lib, name, q, p):
    f = getattr(lib, name)  # renamed in port_reference (the plugin defines the libsasfit names as well)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]
    out = []
    for x in q:
        s = _Param()
        s.p[: len(p)] = [float(v) for v in p]
        out.append(f(float(x), ctypes.byref(s)))
        assert not s.errStatus, s.errStr.decode()
    return np.array(out)


@pytest.mark.parametrize("lib_name,port_name", [("libsasfit_ff_ellip_rwbrush", "ff_ell_chains_rw_"),
                                                ("libsasfit_ff_ellip_rwbrush_rc", "ff_ell_chains_rw__rc"),
                                                ("libsasfit_ff_ellip_rwbrush_nagg", "ff_ell_chains_rw__nagg")])
def test_libsasfit_equals_plugin(portref, lib_name, port_name):
    spec = get(port_name)
    q = np.geomspace(1e-2, 3.0, 20)  # the plain Debye function of libsasfit cancels below q Rg ~ 1e-3
    for p in sample_parameters(spec, 5, seed=7):
        np.testing.assert_allclose(_c(portref, lib_name, q, p), spec(q, p), rtol=1e-8)


@pytest.mark.parametrize("lib_name", ["libsasfit_ff_ellip_rwbrush", "libsasfit_ff_ellip_rwbrush_rc",
                                      "libsasfit_ff_ellip_rwbrush_nagg"])
def test_caller_parameters_unchanged(portref, lib_name):
    f = getattr(portref, lib_name)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]
    s = _Param()
    p = [50.0, 0.05 if lib_name.endswith("brush") else 200.0, 500.0, 1.0, 1.0, 0.0, 0.1, 3.0, 1.0, 1.5]
    if lib_name.endswith("nagg"):
        p[0] = 100.0
    s.p[:10] = p
    s.p[10:16] = [-7.0] * 6
    assert f(0.1, ctypes.byref(s)) > 0.0
    assert not s.errStatus
    assert list(s.p[:10]) == p and list(s.p[10:16]) == [-7.0] * 6


def test_errors_reach_the_caller(portref):
    f = portref.libsasfit_ff_ellip_rwbrush_rc
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]
    s = _Param()
    s.p[:10] = [50.0, -5.0, 500.0, 1.0, 1.0, 0.0, 0.1, 3.0, 1.0, 1.5]  # V_core < 0, checked after the copy
    assert f(0.1, ctypes.byref(s)) == 0.0
    assert s.errStatus and b"V_core" in s.errStr
