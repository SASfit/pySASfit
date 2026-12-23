"""Thin spheroidal shells (thin_objects: ellsh_sd_homoxs, ellsh_sd_bilayergauss, sq P'(q) thin ellipsoidal shell;
libsasfit: EllSh+SD+homoXS, EllSh+SD+homoXS(S)): since 2026-12-23 the amplitude is the thin limit of the shell between
(R, R, εR) and (R+t, R+t, εR+t) of ff_ellipsoidal_shell_0 (before: S j0(q r(α)) with a wrong surface S)."""

from __future__ import annotations

import ctypes
import importlib.util
import math
import os

import numpy as np
import pytest

from pysasfit.studio.ports import get
from pysasfit.studio.ports import thin_objects as T

HERE = os.path.dirname(os.path.abspath(__file__))
R = 20.0


@pytest.mark.parametrize("eps", [0.3, 0.5, 2.0, 4.0])
def test_thin_limit_of_ellipsoidal_shell_0(eps):
    t = 2e-3  # t/R = 1e-4: agreement to O(t/R)
    q = np.array([1e-4, 0.03, 0.1, 0.17, 0.25, 0.4, 0.8, 1.5])
    shell = get("ff_ellipsoidal_shell_0")(q, [eps * R, R, 0, t, 0, 0.0, 1.0, 0.0, 0.0, 0.0])
    thin = get("ff_ellsh_sd_homoxs")(q, [t, 0, R, 0, eps, 0, 1.0, 0.0])
    np.testing.assert_allclose(thin, shell, rtol=2e-3)


@pytest.mark.parametrize("eps,sigma", [(0.5, 0.0), (2.0, 0.2), (1.0, 0.1)])
def test_forward_scattering(eps, sigma):
    p0 = T.thin_ellipsoidal_shell_pprime(np.array([0.0]), R, eps, sigma)[0]
    assert p0 == pytest.approx((4 * math.pi / 3 * (1 + 2 * eps)) ** 2 * R**4 * math.exp(8 * sigma**2), rel=1e-12)


def test_sphere_is_thin_spherical_shell():
    q = np.geomspace(1e-3, 2.0, 30)
    np.testing.assert_allclose(T.thin_ellipsoidal_shell_pprime(q, R, 1.0, 0.0),
                               (4 * math.pi * R * R * np.sinc(q * R / math.pi)) ** 2, rtol=1e-13)  # fmt: skip


def test_amplitude_series_is_continuous():
    for eps in (0.4, 2.5):
        for al in (0.2, 1.0, 1.4):
            a = T.thin_ellipsoidal_shell_amp(np.array([0.1 * (1 - 1e-12)]), eps, al)[0]
            b = T.thin_ellipsoidal_shell_amp(np.array([0.1 * (1 + 1e-12)]), eps, al)[0]
            assert a == pytest.approx(b, rel=1e-13)


def test_volume_is_that_of_the_thin_ellipsoidal_shell():
    p = np.array([0.5, 0.0, R, 0.0, 0.7, 0.0, 1.0, 0.0])
    v_shell = 4 * math.pi / 3 * ((0.7 * R + 0.5) * (R + 0.5) ** 2 - 0.7 * R * R * R)
    assert T.ellsh_volume(np.array([0.5]), p, 0)[0] == pytest.approx(v_shell, rel=0.05)  # O(t/R)
    assert T.ellsh_volume(np.array([0.5]), p, 0)[0] == pytest.approx(4 * math.pi / 3 * (1 + 1.4) * R * R * 0.5, rel=1e-14)


def test_spheroid_surface():
    from scipy import integrate

    for eps in (0.2, 0.5, 0.9, 1.1, 2.0, 5.0):
        num = 2 * math.pi * integrate.quad(lambda th, e=eps: R * math.sin(th) * math.hypot(R * math.cos(th), e * R * math.sin(th)),
                                           0, math.pi, epsabs=0, epsrel=1e-13)[0]  # fmt: skip
        assert float(T._ell_surface(R, eps)) == pytest.approx(num, rel=1e-12)


# ---------------------------------------------------------------------------------------------- C references
class _Param(ctypes.Structure):
    _fields_ = [("p", ctypes.c_double * 50), ("errStatus", ctypes.c_int), ("errStr", ctypes.c_char * 256),
                ("kernelSelector", ctypes.c_int)]


@pytest.fixture(scope="module")
def portref(tmp_path_factory):
    spec = importlib.util.spec_from_file_location("port_reference_build_thinell", os.path.join(HERE, "port_reference", "build.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    lib = mod.build(str(tmp_path_factory.mktemp("portref_thinell")))
    if lib is None:
        pytest.skip("no C compiler or GSL for the C reference of the ports")
    return ctypes.CDLL(lib)


def _c(lib, name, q, p):
    f = getattr(lib, "sasfit_" + name)
    f.restype = ctypes.c_double
    f.argtypes = [ctypes.c_double, ctypes.POINTER(_Param)]
    out = []
    for x in q:
        s = _Param()
        s.p[: len(p)] = [float(v) for v in p]
        out.append(f(float(x), ctypes.byref(s)))
        assert not s.errStatus, s.errStr.decode()
    return np.array(out)


_Q = np.concatenate([[1e-4], np.geomspace(1e-3, 2.0, 25)])


@pytest.mark.parametrize("eps", [0.5, 1.0, 2.0])
def test_libsasfit_and_plugin_equal_the_port(portref, eps):
    y = get("ff_ellsh_sd_homoxs")(_Q, [3.0, 0.0, R, 0.0, eps, 0.0, 1.5, 0.2])
    np.testing.assert_allclose(_c(portref, "ff_ellsh_sd_homoxs", _Q, [3.0, 0.0, R, 0.0, eps, 0.0, 1.5, 0.2]), y, rtol=1e-12)
    np.testing.assert_allclose(_c(portref, "ff_ThinEllShell_homogenousXS", _Q, [3.0, 0.0, R, 0.0, eps, 1.3]), y, rtol=1e-12)
    sq = get("sq_p__q___thin_ellipsoidal_shell")(_Q, [R, eps, 0.0])
    np.testing.assert_allclose(_c(portref, "sq_p__q___thin_ellipsoidal_shell", _Q, [R, eps, 0.0]), sq, rtol=1e-12)


@pytest.mark.parametrize("eps", [0.5, 2.0])
def test_libsasfit_surface_variant(portref, eps):
    """EllSh+SD+homoXS(S) with S0 = surface of the spheroid (R0, R0, ε R0) = EllSh+SD+homoXS(R0) (σ = 0 gave 0)."""
    S0 = float(T._ell_surface(R, eps))
    a = _c(portref, "ff_ThinEllShell_S_homogenousXS", _Q, [3.0, 0.0, S0, 0.0, eps, 1.3])
    b = _c(portref, "ff_ThinEllShell_homogenousXS", _Q, [3.0, 0.0, R, 0.0, eps, 1.3])
    np.testing.assert_allclose(a, b, rtol=1e-12)
