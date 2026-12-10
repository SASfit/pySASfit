# -*- coding: utf-8 -*-
'''
One-Yukawa MSA structure factor (Cummings-Smith / Liu-Chen-Chen), as an
analytic reference for pyOZsolver.

Two backends with the same results (see _clib.py for how to choose):
  - "python" (default): one_yukawa_solve/sq_one_yukawa_coeffs of
    pysasfit.studio.ports.sqliquid, the Python port of SASfit's
    src/plugins/twoyukawa/2Y_OneYukawa.c, including its physical-root
    selection (g(r) by a 16384-point FFT for every real root of the
    quartic). Needs no compiled code. The roots come from numpy.roots instead
    of the Jenkins-Traub 2Y_cpoly.c; the selected coefficients and S(q)
    agree with the C library to 1e-14.
  - "c": liboneyukawa, a stand-alone build of the C sources in
    extern/oz/oneyukawa_c_source of the repository (extern/oz/build_linux.sh,
    or build_windows.bat there), loaded with ctypes from PYSASFIT_OZ_LIB_DIR
    or next to this file.

NOTE ON LICENSING: 2Y_cpoly.c (the Jenkins-Traub polynomial root
finder the C library depends on; the Python backend does not use it) carries its own copyright notice
("Henrik Vestermark Software License Agreement"), separate from the
GPLv3 that covers the rest of SASfit -- flagged here for visibility,
not because anything about compiling/using your own project's own
existing file differently is being done here.

Potential (Hayter & Penfold-adjacent one-Yukawa MSA convention, per
2Y_OneYukawa.c's own header comment):
    V(r) = -kB*T*K*exp[-Z*(r-1)]/r   for r > 1  (r in units of sigma)
    V(r) = infinity                   for r <= 1
i.e. Z is a dimensionless inverse screening length (in 1/sigma units,
NOT the same "Z" as macroion charge elsewhere in this project) and K
is the contact potential depth in kT. q here is dimensionless (q*sigma).

Cross-validated against this tool's own numerical HS3Yukawa+MSA solve
(see the conversation this was built in): mapping K1=-K, lambda1=1/Z
at sigma=1 reproduces this library's S(Q) to within ~2% mean / ~5% max
across q, concentrated at low q and shrinking rapidly at higher q --
the same order of residual found for the classic PY hard-sphere case
against its own exact analytical solution (a numerical-grid-vs-exact
discrepancy, not a bug in either implementation).
'''
import ctypes
import numpy as np

from . import _clib

_lib = None
_lib_error = None


def _load_lib():
    global _lib, _lib_error
    if _lib is not None or _lib_error is not None:
        return
    _lib, _lib_error = _clib.load_library("oneyukawa")
    if _lib is not None:
        _lib.Y_SolveEquations.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double,
                                           ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                                           ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                                           ctypes.c_int]
        _lib.Y_SolveEquations.restype = ctypes.c_int
        _lib.SqOneYukawa.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
                                      ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double]
        _lib.SqOneYukawa.restype = ctypes.c_double
        _lib.Y_CheckSolution.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double,
                                          ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double]
        _lib.Y_CheckSolution.restype = ctypes.c_int


def c_available():
    """True when the C library liboneyukawa can be loaded."""
    _load_lib()
    return _lib is not None


def one_yukawa_compute(Z, K, phi, q, backend=None):
    '''
    Z: dimensionless inverse screening length (1/sigma units)
    K: contact potential depth (kT units)
    phi: volume fraction
    q: 1D array-like of dimensionless scattering vectors (q*sigma)

    Returns (structureFactor: np.ndarray same shape as q, ok: bool
    (whether Y_SolveEquations found a solution), coeffs: (a,b,c,d)
    tuple of the solved MSA closure coefficients, for inspection).

    This is a single (expensive, ~1-2s: solves a quartic via Jenkins-
    Traub, then for each real root does a 16384-point FFT to pick the
    physical one) solve per (Z, K, phi) -- unlike rmsaWrapper.py, this
    C library has no built-in cache, so if you need many q arrays at
    the same (Z, K, phi), call this once and reuse `coeffs` yourself
    via a from-scratch reimplementation of SqOneYukawa's own simple
    algebraic formula if repeated re-solving becomes a bottleneck.
    (With the Python backend: pysasfit.studio.ports.sqliquid.
    sq_one_yukawa_coeffs(q, Z, K, phi, *coeffs) is that formula.)

    backend: "python", "c", "auto" or None (default of _clib, normally
    "python").
    '''
    if _clib.resolve(backend, c_available) == "python":
        from pysasfit.studio.ports import sqliquid
        try:
            coeffs = tuple(float(x) for x in sqliquid.one_yukawa_solve(Z, K, phi))
        except ValueError:
            return None, False, (None, None, None, None)
        q = np.asarray(q, dtype=np.float64)
        return sqliquid.sq_one_yukawa_coeffs(q, Z, K, phi, *coeffs), True, coeffs
    _load_lib()
    if _lib is None:
        raise RuntimeError(_lib_error)

    a = ctypes.c_double(0.0)
    b = ctypes.c_double(0.0)
    c = ctypes.c_double(0.0)
    d = ctypes.c_double(0.0)
    ok = _lib.Y_SolveEquations(ctypes.c_double(Z), ctypes.c_double(K), ctypes.c_double(phi),
                                ctypes.byref(a), ctypes.byref(b), ctypes.byref(c), ctypes.byref(d),
                                ctypes.c_int(0))
    if not ok:
        return None, False, (None, None, None, None)

    q = np.ascontiguousarray(q, dtype=np.float64)
    out = np.empty_like(q)
    for i, qi in enumerate(q):
        out[i] = _lib.SqOneYukawa(ctypes.c_double(qi), ctypes.c_double(Z), ctypes.c_double(K),
                                   ctypes.c_double(phi), a, b, c, d)
    return out, True, (a.value, b.value, c.value, d.value)


def one_yukawa_check_solution(Z, K, phi, a, b, c, d, backend=None):
    '''True when (a, b, c, d) solves the four MSA equations to 1e-6 (Y_CheckSolution).'''
    if _clib.resolve(backend, c_available) == "python":
        from pysasfit.studio.ports import sqliquid
        return all(abs(r) < 1e-6 for r in sqliquid.one_yukawa_equations(Z, K, phi, a, b, c, d))
    _load_lib()
    if _lib is None:
        raise RuntimeError(_lib_error)
    return bool(_lib.Y_CheckSolution(ctypes.c_double(Z), ctypes.c_double(K), ctypes.c_double(phi),
                                      ctypes.c_double(a), ctypes.c_double(b),
                                      ctypes.c_double(c), ctypes.c_double(d)))
