# -*- coding: utf-8 -*-
'''
Nonlinear ORPA (optimized random phase approximation) for the square-well
fluid, as an analytic reference for pyOZsolver.

Two backends with the same results (see _clib.py for how to choose):
  - "python" (default): orpa_solve/orpa_sq of pysasfit.studio.ports.sqliquid,
    the Python port of SASfit's
    src/plugins/hs_plus_shoulder_or_well/sasfit_sq_squarewell_nonlinear_orpa.c
    (MINPACK hybr instead of GSL hybrids). Needs no compiled code; agrees with
    the C library to 1e-11.
  - "c": liborpa, a stand-alone build of extern/oz/orpa_c_source of the
    repository (extern/oz/build_linux.sh, or build_windows.bat there; needs
    GSL), loaded with ctypes from PYSASFIT_OZ_LIB_DIR or next to this file.

Theory: Pini, Parola & Reatto, "A simple approximation for fluids
with narrow attractive potentials," Molecular Physics 100, 1507
(2002); arXiv:cond-mat/0109311. Solves the paper's self-consistency
condition via a projected polynomial correction and GSL's derivative-
free multiroot solver (MINPACK in the port), with continuation in the well depth for
robustness -- a genuinely different theory from RFA (below) or the
Sharma-Sharma first-order perturbative square-well formula already in
oZsolver.py, giving an independent third square-well benchmark.

IMPORTANT (per the original header's own documented validation): a
converged solve does not guarantee a PHYSICAL one -- always check
S(Q)>=0 on the result. The paper's own abstract states no solution
exists inside the liquid-vapor coexistence region, and the original
header notes this solver's own breakdown into unphysical (negative)
S(Q) at low density lines up closely with the literature critical
temperature for lambda=1.5 -- i.e. that breakdown is a genuine
physical feature of the theory, not a bug to work around.

Cross-validated against this tool's own numerical SquareWell+PY solve
(see the conversation this was built in): at a "strong well" test case
(phi=0.15, well depth 0.5 kT, delta=0.3*sigma) where the simpler Sharma-
Sharma perturbative formula (calculateAnalyticalStructureFactorForSquareWell
in oZsolver.py) showed max diff 0.33/mean 0.10 against the numerical
solve, ORPA gave max diff 0.057/mean 0.013 -- roughly 6x closer,
consistent with ORPA being a genuinely non-perturbative, self-
consistent theory rather than a first-order expansion.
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
    _lib, _lib_error = _clib.load_library("orpa")
    if _lib is not None:
        _lib.sw_nonlinear_orpa_create.argtypes = [ctypes.c_double, ctypes.c_double,
                                                   ctypes.c_double, ctypes.c_int]
        _lib.sw_nonlinear_orpa_create.restype = ctypes.c_void_p
        _lib.sw_nonlinear_orpa_free.argtypes = [ctypes.c_void_p]
        _lib.sw_nonlinear_orpa_solve.argtypes = [ctypes.c_void_p, ctypes.c_double,
                                                  ctypes.c_int, ctypes.c_double]
        _lib.sw_nonlinear_orpa_solve.restype = ctypes.c_int
        _lib.sw_nonlinear_orpa_S.argtypes = [ctypes.c_void_p, ctypes.c_double]
        _lib.sw_nonlinear_orpa_S.restype = ctypes.c_double


def c_available():
    """True when the C library liborpa can be loaded."""
    _load_lib()
    return _lib is not None


def orpa_compute(phi, lam, eps_kT, q, k_max=60.0, n_k=6000,
                  n_continuation_steps=15, eps_kT_start=0.05, backend=None):
    '''
    phi: volume fraction
    lam: well outer range in units of sigma (well width = (lam-1)*sigma)
    eps_kT: well depth in kT units (eps_kT>0 = attractive), the same
        project-wide convention A as setSquareWellPotential(epsilon, delta):
        pass the same number to both
    q: 1D array-like of dimensionless scattering vectors (q*sigma)
    k_max, n_k: integration grid range/density for the k-space
        self-consistency condition (defaults match the original
        sasfit_sq_square_well_nonlin_orpa()'s own choices)
    n_continuation_steps, eps_kT_start: well-depth continuation
        schedule for robustness (defaults match the original)

    Returns (structureFactor: np.ndarray same shape as q, ok: bool).
    Does NOT check S(Q)>=0 itself -- see this module's own docstring
    for why a converged-but-unphysical result is a real, expected
    possibility with this theory, not a bug; check the sign yourself.

    backend: "python", "c", "auto" or None (default of _clib, normally
    "python"). Both backends evaluate S from the last converged
    continuation step when the solve fails (ok = False).
    '''
    if _clib.resolve(backend, c_available) == "python":
        from pysasfit.studio.ports import sqliquid
        u, ok = sqliquid.orpa_solve(phi, lam, eps_kT, k_max, n_k, n_continuation_steps, eps_kT_start)
        q = np.asarray(q, dtype=np.float64)
        return sqliquid.orpa_sq(q, phi, lam, eps_kT, u), bool(ok)
    _load_lib()
    if _lib is None:
        raise RuntimeError(_lib_error)

    m = _lib.sw_nonlinear_orpa_create(ctypes.c_double(phi), ctypes.c_double(lam),
                                       ctypes.c_double(k_max), ctypes.c_int(n_k))
    try:
        ok = _lib.sw_nonlinear_orpa_solve(m, ctypes.c_double(eps_kT),
                                           ctypes.c_int(n_continuation_steps),
                                           ctypes.c_double(eps_kT_start))
        q = np.ascontiguousarray(q, dtype=np.float64)
        out = np.empty_like(q)
        for i, qi in enumerate(q):
            out[i] = _lib.sw_nonlinear_orpa_S(m, ctypes.c_double(qi))
        return out, bool(ok)
    finally:
        _lib.sw_nonlinear_orpa_free(m)
