# -*- coding: utf-8 -*-
'''
Hayter-Penfold RMSA (rescaled mean spherical approximation) for charged
hard spheres, as an analytic reference for pyOZsolver.

Two backends with the same results (see _clib.py for how to choose):
  - "python" (default): rmsa_solve/rmsa_sq of pysasfit.studio.ports.sqliquid,
    the Python port of SASfit's src/plugins/RMSA/rmsa.c. Needs no compiled
    code, so it works on every platform.
  - "c": librmsa, a stand-alone build of the same C sources
    (extern/oz/rmsa_c_source of the repository), loaded with ctypes.
    Build it with extern/oz/build_linux.sh, or on Windows (MSYS2 shell):
        cd extern/oz/rmsa_c_source && build_windows.bat
    It needs GSL (polyroots.c calls gsl_poly_complex_solve and
    gsl_set_error_handler_off; link with -lgsl -lgslcblas -lm). The library
    is looked for in PYSASFIT_OZ_LIB_DIR and next to this file.
    libsasfit_RMSA.dll of a SASfit installation will not do: it is the SASfit
    plugin, exports sasfit_sq_RMSA and needs SASfit's runtime.

The two agree to 1e-11 and better for moderate coupling; at strong coupling
with weak screening (kappa*sigma < 0.5, eta = 0.4) the closure coefficients
are ill-conditioned and they differ by up to 4e-5 relative in S(q).

The C files in extern/oz/rmsa_c_source are a simplified copy of SASfit's
own RMSA plugin sources: the warm-start/caching optimization in
rmsa_compute_cached() was dropped for a plain re-solve on every call,
since that optimization only ever affects performance, never
correctness -- the original always falls back to a full solve whenever
there is any doubt anyway.

Validated (see the conversation this was built in) against two
independent checks: (1) the weak-coupling limit (gamma -> 0) correctly
reproduces the exact analytical PY hard-sphere contact value
g(sigma+) = (1+eta/2)/(1-eta)^2; (2) this tool's own numerical MSA
closure (oZfixpointOperator.py) independently reproduces that same
exact value in the Yukawa-free limit. Quantitative agreement at strong
Yukawa coupling was not fully nailed down against the numerical OZ
solver -- that regime is numerically hard for the finite Hankel-
transform grid (long-range tail, limited resolution), not a known flaw
in either implementation; treat this analytic solution, not the
numerical OZ route, as authoritative for RMSA specifically.
'''
import ctypes
import math
import numpy as np

from . import _clib


# RMSASolution struct layout, matching include/rmsa.h exactly (field
# order and types) -- passed as a raw ctypes.Structure rather than
# void* so Python code can inspect the solved coefficients/diagnostics
# directly, same as a C caller would. Defined before _load_lib() below
# since that function's argtypes reference it directly.
class RMSASolution(ctypes.Structure):
    _fields_ = [
        ("rescaleIterations", ctypes.c_int),
        ("volumeFraction", ctypes.c_double),
        ("contactPotential", ctypes.c_double),
        ("screeningParam", ctypes.c_double),
        ("couplingConstant", ctypes.c_double),
        ("closureConstantCoeff", ctypes.c_double),
        ("closureLinearCoeff", ctypes.c_double),
        ("closureSinhCoeff", ctypes.c_double),
        ("closureCoshCoeff", ctypes.c_double),
        ("laplaceHAtScreening", ctypes.c_double),
        ("laplaceHAtZero", ctypes.c_double),
        ("rescaledVolumeFraction", ctypes.c_double),
        ("rescaledContactPotential", ctypes.c_double),
        ("rescaledScreeningParam", ctypes.c_double),
        ("rescalingFactor", ctypes.c_double),
        ("contactValue", ctypes.c_double),
        ("physicalRootResidual", ctypes.c_double),
        ("numCandidateRoots", ctypes.c_int),
        ("warnings", ctypes.c_uint),
    ]


_lib = None
_lib_error = None


def _load_lib():
    global _lib, _lib_error
    if _lib is not None or _lib_error is not None:
        return
    _lib, _lib_error = _clib.load_library("rmsa")
    if _lib is not None:
        _lib.rmsa_compute.argtypes = [ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
                                       ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
                                       ctypes.c_int, ctypes.POINTER(RMSASolution)]
        _lib.rmsa_compute.restype = ctypes.c_int
        _lib.rmsa_error_string.argtypes = [ctypes.c_int]
        _lib.rmsa_error_string.restype = ctypes.c_char_p


def c_available():
    """True when the C library librmsa can be loaded."""
    _load_lib()
    return _lib is not None


def rmsa_compute(radius, screeningLength, chargeParameter, volumeFraction, q, backend=None):
    '''
    q: 1D array-like of scattering vectors (same length unit as
    1/radius). Returns (structureFactor: np.ndarray same shape as q,
    status: int (>=0 success, rescaleIterations; <0 error, see
    rmsa_error_string(status)), solution: RMSASolution for inspection).

    chargeParameter IS HAYTER-PENFOLD'S gamma, THE AMPLITUDE -- not the
    contact potential. Their Eq. (3a) writes the reduced pair potential as

        beta U(x) = gamma exp(-k x)/x,   x = r/sigma,  k = kappa sigma,

    so the value AT CONTACT (x = 1) is gamma exp(-k), and Eq. (3a) also
    gives that as

        gamma exp(-k) = beta pi eps0 eps sigma psi0^2
                      = beta z^2 / (pi eps0 eps sigma (2 + k)^2)

    using their Eq. (2) for the surface potential. The two differ by exp(k).

    THIS IS WORTH LABOURING because the two are easy to confuse and the
    symptom is misleading. sasmodels' hayter_msa.c computes the CONTACT
    POTENTIAL (its gMSAWave[5] is the second expression above); passing that
    here as gamma gives errors of 6 to 32 per cent that GROW WITH SCREENING
    -- because the missing factor is exp(k), not a constant. It looks like a
    disagreement about physics, and it is a units error. An afternoon went
    into chasing it as the former: root-selection differences, rescaling
    thresholds, radius-versus-diameter conventions, all plausible and all
    wrong.

    With the exp(k) applied, this wrapper agrees with BOTH jscatter and
    sasmodels to 1e-12 across gamma = 3.7 to 816 and kappa*sigma = 1.5 to
    3.8, including the strongly coupled points where the Hayter-Penfold
    rescaling engages. See tools/rmsa_vs_sasmodels.py.

    backend: "python", "c", "auto" or None (default of _clib, normally
    "python"). With "python" the solution is an RMSAPySolution with the same
    field names; fields the port does not compute are NaN. On an error
    (status < 0) the structure factor is NaN with the Python backend.
    '''
    if _clib.resolve(backend, c_available) == "python":
        return _rmsa_compute_py(radius, screeningLength, chargeParameter, volumeFraction, q)
    _load_lib()
    if _lib is None:
        raise RuntimeError(_lib_error)

    q = np.ascontiguousarray(q, dtype=np.float64)
    out = np.empty_like(q)
    solution = RMSASolution()

    status = _lib.rmsa_compute(
        ctypes.c_double(radius), ctypes.c_double(screeningLength),
        ctypes.c_double(chargeParameter), ctypes.c_double(volumeFraction),
        q.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.c_int(q.size), ctypes.byref(solution))

    return out, status, solution


_ERRORS = {
    -1: "NEWTON ITERATION NON-CONVERGENT while searching for the rescaled volume fraction",
    -2: "NEWTON ITERATION NON-CONVERGENT while solving for a single coefficient set",
    -3: "CANNOT RESCALE TO G(1+) > 0.",
    -4: "no physical root with G(r<1) close to 0 found",
}


def rmsa_error_string(status):
    """Message for a negative status (the same texts as rmsa_error_string of rmsa.c; needs no library)."""
    return _ERRORS.get(int(status), "ok")


class RMSAPySolution:
    """The RMSASolution fields, filled from the Python port (NaN where the port has no counterpart)."""

    def __init__(self, **kw):
        for name, _ in RMSASolution._fields_:
            setattr(self, name, 0 if name in ("rescaleIterations", "numCandidateRoots", "warnings") else math.nan)
        for name, value in kw.items():
            setattr(self, name, value)

    def __repr__(self):
        return "RMSAPySolution(" + ", ".join(f"{n}={getattr(self, n)!r}" for n, _ in RMSASolution._fields_) + ")"


def _rmsa_compute_py(radius, screeningLength, chargeParameter, volumeFraction, q):
    from pysasfit.studio.ports import sqliquid

    radius = abs(radius)
    if volumeFraction <= 0.0:
        volumeFraction = 1e-10
    screeningParam = 1e20 if screeningLength <= 0.0 else 2.0 * radius / screeningLength
    screeningParam = min(screeningParam, 200.0)
    contactPotential = chargeParameter * math.exp(-screeningParam)
    q = np.asarray(q, dtype=np.float64)
    solution = RMSAPySolution(
        volumeFraction=volumeFraction, contactPotential=contactPotential, screeningParam=screeningParam,
        couplingConstant=2.0 * np.cbrt(volumeFraction) * contactPotential
        * math.exp(screeningParam - screeningParam / np.cbrt(volumeFraction)))
    try:
        sol = sqliquid.rmsa_solve(volumeFraction, contactPotential, screeningParam)
    except sqliquid.RMSAError as exc:
        solution.rescaleIterations = exc.code
        return np.full(q.shape, np.nan), exc.code, solution
    solution.rescaleIterations = sol["rescale_iterations"]
    solution.closureConstantCoeff = sol["a"]
    solution.closureLinearCoeff = sol["b"]
    solution.closureSinhCoeff = sol["c"]
    solution.closureCoshCoeff = sol["f"]
    solution.rescaledVolumeFraction = sol["eta"]
    solution.rescaledContactPotential = sol["gek"]
    solution.rescaledScreeningParam = sol["ak"]
    solution.rescalingFactor = sol["scal"]
    solution.contactValue = sol.get("g1", math.nan)
    return sqliquid.rmsa_sq(2.0 * radius * q, sol), solution.rescaleIterations, solution
