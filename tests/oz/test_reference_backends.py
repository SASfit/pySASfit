"""The analytic OZ references (RMSA, one-Yukawa MSA, RFA, ORPA): Python ports by default, C libraries optional.

The Python tests run everywhere. The C comparisons run when the stand-alone libraries of extern/oz are built
(next to the wrapper modules or in PYSASFIT_OZ_LIB_DIR) and are skipped otherwise.
"""
import math

import numpy as np
import pytest

from pysasfit.oz import _clib
from pysasfit.oz import oneYukawaWrapper as Y
from pysasfit.oz import orpaWrapper as O
from pysasfit.oz import rfaWrapper as F
from pysasfit.oz import rmsaWrapper as R

WRAPPERS = (R, Y, F, O)


@pytest.fixture
def fresh_libs(monkeypatch):
    """Forget loaded/failed C libraries, so a changed PYSASFIT_OZ_LIB_DIR takes effect."""
    for m in WRAPPERS:
        monkeypatch.setattr(m, "_lib", None)
        monkeypatch.setattr(m, "_lib_error", None)
    yield monkeypatch


def _needs_c(module):
    if not module.c_available():
        pytest.skip(f"C library of {module.__name__} not built")


# ---- backend selection ------------------------------------------------------------------------------------------
def test_default_backend_is_python(monkeypatch):
    monkeypatch.delenv(_clib.ENV_BACKEND, raising=False)
    assert _clib.default_backend() == "python"
    assert _clib.resolve(None, lambda: True) == "python"
    monkeypatch.setenv(_clib.ENV_BACKEND, "C")
    assert _clib.resolve(None, lambda: True) == "c"
    assert _clib.resolve("python", lambda: True) == "python"   # an explicit argument wins


def test_unknown_backend_is_rejected(monkeypatch):
    with pytest.raises(ValueError):
        _clib.resolve("fortran", lambda: True)
    monkeypatch.setenv(_clib.ENV_BACKEND, "gpu")
    with pytest.raises(ValueError):
        _clib.default_backend()


def test_auto_falls_back_to_python_without_libraries(fresh_libs, tmp_path):
    fresh_libs.setattr(_clib, "_HERE", str(tmp_path))               # nothing next to the wrappers
    fresh_libs.setenv(_clib.ENV_LIB_DIR, str(tmp_path / "missing"))
    q = np.linspace(0.1, 10, 7)
    for m in WRAPPERS:
        assert not m.c_available()
    S, status, sol = R.rmsa_compute(5.0, 10.0, 100.0, 0.15, q, backend="auto")
    assert status >= 0 and isinstance(sol, R.RMSAPySolution) and np.all(np.isfinite(S))
    with pytest.raises(RuntimeError, match="librmsa"):
        R.rmsa_compute(5.0, 10.0, 100.0, 0.15, q, backend="c")


def test_library_dir_from_environment(fresh_libs, tmp_path):
    """A broken library gives an error message (on Windows without the loader's "Bad Image" box); a library of
    another system (a .so on Windows, a .dll elsewhere) is not tried."""
    fresh_libs.setenv(_clib.ENV_LIB_DIR, str(tmp_path))
    assert _clib.library_dirs()[0] == str(tmp_path)
    name = "librmsa" + _clib._EXTENSIONS[0]                    # .dll on Windows, .dylib on macOS, .so on Linux
    (tmp_path / name).write_bytes(b"not a library")
    assert _clib.find_library("rmsa") == str(tmp_path / name)
    lib, err = _clib.load_library("rmsa")
    assert lib is None and name in err
    fresh_libs.setattr(_clib, "_HERE", str(tmp_path / "nothing"))
    other = ".dll" if _clib._EXTENSIONS[0] != ".dll" else ".so"
    (tmp_path / f"liborpa{other}").write_bytes(b"not a library")
    assert _clib.find_library("orpa") is None


# ---- Python backend ---------------------------------------------------------------------------------------------
def test_rmsa_weak_coupling_gives_py_contact_value():
    """gamma -> 0: the MSA reduces to Percus-Yevick hard spheres, g(sigma+) = (1 + eta/2)/(1 - eta)^2.

    (gamma = 1e-9 at eta = 0.1 gives status -4 in C and Python alike: the quartic is then ill-conditioned.)"""
    for eta in (0.1, 0.3):
        S, status, sol = R.rmsa_compute(5.0, 2.0, 1e-6, eta, [0.0, 0.5])
        assert status == 0
        assert sol.contactValue == pytest.approx((1 + eta / 2) / (1 - eta) ** 2, rel=1e-5)
        assert S[0] == pytest.approx((1 - eta) ** 4 / (1 + 2 * eta) ** 2, rel=1e-5)
    S, status, sol = R.rmsa_compute(5.0, 2.0, 1e-9, 0.1, [0.0])
    assert status == -4 and np.isnan(S[0]) and "no physical root" in R.rmsa_error_string(status)


def test_rmsa_rescaling_reports_iterations():
    S, status, sol = R.rmsa_compute(5.0, 10.0, 100.0, 0.05, np.linspace(0.02, 2, 50))
    assert status > 0 and sol.rescaleIterations == status
    assert sol.rescalingFactor < 1 and abs(sol.contactValue) < 1e-3
    assert np.all(S > 0)
    assert R.rmsa_error_string(-3) == "CANNOT RESCALE TO G(1+) > 0." and R.rmsa_error_string(0) == "ok"


def test_one_yukawa_solution_and_check():
    S, ok, coeffs = Y.one_yukawa_compute(6.0, 1.0, 0.2, np.linspace(0, 30, 31))
    assert ok and np.all(S > 0)
    assert Y.one_yukawa_check_solution(6.0, 1.0, 0.2, *coeffs)
    a, b, c, d = coeffs
    assert not Y.one_yukawa_check_solution(6.0, 1.0, 0.2, a * 1.01, b, c, d)


def test_one_yukawa_without_solution():
    assert Y.one_yukawa_compute(0.5, 3.0, 0.1, [1.0]) == (None, False, (None, None, None, None))


def test_rfa_needs_increasing_steps():
    with pytest.raises(ValueError, match="strictly increasing"):
        F.rfa1_compute(0.2, [1.3, 1.2], [0.5, 0.5], [1.0])


def test_rfa_reduces_to_hard_spheres():
    """Zero well depth: RFA1 is exact Percus-Yevick."""
    eta, q = 0.3, np.array([0.0, 1.0, 5.0, 10.0])
    S, ok = F.rfa1_compute(eta, [1.3], [0.0], q)
    assert ok
    assert S[0] == pytest.approx((1 - eta) ** 4 / (1 + 2 * eta) ** 2, rel=1e-9)


def test_orpa_converges():
    S, ok = O.orpa_compute(0.15, 1.3, 0.5, np.linspace(0, 15, 31))
    assert ok and np.all(S > 0)


# ---- Python backend against the C libraries ---------------------------------------------------------------------
@pytest.mark.parametrize("eta", [0.01, 0.05, 0.15, 0.25, 0.4])
@pytest.mark.parametrize("scl,gam", [(2.0, 20.0), (10.0, 100.0), (1.0, 800.0), (30.0, 5.0)])
def test_rmsa_python_matches_c(eta, scl, gam):
    _needs_c(R)
    q = np.linspace(0.0, 2.0, 201)
    Sc, stc, solc = R.rmsa_compute(5.0, scl, gam, eta, q, backend="c")
    Sp, stp, solp = R.rmsa_compute(5.0, scl, gam, eta, q, backend="python")
    assert stp == stc
    # kappa sigma = 0.33 at eta = 0.4: closure coefficients of order 1e5, ill-conditioned (4e-5 between the two)
    rtol = 1e-4 if (eta >= 0.4 and scl >= 30) else 1e-7
    np.testing.assert_allclose(Sp, Sc, rtol=rtol)
    assert solp.rescalingFactor == pytest.approx(solc.rescalingFactor, rel=1e-9)


@pytest.mark.parametrize("Z,K,phi", [(6, 1, 0.2), (2, -3, 0.05), (10, 0.5, 0.35), (3, -1, 0.3), (6, 1e-3, 0.2),
                                     (0.5, 3, 0.1)])
def test_one_yukawa_python_matches_c(Z, K, phi):
    _needs_c(Y)
    q = np.linspace(0, 30, 121)
    Sc, okc, cc = Y.one_yukawa_compute(Z, K, phi, q, backend="c")
    Sp, okp, cp = Y.one_yukawa_compute(Z, K, phi, q, backend="python")
    assert okp == okc
    if okc:
        np.testing.assert_allclose(cp, cc, rtol=1e-9, atol=1e-12)
        np.testing.assert_allclose(Sp, Sc, rtol=1e-11)
        assert Y.one_yukawa_check_solution(Z, K, phi, *cp, backend="c")


@pytest.mark.parametrize("phi,eps,lam", [(0.15, 0.5, [1.3]), (0.3, 1.0, [1.2]), (0.1, -0.5, [1.5]),
                                         (0.2, 0.5, [1.1, 1.2, 1.4])])
def test_rfa_python_matches_c(phi, eps, lam):
    _needs_c(F)
    q = np.linspace(0.0, 15.0, 61)
    beps = [eps, -0.3, 0.2][: len(lam)]
    Sc, okc = F.rfa1_compute(phi, lam, beps, q, backend="c")
    Sp, okp = F.rfa1_compute(phi, lam, beps, q, backend="python")
    assert okc and okp
    np.testing.assert_allclose(Sp, Sc, rtol=1e-9)


@pytest.mark.parametrize("phi,eps,lam", [(0.15, 0.5, 1.3), (0.3, 0.3, 1.2)])
def test_orpa_python_matches_c(phi, eps, lam):
    _needs_c(O)
    q = np.linspace(0.0, 15.0, 61)
    Sc, okc = O.orpa_compute(phi, lam, eps, q, backend="c")
    Sp, okp = O.orpa_compute(phi, lam, eps, q, backend="python")
    assert okc and okp
    np.testing.assert_allclose(Sp, Sc, rtol=1e-9)


def test_rmsa_coefficients_python_vs_c():
    _needs_c(R)
    _, _, c = R.rmsa_compute(5.0, 10.0, 100.0, 0.15, [1.0], backend="c")
    _, _, p = R.rmsa_compute(5.0, 10.0, 100.0, 0.15, [1.0], backend="python")
    for name in ("closureConstantCoeff", "closureLinearCoeff", "closureSinhCoeff", "closureCoshCoeff",
                 "rescaledVolumeFraction", "rescaledScreeningParam", "rescaledContactPotential", "couplingConstant"):
        assert getattr(p, name) == pytest.approx(getattr(c, name), rel=1e-8), name
    assert math.isnan(p.laplaceHAtZero)                                     # not computed by the port
