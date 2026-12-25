"""C sources for SasView plugin models of other sasmodels versions (pysasfit.studio.sasview_compat, 2026-12-23)."""

from __future__ import annotations

import os

import numpy as np
import pytest

from pysasfit.studio import sasview_compat as sc


def _read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


@pytest.fixture
def compat(tmp_path, monkeypatch):
    monkeypatch.setenv("PYSASFIT_SASVIEW_COMPAT", str(tmp_path / "compat"))
    return tmp_path / "compat"


@pytest.mark.parametrize("n", [2, 4, 8, 16, 64])
def test_gauss_legendre_is_numpys_rule(n):
    x, w = sc.gauss_legendre(n)
    xr, wr = np.polynomial.legendre.leggauss(n)
    np.testing.assert_allclose(x, xr, atol=2e-16)
    np.testing.assert_allclose(w, wr, rtol=1e-11)  # numpy's weights (eigenvectors) are the less accurate ones


def test_gauss_legendre_large_rule():
    n = 2048
    x, w = sc.gauss_legendre(n)
    assert np.all(np.diff(x) > 0) and w.sum() == pytest.approx(2.0, abs=1e-14)
    for m in (0, 50, 500):  # exact for polynomials of degree < 2n
        assert np.sum(w * x ** (2 * m)) == pytest.approx(2 / (2 * m + 1), rel=1e-12)
    # an oscillating integrand: int_0^{pi/2} sin(t) cos(q cos t) dt = sin(q)/q
    t, q = np.pi / 4 * (x + 1), 300.0
    assert np.pi / 4 * np.sum(w * np.sin(t) * np.cos(q * np.cos(t))) == pytest.approx(np.sin(q) / q, abs=1e-13)


def _same_path(a, b):
    """The same file: sasmodels joins with the "/" of its relative names, so Windows paths mix "\\" and "/"
    (compared as strings until 2026-12-24)."""
    return os.path.normcase(os.path.normpath(a)) == os.path.normcase(os.path.normpath(b))


def test_provide_writes_the_files_once(compat, monkeypatch):
    monkeypatch.setattr(sc, "KMAX", 4)
    path = sc.provide("lib/kron.c")
    assert _same_path(path, os.path.join(str(compat), "lib", "kron.c"))
    text = _read(path)
    assert text.startswith(sc._HEADER) and "void get_gauss_points(int n, double **x, double **w)" in text
    assert "pysasfit_gl_x[30]" in text  # 2 + 4 + 8 + 16 nodes
    mtime = os.path.getmtime(path)
    assert sc.provide("kron.c") == path and os.path.getmtime(path) == mtime  # same file, not written again
    assert "get_sin_x" in _read(sc.provide("lib/lookup_sin.c"))
    assert "get_cos_x" in _read(sc.provide("lookup_cos.c"))
    assert sc.provide("lib/no_such_file.c") is None


def test_aliases_copy_the_installed_sasmodels_files(compat):
    pytest.importorskip("sasmodels")
    text = _read(sc.provide("lib/sph_j1c.c"))
    assert "double sas_3j1x_x(double q)" in text and "#define sph_j1c(x) sas_3j1x_x(x)" in text
    assert "sas_gamma" in _read(sc.provide("libsas_gamma.c"))
    assert "MAG_VEC(...)" in _read(sc.provide("magnetic_functions.c"))


def test_search_falls_back_to_file_name_and_compat_folder(compat, tmp_path):
    pytest.importorskip("sasmodels")
    from sasmodels import generate

    assert sc.install()
    model_dir = tmp_path / "plugins"
    model_dir.mkdir()
    (model_dir / "x_integration.c").write_text("/* flat download */\n")
    path = [str(model_dir), generate.MODEL_PATH]
    assert _same_path(generate._search(path, "integration/x_integration.c"), str(model_dir / "x_integration.c"))
    assert _same_path(generate._search(path, "lib/sas_J1.c"), os.path.join(generate.MODEL_PATH, "lib", "sas_J1.c"))
    assert _same_path(generate._search(path, "lib/sph_j1c.c"), os.path.join(str(compat), "lib", "sph_j1c.c"))
    with pytest.raises(ValueError):
        generate._search(path, "lib/no_such_file.c")


_PROBE = '''
from numpy import inf

name = "kron_probe"
title = "probe of lib/kron.c"
description = "probe"
category = "shape-independent"
parameters = [["k", "", 3, [1, 15], "", "log2 of the number of points"],
              ["x", "", 1, [-inf, inf], "", "vector"]]
source = ["lib/kron.c", "lib/lookup_sin.c", "lib/lookup_cos.c", "magnetic_functions.c"]
Iq = """
    const int n = 1 << (int)k;
    double *xg, *wg;
    get_gauss_points(n, &xg, &wg);
    double s = 0.0;
    for (int i = 0; i < n; i++) {
        double si, co;
        get_sin_x(n, i, &si);
        get_cos_x(n, i, &co);
        s += wg[i] * si * cos(q * co);
    }
    return M_PI_4 * s + 0.0 * MAG_VEC(x, 2.0 * x, 3.0 * x);
"""
'''


def test_high_res_style_model_compiles_and_integrates(compat, tmp_path):
    """A plugin model in the style of the *_high_res marketplace models: compiled (DLL only) with the generated
    tables; the integral of sin(t) cos(q cos t) over [0, pi/2] is sin(q)/q."""
    sb = pytest.importorskip("pysasfit.studio.sasmodels_bridge")
    if not sb.available() or sb.compiler() is None:
        pytest.skip("sasmodels or a C compiler is missing")
    (tmp_path / "kron_probe.py").write_text(_PROBE)
    info = sb.load_plugin_info(str(tmp_path / "kron_probe.py"))
    assert info.opencl is False
    m = sb._Model(info)
    old = sb.length_unit()
    sb.set_length_unit("A")
    try:
        q = np.array([1e-3, 1.0, 5.0, 20.0])
        for k in (8, 15):
            np.testing.assert_allclose(m.intensity(q, [k, 1.0]), np.sin(q) / q, atol=1e-12)
    finally:
        sb.set_length_unit(old)
