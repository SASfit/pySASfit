"""Plugin wizard (plugin_template), multi-function Python plugins, SasView plugin models and the marketplace reader."""

import importlib.util
import math
import os
import subprocess
import sys

import numpy as np
import pytest

from pysasfit.studio import functions, marketplace, paths
from pysasfit.studio import plugin_template as pt

P = pt.Parameter


def _demo(name="demo_plugin"):
    return pt.Plugin(name, label="Demo plugin", author="test", references=["ref A"], functions=[
        pt.Function("ff", "t_sphere", label="sphere", parameters=[P("R", "radius", "nm", 10.0, 0.0),
                                                                  P("eta", "contrast", "", 1.0)],
                    intensity="(eta*4/3*pi*R**3*sph_amp(q*R))**2", amplitude="eta*4/3*pi*R**3*sph_amp(q*R)",
                    volume="4/3*pi*R**3"),
        pt.Function("ff", "t_coil", parameters=[P("I0", "", "", 2.0, 0.0), P("Rg", "", "nm", 5.0, 0.0)],
                    intensity="I0*debye((q*Rg)**2)"),
        pt.Function("ff", "t_aniso", anisotropic=True, parameters=[P("I0", "", "", 1.0, 0.0), P("Rx", "", "", 20.0, 0.0),
                                                                    P("Ry", "", "", 5.0, 0.0)],
                    intensity="I0*exp(-(qx*Rx)**2/3 - (qy*Ry)**2/3)"),
        pt.Function("sq", "t_oz", parameters=[P("S0", "", "", 2.0, 0.0), P("xi", "", "nm", 3.0, 0.0)],
                    intensity="1 + (S0 - 1)/(1 + (q*xi)**2)"),
        pt.Function("sd", "t_weibull", parameters=[P("N", "", "", 1.0, 0.0), P("lam", "", "nm", 10.0, 0.0),
                                                   P("k", "", "", 2.0, 0.0)],
                    intensity="N*k/lam*(x/lam)**(k-1)*exp(-(x/lam)**k)"),
    ])  # fmt: skip


@pytest.fixture
def plugin_dir(tmp_path, monkeypatch):
    d = tmp_path / "plugins"
    d.mkdir()
    monkeypatch.setattr(paths, "python_plugin_dirs", lambda: [str(d)])
    yield d
    monkeypatch.setattr(paths, "python_plugin_dirs", lambda: [])
    functions.register_plugin_files(reload=True)


# ----------------------------------------------------------------------------------------------- template
def test_problems_found():
    pl = pt.Plugin("1bad", functions=[pt.Function("ff", "x y", parameters=[P("q"), P("a", default=5, upper=1)],
                                                  intensity="a^2 + foo(q)")])  # fmt: skip
    msgs = " | ".join(pt.problems(pl))
    for part in ("not a valid Python name", "reserved", "outside", "unknown name 'foo'", "write a power as **"):
        assert part in msgs
    assert pt.problems(pt.Plugin("p", functions=[])) == ["the plugin has no function"]
    sq = pt.Function("sq", "s", parameters=[P("a")], intensity="a", volume="a")
    assert any("only for form factors" in m for m in pt.problems(pt.Plugin("p", functions=[sq])))


def test_check_formula():
    probs, used = pt.check_formula("np.exp(-q*R) + j1(q) + sph_amp(q)", ["R"], "q")
    assert probs == [] and {"q", "R", "j1", "sph_amp"} <= used
    assert pt.check_formula("__import__('os')", [], "q")[0]
    assert pt.check_formula("(q", [], "q")[0][0].startswith("syntax error")
    assert pt.check_formula("[q for q in x]", [], "q")[0]


def test_render_and_evaluate():
    pl = _demo()
    assert pt.problems(pl) == []
    mod = pt.load_module(pt.render_plugin(pl))
    assert [f["name"] for f in mod.FUNCTIONS] == ["ff_t_sphere", "ff_t_coil", "ff_t_aniso", "sq_t_oz", "sd_t_weibull"]
    q = np.array([1e-4, 0.1, 0.5])
    V = 4 / 3 * math.pi * 1000
    I = pt.evaluate(pl, 0, q, module=mod)
    assert I[0] == pytest.approx(V**2, rel=1e-6)
    F = mod.ff_t_sphere_amplitude(q, pt.defaults_vector(pl.functions[0]))
    assert np.allclose(F**2, I)
    assert mod.ff_t_sphere_volume(np.array([5.0]), pt.defaults_vector(pl.functions[0]), 0)[0] == pytest.approx(
        4 / 3 * math.pi * 125)
    assert pt.evaluate(pl, 1, np.array([0.0]), module=mod)[0] == pytest.approx(2.0)
    # anisotropic: psi added as last parameter, Q along x sees Rx
    f = pl.functions[2]
    assert [p.name for p in f.all_parameters()][-1] == "psi"
    p = pt.defaults_vector(f)
    p[3] = 0.0
    a = pt.evaluate(pl, 2, np.array([0.05]), p=p.copy(), module=mod)[0]
    p[3] = 90.0
    b = pt.evaluate(pl, 2, np.array([0.05]), p=p.copy(), module=mod)[0]
    assert a == pytest.approx(math.exp(-(0.05 * 20) ** 2 / 3)) and b == pytest.approx(math.exp(-(0.05 * 5) ** 2 / 3))
    # a constant formula still gives an array of the shape of q
    c = pt.Plugin("c", functions=[pt.Function("sq", "one", parameters=[P("a", default=1.0)], intensity="a")])
    assert pt.evaluate(c, 0, np.ones(4)).shape == (4,)


def test_skeleton_raises_until_written():
    pl = pt.Plugin("sk", functions=[pt.Function("ff", "todo", parameters=[P("a")], amplitude="", volume="")])
    mod = pt.load_module(pt.render_plugin(pl))
    with pytest.raises(NotImplementedError):
        mod.ff_todo(np.ones(3), np.zeros(50))
    with pytest.raises(NotImplementedError):
        mod.ff_todo_volume(1.0, np.zeros(50), 0)
    assert "TODO" in pt.render_plugin(pl)


def test_write_files_and_generated_tests(tmp_path):
    pl = _demo()
    files = pt.write(pl, str(tmp_path))
    for key in ("plugin", "wizard", "test", "sheet", "sheet_html"):
        assert os.path.isfile(files[key])
    assert os.path.isfile(tmp_path / "docs" / "fig" / "ff_t_sphere.png")
    assert pt.load(files["plugin"]) == pl
    assert not pt.edited_by_hand(pl, str(tmp_path))
    with open(files["plugin"], "a", encoding="utf-8") as fh:
        fh.write("\n# edited\n")
    assert pt.edited_by_hand(pl, str(tmp_path))
    with pytest.raises(FileExistsError):
        pt.write(pl, str(tmp_path), overwrite=False)
    sheet = open(files["sheet"], encoding="utf-8").read()
    assert "ff_t_sphere" in sheet and "| 0 | `R` |" in sheet and "ref A" in sheet
    r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", files["test"]],
                       capture_output=True, text=True, cwd=str(tmp_path))  # fmt: skip
    assert r.returncode == 0, r.stdout + r.stderr


def test_suggest_name():
    assert pt.suggest_name("My Sphere 2") == "my_sphere_2"
    assert pt.suggest_name("2 shells") == "_2_shells"


# ------------------------------------------------------------------------------------------ registration
def test_multi_function_plugin_registered(plugin_dir):
    pt.write(_demo(), str(plugin_dir), tests=False, sheet=False)
    errors = []
    names = functions.register_plugin_files(reload=True, errors=errors)
    assert errors == []
    assert set(names) == {"ff_t_sphere", "ff_t_coil", "ff_t_aniso", "sq_t_oz", "sd_t_weibull"}
    f = functions.function("ff_t_sphere")
    assert f.info.group == "menu:Python plugins/Demo plugin"
    assert f.info.parameters[0].description == "radius [nm]"
    assert f(np.array([1e-5]), R=10.0, eta=1.0)[0] == pytest.approx((4 / 3 * math.pi * 1000) ** 2, rel=1e-6)
    files = functions.plugin_files()
    assert list(files.values())[0][0] == "ff_t_sphere"


def test_lazy_registration_by_name(plugin_dir):
    functions.register_plugin_files(reload=True)  # nothing there yet
    pt.write(_demo("lazy_plugin"), str(plugin_dir), tests=False, sheet=False)
    assert functions.function("sq_t_oz")(np.array([1e6]))[0] == pytest.approx(1.0, abs=1e-6)


def test_reload_after_edit(plugin_dir):
    pl = _demo()
    pt.write(pl, str(plugin_dir), tests=False, sheet=False)
    functions.register_plugin_files(reload=True)
    pl.functions[3].intensity = "1 + 0*q"
    pt.write(pl, str(plugin_dir), tests=False, sheet=False)
    functions.register_plugin_files(reload=True)
    impl = functions._PYTHON_FUNCTIONS["sq_t_oz"]
    assert impl[1](np.array([0.0]), pt.defaults_vector(pl.functions[3]))[0] == pytest.approx(1.0)


def test_broken_and_conflicting_files_reported(plugin_dir):
    (plugin_dir / "sasstudio_broken.py").write_text("FUNCTIONS = [\n  {'name': 'ff_x', 'intensity': undefined},\n]\n")
    pt.write(_demo("first"), str(plugin_dir), tests=False, sheet=False)
    pt.write(_demo("second"), str(plugin_dir), tests=False, sheet=False)  # same function names
    errors = []
    names = functions.register_plugin_files(reload=True, errors=errors)
    msgs = " ".join(m for _f, m in errors)
    assert "NameError" in msgs and "already used" in msgs
    assert len(names) == 5


def test_single_function_template_still_works(plugin_dir):
    from pysasfit.studio import cli

    cli.new_plugin("old_style", str(plugin_dir))
    names = functions.register_plugin_files(reload=True)
    assert "ff_old_style" in names


# --------------------------------------------------------------------------------- SasView plugin models
_SV_MODEL = '''r"""Guinier test model."""
from numpy import exp, inf
name = "t_guinier"
title = "Guinier"
description = "I0 exp(-(q Rg)^2/3)"
category = "shape-independent"
parameters = [["I0", "cm^-1", 2.0, [0, inf], "", "forward scattering"],
              ["rg", "Ang", 50.0, [0, inf], "", "radius of gyration"]]
def Iq(q, I0, rg):
    return I0 * exp(-(q * rg) ** 2 / 3)
Iq.vectorized = True
'''


@pytest.mark.skipif(importlib.util.find_spec("sasmodels") is None, reason="sasmodels not installed")
def test_sasview_plugin_models(tmp_path):
    from pysasfit.studio import sasmodels_bridge as sb

    (tmp_path / "t_guinier.py").write_text(_SV_MODEL)
    (tmp_path / "t_mix.py").write_text("from sasmodels.core import load_model_info\n"
                                       "from sasmodels.sasview_model import make_model_from_info\n"
                                       "model_info = load_model_info('sphere+cylinder')\nmodel_info.name = 't_mix'\n"
                                       "model_info.id = 't_mix'\nModel = make_model_from_info(model_info)\n")  # fmt: skip
    (tmp_path / "t_broken.py").write_text("parameters = []\ndef Iq(q) return q\n")
    (tmp_path / "helper.py").write_text("X = 1\n")  # not a model: ignored
    old = sb.length_unit()
    sb.set_length_unit("A")
    try:
        errors = []
        names = sb.register_plugin_models(reload=True, dirs=[str(tmp_path)], errors=errors)
        assert names == ["ff_sv_plugin_t_guinier", "ff_sv_plugin_t_mix"]
        assert len(errors) == 1 and "t_broken.py" in errors[0][0]
        info, fi, _fa, _fv = functions._PYTHON_FUNCTIONS["ff_sv_plugin_t_guinier"]
        assert info.group == "menu:SasView/plugin models/shape-independent"
        assert info.header.endswith("t_guinier.py")
        q = np.array([1e-3, 0.02])
        p = np.zeros(50)
        p[:2] = 2.0, 50.0
        assert np.allclose(fi(q, p), 2.0 * np.exp(-(q * 50) ** 2 / 3))
        assert sb.plugin_models()["ff_sv_plugin_t_mix"].endswith("t_mix.py")
    finally:
        sb.register_plugin_models(reload=True, dirs=[])
        sb.set_length_unit(old)
    assert "ff_sv_plugin_t_guinier" not in functions._PYTHON_FUNCTIONS


def test_sasview_plugin_dirs(tmp_path, monkeypatch):
    a, b = tmp_path / "a", tmp_path / "b"
    a.mkdir()
    monkeypatch.setenv("PYSASFIT_SASVIEW_PLUGINS", os.pathsep.join([str(a), str(b)]))
    monkeypatch.setattr(paths, "get_setting", lambda key, default=None: {"sasview_own_plugins": False}.get(key, default))
    dirs = paths.sasview_plugin_dirs()
    assert str(a) in dirs and str(b) not in dirs
    assert not any(d.endswith(os.path.join(".sasview", "plugin_models")) for d in dirs)


# ----------------------------------------------------------------------------------------- marketplace
_LIST = """<html><body><table>
<tr><th>Name</th><th>Description</th><th>Category</th><th>Upload Date</th><th>Author</th><th>Score</th><th>Verified</th></tr>
<tr><td><a href="https://marketplace.sasview.org/models/176/">Tetrahedron</a></td><td>A tetrahedron.</td><td>Other</td>
<td>22 Sep 2026</td><td><a href="/accounts/user/3/">sasview</a></td><td>0</td><td><i class="fa fa-check"></i></td></tr>
<tr><td><a href="/models/180/">polymer_lipid_particle</a></td><td>Nanodiscs &amp; more</td><td>Cylinder</td>
<td>06 Nov 2026</td><td>andreashlarsen</td><td>0</td><td></td></tr>
</table><a href="?page=2">next</a></body></html>"""
_LIST2 = """<table><tr><th>Name</th><th>Category</th><th>Verified</th></tr>
<tr><td><a href="/models/12/">old_model</a></td><td>Sphere</td><td></td></tr></table><a href="?page=1">prev</a>"""
_PAGE = """<html><body><h1>Tetrahedron</h1><p>Description of the model.</p>
<a href="/uploads/873">tetrahedron.py</a> <a href="/uploads/874">tetrahedron.c</a> <a href="/uploads/875">data.txt</a>
<p>Verified by SasView Team on 22 Sep 2026</p></body></html>"""


def _opener(url):
    table = {
        "https://marketplace.sasview.org/models/": _LIST,
        "https://marketplace.sasview.org/models/?page=2": _LIST2,
        "https://marketplace.sasview.org/models/176/": _PAGE,
        "https://marketplace.sasview.org/uploads/873": _SV_MODEL.replace("t_guinier", "tetrahedron"),
        "https://marketplace.sasview.org/uploads/874": "/* c */",
    }
    return table[url].encode()


def test_marketplace_parse_list():
    models, pages = marketplace.parse_list(_LIST)
    assert [m.id for m in models] == [176, 180]
    assert models[0].verified and not models[1].verified
    assert models[1].description == "Nanodiscs & more" and models[1].category == "Cylinder"
    assert models[0].author == "sasview" and pages == {2}


def test_marketplace_all_pages_and_download(tmp_path):
    models = marketplace.list_models(opener=_opener)
    assert [m.id for m in models] == [176, 180, 12]
    files, verified, text = marketplace.model_files(176, opener=_opener)
    assert [n for n, _u in files] == ["tetrahedron.py", "tetrahedron.c", "data.txt"] and verified
    assert "Description of the model." in text
    out = marketplace.download(176, folder=str(tmp_path), opener=_opener)
    assert sorted(os.path.basename(f) for f in out) == ["tetrahedron.c", "tetrahedron.py"]
    with pytest.raises(ValueError):
        marketplace.list_models(category="nonsense", opener=_opener)


def _view_page(name, text):
    """A marketplace "View File" page as the site serves it under /uploads/<n> (since 2026)."""
    import html as _html

    return (f"<!DOCTYPE html>\n<html>\n<head><title>View File | SasView Model Marketplace</title></head><body>\n"
            f'<li><a href="/uploads/919">{name}</a></li>\n<pre>\n    <code>{_html.escape(text)}</code>\n</pre>\n'
            f'<a href="/models/61/" class="btn btn-default">Back to Model</a>\n'
            f'<a href="/uploads/uploaded_models/{name}" class="btn btn-primary"><span class="glyphicon '
            f'glyphicon-download"></span> Download</a>\n</body></html>')


_RAW_PY = _SV_MODEL.replace("t_guinier", "tetrahedron") + "# raw file: <, > & 'quotes' \\n stay\n"


def _view_opener(url):
    table = {
        "https://marketplace.sasview.org/models/176/": _PAGE,
        "https://marketplace.sasview.org/uploads/873": _view_page("tetrahedron.py", _RAW_PY),
        "https://marketplace.sasview.org/uploads/874": _view_page("tetrahedron.c", "/* c */"),
        "https://marketplace.sasview.org/uploads/uploaded_models/tetrahedron.py": _RAW_PY,
        "https://marketplace.sasview.org/uploads/uploaded_models/tetrahedron.c": "/* c */",
    }
    return table[url].encode()


def test_marketplace_download_follows_the_view_page(tmp_path):
    page = _view_page("tetrahedron.py", _RAW_PY)
    assert marketplace.is_html(page) and not marketplace.is_html(_RAW_PY)
    assert marketplace.raw_file_url(page) == "https://marketplace.sasview.org/uploads/uploaded_models/tetrahedron.py"
    assert marketplace.code_from_view_page(page) == _RAW_PY
    (tmp_path / "tetrahedron.py").write_text(page)  # left by an older download: replaced although it exists
    out = marketplace.download(176, folder=str(tmp_path), opener=_view_opener)
    assert sorted(os.path.basename(f) for f in out) == ["tetrahedron.c", "tetrahedron.py"]
    assert (tmp_path / "tetrahedron.py").read_text() == _RAW_PY
    assert (tmp_path / "tetrahedron.c").read_text() == "/* c */"


def test_marketplace_repair_downloads(tmp_path):
    (tmp_path / "a.py").write_text(_view_page("a.py", _RAW_PY))
    (tmp_path / "b.c").write_text(_view_page("b.c", "/* b */"))
    (tmp_path / "ok.py").write_text(_RAW_PY)

    def opener(url):
        if url.endswith("/a.py"):
            return _RAW_PY.encode()
        raise OSError("offline")

    got = {os.path.basename(f): how for f, how in marketplace.repair_downloads(str(tmp_path), opener=opener)}
    assert got["a.py"] == "downloaded" and got["b.c"].endswith("extracted") and "ok.py" not in got
    assert (tmp_path / "a.py").read_text() == _RAW_PY and (tmp_path / "b.c").read_text() == "/* b */"
    assert marketplace.repair_downloads(str(tmp_path), online=False) == []


@pytest.mark.skipif(importlib.util.find_spec("sasmodels") is None, reason="sasmodels not installed")
def test_html_plugin_file_reported_and_repaired(tmp_path, monkeypatch):
    from pysasfit.studio import sasmodels_bridge as sb

    page = tmp_path / "t_guinier.py"
    page.write_text(_view_page("t_guinier.py", _SV_MODEL))
    with pytest.raises(ValueError, match="HTML page"):
        sb.load_plugin_info(str(page))
    monkeypatch.setattr(paths, "sasview_download_dir", lambda create=False: str(tmp_path))
    try:
        errors = []
        names = sb.register_plugin_models(reload=True, dirs=[str(tmp_path)], errors=errors)
        assert names == ["ff_sv_plugin_t_guinier"] and not errors  # repaired offline before loading
        assert page.read_text() == _SV_MODEL
    finally:
        sb.register_plugin_models(reload=True, dirs=[])


def test_numpy_scipy_aliases_for_old_plugin_models(monkeypatch):
    import scipy.integrate as si

    from pysasfit.studio import sasmodels_bridge as sb

    if hasattr(np, "trapezoid"):
        monkeypatch.delattr(np, "trapz", raising=False)
    monkeypatch.delattr(si, "trapz", raising=False)
    sb._numpy_scipy_compat()
    assert np.trapz([1.0, 1.0]) == 1.0 and si.trapz([1.0, 1.0]) == 1.0


# ----------------------------------------------------------------------------------------------- GUI
def test_wizard_dialog(tmp_path):
    pytest.importorskip("PySide6")
    from PySide6 import QtWidgets

    from pysasfit.studio.plugin_wizard import PluginWizard

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    written = []
    w = PluginWizard(folder=str(tmp_path), on_written=written.append)
    w.label.setText("Wizard test")
    w._label_edited("Wizard test")
    assert w.name.text() == "wizard_test"
    w.f_i.setPlainText("(eta*R)**2 + 0*q")
    w._add("sd")
    w.f_i.setPlainText("N/(s*x*sqrt(2*pi))*exp(-log(x/x0)**2/(2*s**2))")
    w._add("sq")  # skeleton
    assert w.problems() == []
    files = w.write(ask=False)
    assert written and os.path.isfile(files["plugin"])
    mod = pt.load_module(open(files["plugin"], encoding="utf-8").read())
    assert [f["name"] for f in mod.FUNCTIONS] == ["ff_my_form_factor", "sd_my_distribution", "sq_my_structure_factor"]
    w.f_i.setPlainText("x^2")
    assert any("**" in m for m in w.problems())
    w.close()
    app.processEvents()


def test_marketplace_dialog(tmp_path, monkeypatch):
    pytest.importorskip("PySide6")
    import time

    from PySide6 import QtWidgets

    from pysasfit.studio.marketplace_dialog import MarketplaceDialog

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    monkeypatch.setattr(paths, "sasview_download_dir", lambda create=False: str(tmp_path))
    monkeypatch.setattr(paths, "sasview_plugin_dirs", lambda: [str(tmp_path)])
    got = []
    d = MarketplaceDialog(on_downloaded=got.append, opener=_opener)
    d.load()

    def spin(cond, timeout=10.0):
        t = time.time()
        while not cond() and time.time() - t < timeout:
            app.processEvents()
            time.sleep(0.01)

    spin(lambda: d.table.rowCount() == 3)
    names = [d.table.item(r, 0).text() for r in range(3)]
    assert names == ["old_model", "polymer_lipid_particle", "Tetrahedron"]
    d.verified_only.setChecked(True)
    assert d.table.rowCount() == 1
    d.table.selectRow(0)
    d.download_selected()
    spin(lambda: bool(got))
    assert sorted(os.path.basename(f) for f in got[0]) == ["tetrahedron.c", "tetrahedron.py"]
    assert d.table.item(0, 5).text() == "✓"
    d.close()


_C_MODEL_PY = '''r"""Test plugin: homogeneous sphere with the kernel in C."""
from numpy import inf
name = "t_c_sphere"
title = "sphere, C kernel"
description = "sphere in C"
category = "shape:sphere"
parameters = [["sld", "1e-6/Ang^2", 1, [-inf, inf], "sld", "particle SLD"],
              ["sld_solvent", "1e-6/Ang^2", 6, [-inf, inf], "sld", "solvent SLD"],
              ["radius", "Ang", 50, [0, inf], "volume", "radius"]]
source = ["lib/sas_3j1x_x.c", "t_c_sphere.c"]
have_Fq = True
radius_effective_modes = ["radius"]
'''
_C_MODEL_C = """static double form_volume(double radius) { return M_4PI_3*cube(radius); }
static double radius_effective(int mode, double radius) { return radius; }
static void Fq(double q, double *F1, double *F2, double sld, double sld_solvent, double radius)
{
    const double form = (sld - sld_solvent) * form_volume(radius) * sas_3j1x_x(q*radius);
    *F1 = 1.0e-2*form;
    *F2 = 1.0e-4*form*form;
}
"""


@pytest.mark.skipif(importlib.util.find_spec("sasmodels") is None, reason="sasmodels not installed")
def test_sasview_plugin_model_with_c_kernel(tmp_path):
    """A plugin model whose kernel is a .c file next to the .py: compiled by sasmodels, equal to its sphere."""
    from pysasfit.studio import sasmodels_bridge as sb

    (tmp_path / "t_c_sphere.py").write_text(_C_MODEL_PY)
    (tmp_path / "t_c_sphere.c").write_text(_C_MODEL_C)
    old = sb.length_unit()
    sb.set_length_unit("A")
    q = np.array([1e-3, 0.05, 0.1])
    p = np.zeros(50)
    p[:3] = 1.0, 6.0, 50.0
    try:
        sb.register_all("A")  # the library sphere as reference (also reloads the default plugin folders)
        try:
            ref = functions._PYTHON_FUNCTIONS["ff_sv_sphere"][1](q, p)
        except RuntimeError as exc:
            if "compile failed" in str(exc):
                pytest.skip(f"no working C compiler for sasmodels ({sb.compiler()})")
            raise
        errors = []
        assert sb.register_plugin_models(reload=True, dirs=[str(tmp_path)], errors=errors) == ["ff_sv_plugin_t_c_sphere"]
        assert errors == []
        I = functions._PYTHON_FUNCTIONS["ff_sv_plugin_t_c_sphere"][1](q, p)
        assert np.allclose(I, ref, rtol=1e-10)
        V = functions._PYTHON_FUNCTIONS["ff_sv_plugin_t_c_sphere"][3](np.array([50.0]), p, 2)
        assert V[0] == pytest.approx(4 / 3 * math.pi * 50**3)
    finally:
        sb.register_plugin_models(reload=True, dirs=[])
        sb.set_length_unit(old)


# ------------------------------------------------------------------------------- existing functions used
def test_uses_checks_and_code():
    u = pt.Uses("base", "ff_some_function", "Some function", ["R", "eta"])
    assert u.call() == "base(q, R=R, eta=eta)"
    assert u.call("x", "volume") == "base.volume(x, R=R, eta=eta, dist=0)"
    f = pt.Function("ff", "re", parameters=[P("V", default=1.0, lower=0.0)], intensity="base(q, R=V**(1/3))",
                    amplitude="base.amplitude(q, R=V**(1/3))", volume="base.volume(x, R=V**(1/3), dist=0)")
    pl = pt.Plugin("re_plugin", functions=[f], uses=[u])
    assert pt.problems(pl) == []
    src = pt.render_plugin(pl)
    assert "base = _Uses('ff_some_function')" in src and "class _Uses" in src
    mod = pt.load_module(src)  # the existing function is loaded only when called
    assert mod.base.name == "ff_some_function" and mod.base._f is None
    assert pt.Plugin.from_dict(pl.to_dict()) == pl
    bad = pt.Plugin("b", functions=[pt.Function("ff", "x", parameters=[P("a")], intensity="base.foo(q) + other(q)")],
                    uses=[pt.Uses("base", "ff_y"), pt.Uses("base", "ff_z"), pt.Uses("exp", "ff_w"),
                          pt.Uses("selfuse", "ff_x")])  # fmt: skip
    msgs = " | ".join(pt.problems(bad))
    for part in ("only base.amplitude", "unknown name 'other'", "used twice", "clashes", "cannot use itself"):
        assert part in msgs
    assert pt.suggest_alias("ff_sphere") == "sphere"
    assert pt.suggest_alias("ff_sphere", {"sphere"}) == "sphere_2"
    assert pt.suggest_alias("ff_exp") == "ff_exp"


@pytest.mark.skipif(importlib.util.find_spec("sasmodels") is None, reason="sasmodels not installed")
def test_reparametrise_an_existing_function(tmp_path):
    """A sphere given by its volume, calling SasView's sphere: same values as the sphere itself."""
    from pysasfit.studio import sasmodels_bridge as sb

    old = sb.length_unit()
    sb.set_length_unit("A")
    try:
        u = pt.describe_function("ff_sv_sphere")
        assert u.parameters == ["sld", "sld_solvent", "radius"]
        u.alias = "sphere"
        R = "(3*V/(4*pi))**(1/3)"
        pl = pt.Plugin("reparam", uses=[u], functions=[pt.Function(
            "ff", "sphere_by_volume", parameters=[P("V", "", "", 5e5, 0.0), P("dsld", "", "", 5.0)],
            intensity=f"sphere(q, sld=dsld, sld_solvent=0, radius={R})",
            amplitude=f"sphere.amplitude(q, sld=dsld, sld_solvent=0, radius={R})", volume="V")])  # fmt: skip
        assert pt.problems(pl) == []
        mod = pt.load_module(pt.render_plugin(pl))
        q = np.array([1e-3, 0.05, 0.1])
        p = pt.defaults_vector(pl.functions[0])
        r = (3 * 5e5 / (4 * math.pi)) ** (1 / 3)
        try:
            ref = functions.function("ff_sv_sphere")(q, sld=5.0, sld_solvent=0.0, radius=r)
        except RuntimeError as exc:
            if "compile failed" in str(exc):
                pytest.skip("no working C compiler for sasmodels")
            raise
        assert np.allclose(mod.ff_sphere_by_volume(q, p), ref, rtol=1e-12)
        assert np.allclose(mod.ff_sphere_by_volume_amplitude(q, p) ** 2, ref, rtol=1e-10)
        files = pt.write(pl, str(tmp_path), figures=False)
        assert "`ff_sv_sphere`" in open(files["sheet"], encoding="utf-8").read()
    finally:
        sb.set_length_unit(old)


def test_wizard_uses_panel(tmp_path):
    pytest.importorskip("PySide6")
    from PySide6 import QtWidgets

    from pysasfit.studio.plugin_wizard import FunctionChooser, PluginWizard

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    cat = {"ff_base": functions.headers.PluginInfo(
        name="ff_base", label="base function", collection="test",
        parameters=[functions.headers.ParameterInfo("R", "", 1.0), functions.headers.ParameterInfo("eta", "", 1.0)])}  # fmt: skip
    w = PluginWizard(folder=str(tmp_path))
    w._catalogue = cat
    ch = FunctionChooser(cat, w)
    ch.filter.setText("base eta")
    assert ch.tree.topLevelItemCount() == 1 and ch.selected() == ["ff_base"]
    ch.close()
    u = w.add_use("ff_base")
    assert u.alias == "base" and w.utable.item(0, 0).text() == "base"
    w.utable.selectRow(0)
    w._last_formula = w.f_i
    w.f_i.clear()
    w._insert_call(None)
    assert w.f_i.toPlainText() == "base(q, R=R, eta=eta)"
    w.utable.item(0, 0).setText("b2")  # rename the short name
    assert w.plugin.uses[0].alias == "b2" and any("unknown name 'base'" in m for m in w.problems())
    w.close()
    app.processEvents()
