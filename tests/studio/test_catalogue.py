"""Header catalogue and ctypes layout -- no SASfit libraries needed."""

import ast
import ctypes
import os

import pytest

from pysasfit import studio
from pysasfit.studio import cli, headers
from pysasfit.studio._ctypes import SasfitParam


def _plugin_header_dirs():
    """Header folders of the SASfit installation in use (the bundled folder is empty: the headers live there)."""
    return [d for d in studio.paths.header_dirs() if d != studio.paths.BUNDLED_HEADERS]


needs_headers = pytest.mark.skipif(
    not _plugin_header_dirs(), reason="no SASfit plugin headers (choose a SASfit installation or set SASFIT_LOCATION)"
)


@needs_headers
def test_catalogue_counts():
    cat = studio.catalogue(header_dirs=studio.paths.header_dirs())
    n = {t: sum(p.type == t for p in cat.values()) for t in ("ff", "sq", "sd", "peak")}
    assert n["ff"] >= 449 + 50 and n["sq"] >= 138 and n["sd"] >= 42 + 10 and n["peak"] >= 74
    assert all(p.parameters for p in cat.values() if not p.builtin)


@needs_headers
def test_plugin_entry():
    p = studio.info("ff_profile__power_law")
    assert p.collection == "sasfit_powerlaw" and p.library == "libsasfit_powerlaw"
    assert p.parameter_names == ["R", "alpha", "Deta"]
    assert p.symbol == "sasfit_ff_profile__power_law"
    assert p.brief == ""  # template placeholder dropped
    assert studio.info("profile__power_law") is p or studio.info("profile__power_law").name == p.name


@needs_headers
def test_malformed_tables_are_parsed():
    # ff_boucher_cyl has '</tr></tr>' typos in its table
    p = studio.info("ff_boucher_cyl")
    assert len(p.parameters) >= 6 and "sigma_R0" in p.parameter_names


def test_builtin_functions_listed():
    # without plugin headers only the built-in functions are listed (an installation's header would replace them)
    cat = studio.catalogue(header_dirs=[studio.paths.BUNDLED_HEADERS])
    s = cat["ff_sphere"]
    assert s.builtin and s.parameter_names[0] == "R" and s.parameter_names[3] == "eta"
    assert cat["sd_LogNorm"].parameter_names == ["N", "s", "p", "mu"]
    assert cat["sq_HardSphere"].builtin


def test_search():
    hits = studio.search("hard", "sphere", type="sq")
    assert hits and all(h.type == "sq" for h in hits)
    with pytest.raises(KeyError):
        studio.info("no_such_function_xyz")


def test_param_struct_matches_sasfit_function_h():
    assert ctypes.sizeof(SasfitParam) == 1104
    assert SasfitParam.errStr.offset == 408
    assert SasfitParam.errStatus.offset == 668
    assert SasfitParam.xarr.offset == 672
    assert SasfitParam.more_p.offset == 696
    assert SasfitParam.function.offset == 1096


@needs_headers
def test_profiles(tmp_path):
    files = headers.write_profiles(str(tmp_path), header_dirs=studio.paths.header_dirs())
    assert len(files) > 600
    txt = (tmp_path / "profile_ff_profile__power_law.txt").read_text()
    assert txt.startswith("R: radius")


def test_sasview_adapter_and_new_plugin(tmp_path):
    fn = cli.sasview_adapter("ff_profile__power_law", str(tmp_path))
    ast.parse(open(fn).read())
    plugin, test = cli.new_plugin("my_guinier", str(tmp_path / "plugins"))
    ast.parse(open(plugin).read())
    assert os.path.isfile(test)


def test_cli_list(capsys):
    cli.main(["search", "lognorm", "--type", "sd"])
    assert "sd_" in capsys.readouterr().out


def test_builtin_functions_shown_by_the_sasfit_gui_have_names_and_menus():
    """Built-ins from the Tcl/Tk GUI (sasfit_analytical.tcl): labels, parameter names and help lines; the others
    are hidden but still found by name."""
    from pysasfit.studio import headers
    from pysasfit.studio.core_functions import CORE_EXPORTS, CORE_GUI

    cat = headers.catalogue([])
    assert set(CORE_GUI) <= {n for n, _, _ in CORE_EXPORTS}
    rob = cat["ff_Robertus2"]
    assert not rob.hidden and rob.label == "Robertus2" and rob.menu_path == ("other form factors",)
    assert rob.parameter_names[:4] == ["Rmean", "dR", "sigma", "tau"]
    hp = cat["sq_HayterPenfoldMSA"]
    assert hp.label == "Hayter Penfold RMSA" and hp.parameter_names == ["RHS", "Z", "eta", "T", "salt", "eps_r"]
    assert cat["sd_Schulz_Zimm"].parameter_names == ["N", "Xa", "sig"]
    assert cat["sq_HardSphere"].hidden and cat["ff_StackDiscs"].hidden  # migrated to plugins, not in the GUI
    for name in CORE_GUI:  # parameter names are unique within a function
        names = cat[name].parameter_names
        assert len(names) == len(set(names)), name


def test_builtin_variants_of_one_c_function_are_separate_functions_with_their_kernel_selector():
    """ROD+Chains(RW), ROD+Chains(RW)_Rc and ROD+Chains(RW)_nagg are one C function (ff_Rod_RWbrush) whose variant
    SASfit selects by kernelSelector (sasfit_core/sasfit_ff.c; enum sasfit_kernel_type of sasfit_function.h)."""
    from types import SimpleNamespace

    from pysasfit.studio import headers
    from pysasfit.studio.functions import SASfitFunction

    cat = headers.catalogue([])
    plain, rc, nagg = cat["ff_Rod_RWbrush"], cat["ff_Rod_RWbrush__rc"], cat["ff_Rod_RWbrush__nagg"]
    assert (plain.label, rc.label, nagg.label) == ("ROD+Chains(RW)", "ROD+Chains(RW)_Rc", "ROD+Chains(RW)_nagg")
    assert {plain.c_name, rc.c_name, nagg.c_name} == {"ff_Rod_RWbrush"}
    assert (plain.kernel, rc.kernel, nagg.kernel) == (41, 42, 43)  # ROD_RWBRUSH, _RC, _NAGG
    assert plain.parameter_names != nagg.parameter_names  # the variants have different parameters
    assert cat["ff_LangevinMH"].kernel == 30 and cat["ff_Robertus2"].kernel == -1  # LANGEVIN1; no selector
    # ROD+R^-a: sasfit_ff.c selected ROD_RMA for "ROD+R^-a_nagg" (typo, fixed 2026-12-10)
    assert (cat["ff_Rod_R_ma_Profile"].kernel, cat["ff_Rod_R_ma_Profile__rc"].kernel,
            cat["ff_Rod_R_ma_Profile__nagg"].kernel) == (38, 39, 40)  # ROD_RMA, _RC, _NAGG
    assert cat["ff_Rod_RWbrush__rc"].symbol == "sasfit_ff_Rod_RWbrush__rc"  # the C symbol is c_name, see functions
    s = SASfitFunction._param(SimpleNamespace(_kernel=42), [1.0, 2.0])
    assert s.kernelSelector == 42 and s.p[1] == 2.0
    assert SASfitFunction._param(SimpleNamespace(_kernel=-1), [1.0]).kernelSelector == 0
