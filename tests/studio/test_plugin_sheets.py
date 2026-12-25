"""Function reference sheets (tools/gen_plugin_sheets.py): content consistent with the ports, pages build."""

from __future__ import annotations

import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "tools"))

pytest.importorskip("matplotlib")

from plugin_sheets.content import all_sheets

from pysasfit.studio import ports

SHEETS = all_sheets()


@pytest.mark.parametrize("name", sorted(SHEETS))
def test_content_matches_port(name):
    sheet = SHEETS[name]
    spec = ports.get(name)
    # the parameter table may also describe trailing parameters of the variants (e.g. the static Langevin field)
    n = max([len(spec.parameters)] + [len(ports.get(v).parameters) for v in sheet.variants if v in ports.names()])
    assert all(0 <= i < n for i in sheet.params), "parameter index out of range"
    missing = [i for i, prm in enumerate(spec.params) if prm.kind != "dummy" and i not in sheet.params]
    assert not missing, f"no description for p{missing}"
    for i in sheet.plot.params:
        assert 0 <= i < n
    if sheet.plot.vary:
        assert 0 <= sheet.plot.vary[0] < n
    if sheet.plot.kind == "2d":
        assert spec.psi_index is not None
    for s in sheet.see_also:
        assert s in ports.names(), f"see_also: {s} is not a port"


def test_generator_writes_pages(tmp_path):
    import gen_plugin_sheets

    name = min(SHEETS)
    done = gen_plugin_sheets.main([name, "--out", str(tmp_path)])
    assert done == [name]
    pages = list(tmp_path.rglob(f"{name}.md"))
    assert len(pages) == 1
    text = pages[0].read_text(encoding="utf-8")
    for section in ("## Mathematics", "## Parameters", "## Plots", "## References"):
        assert section in text
    assert (tmp_path / "index.md").exists()


def _write_def(path):
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("/**\n * \\defgroup sq_plugins_top structure factor\n * \\toplvldescr{structure factor,sasfit_sq,struct_fac}\n */\n"
                 "/**\n * \\defgroup sq_plugins by plugins\n * \\ingroup sq_plugins_top\n */\n"
                 "/**\n * \\defgroup sq_plugins_yukawa Yukawa like\n * \\ingroup sq_plugins\n */\n")


def test_index_grouped_like_the_menu(tmp_path, monkeypatch):
    import gen_plugin_sheets as g
    from plugin_sheets import page

    hdr = tmp_path / "hdr"
    hdr.mkdir()
    (hdr / "sasfit_twoyukawa.h").write_text(
        "/* ################ start sq_two_yukawa ################ */\n/**\n * \\defgroup sq_two_yukawa 2-Yukawa\n"
        " * \\ingroup sq_plugins_yukawa\n *\n * \\brief two Yukawa\n *\n * \\par Required parameters:\n"
        " *      <table border=\"0\"><tr>\n *       <td>\\b R</td>\n *       <td>radius</td>\n"
        " *       <td>(default=50)</td>\n *       <td>(0;+inf)</td>\n *      </tr></table>\n */\n"
        "/* ################ stop sq_two_yukawa ################ */\n", encoding="utf-8")
    defs = tmp_path / "defs"
    defs.mkdir()
    _write_def(defs / "groups.struct_fac.def")
    monkeypatch.setattr(page, "HEADER_DIRS", [str(hdr)])
    monkeypatch.setattr(g, "DEF_DIRS", [str(defs)])
    sheets = {n: SHEETS[n] for n in ("sq_two_yukawa", "sq_hard_sphere__py_")}
    assert g.menu_paths(set(sheets))["sq_two_yukawa"] == ("Yukawa like",)
    out = tmp_path / "out"
    out.mkdir()
    written = g.write_index(str(out), sheets, ports)
    assert "sq_yukawa_like" in written
    text = (out / "sq_yukawa_like.md").read_text(encoding="utf-8")
    assert "twoyukawa/sq_two_yukawa" in text
    # functions without a menu group (here: no header for the hard spheres) are grouped by plugin
    assert "sq_plugin_hard_spheres" in written
    index = (out / "index.md").read_text(encoding="utf-8")
    assert "[Yukawa like](sq_yukawa_like.md)" in index


@pytest.mark.parametrize("name", sorted(n for n, s in SHEETS.items() if s.variants))
def test_variants_are_ports_without_own_sheet(name):
    """Functions documented on another function's sheet are ports with a title and without a sheet of their own.
    They may differ in a choice such as the peak shape (same parameters) or be related functions with other
    parameters that the text explains (spheroid by volume or axis ratio, the randomly oriented primitive objects,
    the thickness variants of the shells, ...). Before 2026-12-24 the parameters had to be the same, a rule the
    sheets written since 2026-12-18 deliberately no longer follow."""
    for v, title in SHEETS[name].variants.items():
        assert v in ports.names(), v
        assert v not in SHEETS, f"{v} has its own sheet too"
        assert str(title).strip(), f"{v}: no title"


def test_generator_writes_variant_pages(tmp_path):
    import gen_plugin_sheets

    name = next(n for n, s in sorted(SHEETS.items()) if s.variants)
    v = next(iter(SHEETS[name].variants))
    done = gen_plugin_sheets.main([v, "--out", str(tmp_path)])        # a variant name selects its sheet
    assert done == [name]
    page = next(tmp_path.rglob(f"{name}.md")).read_text(encoding="utf-8")
    assert f"({v})=" in page and f"`sasfit_{v}`" in page
    stub = next(tmp_path.rglob(f"{v}.md")).read_text(encoding="utf-8")
    assert "orphan: true" in stub and f"{name}.html" in stub
    index = (tmp_path / "index.md").read_text(encoding="utf-8")
    assert f"`{v}`" in index
