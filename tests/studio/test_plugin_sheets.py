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
    n = len(spec.parameters)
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
