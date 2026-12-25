"""The manual keeps step with the launcher: every tool has a page and is on the overview pages.

2026-12-25: pySASscout had no page at all, four tools were missing on the launcher page and ten programs in the
table of the installation page. A new tool fails here until it is in the manual.
"""
import os
import re

import pytest

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pysasfit.gui import launcher

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DOCS = os.path.join(ROOT, "docs")
TITLES = [t[0] for t in launcher.TOOLS]

pytestmark = pytest.mark.skipif(not os.path.isfile(os.path.join(DOCS, "index.md")), reason="no source checkout")


def _read(*path):
    with open(os.path.join(ROOT, *path), encoding="utf-8") as fh:
        return fh.read()


@pytest.mark.parametrize("contents", ["index.md", "book.md"])  # HTML start page, root of the PDF book
@pytest.mark.parametrize("title", TITLES)
def test_every_tool_has_a_page(title, contents):
    m = re.search(rf"^{title} <(.+)>$", _read("docs", contents), re.MULTILINE)
    assert m, f"{title} is not in the table of contents of docs/{contents}"
    page = os.path.join(DOCS, *m.group(1).split("/"))
    assert os.path.isfile(page + ".md") or os.path.isfile(page + ".rst"), f"docs/{m.group(1)} does not exist"


def test_the_launcher_page_lists_the_tools_in_the_order_of_the_side_bar():
    rows = re.findall(r"^\| (\*\*py\*\*\S+) \|", _read("docs", "launcher.md"), re.MULTILINE)
    assert [r.replace("*", "") for r in rows] == TITLES


def test_the_installation_page_names_every_program():
    scripts = _read("pyproject.toml").split("[project.scripts]")[1].split("\n[")[0]
    programs = re.findall(r"^(pysasfit-[\w-]+)\s*=", scripts, re.MULTILINE)
    assert "pysasfit-gui" in programs
    programs.remove("pysasfit-sasbox")  # old name of pysasfit-toolbox
    text = _read("docs", "installation.md")
    missing = [p for p in programs if not re.search(rf"`{p}[ `]", text)]
    assert not missing, f"docs/installation.md does not name {', '.join(missing)}"
