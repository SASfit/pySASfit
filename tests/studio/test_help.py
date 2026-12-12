"""Extended help (pysasfit.studio.help): finding the HTML documentation, sheet URLs, generated pages."""

from __future__ import annotations

import os

import pytest

from pysasfit.studio import help as H


def _docs(tmp_path, names=("sphericalshells/ff_sphere",)):
    root = tmp_path / "html"
    (root / "studio_manual" / "functions").mkdir(parents=True)
    (root / "index.html").write_text("<html></html>")
    (root / "studio_manual" / "index.html").write_text("<html></html>")
    (root / "studio_manual" / "functions" / "index.html").write_text("<html></html>")
    for n in names:
        p = root / "studio_manual" / "functions" / f"{n}.html"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("<html></html>")
    return root


def test_docs_root_from_environment(tmp_path, monkeypatch):
    root = _docs(tmp_path)
    monkeypatch.setenv("PYSASFIT_DOCS_HTML", str(root))
    monkeypatch.setattr(H.paths, "get_setting", lambda key, default=None: None)
    assert H.docs_root() == os.path.abspath(root)


def test_sheet_url_and_missing_sheet(tmp_path):
    root = str(_docs(tmp_path))
    url = H.sheet_url("ff_sphere", root)
    assert url.startswith("file:") and url.endswith("studio_manual/functions/sphericalshells/ff_sphere.html")
    assert H.sheet_url("ff_cylinder", root) is None


def test_published_docs_url():
    url = H.sheet_url("ff_cylinder", "https://example.org/pysasfit")
    assert url == "https://example.org/pysasfit/studio_manual/functions/cylinders/ff_cylinder.html"


def test_open_function_falls_back_to_generated_page(tmp_path, monkeypatch):
    root = _docs(tmp_path)
    monkeypatch.setattr(H, "docs_root", lambda: str(root))
    opened = []
    monkeypatch.setattr(H, "_open", lambda url: opened.append(url) or True)
    assert H.open_function("ff_sphere").endswith("ff_sphere.html")
    url = H.open_function("ff_cylinder")
    assert "pysasfit_help" in url
    text = H.summary_page("ff_cylinder", root=str(root))
    for s in ("ff_cylinder", "Parameters", "not written yet", "function reference"):
        assert s in text
    assert opened == [H.function_url("ff_sphere"), url]


def test_summary_page_without_docs():
    text = H.summary_page("ff_cylinder", root=None)
    assert "sphinx" in text
    assert "<td><code>L</code></td>" in text


def test_f1_in_explorer(tmp_path, monkeypatch):
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from PySide6 import QtCore, QtGui, QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    root = _docs(tmp_path)
    monkeypatch.setattr(H, "docs_root", lambda: str(root))
    opened = []
    monkeypatch.setattr(H, "_open", lambda url: opened.append(url) or True)
    try:
        from pysasfit.studio import ports
        from pysasfit.studio.explorer import ModelExplorer

        ports.enable()

        w = ModelExplorer("ff_sphere")
    except Exception as exc:  # noqa: BLE001 -- no library / functions here
        pytest.skip(f"explorer cannot be created here: {type(exc).__name__}: {exc}")
    try:
        p = w.current_panel()
        if not p.picker["ff"].current():
            pytest.skip("ff_sphere is not in the function menu here")
        assert p.help_button["ff"].isEnabled()
        p.help_button["ff"].click()
        assert opened[-1].endswith("ff_sphere.html")
        w.show()
        p.picker["ff"].button.setFocus()
        app.processEvents()
        ev = QtGui.QKeyEvent(QtCore.QEvent.Type.KeyPress, QtCore.Qt.Key.Key_F1, QtCore.Qt.KeyboardModifier.NoModifier)
        app.sendEvent(p.picker["ff"].button, ev)
        app.processEvents()
        assert len(opened) == 2
        assert [a.text() for a in w.menuBar().actions()][-1] == "&Help"
    finally:
        w.close()
        w.deleteLater()
