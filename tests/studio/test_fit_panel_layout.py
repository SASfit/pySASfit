"""Fit panel layout (2026-12-22): Fit first, the data name on its own line, bounds in the table of the Constraints tab,
constraints and priors with on/off boxes, priors an optimiser cannot use switched off after a question."""

import os

import numpy as np
import pytest

from pysasfit.studio import fitting, functions

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtWidgets  # noqa: E402


def _guinier(q, p):
    return p[0] * np.exp(-((np.asarray(q, float) * p[1]) ** 2) / 3.0)


_guinier.vectorized = True


@pytest.fixture
def ex():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    functions.register_python_function("ff_fplayout_guinier", _guinier, parameters=["I0", "Rg"], defaults=[100.0, 5.0])
    from pysasfit.studio.explorer import ModelExplorer

    w = ModelExplorer("ff_fplayout_guinier", qmin=0.02, qmax=3.0)
    w._autocalc = False
    q = np.geomspace(0.02, 3, 40)
    I = w.model_for(None)(q)
    w.add_dataset(q, I, 0.03 * I, "a_rather_long_file_name_of_a_measurement.dat")
    yield w
    w.close()
    functions.unregister_python_function("ff_fplayout_guinier")


def test_fit_button_first_and_data_name_visible(ex):
    fp = ex.fit_panel
    first = fp.layout().itemAt(0).layout()
    assert first.itemAt(0).widget() is fp.fit_btn and first.itemAt(1).widget() is fp.undo_btn
    assert "a_rather_long_file_name_of_a_measurement.dat" in fp.data_label.text()
    # no horizontal scrolling in a docked panel (754 px on Windows with its default font, 2026-12-24)
    assert fp.minimumSizeHint().width() < 800
    assert not fp.options_box.isVisible()
    fp.vp.setChecked(True)
    assert "variable projection" in fp.options_btn.text()


def test_bounds_in_the_table(ex):
    fp = ex.fit_panel
    row = ex.panels()[0].param_rows["ff"][1]  # Rg
    row.set_fit(True, emit=True)
    assert not row.bounds_box.isVisible()  # no min / max line beneath the row any more
    t = fp.summary
    i = next(i for i in range(t.rowCount()) if t.item(i, 0).text() == "ff.Rg")
    t.item(i, 1).setText("2")
    t = fp.summary  # refreshed
    i = next(i for i in range(t.rowCount()) if t.item(i, 0).text() == "ff.Rg")
    assert row.bounds_text() == ("2", "") and t.item(i, 1).text() == "2"
    assert ("0.ff.Rg", "ff.Rg", "2", "") in ex.fit_selection()
    t.item(i, 2).setText("inf")
    assert row.bounds_text() == ("2", "")
    t.item(i, 2).setText("nonsense")
    assert row.bounds_text() == ("2", "")


def test_line_list_round_trip():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from pysasfit.studio.fit_panel import _LineList

    w = _LineList("constraint")
    w.setPlainText("a < 1\n# b > 2\n\n#c > 3")
    assert w.rows() == [(True, "a < 1"), (False, "b > 2"), (False, "c > 3")]
    assert w.toPlainText() == "a < 1\n# b > 2\n# c > 3"
    assert w.active_lines() == ["a < 1"]
    w.set_enabled(1, True)
    assert w.active_lines() == ["a < 1", "b > 2"]
    w.table.item(w.table.rowCount() - 1, 1).setText("d < 4")  # typing in the empty last row adds a line
    assert w.rows()[-1] == (True, "d < 4") and w.table.item(w.table.rowCount() - 1, 1).text() == ""
    w.table.item(0, 1).setText("")  # deleting the text removes the line
    assert [t for _on, t in w.rows()] == ["b > 2", "c > 3", "d < 4"]


def test_optimiser_compatibility(ex, monkeypatch):
    fp = ex.fit_panel
    assert fitting.constraint_handling("nlopt", "LN_COBYLA") == "native"
    assert fitting.constraint_handling("nlopt", "LN_BOBYQA") == "lagrangian"
    assert fitting.constraint_handling("nlopt", "LD_MMA", equality=True) == "lagrangian"
    assert fitting.constraint_handling("scipy", "trf") == "penalty"
    assert fitting.prior_kind("background loguniform") == "loguniform" and fitting.prior_kind("ff.R 5 1") == "normal"
    assert not fitting.prior_supported("loguniform", "scipy") and fitting.prior_supported("loguniform", "nlopt")
    fp.priors.setPlainText("ff.Rg 5 1\nbackground loguniform")
    fp.constraints.setPlainText("ff_Rg < 20")
    monkeypatch.setattr(QtWidgets.QMessageBox, "question",
                        lambda *a, **k: QtWidgets.QMessageBox.StandardButton.Yes)  # fmt: skip
    fp.backend.setCurrentIndex(fp.backend.findData("scipy"))
    bad = fp._check_compatibility(ask=True)
    assert [t for _k, t in bad] == ["background loguniform"]
    assert fp.priors.rows() == [(True, "ff.Rg 5 1"), (False, "background loguniform")]
    assert fp.constraints.table.item(0, 1).font().italic()  # only a penalty term with scipy
    assert fp.priors.toPlainText() == "ff.Rg 5 1\n# background loguniform"
