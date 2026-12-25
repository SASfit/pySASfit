"""The "Resolution" box of the fit windows (pySASstudio, pySEBpolymers): how the model is smeared with the q resolution
of a data set.

The settings are a plain dictionary (kept with the data set, in project and session files)::

    {"kind": "none" | "column" | "relative", "percent": 5.0, "fwhm": False}

``"column"``: the standard deviation of q at every data point, from the 4th column of the file (as pySASred writes it and
SASfit reads it). ``"relative"``: the same σ_q/q (``percent``) at all points, for files without the column. ``fwhm``:
the values are full widths at half maximum. The kernel is the Rician one of SASfit
(:mod:`pysasfit.core.resolution`); the background is not smeared.
"""

from __future__ import annotations

import numpy as np
from PySide6 import QtCore, QtWidgets

from .resolution import PointResolution, dq_problem, resolution_text

__all__ = ["ResolutionBox", "build_resolution", "default_settings", "describe"]

_KINDS = (("none", "none"), ("column", "4th column of the data (σ_q)"), ("relative", "constant σ_q/q"))


def default_settings(kind="none", **values):
    return {"kind": kind, "percent": 5.0, "fwhm": False, **values}


def build_resolution(settings, q=None, dq=None):
    """The :class:`~pysasfit.core.resolution.PointResolution` of ``settings`` for a data set (its ``q`` and ``dq``),
    or None. ValueError if the column is wanted and the data set has no usable one."""
    s = default_settings(**(settings or {}))
    if s["kind"] == "none":
        return None
    if s["kind"] == "relative":
        return PointResolution(float(s["percent"]) / 100.0, fwhm=bool(s["fwhm"]))
    if s["kind"] != "column":
        raise ValueError(f"resolution: unknown kind '{s['kind']}' (none, column, relative)")
    problem = dq_problem(q, dq)
    if problem:
        raise ValueError(f"resolution: {problem}")
    return PointResolution(np.asarray(dq, float), q=np.asarray(q, float), fwhm=bool(s["fwhm"]))


def describe(settings, q=None, dq=None):
    """One line about the resolution of a data set, e.g. ``"σ_q/q = 4 ... 55 %, median 6.3 %"``."""
    r = build_resolution(settings, q, dq)
    return "" if r is None else resolution_text(r).replace("sigma_q", "σ_q")


class ResolutionBox(QtWidgets.QGroupBox):
    """Where the q resolution of the data set comes from; a line says how large it is, or why there is none.
    ``from_file``: a button to read σ_q from a data file, for data sets that are not read from one each time."""

    changed = QtCore.Signal()
    file_wanted = QtCore.Signal()  # "σ_q from file…": the 4th column of a file for a data set that has none

    def __init__(self, parent=None, from_file=False):
        super().__init__("Resolution  (the model is smeared in q)", parent)
        self._data = None  # (q, dq) of the data set shown, or None
        v = QtWidgets.QVBoxLayout(self)
        v.setContentsMargins(6, 4, 6, 4)
        v.setSpacing(2)
        row = QtWidgets.QHBoxLayout()
        self.kind = QtWidgets.QComboBox()
        for key, text in _KINDS:
            self.kind.addItem(text, key)
        self.kind.setToolTip(
            "The instrument smears the curve like a size distribution would: with σ_q/q = 5 %, monodisperse spheres look\n"
            "5 % polydisperse. The model is therefore folded with the resolution before it is compared with the data.\n"
            "4th column: the standard deviation of q at every point, as pySASred writes it and SASfit reads it; used when\n"
            "the file has it. Constant σ_q/q: for files without it (Δλ/λ = 10 % FWHM alone gives 4 %).\n"
            "Kernel: Rician (Pedersen et al. 1990), as in SASfit. The background is not smeared."
        )
        self.percent = QtWidgets.QDoubleSpinBox()
        self.percent.setRange(0.01, 60.0)
        self.percent.setDecimals(2)
        self.percent.setValue(5.0)
        self.percent.setSuffix(" %")
        self.percent.setKeyboardTracking(False)
        self.percent.setToolTip("σ_q/q of all points")
        self.fwhm = QtWidgets.QCheckBox("FWHM")
        self.fwhm.setToolTip("the values are full widths at half maximum, not standard deviations (FWHM = 2.355 σ)")
        self._ask_file = bool(from_file)
        self.from_file = QtWidgets.QPushButton("σ_q from file…")
        self.from_file.setToolTip("read the 4th column of a data file for this data set, e.g. in a project saved without it")
        row.addWidget(self.kind, 1)
        row.addWidget(self.percent)
        row.addWidget(self.fwhm)
        row.addWidget(self.from_file)
        v.addLayout(row)
        self.info = QtWidgets.QLabel("")
        self.info.setWordWrap(True)
        self.info.setStyleSheet("color: gray")
        v.addWidget(self.info)
        self.kind.currentIndexChanged.connect(self._edited)
        self.percent.valueChanged.connect(self._edited)
        self.fwhm.toggled.connect(self._edited)
        self.from_file.clicked.connect(lambda _on=False: self.file_wanted.emit())
        self._update()

    def settings(self):
        return default_settings(self.kind.currentData(), percent=float(self.percent.value()), fwhm=self.fwhm.isChecked())

    def set_settings(self, s, q=None, dq=None):
        """Show the settings ``s`` of the data set with the points ``q`` and their ``dq`` (None: no data)."""
        s = default_settings(**(s or {}))
        widgets = (self.kind, self.percent, self.fwhm)
        for w in widgets:
            w.blockSignals(True)
        try:
            self._data = None if q is None else (q, dq)
            self.kind.setCurrentIndex(max(self.kind.findData(s["kind"]), 0))
            self.percent.setValue(float(s["percent"]))
            self.fwhm.setChecked(bool(s["fwhm"]))
        finally:
            for w in widgets:
                w.blockSignals(False)
        self._update()

    def _update(self):
        kind = self.kind.currentData()
        problem = "no data" if self._data is None else dq_problem(*self._data)
        self.kind.model().item(self.kind.findData("column")).setEnabled(not problem)
        self.percent.setVisible(kind == "relative")
        self.fwhm.setVisible(kind != "none")
        self.from_file.setVisible(self._ask_file and self._data is not None and bool(problem))
        if self._data is None:
            text = "" if kind != "none" else "used automatically when a data file has it as the 4th column"
        elif kind == "none":
            text = f"not smeared: {problem}" if problem else "not smeared, although the data have σ_q (4th column)"
        elif kind == "column" and problem:
            text = problem
        else:
            text = describe(self.settings(), *self._data) if kind == "column" else ""
        self.info.setText(text)
        self.info.setVisible(bool(text))

    def _edited(self, *_):
        self._update()
        self.changed.emit()
