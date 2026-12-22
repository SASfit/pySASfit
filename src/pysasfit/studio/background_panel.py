"""The background of the model explorer as its own tab ("0: background") next to the contributions.

The background is not a contribution of the model: it has no size distribution, no structure factor, no scale and
no resolution smearing, it is only added after multiple scattering (MSAS) and is the offset of G(δ) with SESANS.
Its fit addresses stay ``background``, ``bg.A``, ``bg.alpha``; a correction factor C(q) (solid angle / flat
panel) adds ``bg.corr.<parameter>``. The tab holds

* the constant and the power law A q^-alpha, with an on/off switch;
* an optional correction factor C(q), applied to the background or to the whole model
  (:class:`pysasfit.studio.model.ModelFunction`, ``bg_corr``, ``bg_corr_p``, ``bg_corr_target``).

The parameters of the correction are not fitted unless their fit box is ticked (λ and the transmissions are
known from the measurement; free, they correlate strongly with the background).
"""

from __future__ import annotations

import math

from PySide6 import QtCore, QtWidgets

from .param_row import ParameterRow

CORRECTIONS = [  # (menu text, function name or None)
    ("(none)", None),
    ("solid angle and transmission (flat detector)", "sq_py_solid_angle_correction"),
    ("flat panel (sample / flat-field scatterer)", "sq_py_flat_panel_correction"),
]
TARGETS = [("the background", "background"), ("the whole model", "all")]
_DESCRIPTIONS = {
    "lambda": "wavelength λ, in the length unit of 1/q (nm for q in 1/nm); 2θ = 2 arcsin(qλ/4π)",
    "T0": "transmission of the sample at 2θ = 0",
    "T0sample": "transmission of the sample at 2θ = 0",
    "T0flat": "transmission of the flat-field (calibration) scatterer at 2θ = 0",
    "D_sample": "multiple-incoherent-scattering parameter of the sample (t of the C code)",
    "D_flat": "multiple-incoherent-scattering parameter of the flat-field scatterer (t of the C code)",
}
DEFAULT_STATE = {"background": 0.0, "bg_A": 0.0, "bg_alpha": 4.0, "bg_on": True, "bg_corr": None, "bg_corr_p": None,
                 "bg_corr_target": "background"}  # fmt: skip


def full_state(d):
    """A background dictionary with every key (older projects and data sets have only the first three)."""
    out = dict(DEFAULT_STATE)
    out.update({k: v for k, v in (d or {}).items() if k in DEFAULT_STATE})
    return out


def model_kwargs(state):
    """Keyword arguments of :class:`~pysasfit.studio.model.ModelFunction` for a background dictionary."""
    s = full_state(state)
    on = bool(s["bg_on"])
    kw = {"background": float(s["background"]) if on else 0.0, "bg_A": float(s["bg_A"]) if on else 0.0,
          "bg_alpha": float(s["bg_alpha"])}  # fmt: skip
    if s["bg_corr"] and (on or s["bg_corr_target"] == "all"):
        kw.update(bg_corr=s["bg_corr"], bg_corr_p=list(s["bg_corr_p"] or []) or None, bg_corr_target=s["bg_corr_target"])
    return kw


def corr_parameters(name):
    """``[(name, default, (lower, upper))]`` of a correction function."""
    from .functions import function

    f = function(name)
    return [(p.name, float(p.default), tuple(p.bounds)) for p in f.info.parameters]


class BackgroundPanel(QtWidgets.QWidget):
    """The tab "0: background". Signals: ``changed`` (a value or setting), ``fit_changed`` (fit box or bounds),
    ``structure_changed`` (on/off, other correction: the fit table changes)."""

    changed = QtCore.Signal()
    fit_changed = QtCore.Signal()
    structure_changed = QtCore.Signal()

    def __init__(self, sliders=False, parent=None):
        super().__init__(parent)
        self._sliders = sliders
        lay = QtWidgets.QVBoxLayout(self)
        lay.setSpacing(2)
        self.on = QtWidgets.QCheckBox("background on")
        self.on.setChecked(True)
        self.on.setToolTip("off: no constant and no power law (a correction of the whole model still applies)")
        self.sub_box = QtWidgets.QCheckBox("subtract from data")
        self.sub_box.setToolTip("show the data minus the background (open symbols, together with the ticked\n"
                                "contributions) and the model without it (dashed); display only")
        orow = QtWidgets.QHBoxLayout()
        orow.addWidget(self.on)
        orow.addWidget(self.sub_box)
        orow.addStretch(1)
        lay.addLayout(orow)
        self.formula = QtWidgets.QLabel()
        self.formula.setStyleSheet("color: gray")
        lay.addWidget(self.formula)
        self.bg_row = ParameterRow("background", 0.0, "constant background added to I(q)", sliders=sliders)
        self.bgA_row = ParameterRow("bg.A", 0.0, "amplitude A of a power-law background A * q^(-alpha); 0 = off "
                                    "(e.g. Porod-like tail, alpha = 4)", sliders=sliders)  # fmt: skip
        self.bgalpha_row = ParameterRow("bg.alpha", 4.0, "exponent alpha of the power-law background A * q^(-alpha)",
                                        sliders=sliders)  # fmt: skip
        for r in self.rows():
            self._connect(r)
            lay.addWidget(r)

        box = QtWidgets.QGroupBox("Correction factor C(q)")
        bl = QtWidgets.QVBoxLayout(box)
        bl.setSpacing(2)
        g = QtWidgets.QGridLayout()
        self.corr = QtWidgets.QComboBox()
        for text, name in CORRECTIONS:
            self.corr.addItem(text, name)
        self.corr.setToolTip("angle-dependent correction of a flat detector and of the sample transmission;\n"
                             "1 at q = 0, the Python ports of SASfit's solid_angle plugin (reference sheets)")
        self.target = QtWidgets.QComboBox()
        for text, t in TARGETS:
            self.target.addItem(text, t)
        self.target.setToolTip(
            "the background: I = particles + C(q)·(background + A q^-alpha)\n"
            "the whole model: I = C(q)·(particles + background + A q^-alpha) — if the data reduction did not apply\n"
            "the correction; with SESANS no correction is applied")
        g.addWidget(QtWidgets.QLabel("factor"), 0, 0)
        g.addWidget(self.corr, 0, 1)
        g.addWidget(QtWidgets.QLabel("applied to"), 1, 0)
        g.addWidget(self.target, 1, 1)
        g.setColumnStretch(1, 1)
        bl.addLayout(g)
        self.corr_box = QtWidgets.QWidget()
        self.corr_layout = QtWidgets.QVBoxLayout(self.corr_box)
        self.corr_layout.setContentsMargins(0, 0, 0, 0)
        self.corr_layout.setSpacing(2)
        bl.addWidget(self.corr_box)
        lay.addWidget(box)
        lay.addStretch(1)
        self.corr_rows = []
        self.on.toggled.connect(self._on_toggled)
        self.sub_box.toggled.connect(lambda _on: (self.structure_changed.emit(), self.changed.emit()))
        self.corr.currentIndexChanged.connect(self._corr_changed)
        self.target.currentIndexChanged.connect(self._target_changed)
        self._update_formula()

    # ------------------------------------------------------------------ rows
    def rows(self):
        return [self.bg_row, self.bgA_row, self.bgalpha_row]

    def all_rows(self):
        return self.rows() + list(self.corr_rows)

    def _connect(self, r):
        r.valueChanged.connect(lambda _v: self.changed.emit())
        r.fitToggled.connect(lambda _on: self.fit_changed.emit())
        r.boundsEdited.connect(self.fit_changed.emit)

    def set_sliders(self, on):
        self._sliders = bool(on)
        for r in self.all_rows():
            r.set_sliders(on)

    def corr_name(self):
        return self.corr.currentData()

    def corr_row(self, name):
        return next((r for r in self.corr_rows if r.name == name), None)

    def _build_corr_rows(self, values=None):
        for r in self.corr_rows:
            self.corr_layout.removeWidget(r)
            r.deleteLater()
        self.corr_rows = []
        name = self.corr_name()
        if name:
            for k, (pn, default, bounds) in enumerate(corr_parameters(name)):
                v = values[k] if values is not None and k < len(values) and values[k] is not None else default
                r = ParameterRow(pn, v, _DESCRIPTIONS.get(pn, pn), bounds=bounds, sliders=self._sliders)
                r.set_fit(False)  # known from the measurement: fixed unless ticked
                self._connect(r)
                self.corr_layout.addWidget(r)
                self.corr_rows.append(r)
        self.target.setEnabled(bool(name))

    # --------------------------------------------------------------- signals
    def subtracted(self):
        """The background is subtracted from the data in the plot (only while it is on)."""
        return self.sub_box.isChecked() and self.on.isChecked()

    def _on_toggled(self, on):
        self.sub_box.setEnabled(on)
        for r in self.rows():
            r.setEnabled(on)
        self._update_formula()
        self.structure_changed.emit()

    def _corr_changed(self, _i):
        self._build_corr_rows()
        self._update_formula()
        self.structure_changed.emit()

    def _target_changed(self, _i):
        self._update_formula()
        self.structure_changed.emit()

    def _update_formula(self):
        b = "(background + A·q^-α)" if self.on.isChecked() else "0"
        if not self.corr_name():
            text = f"I(q) = Σ scale_i·I_i(q) + {b}"
        elif self.target.currentData() == "all":
            text = f"I(q) = C(q)·[Σ scale_i·I_i(q) + {b}]"
        else:
            text = f"I(q) = Σ scale_i·I_i(q) + C(q)·{b}"
        self.formula.setText(text)

    # ----------------------------------------------------------------- state
    def state(self):
        """The background dictionary (as stored per data set and in projects)."""
        return {
            "background": self.bg_row.value, "bg_A": self.bgA_row.value, "bg_alpha": self.bgalpha_row.value,
            "bg_on": self.on.isChecked(), "bg_corr": self.corr_name(),
            "bg_corr_p": [r.value for r in self.corr_rows] if self.corr_rows else None,
            "bg_corr_target": self.target.currentData(),
        }  # fmt: skip

    def set_state(self, d, emit=False):
        """Show a background dictionary (missing keys: defaults; the fit boxes of the rows stay)."""
        s = full_state(d)
        blockers = [QtCore.QSignalBlocker(w) for w in (self.on, self.corr, self.target)]
        try:
            self.bg_row.set_value(s["background"], emit=False)
            self.bgA_row.set_value(s["bg_A"], emit=False)
            self.bgalpha_row.set_value(s["bg_alpha"], emit=False)
            self.on.setChecked(bool(s["bg_on"]))
            for r in self.rows():
                r.setEnabled(bool(s["bg_on"]))
            self.sub_box.setEnabled(bool(s["bg_on"]))
            i = max(0, self.corr.findData(s["bg_corr"])) if s["bg_corr"] else 0
            if i == 0 and s["bg_corr"]:  # another S(q) set in a script: offer it under its own name
                self.corr.addItem(s["bg_corr"], s["bg_corr"])
                i = self.corr.count() - 1
            changed = self.corr.currentIndex() != i
            self.corr.setCurrentIndex(i)
            self.target.setCurrentIndex(max(0, self.target.findData(s["bg_corr_target"])))
            if changed or not self.corr_rows and self.corr_name():
                self._build_corr_rows(s["bg_corr_p"])
            else:
                for r, v in zip(self.corr_rows, s["bg_corr_p"] or []):
                    r.set_value(v, emit=False)
            self.target.setEnabled(bool(self.corr_name()))
        finally:
            del blockers
        self._update_formula()
        if emit:
            self.structure_changed.emit()

    def model_kwargs(self):
        return model_kwargs(self.state())

    def addresses(self):
        """``[(address, label, default lower, default upper)]`` of the fit parameters of the background."""
        out = []
        if self.on.isChecked():
            out += [("background", "background", "", ""), ("bg.A", "bg.A", "0", ""), ("bg.alpha", "bg.alpha", "0", "8")]
        if self.corr_rows and (self.on.isChecked() or self.target.currentData() == "all"):
            for r in self.corr_rows:
                lo, hi = r.bounds
                out.append((f"bg.corr.{r.name}", f"bg.corr.{r.name}", f"{lo:g}" if math.isfinite(lo) else "",
                            f"{hi:g}" if math.isfinite(hi) else ""))  # fmt: skip
        return out

    def row_of(self, address):
        """The row of a fit address of the background, or None."""
        if address == "background":
            return self.bg_row
        if address == "bg.A":
            return self.bgA_row
        if address == "bg.alpha":
            return self.bgalpha_row
        if address.startswith("bg.corr."):
            return self.corr_row(address[len("bg.corr."):])
        return None

    def label(self):
        parts = ["background" if self.on.isChecked() else "background (off)"]
        if self.corr_name():
            parts.append("× C(q)" if self.target.currentData() == "background" else "C(q) on all")
        if self.subtracted():
            parts.append(" −")
        return " ".join(parts)
