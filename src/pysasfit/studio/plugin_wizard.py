"""Plugin wizard: a dialog that writes a pySASstudio Python plugin with one or several functions.

For each function: the kind (form factor, structure factor, size distribution), name and label, the parameters
(name, meaning, unit, default, domain) and either a formula (numpy expression) or nothing, which writes a commented
skeleton to be completed in an editor. Options for form factors: amplitude (decoupling approximation), volume
(local monodisperse approximation, volume weighting) and anisotropy (ψ on the detector). A preview plot shows the
function for the default parameters while typing. "Write plugin" creates the plugin file, its tests and its data
sheet (:mod:`pysasfit.studio.plugin_template`); the model explorer then offers the functions at once.
"""

from __future__ import annotations

import html
import math
import os
import subprocess
import sys

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

from . import paths
from . import plugin_template as pt

PAR_COLUMNS = ("name", "meaning", "unit", "default", "lower", "upper")
_KIND_ITEMS = [("form factor  P(q)", "ff"), ("structure factor  S(q)", "sq"), ("size distribution  N(x)", "sd")]


def _num(text, default):
    t = text.strip().replace("∞", "inf").replace("−", "-")
    if not t:
        return default
    return float(t)


def _txt(v):
    return "" if (isinstance(v, float) and math.isinf(v)) else f"{v:g}"


def _new_function(kind, existing):
    base = {"ff": "my_form_factor", "sq": "my_structure_factor", "sd": "my_distribution"}[kind]
    name, i = base, 2
    while f"{kind}_{name}" in existing:
        name, i = f"{base}{i}", i + 1
    pars = {
        "ff": [pt.Parameter("R", "radius", "nm", 10.0, 0.0), pt.Parameter("eta", "scattering contrast Δρ", "", 1.0)],
        "sq": [pt.Parameter("R", "interaction radius", "nm", 10.0, 0.0),
               pt.Parameter("fp", "volume fraction", "", 0.1, 0.0, 1.0)],  # fmt: skip
        "sd": [pt.Parameter("N", "number density (∫ N(x) dx = N)", "", 1.0, 0.0),
               pt.Parameter("x0", "position", "nm", 10.0, 0.0), pt.Parameter("s", "width", "", 0.2, 0.0)],  # fmt: skip
    }[kind]
    return pt.Function(kind, name, label=name.replace("_", " "), parameters=pars)


class _Preview(QtWidgets.QWidget):
    """Small matplotlib plot of the function for its default parameters."""

    def __init__(self, parent=None):
        super().__init__(parent)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure

        self.fig = Figure(figsize=(4, 2.6), dpi=90)
        self.canvas = FigureCanvasQTAgg(self.fig)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.canvas)

    def show_values(self, f, x, y, message=""):
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        if y is not None:
            ax.plot(x, y, color="black", lw=1.4)
            if f.kind == "ff" and np.all(np.asarray(y) > 0):
                ax.set_xscale("log")
                ax.set_yscale("log")
            elif f.kind == "sq":
                ax.set_xscale("log")
        else:
            ax.text(0.5, 0.5, message, ha="center", va="center", transform=ax.transAxes, wrap=True, fontsize=9,
                    color="#666")  # fmt: skip
            ax.set_xticks([])
            ax.set_yticks([])
        ax.set_xlabel(f.variable if f else "")
        ax.set_ylabel({"ff": "P(q)", "sq": "S(q)", "sd": "N(x)"}.get(f.kind, "") if f else "")
        self.fig.tight_layout()
        self.canvas.draw_idle()


class PluginWizard(QtWidgets.QDialog):
    """The plugin wizard. ``on_written(files)`` is called after the plugin was written (``files``: dict of
    :func:`pysasfit.studio.plugin_template.write`); the explorer reloads its Python plugins there."""

    def __init__(self, parent=None, plugin=None, folder=None, on_written=None):
        super().__init__(parent)
        self.setWindowTitle("New pySASstudio plugin")
        self.resize(1180, 820)
        self.on_written = on_written
        self.plugin = plugin or pt.Plugin("my_plugin", label="My plugin", functions=[_new_function("ff", set())])
        self._cur = -1
        self._name_edited = plugin is not None
        self._loading = False
        self._timer = QtCore.QTimer(self, singleShot=True, interval=350)
        self._timer.timeout.connect(self._update_preview)

        lay = QtWidgets.QVBoxLayout(self)
        # ---- plugin
        box = QtWidgets.QGroupBox("Plugin")
        form = QtWidgets.QGridLayout(box)
        self.label = QtWidgets.QLineEdit()
        self.name = QtWidgets.QLineEdit()
        self.name.setToolTip("Python name of the plugin: file sasstudio_<name>.py")
        self.author = QtWidgets.QLineEdit()
        self.group = QtWidgets.QLineEdit()
        self.group.setToolTip("menu place 'Top/Sub' in the function menus (empty: Python plugins/<label>)")
        self.folder = QtWidgets.QLineEdit(folder or paths.user_plugin_dir())
        browse = QtWidgets.QToolButton(text="…")
        browse.clicked.connect(self._browse)
        self.description = QtWidgets.QPlainTextEdit()
        self.description.setPlaceholderText("description of the plugin (data sheet and file header)")
        self.description.setFixedHeight(48)
        self.references = QtWidgets.QPlainTextEdit()
        self.references.setPlaceholderText("references, one per line")
        self.references.setFixedHeight(48)
        form.addWidget(QtWidgets.QLabel("Label"), 0, 0)
        form.addWidget(self.label, 0, 1)
        form.addWidget(QtWidgets.QLabel("Name"), 0, 2)
        form.addWidget(self.name, 0, 3)
        form.addWidget(QtWidgets.QLabel("Author"), 0, 4)
        form.addWidget(self.author, 0, 5)
        form.addWidget(QtWidgets.QLabel("Menu"), 1, 0)
        form.addWidget(self.group, 1, 1)
        form.addWidget(QtWidgets.QLabel("Folder"), 1, 2)
        fl = QtWidgets.QHBoxLayout()
        fl.addWidget(self.folder, 1)
        fl.addWidget(browse)
        form.addLayout(fl, 1, 3, 1, 3)
        form.addWidget(self.description, 2, 0, 1, 3)
        form.addWidget(self.references, 2, 3, 1, 3)
        form.setColumnStretch(1, 2)
        form.setColumnStretch(3, 2)
        form.setColumnStretch(5, 1)
        lay.addWidget(box)

        # ---- functions | editor
        split = QtWidgets.QSplitter()
        left = QtWidgets.QWidget()
        lv = QtWidgets.QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        lv.addWidget(QtWidgets.QLabel("Functions"))
        self.flist = QtWidgets.QListWidget()
        lv.addWidget(self.flist, 1)
        add = QtWidgets.QToolButton(text="Add")
        add.setPopupMode(QtWidgets.QToolButton.ToolButtonPopupMode.InstantPopup)
        m = QtWidgets.QMenu(add)
        for text, kind in _KIND_ITEMS:
            m.addAction(text).triggered.connect(lambda _=False, k=kind: self._add(k))
        add.setMenu(m)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(add)
        for text, slot in (("Copy", self._duplicate), ("Remove", self._remove), ("▲", lambda: self._move(-1)),
                           ("▼", lambda: self._move(1))):  # fmt: skip
            b = QtWidgets.QToolButton(text=text)
            b.clicked.connect(slot)
            row.addWidget(b)
        row.addStretch(1)
        lv.addLayout(row)
        ul = QtWidgets.QLabel("Existing functions used")
        ul.setToolTip("functions of pySASstudio (SASfit plugins, Python ports, SasView models, other plugins) that the\n"
                      "formulas call by their short name, e.g. sphere(q, R=..., eta=...), sphere.amplitude(q, ...)")
        lv.addWidget(ul)
        self.utable = QtWidgets.QTableWidget(0, 2)
        self.utable.setHorizontalHeaderLabels(["short name", "function"])
        self.utable.verticalHeader().setVisible(False)
        self.utable.horizontalHeader().setStretchLastSection(True)
        self.utable.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.utable.setToolTip("double-click a short name to rename it")
        lv.addWidget(self.utable, 1)
        urow = QtWidgets.QHBoxLayout()
        b = QtWidgets.QToolButton(text="Add…")
        b.setToolTip("choose an existing function to call in the formulas")
        b.clicked.connect(self._add_use)
        urow.addWidget(b)
        b = QtWidgets.QToolButton(text="Remove")
        b.clicked.connect(self._remove_use)
        urow.addWidget(b)
        self.insert_btn = QtWidgets.QToolButton(text="Insert call")
        self.insert_btn.setPopupMode(QtWidgets.QToolButton.ToolButtonPopupMode.MenuButtonPopup)
        self.insert_btn.setToolTip("insert a call of the selected function, with all its parameters by name, into the\n"
                                   "formula field last used (then replace the parameter values by expressions)")
        im = QtWidgets.QMenu(self.insert_btn)
        for text, what in (("intensity / N(x)", ""), ("amplitude", "amplitude"), ("volume", "volume")):
            im.addAction(text).triggered.connect(lambda _=False, w=what: self._insert_call(w))
        self.insert_btn.setMenu(im)
        self.insert_btn.clicked.connect(lambda: self._insert_call(None))
        urow.addWidget(self.insert_btn)
        urow.addStretch(1)
        lv.addLayout(urow)
        split.addWidget(left)

        right = QtWidgets.QWidget()
        rv = QtWidgets.QVBoxLayout(right)
        rv.setContentsMargins(0, 0, 0, 0)
        g = QtWidgets.QGridLayout()
        self.kind = QtWidgets.QComboBox()
        for text, kind in _KIND_ITEMS:
            self.kind.addItem(text, kind)
        self.prefix = QtWidgets.QLabel("ff_")
        self.fname = QtWidgets.QLineEdit()
        self.flabel = QtWidgets.QLineEdit()
        self.fbrief = QtWidgets.QLineEdit()
        self.fbrief.setPlaceholderText("one line shown under the function in the explorer")
        g.addWidget(QtWidgets.QLabel("Kind"), 0, 0)
        g.addWidget(self.kind, 0, 1)
        g.addWidget(QtWidgets.QLabel("Name"), 0, 2)
        nl = QtWidgets.QHBoxLayout()
        nl.setSpacing(0)
        nl.addWidget(self.prefix)
        nl.addWidget(self.fname, 1)
        g.addLayout(nl, 0, 3)
        g.addWidget(QtWidgets.QLabel("Label"), 1, 0)
        g.addWidget(self.flabel, 1, 1)
        g.addWidget(QtWidgets.QLabel("Brief"), 1, 2)
        g.addWidget(self.fbrief, 1, 3)
        g.setColumnStretch(1, 1)
        g.setColumnStretch(3, 2)
        rv.addLayout(g)
        opts = QtWidgets.QHBoxLayout()
        self.aniso = QtWidgets.QCheckBox("anisotropic (ψ on the detector)")
        self.aniso.setToolTip("adds the parameter psi (deg); the formula may use psi (rad), qx = q cos ψ, qy = q sin ψ")
        self.has_amp = QtWidgets.QCheckBox("amplitude F(q)")
        self.has_amp.setToolTip("for the decoupling approximation with a structure factor")
        self.has_vol = QtWidgets.QCheckBox("volume V")
        self.has_vol.setToolTip("for the local monodisperse approximation and volume-weighted distributions")
        for w in (self.aniso, self.has_amp, self.has_vol):
            opts.addWidget(w)
        opts.addStretch(1)
        rv.addLayout(opts)

        pbox = QtWidgets.QGroupBox("Parameters  p[0], p[1], …   (empty lower/upper: no limit)")
        pl = QtWidgets.QVBoxLayout(pbox)
        self.ptable = QtWidgets.QTableWidget(0, len(PAR_COLUMNS))
        self.ptable.setHorizontalHeaderLabels(PAR_COLUMNS)
        self.ptable.verticalHeader().setDefaultSectionSize(22)
        hh = self.ptable.horizontalHeader()
        for c, wdt in ((0, 90), (2, 70), (3, 80), (4, 70), (5, 70)):
            hh.setSectionResizeMode(c, QtWidgets.QHeaderView.ResizeMode.Interactive)
            self.ptable.setColumnWidth(c, wdt)
        hh.setSectionResizeMode(1, QtWidgets.QHeaderView.ResizeMode.Stretch)
        pl.addWidget(self.ptable)
        prow = QtWidgets.QHBoxLayout()
        for text, slot in (("Add parameter", self._add_par), ("Remove", self._remove_par),
                           ("▲", lambda: self._move_par(-1)), ("▼", lambda: self._move_par(1))):  # fmt: skip
            b = QtWidgets.QToolButton(text=text)
            b.clicked.connect(slot)
            prow.addWidget(b)
        prow.addStretch(1)
        pl.addLayout(prow)
        rv.addWidget(pbox, 2)

        fbox = QtWidgets.QGroupBox("Formulas (numpy expressions; leave empty to write a skeleton to fill in an editor)")
        fg = QtWidgets.QGridLayout(fbox)
        self.f_i = QtWidgets.QPlainTextEdit()
        self.f_a = QtWidgets.QPlainTextEdit()
        self.f_v = QtWidgets.QPlainTextEdit()
        self.l_i = QtWidgets.QLabel("P(q) =")
        self.l_a = QtWidgets.QLabel("F(q) =")
        self.l_v = QtWidgets.QLabel("V =")
        for r, (lab, ed) in enumerate(((self.l_i, self.f_i), (self.l_a, self.f_a), (self.l_v, self.f_v))):
            ed.setFixedHeight(46)
            ed.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
            fg.addWidget(lab, r, 0, QtCore.Qt.AlignmentFlag.AlignTop)
            fg.addWidget(ed, r, 1)
        self.hint = QtWidgets.QLabel()
        self.hint.setWordWrap(True)
        self.hint.setStyleSheet("color: gray")
        fg.addWidget(self.hint, 3, 0, 1, 2)
        rv.addWidget(fbox, 2)
        split.addWidget(right)

        prev = QtWidgets.QWidget()
        pv = QtWidgets.QVBoxLayout(prev)
        pv.setContentsMargins(0, 0, 0, 0)
        pv.addWidget(QtWidgets.QLabel("Preview (default parameters)"))
        self.preview = _Preview()
        pv.addWidget(self.preview, 1)
        split.addWidget(prev)
        split.setSizes([190, 640, 350])
        lay.addWidget(split, 1)

        self.problems_label = QtWidgets.QLabel()
        self.problems_label.setWordWrap(True)
        self.problems_label.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.problems_label)
        bb = QtWidgets.QHBoxLayout()
        open_btn = QtWidgets.QPushButton("Open…")
        open_btn.setToolTip("continue a plugin written by the wizard (sasstudio_<name>.wizard.json)")
        code_btn = QtWidgets.QPushButton("Show code")
        self.tests = QtWidgets.QCheckBox("tests")
        self.tests.setChecked(True)
        self.sheet = QtWidgets.QCheckBox("data sheet")
        self.sheet.setChecked(True)
        self.write_btn = QtWidgets.QPushButton("Write plugin")
        self.write_btn.setDefault(True)
        close = QtWidgets.QPushButton("Close")
        bb.addWidget(open_btn)
        bb.addWidget(code_btn)
        bb.addStretch(1)
        bb.addWidget(self.tests)
        bb.addWidget(self.sheet)
        bb.addWidget(self.write_btn)
        bb.addWidget(close)
        lay.addLayout(bb)

        # ---- signals
        self.label.textEdited.connect(self._label_edited)
        self.name.textEdited.connect(lambda _t: setattr(self, "_name_edited", True))
        for w in (self.name, self.author, self.group, self.folder):
            w.textChanged.connect(self._changed)
        for w in (self.description, self.references):
            w.textChanged.connect(self._changed)
        self.flist.currentRowChanged.connect(self._select)
        self.kind.currentIndexChanged.connect(self._kind_changed)
        for w in (self.fname, self.flabel, self.fbrief):
            w.textChanged.connect(self._fchanged)
        for w in (self.aniso, self.has_amp, self.has_vol):
            w.toggled.connect(self._fchanged)
        for w in (self.f_i, self.f_a, self.f_v):
            w.textChanged.connect(self._fchanged)
        self.ptable.itemChanged.connect(self._fchanged)
        open_btn.clicked.connect(self._open)
        code_btn.clicked.connect(self._show_code)
        self.write_btn.clicked.connect(self.write)
        close.clicked.connect(self.reject)
        self.utable.itemChanged.connect(self._use_renamed)
        self._catalogue = None
        self._last_formula = self.f_i
        QtWidgets.QApplication.instance().focusChanged.connect(self._focus_changed)
        self.set_plugin(self.plugin)

    # ----------------------------------------------------------------- plugin
    def set_plugin(self, plugin):
        self._loading = True
        self.plugin = plugin
        self.label.setText(plugin.label)
        self.name.setText(plugin.name)
        self.author.setText(plugin.author)
        self.group.setText(plugin.group)
        self.description.setPlainText(plugin.description)
        self.references.setPlainText("\n".join(plugin.references))
        self._cur = -1
        self._fill_uses()
        self._loading = False
        self._refresh_list(0)

    def _label_edited(self, text):
        if not self._name_edited:
            self.name.setText(pt.suggest_name(text))
        self._changed()

    def _store_plugin(self):
        p = self.plugin
        self.group.setPlaceholderText(f"Python plugins/{self.label.text().strip() or self.name.text().strip()}")
        p.label = self.label.text().strip()
        p.name = self.name.text().strip()
        p.author = self.author.text().strip()
        p.group = self.group.text().strip()
        p.description = self.description.toPlainText().strip()
        p.references = [r.strip() for r in self.references.toPlainText().splitlines() if r.strip()]

    def _changed(self, *_):
        if not self._loading:
            self._store_plugin()
            self._check()

    def _browse(self):
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "Plugin folder", self.folder.text())
        if d:
            self.folder.setText(d)

    # -------------------------------------------------------------- functions
    def _refresh_list(self, select):
        self.flist.blockSignals(True)
        self.flist.clear()
        for f in self.plugin.functions:
            self.flist.addItem(f"{f.full_name}   ({pt.KINDS[f.kind]})")
        self.flist.blockSignals(False)
        if self.plugin.functions:
            self.flist.setCurrentRow(max(0, min(select, len(self.plugin.functions) - 1)))
            self._select(self.flist.currentRow())
        self._check()

    def _add(self, kind):
        self._store_function()
        existing = {f.full_name for f in self.plugin.functions}
        self.plugin.functions.append(_new_function(kind, existing))
        self._cur = -1
        self._refresh_list(len(self.plugin.functions) - 1)

    def _duplicate(self):
        if self._cur < 0:
            return
        import copy

        self._store_function()
        f = copy.deepcopy(self.plugin.functions[self._cur])
        existing = {x.full_name for x in self.plugin.functions}
        base, i = f.name.removeprefix(f"{f.kind}_"), 2
        while f"{f.kind}_{base}_{i}" in existing:
            i += 1
        f.name = f"{base}_{i}"
        self.plugin.functions.insert(self._cur + 1, f)
        self._cur = -1
        self._refresh_list(self.flist.currentRow() + 1)

    def _remove(self):
        i = self._cur
        if i < 0 or len(self.plugin.functions) <= 1:
            return
        del self.plugin.functions[i]
        self._cur = -1
        self._refresh_list(i)

    def _move(self, step):
        i = self._cur
        j = i + step
        if i < 0 or not (0 <= j < len(self.plugin.functions)):
            return
        self._store_function()
        fs = self.plugin.functions
        fs[i], fs[j] = fs[j], fs[i]
        self._cur = -1
        self._refresh_list(j)

    def _select(self, row):
        if row < 0 or row >= len(self.plugin.functions):
            return
        if self._cur >= 0 and self._cur != row:
            self._store_function()
        self._cur = row
        f = self.plugin.functions[row]
        self._loading = True
        self.kind.setCurrentIndex([k for _t, k in _KIND_ITEMS].index(f.kind))
        self.fname.setText(f.name.removeprefix(f"{f.kind}_"))
        self.flabel.setText(f.label)
        self.fbrief.setText(f.brief)
        self.aniso.setChecked(f.anisotropic)
        self.has_amp.setChecked(f.amplitude is not None)
        self.has_vol.setChecked(f.volume is not None)
        self.f_i.setPlainText(f.intensity)
        self.f_a.setPlainText(f.amplitude or "")
        self.f_v.setPlainText(f.volume or "")
        self.ptable.setRowCount(0)
        for prm in f.parameters:
            self._append_row(prm)
        self._loading = False
        self._kind_widgets()
        self._check()
        self._timer.start()

    def _append_row(self, prm):
        r = self.ptable.rowCount()
        self.ptable.insertRow(r)
        for c, v in enumerate((prm.name, prm.description, prm.unit, f"{prm.default:g}", _txt(prm.lower),
                               _txt(prm.upper))):  # fmt: skip
            self.ptable.setItem(r, c, QtWidgets.QTableWidgetItem(v))

    def _read_parameters(self):
        out, errs = [], []
        for r in range(self.ptable.rowCount()):
            cells = [(self.ptable.item(r, c).text() if self.ptable.item(r, c) else "") for c in range(len(PAR_COLUMNS))]
            name = cells[0].strip()
            if not name:
                continue
            try:
                out.append(pt.Parameter(name, cells[1].strip(), cells[2].strip(), _num(cells[3], 0.0),
                                        _num(cells[4], -math.inf), _num(cells[5], math.inf)))  # fmt: skip
            except ValueError:
                errs.append(f"parameter '{name}': default/lower/upper must be numbers")
        return out, errs

    def _store_function(self):
        if self._cur < 0 or self._cur >= len(self.plugin.functions) or self._loading:
            return []
        f = self.plugin.functions[self._cur]
        f.kind = self.kind.currentData()
        f.name = self.fname.text().strip()
        f.label = self.flabel.text().strip()
        f.brief = self.fbrief.text().strip()
        f.anisotropic = self.aniso.isChecked() and f.kind != "sd"
        f.intensity = self.f_i.toPlainText().strip()
        ff = f.kind == "ff"
        f.amplitude = self.f_a.toPlainText().strip() if ff and self.has_amp.isChecked() else None
        f.volume = self.f_v.toPlainText().strip() if ff and self.has_vol.isChecked() else None
        f.parameters, errs = self._read_parameters()
        item = self.flist.item(self._cur)
        if item is not None:
            item.setText(f"{f.full_name}   ({pt.KINDS[f.kind]})")
        return errs

    def _fchanged(self, *_):
        if self._loading:
            return
        self._kind_widgets()
        self._store_function()
        self._check()
        self._timer.start()

    def _kind_changed(self, *_):
        if self._loading:
            return
        self._fchanged()

    def _kind_widgets(self):
        kind = self.kind.currentData()
        self.prefix.setText(f"{kind}_")
        ff = kind == "ff"
        self.aniso.setEnabled(kind != "sd")
        self.has_amp.setEnabled(ff)
        self.has_vol.setEnabled(ff)
        self.l_i.setText({"ff": "P(q) =", "sq": "S(q) =", "sd": "N(x) ="}[kind])
        for lab, ed, on in ((self.l_a, self.f_a, self.has_amp.isChecked()), (self.l_v, self.f_v, self.has_vol.isChecked())):
            lab.setVisible(ff and on)
            ed.setVisible(ff and on)
        var = pt.VARIABLE[kind]
        extra = ", psi (rad), qx, qy" if (self.aniso.isChecked() and kind != "sd") else ""
        self.hint.setText(
            f"Names: {var}{extra}, the parameter names, numpy functions (exp, sqrt, sin, where, …, also np.<name>), "
            "scipy.special (j1, erf, gamma, …) and the helpers " + ", ".join(
                f"{h}: {d}" for h, (d, _c) in pt.HELPERS.items()) + ". The volume formula uses the parameter names "
            "(no q; x = the value of the distributed parameter). Powers: **. Existing functions (left, \"Existing functions used\"): short_name(q, name=value, …), "
            "short_name.amplitude(q, …), short_name.volume(x, …, dist=0)."
        )

    # -------------------------------------------------------------- parameters
    def _add_par(self):
        existing = {self.ptable.item(r, 0).text() for r in range(self.ptable.rowCount()) if self.ptable.item(r, 0)}
        i = 1
        while f"a{i}" in existing:
            i += 1
        self._append_row(pt.Parameter(f"a{i}", "", "", 1.0))
        self._fchanged()

    def _remove_par(self):
        r = self.ptable.currentRow()
        if r >= 0:
            self.ptable.removeRow(r)
            self._fchanged()

    def _move_par(self, step):
        r = self.ptable.currentRow()
        j = r + step
        if r < 0 or not (0 <= j < self.ptable.rowCount()):
            return
        self._loading = True
        for c in range(self.ptable.columnCount()):
            a, b = self.ptable.takeItem(r, c), self.ptable.takeItem(j, c)
            self.ptable.setItem(r, c, b)
            self.ptable.setItem(j, c, a)
        self._loading = False
        self.ptable.setCurrentCell(j, self.ptable.currentColumn())
        self._fchanged()

    # -------------------------------------------------------------- checks
    def problems(self):
        errs = self._store_function()
        self._store_plugin()
        return errs + pt.problems(self.plugin)

    def _check(self):
        probs = self.problems()
        if probs:
            self.problems_label.setText("<span style='color:#b00'>" + "<br>".join(html.escape(p) for p in probs[:6])
                                        + ("<br>…" if len(probs) > 6 else "") + "</span>")  # fmt: skip
        else:
            skel = [f.full_name for f in self.plugin.functions if not f.intensity]
            self.problems_label.setText(
                "<span style='color:#060'>Ready to write.</span>"
                + (f" Skeletons to complete in an editor: {', '.join(skel)}." if skel else "")
            )
        self.write_btn.setEnabled(not probs)
        return probs

    # ------------------------------------------------------------ existing functions
    def _fill_uses(self):
        was = self._loading
        self._loading = True
        self.utable.setRowCount(0)
        for u in self.plugin.uses:
            r = self.utable.rowCount()
            self.utable.insertRow(r)
            a = QtWidgets.QTableWidgetItem(u.alias)
            n = QtWidgets.QTableWidgetItem(u.name)
            n.setFlags(n.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            n.setToolTip(f"{u.label}\nparameters: {', '.join(u.parameters)}")
            a.setToolTip(n.toolTip())
            self.utable.setItem(r, 0, a)
            self.utable.setItem(r, 1, n)
        self.utable.resizeColumnToContents(0)
        self._loading = was

    def catalogue(self):
        """The functions that can be used (read once; SASfit headers, ports, SasView models, plugins)."""
        if self._catalogue is None:
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
            try:
                self._catalogue = pt.function_catalogue()
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
        return self._catalogue

    def _add_use(self):
        dlg = FunctionChooser(self.catalogue(), self)
        if dlg.exec() != QtWidgets.QDialog.DialogCode.Accepted or not dlg.selected():
            return
        taken = set(self.plugin.aliases) | {p.name for f in self.plugin.functions for p in f.all_parameters()}
        for name in dlg.selected():
            if name in {u.name for u in self.plugin.uses}:
                continue
            u = pt.describe_function(name, self._catalogue, taken)
            taken.add(u.alias)
            self.plugin.uses.append(u)
        self._fill_uses()
        self.utable.selectRow(self.utable.rowCount() - 1)
        self._check()

    def add_use(self, name, alias=None):
        """Use the existing function ``name`` (short name ``alias`` or a suggested one); returns its :class:`Uses`."""
        taken = set(self.plugin.aliases)
        u = pt.describe_function(name, self._catalogue, taken)
        if alias:
            u.alias = alias
        self.plugin.uses.append(u)
        self._fill_uses()
        self._check()
        return u

    def _remove_use(self):
        r = self.utable.currentRow()
        if 0 <= r < len(self.plugin.uses):
            del self.plugin.uses[r]
            self._fill_uses()
            self._check()
            self._timer.start()

    def _use_renamed(self, item):
        if self._loading or item.column() != 0:
            return
        r = item.row()
        if 0 <= r < len(self.plugin.uses):
            self.plugin.uses[r].alias = item.text().strip()
            self._check()
            self._timer.start()

    def _focus_changed(self, _old, new):
        if new in (self.f_i, self.f_a, self.f_v):
            self._last_formula = new

    def _insert_call(self, what):
        r = self.utable.currentRow()
        if not (0 <= r < len(self.plugin.uses)):
            if len(self.plugin.uses) == 1:
                r = 0
            else:
                QtWidgets.QMessageBox.information(self, "Insert call", "Select an existing function first.")
                return
        ed = self._last_formula if self._last_formula.isVisible() else self.f_i
        if what is None:  # main button: the call that fits the field
            what = {self.f_a: "amplitude", self.f_v: "volume"}.get(ed, "")
        kind = self.kind.currentData()
        text = self.plugin.uses[r].call(pt.VARIABLE.get(kind, "q"), what)
        ed.insertPlainText(text)
        ed.setFocus()

    def _update_preview(self):
        if self._cur < 0:
            return
        f = self.plugin.functions[self._cur]
        if not f.intensity:
            self.preview.show_values(f, None, None, "no formula: a skeleton will be written")
            return
        preview = pt.Plugin("preview", functions=[f], uses=list(self.plugin.uses))
        own = [x for x in pt.problems(preview)]
        if own:
            self.preview.show_values(f, None, None, own[0])
            return
        try:
            x = pt.default_grid(f)
            y = pt.evaluate(preview, 0, x)
            if not np.all(np.isfinite(y)):
                raise ValueError("values are not finite for the defaults")
        except Exception as exc:  # noqa: BLE001 -- shown in the plot
            self.preview.show_values(f, None, None, f"{type(exc).__name__}: {exc}")
            return
        self.preview.show_values(f, x, y)

    # -------------------------------------------------------------- files
    def _open(self):
        fn, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open plugin description", self.folder.text(),
                                                      "Wizard descriptions (*.wizard.json)")  # fmt: skip
        if not fn:
            return
        try:
            plugin = pt.load(fn)
        except Exception as exc:  # noqa: BLE001
            QtWidgets.QMessageBox.warning(self, "Open", f"The description could not be read:\n{exc}")
            return
        self._name_edited = True
        self.folder.setText(os.path.dirname(fn))
        self.set_plugin(plugin)

    def _show_code(self):
        if self.problems():
            QtWidgets.QMessageBox.information(self, "Code", "Fix the problems shown first.")
            return
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle(f"sasstudio_{self.plugin.name}.py")
        dlg.resize(900, 700)
        v = QtWidgets.QVBoxLayout(dlg)
        tabs = QtWidgets.QTabWidget()
        mono = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont)
        for title, text in (("plugin", pt.render_plugin(self.plugin)), ("tests", pt.render_test(self.plugin)),
                            ("data sheet", pt.render_sheet(self.plugin))):  # fmt: skip
            ed = QtWidgets.QPlainTextEdit(text)
            ed.setReadOnly(True)
            ed.setFont(mono)
            ed.setLineWrapMode(QtWidgets.QPlainTextEdit.LineWrapMode.NoWrap)
            tabs.addTab(ed, title)
        v.addWidget(tabs)
        b = QtWidgets.QPushButton("Close")
        b.clicked.connect(dlg.accept)
        v.addWidget(b, 0, QtCore.Qt.AlignmentFlag.AlignRight)
        dlg.exec()

    def write(self, ask=True):
        """Write the files (asks before overwriting a plugin file edited by hand); returns the files or None."""
        if self.problems():
            return None
        folder = os.path.abspath(os.path.expanduser(self.folder.text().strip() or paths.user_plugin_dir()))
        files = pt.paths_of(self.plugin, folder)
        if ask and os.path.exists(files["plugin"]):
            hand = pt.edited_by_hand(self.plugin, folder)
            text = (f"{files['plugin']} exists" + (" and was edited after the wizard wrote it" if hand else "")
                    + ".\nReplace it (and its tests and data sheet)?")  # fmt: skip
            icon = QtWidgets.QMessageBox.Icon.Warning if hand else QtWidgets.QMessageBox.Icon.Question
            box = QtWidgets.QMessageBox(icon, "Write plugin", text,
                                        QtWidgets.QMessageBox.StandardButton.Yes
                                        | QtWidgets.QMessageBox.StandardButton.Cancel, self)  # fmt: skip
            if box.exec() != QtWidgets.QMessageBox.StandardButton.Yes:
                return None
        try:
            written = pt.write(self.plugin, folder, tests=self.tests.isChecked(), sheet=self.sheet.isChecked())
        except Exception as exc:  # noqa: BLE001
            QtWidgets.QMessageBox.warning(self, "Write plugin", f"The plugin could not be written:\n{exc}")
            return None
        if self.on_written is not None:
            self.on_written(written)
        if ask:
            self._written_message(written, folder)
        return written

    def _written_message(self, written, folder):
        box = QtWidgets.QMessageBox(self)
        box.setWindowTitle("Plugin written")
        skel = [f.full_name for f in self.plugin.functions if not f.intensity
                or (f.amplitude == "") or (f.volume == "")]  # fmt: skip
        text = "Written:\n" + "\n".join(f"  {v}" for k, v in written.items())
        if folder not in paths.python_plugin_dirs():
            text += ("\n\nThis folder is not searched for plugins: add it to PYSASFIT_STUDIO_PLUGINS or write to "
                     f"{paths.user_plugin_dir()}.")  # fmt: skip
        if skel:
            text += f"\n\nComplete the skeletons of {', '.join(skel)} in an editor, then use Plugins › Reload plugins."
        box.setText(text)
        edit = box.addButton("Open in editor", QtWidgets.QMessageBox.ButtonRole.ActionRole)
        box.addButton(QtWidgets.QMessageBox.StandardButton.Ok)
        box.exec()
        if box.clickedButton() is edit:
            open_in_editor(written["plugin"])


class FunctionChooser(QtWidgets.QDialog):
    """Choose existing functions (all pySASstudio functions: SASfit plugins and built-ins, Python ports, SasView
    models, Python plugins) by searching their name, label and parameters."""

    def __init__(self, catalogue, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Existing functions to use")
        self.resize(760, 560)
        self.catalogue = catalogue
        lay = QtWidgets.QVBoxLayout(self)
        top = QtWidgets.QHBoxLayout()
        self.kind = QtWidgets.QComboBox()
        for text, k in (("all", ""), ("form factors", "ff"), ("structure factors", "sq"),
                        ("size distributions", "sd"), ("peaks", "peak")):  # fmt: skip
            self.kind.addItem(text, k)
        self.filter = QtWidgets.QLineEdit()
        self.filter.setPlaceholderText("search name, label, collection or parameter, e.g. sphere shell")
        self.filter.setClearButtonEnabled(True)
        top.addWidget(self.kind)
        top.addWidget(self.filter, 1)
        lay.addLayout(top)
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderLabels(["name", "label", "collection", "parameters"])
        self.tree.setRootIsDecorated(False)
        self.tree.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.setSortingEnabled(True)
        self.tree.sortByColumn(0, QtCore.Qt.SortOrder.AscendingOrder)
        lay.addWidget(self.tree, 1)
        self.count = QtWidgets.QLabel()
        self.count.setStyleSheet("color: gray")
        lay.addWidget(self.count)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok
                                        | QtWidgets.QDialogButtonBox.StandardButton.Cancel)  # fmt: skip
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.filter.textChanged.connect(self._fill)
        self.kind.currentIndexChanged.connect(self._fill)
        self.tree.itemDoubleClicked.connect(lambda *_: self.accept())
        self._fill()
        self.filter.setFocus()

    def _fill(self, *_):
        words = self.filter.text().lower().split()
        kind = self.kind.currentData()
        self.tree.setSortingEnabled(False)
        self.tree.clear()
        items = []
        for name, info in self.catalogue.items():
            if kind and name.split("_", 1)[0] != kind:
                continue
            pars = ", ".join(p.name for p in info.parameters)
            hay = f"{name} {info.label} {info.collection} {pars}".lower()
            if words and not all(w in hay for w in words):
                continue
            it = QtWidgets.QTreeWidgetItem([name, info.label or "", info.collection or "", pars])
            it.setToolTip(0, (getattr(info, "brief", "") or info.label or name))
            items.append(it)
            if len(items) >= 2000:
                break
        self.tree.addTopLevelItems(items)
        self.tree.setSortingEnabled(True)
        for c in range(3):
            self.tree.resizeColumnToContents(c)
        self.count.setText(f"{len(items)} of {len(self.catalogue)} functions"
                           + (" (first 2000 shown)" if len(items) >= 2000 else ""))  # fmt: skip
        if items:
            self.tree.setCurrentItem(self.tree.topLevelItem(0))

    def selected(self):
        return [it.text(0) for it in self.tree.selectedItems()]


def open_in_editor(path):
    """Open a file with the system's editor for its type (on Windows a .py file may be run instead of opened;
    then the folder is shown)."""
    if sys.platform.startswith("win"):
        try:
            os.startfile(path, "edit")  # noqa: S606 -- the user's own file
            return
        except OSError:
            subprocess.Popen(["explorer", "/select,", os.path.normpath(path)])  # noqa: S603, S607
            return
    QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(path))
