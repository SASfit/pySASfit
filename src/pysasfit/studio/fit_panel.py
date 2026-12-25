"""Fit panel of the model explorer: load a data set, choose the optimiser, constraints, priors, run.

The parameters to fit are ticked in the explorer next to each parameter (fit box); the bounds appear
beneath the box while it is ticked. The panel is a widget that docks into
:class:`pysasfit.studio.explorer.ModelExplorer`. It builds a :class:`pysasfit.studio.fitting.FitProblem`
from the model on screen and its data sets (several data sets as in SASfit: every contribution belongs to some of
them, every data set has its own background; parameters are common or separate per data set; global parameters
P1, P2 … drive model parameters through links ``c2.ff.R = 2 * P1``, see :mod:`.multidata`) and runs it in a thread, so the window stays responsive and the fit can be stopped. The result
is written back into the parameter fields.

Explorer interface used here: ``has_model``, ``parameter_entries``, ``fit_selection``, ``build_model``,
``snapshot``, ``restore``, ``apply_model_values``, ``set_data``, ``clear_data``, ``set_busy`` and ``data``.
The model is a mixture of contributions; with several contributions the parameters are labelled
``c1.ff.R``, ``c2.ff.R`` ... (``c1.scale``; ``ff.R`` with a single one), the background ones ``background``,
``bg.A``, ``bg.alpha``.
"""

from __future__ import annotations

import math
import os
import re
import threading
import time

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

from . import export, fitting, integration, multidata, profiling

__all__ = ["FitPanel"]


_TAB10 = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"]


def _bound(text, default):
    text = text.strip().replace(",", ".")
    if not text:
        return default
    return float(text)


class _LineList(QtWidgets.QWidget):
    """Constraints or priors: one per row, each with an on/off box (``#`` lines of the text are the rows switched off).

    Text interface as the plain text field it replaces: :meth:`toPlainText` / :meth:`setPlainText` (a row switched off
    is written as ``# <line>``), :meth:`setPlaceholderText`, signal ``textChanged``. The last row is always empty, for a
    new line; a row whose text is deleted disappears."""

    textChanged = QtCore.Signal()

    def __init__(self, what, parent=None):
        super().__init__(parent)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        self.table = QtWidgets.QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(["on", what])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setDefaultSectionSize(22)
        self.table.itemChanged.connect(self._changed)
        lay.addWidget(self.table, 1)
        self.help = QtWidgets.QLabel()
        self.help.setWordWrap(True)
        self.help.setStyleSheet("color: gray")
        self.help.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.help)
        self._busy = False
        self._ensure_empty_row()

    # ---- text interface
    def setPlaceholderText(self, text):
        self.help.setText(text)

    def placeholderText(self):
        return self.help.text()

    def setToolTip(self, text):
        super().setToolTip(text)
        self.table.setToolTip(text)

    def rows(self):
        """``[(on, text)]`` of the non-empty rows."""
        out = []
        for i in range(self.table.rowCount()):
            it = self.table.item(i, 1)
            text = it.text().strip() if it is not None else ""
            if text:
                box = self.table.item(i, 0)
                out.append((box is not None and box.checkState() == QtCore.Qt.CheckState.Checked, text))
        return out

    def active_lines(self):
        return [t for on, t in self.rows() if on]

    def toPlainText(self):
        return "\n".join(t if on else (t if t.startswith("#") else "# " + t) for on, t in self.rows())

    def setPlainText(self, text):
        self._busy = True
        self.table.setRowCount(0)
        for line in (text or "").splitlines():
            line = line.strip()
            if not line:
                continue
            on = not line.startswith("#")
            self._add_row(line if on else line.lstrip("#").strip() or line, on)
        self._busy = False
        self._ensure_empty_row()
        self.textChanged.emit()

    def set_enabled(self, index, on):
        """Switch row ``index`` (of :meth:`rows`) on or off."""
        k = -1
        for i in range(self.table.rowCount()):
            it = self.table.item(i, 1)
            if it is not None and it.text().strip():
                k += 1
                if k == index:
                    self.table.item(i, 0).setCheckState(QtCore.Qt.CheckState.Checked if on else QtCore.Qt.CheckState.Unchecked)
                    return

    def mark(self, index, note):
        """Grey italic text and a tooltip for row ``index`` (e.g. 'a penalty term with this optimiser'); '' clears."""
        k = -1
        for i in range(self.table.rowCount()):
            it = self.table.item(i, 1)
            if it is not None and it.text().strip():
                k += 1
                if k == index:
                    self._busy = True
                    f = it.font()
                    f.setItalic(bool(note))
                    it.setFont(f)
                    it.setToolTip(note)
                    self._busy = False
                    return

    # ---- rows
    def _add_row(self, text, on=True):
        i = self.table.rowCount()
        self.table.insertRow(i)
        box = QtWidgets.QTableWidgetItem("")
        box.setFlags(QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsEnabled)
        box.setCheckState(QtCore.Qt.CheckState.Checked if on else QtCore.Qt.CheckState.Unchecked)
        box.setToolTip("used in the fit (untick: kept but not used)")
        self.table.setItem(i, 0, box)
        self.table.setItem(i, 1, QtWidgets.QTableWidgetItem(text))

    def _ensure_empty_row(self):
        n = self.table.rowCount()
        last = self.table.item(n - 1, 1) if n else None
        if n == 0 or (last is not None and last.text().strip()):
            busy, self._busy = self._busy, True
            self._add_row("", True)
            self._busy = busy

    def _changed(self, item):
        if self._busy:
            return
        self._busy = True
        try:  # rows emptied by the user disappear (not the last one)
            for i in reversed(range(self.table.rowCount() - 1)):
                it = self.table.item(i, 1)
                if it is not None and not it.text().strip() and item.column() == 1 and i == item.row():
                    self.table.removeRow(i)
        finally:
            self._busy = False
        self._ensure_empty_row()
        self.textChanged.emit()


class _ParameterTable(QtWidgets.QTableWidget):
    """Table of the parameters to fit; ``toPlainText`` gives it as text (label [lower, upper] per line)."""

    def toPlainText(self):
        lines = ["parameters to fit   [lower, upper]", ""]
        for i in range(self.rowCount()):
            cells = [self.item(i, j).text() if self.item(i, j) is not None else "" for j in range(3)]
            if cells[1] or cells[2]:
                local = self.item(i, 3) is not None and self.item(i, 3).checkState() == QtCore.Qt.CheckState.Checked
                lines.append(f"{cells[0]:<22s} [{cells[1]}, {cells[2]}]" + ("  per data set" if local else ""))
            else:
                lines.append(cells[0])
        return "\n".join(lines)


class _FitThread(QtCore.QThread):
    progress = QtCore.Signal(int, float)
    snapshot = QtCore.Signal(object)  # live view: dict with the best point so far (see _on_best)
    done = QtCore.Signal(object)  # FitSummary or an exception

    SNAPSHOT_INTERVAL = 0.4  # s between two live-view updates (the plot need not follow every improvement)

    def __init__(self, problem, backend, algorithm, options, parent=None, live=False):
        super().__init__(parent)
        self.problem, self.backend, self.algorithm, self.options = problem, backend, algorithm, options
        self.cancel = threading.Event()
        self.live = live
        self._last = 0.0
        self._last_snap = -math.inf
        self.trace = []  # (evaluations, best chi2/dof) at every improvement
        self._ctx, self._offset = None, 0  # coarse to fine runs two fits: count the evaluations on

    def _on_best(self, ctx):
        """A new best point (called in this thread). The snapshot holds only copies and arrays the fit does not change
        again: the plot is drawn in the window's thread while the fit goes on."""
        if ctx is not self._ctx:
            if self._ctx is not None:
                self._offset += self._ctx.nfev
            self._ctx = ctx
        n = self._offset + ctx.nfev
        self.trace.append((n, ctx.best_chi2 / ctx.dof))
        now = time.monotonic()
        if now - self._last_snap < self.SNAPSHOT_INTERVAL:
            return
        self._last_snap = now
        self.snapshot.emit({"nfev": n, "chi2_red": ctx.best_chi2 / ctx.dof, "trace": list(self.trace),
                            "values": np.array(ctx.best_vals, float), "curves": ctx.best_curves()})

    def run(self):
        thread = self

        class _Callback:
            def __call__(self, n, chi2_red):
                now = time.monotonic()
                if now - thread._last > 0.1:  # the window need not hear about every evaluation
                    thread._last = now
                    thread.progress.emit(thread._offset + n, chi2_red)

        callback = _Callback()
        if self.live:
            callback.on_best = self._on_best
        try:
            result = self.problem.fit(self.backend, self.algorithm, callback=callback, cancel=self.cancel, **self.options)
        except Exception as exc:  # noqa: BLE001 -- shown in the panel
            result = exc
        self.done.emit(result)


class _LiveView(QtWidgets.QWidget):
    """'Progress' tab: data and the best model so far, chi²/dof against the evaluations, start and current values."""

    def __init__(self, parent=None):
        super().__init__(parent)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(2, 2, 2, 2)
        self.info = QtWidgets.QLabel("Start a fit: the best point found so far is shown here while it runs.")
        self.info.setWordWrap(True)
        lay.addWidget(self.info)
        split = QtWidgets.QSplitter()
        self.fig = self.canvas = None
        try:
            from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
            from matplotlib.figure import Figure

            self.fig = Figure(figsize=(4, 3), layout="constrained")
            gs = self.fig.add_gridspec(2, 1, height_ratios=[3, 1])
            self.ax = self.fig.add_subplot(gs[0])
            self.ax_chi = self.fig.add_subplot(gs[1])
            self.canvas = FigureCanvasQTAgg(self.fig)
            from ..core.docking import plot_panel
            split.addWidget(plot_panel(self.canvas, self))  # with the matplotlib toolbar, like every plot
            self.canvas.setMinimumHeight(180)
        except Exception:  # noqa: BLE001, S110 -- no matplotlib: the table alone
            pass
        self.table = QtWidgets.QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["parameter", "start", "best so far"])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        split.addWidget(self.table)
        split.setSizes([420, 220])
        lay.addWidget(split, 1)
        self._rows, self._names, self._lines = [], [], []
        self.logx = self.logy = True
        self.draws = 0  # number of plot updates (tests)

    def start(self, rows, names, logx=True, logy=True):
        """A new fit. ``rows``: [(index in the value vector, label, start value)] of the free parameters;
        ``names``: data set names."""
        self._rows, self._names, self._lines = list(rows), list(names), []
        self.logx, self.logy = logx, logy
        t = self.table
        t.setRowCount(len(self._rows))
        for r, (_i, label, v0) in enumerate(self._rows):
            for c, text in enumerate((label, f"{v0:.6g}", "")):
                t.setItem(r, c, QtWidgets.QTableWidgetItem(text))
        t.resizeColumnsToContents()
        self.info.setText("fitting … waiting for the first evaluation")
        if self.fig is not None:
            self.ax.clear()
            self.ax_chi.clear()
            self.canvas.draw_idle()

    def update_snapshot(self, snap, final=None):
        """Show a snapshot of :class:`_FitThread` (``final``: text for the finished fit)."""
        vals = snap.get("values")
        if vals is not None:
            for r, (i, _label, _v0) in enumerate(self._rows):
                if i < len(vals):
                    item = self.table.item(r, 2)
                    if item is not None:
                        item.setText(f"{vals[i]:.6g}")
        self.info.setText(final or f"fitting …  best so far after {snap['nfev']} evaluations:  chi²/dof = {snap['chi2_red']:.4g}")
        if self.fig is None:
            return
        curves = snap.get("curves") or []
        ax = self.ax
        if len(self._lines) != len(curves):  # first snapshot: data points and one model line per data set
            ax.clear()
            self._lines = []
            for k, (q, I, sig, Im) in enumerate(curves):
                color = _TAB10[k % len(_TAB10)]
                name = self._names[k] if k < len(self._names) else f"data {k + 1}"
                ax.errorbar(q, I, yerr=sig, fmt="o", ms=2.5, lw=0.6, color=color, alpha=0.45, label=name)
                (line,) = ax.plot(q, Im, "-", lw=1.6, color=color)
                self._lines.append(line)
            ax.set_xscale("log" if self.logx else "linear")
            if self.logy:
                ax.set_yscale("log", nonpositive="mask")
                pos = np.concatenate([np.asarray(I, float)[np.asarray(I, float) > 0] for _q, I, _s, _m in curves] or [[]])
                if pos.size:  # the data set the range, not the error bars reaching down to 0
                    ax.set_ylim(pos.min() / 2, pos.max() * 2)
                from matplotlib.ticker import NullFormatter

                ax.yaxis.set_minor_formatter(NullFormatter())  # minor labels overlap on a short log range
            ax.set_ylabel("I(q)", fontsize="small")
            ax.tick_params(labelsize="small")
            ax.grid(True, which="both", alpha=0.25)
            if len(curves) > 1:
                ax.legend(fontsize="small")
        else:
            for line, (q, _I, _s, Im) in zip(self._lines, curves):
                line.set_data(q, Im)
        trace = snap.get("trace") or []
        chi = self.ax_chi
        chi.clear()
        if trace:
            n, c = np.array(trace, float).T
            chi.step(n, c, where="post", color="#d62728", lw=1.4)
            if np.all(c > 0):
                chi.set_yscale("log")
        chi.set_xlabel("evaluations", fontsize="small")
        chi.set_ylabel("chi²/dof", fontsize="small")
        chi.tick_params(labelsize="small")
        chi.grid(True, which="both", alpha=0.25)
        self.canvas.draw_idle()
        self.draws += 1


class FitPanel(QtWidgets.QWidget):
    def __init__(self, explorer, parent=None):
        super().__init__(parent)
        self.explorer = explorer
        self._selection = []  # (address, label, lower text, upper text) of the parameters ticked in the explorer
        self._thread = None
        self._before = None  # parameter values before the last fit (for Undo)
        self._summary = None  # FitSummary of the last finished fit (for the export)
        self._problem = None
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 6, 4)
        lay.setSpacing(3)
        top_row = QtWidgets.QHBoxLayout()  # Fit, Undo and the status (filled below)
        lay.addLayout(top_row)

        # ---- data
        row = QtWidgets.QHBoxLayout()
        self.load_btn = QtWidgets.QPushButton("Add data…")
        self.load_btn.setToolTip(
            "q, I(q), sigma(q) columns (pysasfit.core.io.load_data) or SESANS files (.ses: spin-echo length, "
            "depolarisation / polarisation, wavelength); one or several files. Several data sets are fitted "
            "together: every contribution belongs to the data sets given in its tab ('contributes to data sets'), every "
            "data set has its own background"
        )
        self.load_btn.clicked.connect(self._load)
        self.remove_btn = QtWidgets.QPushButton("Remove")
        self.remove_btn.setToolTip("remove the data sets selected in the list")
        self.remove_btn.clicked.connect(self._remove)
        self.clear_btn = QtWidgets.QPushButton("Clear all")
        self.clear_btn.clicked.connect(self._clear)
        self.q_scale = QtWidgets.QLineEdit("1")
        self.q_scale.setFixedWidth(60)
        self.q_scale.setToolTip("factor applied to the q values of a file loaded next (e.g. 10 for 1/Å -> 1/nm)")
        self.data_label = QtWidgets.QLabel("no data")
        self.data_label.setSizePolicy(QtWidgets.QSizePolicy.Policy.Ignored, QtWidgets.QSizePolicy.Policy.Preferred)
        self.data_label.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        f = self.data_label.font()
        f.setBold(True)
        self.data_label.setFont(f)
        self.fit_qmin, self.fit_qmax = QtWidgets.QLineEdit(), QtWidgets.QLineEdit()
        for e in (self.fit_qmin, self.fit_qmax):
            e.setFixedWidth(70)
            e.setPlaceholderText("all")
            e.setToolTip("only data points inside this q range are fitted (empty: all); not applied to SESANS data")
        # the name of the data on its own line, so that it is always visible (full paths in the tooltip)
        drow = QtWidgets.QHBoxLayout()
        drow.addWidget(QtWidgets.QLabel("Data:"))
        drow.addWidget(self.data_label, 1)
        lay.addLayout(drow)
        for w in (self.load_btn, self.remove_btn, self.clear_btn, QtWidgets.QLabel("q ×"), self.q_scale):
            row.addWidget(w)
        row.addSpacing(8)
        row.addWidget(QtWidgets.QLabel("fit q range"))
        row.addWidget(self.fit_qmin)
        row.addWidget(QtWidgets.QLabel("…"))
        row.addWidget(self.fit_qmax)
        row.addStretch(1)
        lay.addLayout(row)
        self.data_list = QtWidgets.QListWidget()
        self.data_list.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.data_list.setMaximumHeight(64)
        self.data_list.setToolTip("data sets (numbered from 1: these numbers are used in 'contributes to data sets' and "
                                  "in links such as  background[2] = P3)")
        self.data_list.setVisible(False)
        lay.addWidget(self.data_list)

        # ---- method
        row = QtWidgets.QHBoxLayout()
        self.backend = QtWidgets.QComboBox()
        self.available = fitting.available_backends()
        for key, (label, _algs) in self.available.items():
            self.backend.addItem(label, key)
        self.algorithm = QtWidgets.QComboBox()
        self.backend.currentIndexChanged.connect(self._fill_algorithms)
        self.max_eval = QtWidgets.QSpinBox()
        self.max_eval.setRange(0, 10_000_000)
        self.max_eval.setSpecialValueText("auto")
        self.max_eval.setToolTip("maximum number of model evaluations (auto: backend default)")
        self.polish = QtWidgets.QCheckBox("refine")
        self.polish.setChecked(True)
        self.polish.setToolTip(
            "finish with a least-squares fit started at the best point found "
            "(reaches the minimum of chi² exactly and gives the errors)"
        )
        self.live = QtWidgets.QCheckBox("live view")
        self.live.setChecked(True)
        self.live.setToolTip(
            "show the best point found so far while the fit runs (tab 'Progress': data and model, chi²/dof against the "
            "evaluations, start and current values). Costs no extra model evaluations. Stop keeps that best point."
        )
        self.fit_btn = QtWidgets.QPushButton("Fit")
        self.fit_btn.setToolTip("start the fit; while it runs: stop it and keep the best point found so far")
        self.fit_btn.clicked.connect(self._fit_or_stop)
        self.undo_btn = QtWidgets.QPushButton("Undo fit")
        self.undo_btn.setEnabled(False)
        self.undo_btn.clicked.connect(self._undo)
        self.status = QtWidgets.QLabel("")
        self.status.setSizePolicy(QtWidgets.QSizePolicy.Policy.Ignored, QtWidgets.QSizePolicy.Policy.Preferred)
        self.fit_btn.setMinimumWidth(90)
        f = self.fit_btn.font()
        f.setBold(True)
        self.fit_btn.setFont(f)
        top_row.addWidget(self.fit_btn)
        top_row.addWidget(self.undo_btn)
        top_row.addWidget(self.status, 1)
        for w in (QtWidgets.QLabel("optimiser"), self.backend, self.algorithm):
            row.addWidget(w)
        row.addStretch(1)
        lay.addLayout(row)
        row = QtWidgets.QHBoxLayout()
        for w in (QtWidgets.QLabel("max evaluations"), self.max_eval, self.polish, self.live):
            row.addWidget(w)
        row.addStretch(1)
        lay.addLayout(row)
        row = QtWidgets.QHBoxLayout()
        self.bumps_label = QtWidgets.QLabel("bumps options")
        self.bumps_opts = QtWidgets.QLineEdit()
        self.bumps_opts.setPlaceholderText("e.g.  samples=100000, burn=200, pop=20, init=lhs, thin=2   (empty: defaults)")
        self.bumps_opts.setToolTip(
            "options of the bumps method, name=value separated by commas.\n"
            "dream: steps samples burn pop thin init(eps|lhs|cov|random) alpha outliers(none|iqr|grubbs|mahal) trim\n"
            "de: steps pop CR F ftol xtol     amoeba: steps starts radius xtol ftol jump\n"
            "lm, newton: steps starts ftol xtol jump     pt: steps nT Tmin Tmax CR burn"
        )
        row.addWidget(self.bumps_label)
        row.addWidget(self.bumps_opts, 1)
        lay.addLayout(row)
        self._fill_algorithms()

        # ---- speed-ups (both optional; the result is the same)
        row = QtWidgets.QHBoxLayout()
        self.vp = QtWidgets.QCheckBox("solve linear parameters (variable projection)")
        self.vp.setToolTip(
            "scale factors, the background and the amplitude N of a size distribution are not searched by the "
            "optimiser but solved exactly by linear least squares for every trial: fewer parameters, faster, "
            "more robust. Parameters used in a constraint or prior stay with the optimiser."
        )
        self.cache = QtWidgets.QCheckBox("cache form factors")
        self.cache.setToolTip(
            "remember the intensity of every contribution and the form factor on the integration nodes during the fit: "
            "a change of the size distribution, a scale or another contribution does not recompute them. "
            "The automatic integration range is rounded outwards to a 5 % geometric grid while fitting."
        )
        self.coarse = QtWidgets.QCheckBox("coarse to fine")
        self.coarse.setToolTip(
            "first fit with a cheap size-distribution integral (a quarter of the nodes, rtol >= 1e-3), then repeat from "
            "that result with the integration settings of the Integration dialog. Needs a size distribution; a global "
            "optimiser is followed by a least-squares refinement."
        )
        self.grid = QtWidgets.QCheckBox("fixed size grid")
        self.grid.setToolTip(
            "compute the form factor once on a fixed logarithmic grid of sizes and integrate every trial of the size "
            "distribution as a weighted sum on it (implies the cache). Fast when the distribution parameters change; "
            "the grid resolves the distribution with about n_x * 2 nodes (Integration dialog) and is rebuilt when the "
            "distribution leaves it. Not used with the local monodisperse approximation."
        )
        self.profile_btn = QtWidgets.QPushButton("Profile model")
        self.profile_btn.setToolTip("time one evaluation of the model: form factor, size distribution, structure factor, overhead")
        self.profile_btn.clicked.connect(self._profile)
        self.nodes_btn = QtWidgets.QPushButton("Check nodes")
        self.nodes_btn.setToolTip(
            "find the smallest number of integration nodes n_x per panel whose result agrees with a much finer integration "
            "to 1e-4; offers to use it"
        )
        self.nodes_btn.clicked.connect(self._check_nodes)
        self._cache_before = False  # the cache box as the user set it, while the fixed grid forces it on
        self._coarse_tip = self.coarse.toolTip()
        self.grid.toggled.connect(self._grid_toggled)
        self.coarse.toggled.connect(self._coarse_note)
        self.options_btn = QtWidgets.QToolButton()
        self.options_btn.setCheckable(True)
        self.options_btn.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.options_btn.setAutoRaise(True)
        self.options_btn.toggled.connect(self._options_toggled)
        lay.addWidget(self.options_btn)
        self.options_box = QtWidgets.QWidget()
        ol = QtWidgets.QGridLayout(self.options_box)
        ol.setContentsMargins(18, 0, 0, 0)
        ol.setVerticalSpacing(2)
        ol.addWidget(self.vp, 0, 0, 1, 2)
        ol.addWidget(self.cache, 1, 0)
        ol.addWidget(self.coarse, 1, 1)
        ol.addWidget(self.grid, 2, 0)
        brow = QtWidgets.QHBoxLayout()
        brow.addWidget(self.profile_btn)
        brow.addWidget(self.nodes_btn)
        brow.addStretch(1)
        ol.addLayout(brow, 3, 0, 1, 2)
        ol.setColumnStretch(2, 1)
        lay.addWidget(self.options_box)
        for w in (self.vp, self.cache, self.coarse, self.grid):
            w.toggled.connect(lambda _on: self._options_toggled(self.options_btn.isChecked()))
        self._options_toggled(False)

        # ---- tabs: Constraints (parameters to fit with their bounds, constraints), priors, global parameters, result
        self.summary = _ParameterTable(0, 4)
        self.summary.setHorizontalHeaderLabels(["parameter to fit", "lower", "upper", "per data set"])
        self.summary.verticalHeader().setVisible(False)
        self.summary.verticalHeader().setDefaultSectionSize(22)
        hh = self.summary.horizontalHeader()
        hh.setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.Stretch)
        for c in (1, 2, 3):
            hh.setSectionResizeMode(c, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.summary.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.DoubleClicked
                                     | QtWidgets.QAbstractItemView.EditTrigger.EditKeyPressed
                                     | QtWidgets.QAbstractItemView.EditTrigger.SelectedClicked)  # fmt: skip
        self.summary.setToolTip(
            "parameters ticked for fitting (fit box next to the parameter in the model panel). lower / upper: the bounds "
            "of the fit (double-click to edit; empty or ±inf: none). 'per data set': a separate value for every data set "
            "instead of one common value (with several data sets)"
        )
        self.summary.itemChanged.connect(self._local_toggled)
        self.summary.itemChanged.connect(self._bound_edited)
        self._local = set()  # addresses fitted separately per data set

        tabs = QtWidgets.QTabWidget()
        self.constraints = _LineList("constraint")
        self.constraints.setPlaceholderText(
            "one inequality or equality per line, e.g.\n   c1_ff_R + c1_ff_L < 100\n   c2_scale < c1_scale\n"
            "names: the parameter labels with '.' replaced by '_' (c1.ff.R -> c1_ff_R; with one contribution ff_R); "
            "the tooltip lists them"
        )
        self.priors = _LineList("prior")
        self.priors.setPlaceholderText(
            "priors, one per line (a term is added to chi²):\n"
            "   c1.ff.R  50  2               Gaussian: name mean sigma\n"
            "   c1.scale lognormal 1e-3 3    positive, known to a factor: name lognormal median factor\n"
            "   background halfnormal 0.1    small values preferred, >= 0: name halfnormal sigma\n"
            "   bg.A loguniform              every decade equally likely (lower bound > 0; not with scipy/DFO-LS)"
        )
        self.result = QtWidgets.QPlainTextEdit()
        self.result.setReadOnly(True)
        self.result.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
        cpage = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        cpage.addWidget(self.summary)
        cpage.addWidget(self.constraints)
        cpage.setStretchFactor(0, 3)
        cpage.setStretchFactor(1, 2)
        tabs.addTab(cpage, "Constraints")
        tabs.addTab(self.priors, "Priors")
        gpage = QtWidgets.QWidget()
        gl = QtWidgets.QVBoxLayout(gpage)
        gl.setContentsMargins(2, 2, 2, 2)
        grow = QtWidgets.QHBoxLayout()
        b = QtWidgets.QPushButton("Add P")
        b.setToolTip("a new global parameter P1, P2, …")
        b.clicked.connect(lambda: self.add_global())
        grow.addWidget(b)
        b = QtWidgets.QPushButton("Remove")
        b.clicked.connect(self._remove_global)
        grow.addWidget(b)
        grow.addStretch(1)
        gl.addLayout(grow)
        self.globals = QtWidgets.QTableWidget(0, 5)
        self.globals.setHorizontalHeaderLabels(["name", "value", "fit", "lower", "upper"])
        self.globals.verticalHeader().setVisible(False)
        self.globals.setMaximumHeight(130)
        self.globals.setToolTip("global parameters: fitted like any parameter, they drive the parameters linked to them below")
        self.globals.itemChanged.connect(self._globals_edited)
        gl.addWidget(self.globals)
        self.links_edit = QtWidgets.QPlainTextEdit()
        self.links_edit.setPlaceholderText(
            "links, one per line:  parameter = factor * P\n"
            "   c1.ff.R = P1              radius of contribution 1 = P1\n"
            "   c2.ff.R = 2 * P1          … of contribution 2 twice that\n"
            "   c1.sd.mu[2] = 0.5 * P2    only in data set 2\n"
            "   background[1,3] = P3      same background in data sets 1 and 3\n"
            "   c1.ff.L = P1 + P2         any expression: + - * / **, sqrt exp log sin cos tan atan …\n"
            "the parameter names are those of the fit table (ff.R, c1.ff.R, c1.scale, background, bg.A …)"
        )
        self.links_edit.textChanged.connect(self._links_edited)
        gl.addWidget(self.links_edit, 1)
        self.link_status = QtWidgets.QLabel("")
        self.link_status.setWordWrap(True)
        gl.addWidget(self.link_status)
        tabs.addTab(gpage, "Global parameters")
        self.result_page = QtWidgets.QWidget()
        page = QtWidgets.QVBoxLayout(self.result_page)
        page.setContentsMargins(0, 0, 0, 0)
        brow = QtWidgets.QHBoxLayout()
        self.export_btn = QtWidgets.QPushButton("Export result…")
        self.export_btn.setToolTip(
            "save the last fit: Excel workbook (parameters, correlation matrix, curve, plot), PDF/PNG summary page or CSV files"
        )
        self.export_btn.clicked.connect(self._export)
        self.copy_btn = QtWidgets.QPushButton("Copy summary image")
        self.copy_btn.setToolTip("copy the summary page (data, fit, residuals, parameters, correlation matrix) as a PNG to the clipboard")
        self.copy_btn.clicked.connect(self._copy_image)
        brow.addWidget(self.export_btn)
        brow.addWidget(self.copy_btn)
        brow.addStretch(1)
        page.addLayout(brow)
        page.addWidget(self.result, 1)
        tabs.addTab(self.result_page, "Result")
        self.progress_page = _LiveView()
        tabs.addTab(self.progress_page, "Progress")
        self.tabs = tabs
        lay.addWidget(tabs, 1)
        self.backend.currentIndexChanged.connect(lambda _i: self._check_compatibility(ask=True))
        self.algorithm.currentIndexChanged.connect(lambda _i: self._check_compatibility(ask=False))
        self.constraints.textChanged.connect(lambda: self._check_compatibility(ask=False))
        self.priors.textChanged.connect(lambda: self._check_compatibility(ask=False))
        self._update_buttons()

    # ------------------------------------------------------------------ selection
    def refresh_table(self):
        """Show the parameters ticked for fitting (called by the explorer when the model or a fit box changes)."""
        e = self.explorer
        self._selection = e.fit_selection() if e.has_model() else []
        multi = len(getattr(e, "datasets", [])) > 1
        t = self.summary
        t.blockSignals(True)
        t.setRowCount(0)
        for address, label, lo, hi in self._selection:
            i = t.rowCount()
            t.insertRow(i)
            for j, v in enumerate((label, lo or "-inf", hi or "inf")):
                it = QtWidgets.QTableWidgetItem(v)
                it.setData(QtCore.Qt.ItemDataRole.UserRole, address)
                if j == 0:
                    it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                else:
                    it.setToolTip("bound of the fit: double-click to edit (empty or ±inf: none)")
                t.setItem(i, j, it)
            loc = QtWidgets.QTableWidgetItem("")
            flags = QtCore.Qt.ItemFlag.ItemIsUserCheckable | (QtCore.Qt.ItemFlag.ItemIsEnabled if multi else QtCore.Qt.ItemFlag.NoItemFlags)
            loc.setFlags(flags)
            loc.setCheckState(QtCore.Qt.CheckState.Checked if address in self._local else QtCore.Qt.CheckState.Unchecked)
            loc.setData(QtCore.Qt.ItemDataRole.UserRole, address)
            t.setItem(i, 3, loc)
        if not self._selection:
            t.insertRow(0)
            it = QtWidgets.QTableWidgetItem("(none: tick the fit boxes next to the parameters)")
            it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            t.setItem(0, 0, it)
        t.setColumnHidden(3, not multi)
        t.blockSignals(False)
        names = [fitting._ident(label) for _a, label, *_ in e.parameter_entries()] if e.has_model() else []
        names += [g.name for g in self.global_parameters()]
        self.constraints.setToolTip("usable names: " + ", ".join(names))
        self.priors.setToolTip("usable names: " + ", ".join(names))
        self._update_buttons()

    def _bound_edited(self, item):
        """A lower / upper cell edited: the bound of the parameter row (as typed there; empty or ±inf: none)."""
        if item.column() not in (1, 2):
            return
        address = item.data(QtCore.Qt.ItemDataRole.UserRole)
        row = self.explorer._row(address) if address else None
        if row is None:
            return
        text = item.text().strip().replace(",", ".").replace("∞", "inf")
        if text.lower().lstrip("+-") in ("", "inf", "infinity"):
            text = ""
        else:
            try:
                float(text)
            except ValueError:
                self._message(f"{item.text()!r} is not a number", error=True)
                QtCore.QTimer.singleShot(0, self.refresh_table)
                return
        edit = row.lower if item.column() == 1 else row.upper
        edit.setText(text)
        row._on_bounds()  # emits boundsEdited: the table is refreshed

    # ---- optimiser and constraints / priors
    def _options_toggled(self, on):
        on = bool(on)
        used = [name for w, name in ((self.vp, "variable projection"), (self.cache, "cache"),
                                     (self.coarse, "coarse to fine"), (self.grid, "fixed size grid")) if w.isChecked()]  # fmt: skip
        self.options_btn.setArrowType(QtCore.Qt.ArrowType.DownArrow if on else QtCore.Qt.ArrowType.RightArrow)
        self.options_btn.setText("Options" + (f":  {', '.join(used)}" if used and not on else ""))
        self.options_box.setVisible(on)

    def _check_compatibility(self, ask=False):
        """Mark the constraints that are only penalty terms with the optimiser chosen; priors it cannot use (the
        log-uniform prior with least-squares optimisers) are switched off after a question (``ask``)."""
        backend, alg = self.backend.currentData(), self.algorithm.currentData()
        for k, (_on, text) in enumerate(self.constraints.rows()):
            mode = fitting.constraint_handling(backend, alg, "==" in text)
            self.constraints.mark(k, "" if mode == "native" else (
                "only a penalty term with this optimiser (exact: NLopt COBYLA, SLSQP, MMA, ISRES)" if mode == "penalty"
                else "augmented Lagrangian with this NLopt algorithm (exact: COBYLA, SLSQP, MMA, ISRES)"))  # fmt: skip
        bad = []
        for k, (on, text) in enumerate(self.priors.rows()):
            usable = fitting.prior_supported(fitting.prior_kind(text), backend, alg)
            self.priors.mark(k, "" if usable else f"cannot be used with {self.backend.currentText()}")
            if on and not usable:
                bad.append((k, text))
        if bad and ask:
            ans = QtWidgets.QMessageBox.question(
                self, "Priors", f"{self.backend.currentText()} cannot use these priors:\n\n"
                + "\n".join(f"  {t}" for _k, t in bad) + "\n\nSwitch them off? (They are kept and can be switched on again.)")
            if ans == QtWidgets.QMessageBox.StandardButton.Yes:
                for k, _t in bad:
                    self.priors.set_enabled(k, False)
        return bad

    def _local_toggled(self, item):
        if item.column() != 3:
            return
        address = item.data(QtCore.Qt.ItemDataRole.UserRole)
        if item.checkState() == QtCore.Qt.CheckState.Checked:
            self._local.add(address)
        else:
            self._local.discard(address)

    def local_addresses(self):
        return set(self._local)

    def set_local_addresses(self, addresses):
        self._local = set(addresses or ())
        self.refresh_table()

    # ------------------------------------------------------- global parameters
    def add_global(self, name=None, value=1.0, fit=True, lower="", upper=""):
        names = {g.name for g in self.global_parameters()}
        if name is None:
            k = 1
            while f"P{k}" in names:
                k += 1
            name = f"P{k}"
        t = self.globals
        t.blockSignals(True)
        i = t.rowCount()
        t.insertRow(i)
        t.setItem(i, 0, QtWidgets.QTableWidgetItem(name))
        t.setItem(i, 1, QtWidgets.QTableWidgetItem(f"{float(value):.6g}"))
        it = QtWidgets.QTableWidgetItem("")
        it.setFlags(QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsEnabled)
        it.setCheckState(QtCore.Qt.CheckState.Checked if fit else QtCore.Qt.CheckState.Unchecked)
        t.setItem(i, 2, it)
        t.setItem(i, 3, QtWidgets.QTableWidgetItem(str(lower)))
        t.setItem(i, 4, QtWidgets.QTableWidgetItem(str(upper)))
        t.blockSignals(False)
        self._globals_edited()
        return name

    def _remove_global(self):
        rows = sorted({ix.row() for ix in self.globals.selectedIndexes()}, reverse=True)
        if not rows and self.globals.rowCount():
            rows = [self.globals.rowCount() - 1]
        for r in rows:
            self.globals.removeRow(r)
        self._globals_edited()

    def global_parameters(self):
        """The global parameters of the table (:class:`~.multidata.GlobalParameter`); a bad number raises ValueError."""
        out = []
        t = self.globals
        for i in range(t.rowCount()):
            cell = lambda j: (t.item(i, j).text() if t.item(i, j) is not None else "").strip()  # noqa: E731
            name = cell(0)
            if not name:
                continue
            if not name.isidentifier():
                raise ValueError(f"global parameter '{name}': use a name like P1")
            try:
                value = float(cell(1).replace(",", "."))
                lo, hi = _bound(cell(3), -math.inf), _bound(cell(4), math.inf)
            except ValueError:
                raise ValueError(f"global parameter {name}: value, lower and upper must be numbers") from None
            fit = t.item(i, 2) is not None and t.item(i, 2).checkState() == QtCore.Qt.CheckState.Checked
            out.append(multidata.GlobalParameter(name, value, fit, lo, hi))
        return out

    def global_values(self):
        return {g.name: g.value for g in self.global_parameters()}

    def global_table_values(self):
        try:
            return [(g.name, g.value, g.fit, g.lower, g.upper) for g in self.global_parameters()]
        except ValueError:
            return []

    def set_global_table_values(self, rows, links=None):
        self.globals.blockSignals(True)
        self.globals.setRowCount(0)
        self.globals.blockSignals(False)
        for name, value, fit, lo, hi in rows:
            self.add_global(name, value, fit, "" if lo in (None, -math.inf) else f"{lo:g}",
                            "" if hi in (None, math.inf) else f"{hi:g}")
        if links is not None:
            self.links_edit.setPlainText(links)

    def set_global_value(self, name, value):
        t = self.globals
        for i in range(t.rowCount()):
            if t.item(i, 0) is not None and t.item(i, 0).text().strip() == name:
                t.blockSignals(True)
                t.item(i, 1).setText(f"{value:.6g}")
                t.blockSignals(False)

    def links(self):
        """Links of the text box (:class:`~.multidata.Link`); errors raise ValueError."""
        return multidata.parse_links(self.links_edit.toPlainText(), len(self._datasets()) or None)

    def link_message(self, text, error=False):
        self.link_status.setStyleSheet("color: #b00020;" if error else "color: gray;")
        self.link_status.setText(text)

    def _globals_edited(self, *_):
        try:
            self.global_parameters()
            self.link_message("")
        except ValueError as exc:
            self.link_message(str(exc), error=True)
            return
        self.refresh_table()
        if hasattr(self.explorer, "_schedule"):
            self.explorer._schedule()

    def _links_edited(self):
        try:
            links = self.links()
        except ValueError as exc:
            self.link_message(str(exc), error=True)
            return
        self.link_message(f"{len(links)} link(s)" if links else "")
        if hasattr(self.explorer, "_schedule"):
            self.explorer._schedule()

    # ------------------------------------------------------------- data sets
    def refresh_datasets(self):
        """The data sets of the explorer changed: list, label, buttons, table."""
        e = self.explorer
        self.data_list.clear()
        for k, d in enumerate(e.datasets):
            it = QtWidgets.QListWidgetItem(f"{k + 1}: {d['name']}  ({d['q'].size} points)")
            if len(e.datasets) > 1:
                it.setForeground(QtGui.QBrush(QtGui.QColor(_TAB10[k % 10])))
            self.data_list.addItem(it)
        self.data_list.setVisible(len(e.datasets) > 1)
        if not e.datasets:
            self.data_label.setText("no data")
        elif len(e.datasets) == 1:
            self.data_label.setText(f"{e.datasets[0]['name']}: {e.datasets[0]['q'].size} points")
        else:
            self.data_label.setText(f"{len(e.datasets)} data sets, {sum(d['q'].size for d in e.datasets)} points")
        self.refresh_table()

    def refresh_values(self):
        """(The values are shown next to the parameters in the explorer.)"""

    # ------------------------------------------------------------------- data
    def _load(self):
        fns, _ = QtWidgets.QFileDialog.getOpenFileNames(self, "Add data", "", "Data files (*.dat *.txt *.csv *.ses *.*);;All files (*)")
        if fns:
            self.load_files(fns)

    def load_files(self, fns, sesans_options=None):
        """Add data files (each a data set). SESANS files (:func:`pysasfit.core.sesans_io.is_sesans_file`) are read with
        :func:`load_sesans_file`; ``sesans_options`` (dict, see there) skips the dialog that asks for their units."""
        from ..core.io import load_data
        from ..core.sesans_io import is_sesans_file

        try:
            scale = float(self.q_scale.text().replace(",", "."))
        except ValueError:
            self._message("q × must be a number", error=True)
            return
        note = ""
        for fn in fns:
            try:
                if is_sesans_file(fn) and hasattr(self.explorer, "add_dataset"):
                    if not self.load_sesans_file(fn, sesans_options):
                        return
                    note = self.status.text()
                    continue
                q, I, s, dq = load_data(fn, q_scale=scale)
                if hasattr(self.explorer, "add_dataset"):
                    self.explorer.add_dataset(q, I, s, fn, dq=dq)  # dq: the q resolution, see the box "Resolution"
                    self.explorer.datasets[-1]["q_scale"] = scale      # for "Copy Python code"
                else:
                    self.explorer.set_data(q, I, s, fn)
            except Exception as exc:  # noqa: BLE001 -- file format problems etc.
                self._message(f"{fn}: {type(exc).__name__}: {exc}", error=True)
                return
        self.data_label.setToolTip("\n".join(fns))
        self._message(note)
        self._update_buttons()

    def load_sesans_file(self, fn, options=None):
        """Add a SESANS file as a data set. ``options``: ``length_unit`` (default: that of the explorer's q unit),
        ``delta_unit`` / ``wavelength_unit`` (override the file), ``thickness_cm``, ``observable`` ("G" or "P");
        None asks with a dialog. Returns False if cancelled."""
        from ..core.sesans_io import load_sesans
        from .transform_panel import LENGTH_OF_Q_UNIT, default_settings

        e = self.explorer
        unit = LENGTH_OF_Q_UNIT.get(e.units.currentText(), "nm") if hasattr(e, "units") else "nm"
        unit = {"Å": "A"}.get(unit, unit)
        if options is None:
            options = sesans_dialog(self, fn, unit)
            if options is None:
                return False
        opts = {"length_unit": unit, **options}
        obs = opts.pop("observable", "G")
        data = load_sesans(fn, **{k: v for k, v in opts.items() if v not in (None, "")})
        if not np.isfinite(data.thickness) and obs == "P":
            raise ValueError("the file gives no sample thickness: enter it")
        tr = default_settings("sesans" if obs == "G" else "sesans_p")
        tr["thickness"] = float(data.thickness) if np.isfinite(data.thickness) else 0.1
        lam = data.wavelength
        if np.all(np.isfinite(lam)):
            tr["wavelength"] = float(np.median(lam))
        else:
            lam = None
        if data.q_accept:  # SESANS resolution: z-acceptance in Q, or the acceptance angle (Q_max per λ)
            tr["accept"], tr["q_accept"] = "q", float(data.q_accept)
        elif data.theta_max:
            tr["accept"], tr["theta_max"] = "theta", float(data.theta_max)
        y, sig = data.observable(obs)
        e.add_dataset(data.delta, y, sig, fn, transform=tr,
                      sesans={"G": (data.G, data.dG), "P": (data.P, data.dP), "lam": lam,
                              "options": {**opts, "observable": obs}})  # fmt: skip
        self._message(f"{os.path.basename(fn)}: SESANS, {data.delta.size} spin-echo lengths "
                      f"{data.delta.min():.4g} … {data.delta.max():.4g} {data.length_unit}, t = {data.thickness:g} cm")
        return True

    def _remove(self):
        rows = sorted({i.row() for i in self.data_list.selectedIndexes()}, reverse=True)
        if not hasattr(self.explorer, "remove_dataset"):
            self._clear()
            return
        if not rows and len(self._datasets()) == 1:
            rows = [0]
        for r in rows:
            self.explorer.remove_dataset(r)
        self._update_buttons()

    def _clear(self):
        self.explorer.clear_data()
        self.data_label.setText("no data")
        self._update_buttons()

    def q_range(self):
        """Fit range (q min, q max) or None."""
        lo = _bound(self.fit_qmin.text(), -math.inf)
        hi = _bound(self.fit_qmax.text(), math.inf)
        return None if (lo == -math.inf and hi == math.inf) else (lo, hi)

    # ----------------------------------------------------------------- method
    def _fill_algorithms(self, *_):
        self.algorithm.clear()
        key = self.backend.currentData()
        self.polish.setVisible(key != "scipy")
        self.bumps_label.setVisible(key == "bumps")
        self.bumps_opts.setVisible(key == "bumps")
        algs = self.available.get(key, ("", {}))[1]
        for name, text in algs.items():
            self.algorithm.addItem(name or "default", name)
            self.algorithm.setItemData(self.algorithm.count() - 1, text, QtCore.Qt.ItemDataRole.ToolTipRole)

    def _update_buttons(self):
        busy = self._thread is not None
        ready = self.explorer.has_model() and self.explorer.data is not None
        self.fit_btn.setEnabled(ready or busy)
        self.fit_btn.setText("Stop" if busy else "Fit")
        self.load_btn.setEnabled(not busy)
        self.profile_btn.setEnabled(not busy)
        self.nodes_btn.setEnabled(not busy)
        self.clear_btn.setEnabled(not busy and self.explorer.data is not None)
        self.remove_btn.setEnabled(not busy and self.explorer.data is not None)
        have = self._summary is not None and self._problem is not None
        self.export_btn.setEnabled(have and not busy)
        self.copy_btn.setEnabled(have and not busy and export.have_matplotlib())

    def _message(self, text, error=False):
        self.status.setStyleSheet("color: #b00020;" if error else "")
        self.status.setText(text)

    # ------------------------------------------------------------------- fit
    def _datasets(self):
        """The data sets of the explorer (an explorer without ``datasets`` has one, ``data``)."""
        e = self.explorer
        ds = getattr(e, "datasets", None)
        if ds is not None:
            return ds
        return [e.data] if getattr(e, "data", None) is not None else []

    def _model_for(self, k):
        e = self.explorer
        return e.model_for(k) if hasattr(e, "model_for") else e.build_model()

    def _build_problem(self):
        e = self.explorer
        for name in ("_store_bg", "_apply_links_to_rows"):
            if hasattr(e, name):
                getattr(e, name)()
        problem = fitting.FitProblem()
        sets = self._datasets()
        n = len(sets)
        names = [d["name"] for d in sets]
        if len(set(names)) < n:  # labels of separate parameters need distinct names
            names = [f"{k + 1}" for k in range(n)]
        for k, d in enumerate(sets):
            m = self._model_for(k)
            if not any(m.is_active(i) for i in range(len(m.contributions))):
                raise ValueError(f"data set {k + 1} ({d['name']}) has no contribution: see 'contributes to data sets'")
            rng = self.q_range() if d.get("domain", "q") == "q" else None     # the fit q range is not one of δ
            problem.add_dataset((d["q"], d["I"], d["sigma"]), m, name=names[k], q_range=rng)
        model = problem.datasets[0].model
        self.refresh_table()
        links = self.links()
        amap = e.label_map() if hasattr(e, "label_map") else {lab: a for a, lab, *_ in e.parameter_entries()}
        linked = {}  # address -> data sets (None = all) driven by links
        for ln in links:
            if ln.target not in amap:
                raise ValueError(f"link '{ln.text}': unknown parameter '{ln.target}'")
            linked.setdefault(amap[ln.target], set()).update(range(n) if ln.datasets is None else ln.datasets)
        for address, label, lo_text, hi_text in self._selection:
            try:
                lo, hi = _bound(lo_text, -math.inf), _bound(hi_text, math.inf)
            except ValueError:
                raise ValueError(f"{label}: lower/upper must be numbers") from None
            if not lo < hi:
                raise ValueError(f"{label}: lower must be smaller than upper")
            free = [k for k in range(n) if k not in linked.get(address, set())]
            if not free:
                continue  # set by a link in every data set
            if address in self._local and n > 1:
                base = label
                for k in free:
                    problem.add_parameter(address, [k], lower=lo, upper=hi, label=f"{base}[{problem.datasets[k].name}]")
            else:
                problem.add_parameter(address, free, lower=lo, upper=hi, label=label)
        # values that differ per data set (separate parameters of an earlier fit) are the start values there
        for k, ov in getattr(e, "overrides", {}).items():
            for a, v in ov.items():
                if k < n:
                    try:
                        problem._remember(k, a)
                        problem._base[(k, a)] = float(v)
                    except KeyError:
                        pass
                    for p in problem.parameters:
                        if p.address == a and p.datasets == (k,):
                            p.value = float(v)
        glob = {g.name: g for g in self.global_parameters()}
        used = set().union(*[ln.names for ln in links]) if links else set()
        for name in used:
            if name not in glob:
                raise ValueError(f"global parameter '{name}' is used in a link but not in the table")
        for g in glob.values():
            if g.name in used:
                problem.add_global(g.name, g.value, g.lower, g.upper, fixed=not g.fit)
        for ln in links:
            if ln.factor is not None:
                problem.link(ln.name, amap[ln.target], ln.datasets, ln.factor)
            else:
                problem.link_expression(amap[ln.target], ln.expression, ln.datasets, label=ln.target)
        if not any(not p.fixed for p in problem.parameters):
            raise ValueError("tick the fit boxes of the parameters to fit (or fit a global parameter)")
        for line in self.constraints.active_lines():
            if not line.startswith("#"):
                problem.add_constraint(line)
        for line in self.priors.active_lines():
            if not line.startswith("#"):
                problem.add_prior_text(line)
        return problem, model

    def python_fit_code(self, sc, n):
        """Add the fit as set up here to the script ``sc`` (data sets ``q1, I1, s1`` ... and models ``model1`` ... are
        defined there): the same FitProblem as :meth:`_build_problem`, the method and its options."""
        from ..core.pycode import Code, call, lit

        try:
            self._build_problem()                       # the same checks as the Fit button
        except (ValueError, KeyError) as exc:
            sc.comment(f"no fit: {exc.args[0] if exc.args else exc}")
            return
        e = self.explorer
        sc.imp("from pysasfit.studio.fitting import FitProblem")
        sc.comment("the fit problem as in the Fit panel")
        sc.add("problem = FitProblem()")
        sets = self._datasets()
        names = [d["name"] for d in sets]
        if len(set(names)) < n:
            names = [f"{k + 1}" for k in range(n)]
        rng = self.q_range()
        for k in range(n):
            rk = rng if sets[k].get("domain", "q") == "q" else None
            sc.add(call("problem.add_dataset", Code(f"(q{k + 1}, I{k + 1}, s{k + 1})"), Code(f"model{k + 1}"),
                        name=names[k], q_range=rk))
        links = self.links()
        amap = e.label_map() if hasattr(e, "label_map") else {lab: a for a, lab, *_ in e.parameter_entries()}
        linked = {}
        for ln in links:
            linked.setdefault(amap[ln.target], set()).update(range(n) if ln.datasets is None else ln.datasets)
        for address, label, lo_text, hi_text in self._selection:
            lo, hi = _bound(lo_text, -math.inf), _bound(hi_text, math.inf)
            free = [k for k in range(n) if k not in linked.get(address, set())]
            if not free:
                continue
            bounds = {}
            if lo != -math.inf:
                bounds["lower"] = lo
            if hi != math.inf:
                bounds["upper"] = hi
            if address in self._local and n > 1:
                for k in free:
                    sc.add(call("problem.add_parameter", address, [k], label=f"{label}[{names[k]}]", **bounds))
            else:
                sc.add(call("problem.add_parameter", address, free, label=label, **bounds))
        starts = [(k, a, float(v)) for k, ov in getattr(e, "overrides", {}).items() for a, v in ov.items() if k < n]
        if starts:
            sc.comment("start values that differ per data set (separate parameters of an earlier fit)")
            for k, a, v in starts:
                sc.add(f"problem._remember({k}, {a!r})", f"problem._base[({k}, {a!r})] = {lit(v)}",
                       f"for p in problem.parameters:",
                       f"    if p.address == {a!r} and p.datasets == ({k},):",
                       f"        p.value = {lit(v)}")
        glob = {g.name: g for g in self.global_parameters()}
        used = set().union(*[ln.names for ln in links]) if links else set()
        for g in glob.values():
            if g.name in used:
                kw = {}
                if g.lower != -math.inf:
                    kw["lower"] = g.lower
                if g.upper != math.inf:
                    kw["upper"] = g.upper
                if not g.fit:
                    kw["fixed"] = True
                sc.add(call("problem.add_global", g.name, g.value, **kw))
        for ln in links:
            ds = None if ln.datasets is None else list(ln.datasets)
            if ln.factor is not None:
                sc.add(call("problem.link", ln.name, amap[ln.target], ds, ln.factor))
            else:
                sc.add(call("problem.link_expression", amap[ln.target], ln.expression, ds, label=ln.target))
        for line in self.constraints.active_lines():
            if not line.startswith("#"):
                sc.add(f"problem.add_constraint({line!r})")
        for line in self.priors.active_lines():
            if not line.startswith("#"):
                sc.add(f"problem.add_prior_text({line!r})")
        options = {}
        if self.max_eval.value():
            options["maxeval"] = self.max_eval.value()
        if self.backend.currentData() != "scipy" and self.polish.isChecked():
            options["polish"] = True
        if self.backend.currentData() == "bumps" and self.bumps_opts.text().strip():
            options["bumps"] = fitting.parse_option_text(self.bumps_opts.text())
        for key, box in (("vp", self.vp), ("cache", self.cache), ("coarse", self.coarse), ("grid", self.grid)):
            if box.isChecked():
                options[key] = True
        sc.comment(f"fit ({self.backend.currentText()}, {self.algorithm.currentText()})")
        sc.add(call("summary = problem.fit", self.backend.currentData(), self.algorithm.currentData(), **options),
               "print(summary.text())",
               "# the fitted values are now in the contributions and models above")

    def _fit_or_stop(self):
        if self._thread is not None:
            self._thread.cancel.set()
            self._message("stopping …")
            return
        try:
            problem, model = self._build_problem()
        except (ValueError, KeyError) as exc:
            self._message(str(exc.args[0]), error=True)
            return
        e = self.explorer
        self._before = e.snapshot()
        options = {}
        if self.max_eval.value():
            options["maxeval"] = self.max_eval.value()
        if self.backend.currentData() != "scipy" and self.polish.isChecked():
            options["polish"] = True
        if self.backend.currentData() == "bumps" and self.bumps_opts.text().strip():
            try:
                options["bumps"] = fitting.parse_option_text(self.bumps_opts.text())
            except ValueError as exc:
                self._message(str(exc), error=True)
                return
        if self.vp.isChecked():
            options["vp"] = True
        if self.cache.isChecked():
            options["cache"] = True
        if self.coarse.isChecked():
            options["coarse"] = True
        if self.grid.isChecked():
            options["grid"] = True
        self._problem, self._model = problem, model
        live = self.live.isChecked()
        self._thread = _FitThread(problem, self.backend.currentData(), self.algorithm.currentData(), options, self,
                                  live=live)  # fmt: skip
        self._thread.progress.connect(
            lambda n, c: self._message(f"fitting …  {n} evaluations, chi²/dof ≈ {c:.4g}"))
        self._thread.done.connect(self._finished)
        if live:
            self._start_live(problem)
            self._thread.snapshot.connect(self.progress_page.update_snapshot)
        e.set_busy(True)
        self._update_buttons()
        self._message("fitting …")
        self._thread.start()

    def _finished(self, result):
        thread, self._thread = self._thread, None
        thread.wait()
        thread.deleteLater()
        e = self.explorer
        e.set_busy(False)
        self._update_buttons()
        if isinstance(result, Exception):
            self._message(f"{type(result).__name__}: {result}", error=True)
            self._restore()
            return
        self._write_back(self._problem)
        self._summary = result
        self.result.setPlainText(result.text())
        stopped = "cancelled" in result.message
        if thread.live:
            self._final_live(thread, result, stopped)
        if not stopped:
            self.tabs.setCurrentWidget(self.result_page)
        self.undo_btn.setEnabled(True)
        self._update_buttons()
        if stopped:
            self._message(f"stopped after {result.nfev} evaluations: best point so far kept, chi²/dof = {result.chi2_red:.4g}"
                          "   (Undo fit restores the start values)")
        else:
            self._message(
                f"{'converged' if result.success else 'NOT converged: ' + result.message}   chi²/dof = {result.chi2_red:.4g}",
                error=not result.success,
            )

    def _start_live(self, problem):
        """Prepare the Progress tab for the fit of ``problem`` and show it."""
        rows = [(i, p.label, float(p.value)) for i, p in enumerate(problem.parameters) if not p.fixed]
        e = self.explorer
        logx = e.logx.isChecked() if hasattr(e, "logx") else True
        logy = e.logy.isChecked() if hasattr(e, "logy") else True
        self.progress_page.start(rows, [d.name for d in problem.datasets], logx, logy)
        self.tabs.setCurrentWidget(self.progress_page)

    def _final_live(self, thread, result, stopped):
        """The finished fit in the Progress tab: the final curves (after a refinement, they differ from the last
        snapshot) and values."""
        problem = self._problem
        curves = [(d.q, d.I, d.sigma, np.asarray(Im, float)) for d, (_q, Im) in zip(problem.datasets, result.curves)]
        trace = list(thread.trace)
        n_total = thread._offset + (thread._ctx.nfev if thread._ctx is not None else 0)
        if trace and n_total > trace[-1][0]:
            trace.append((n_total, trace[-1][1]))
        values = np.array([p.value for p in problem.parameters], float)
        state = "stopped: best point so far kept" if stopped else ("converged" if result.success else "NOT converged")
        self.progress_page.update_snapshot(
            {"nfev": result.nfev, "chi2_red": result.chi2_red, "trace": trace, "values": values, "curves": curves},
            final=f"{state}   {result.nfev} evaluations,  chi²/dof = {result.chi2_red:.4g}",
        )

    def _write_back(self, problem):
        """Fitted values into the explorer: common values into the rows, separate ones per data set as overrides,
        backgrounds per data set, global parameters into their table."""
        e = self.explorer
        n = len(problem.datasets)
        if not hasattr(e, "datasets"):  # an explorer with one data set and no per-data-set values
            for p in problem.parameters:
                if not p.address:
                    self.set_global_value(p.label, p.value)
            problem.apply(0)
            e.apply_model_values(problem.datasets[0].model)
            return
        overrides = {}
        for p in problem.parameters:
            if p.address and len(p.datasets) == 1 and n > 1 and p.address in self._local:
                overrides.setdefault(p.datasets[0], {})[p.address] = p.value
            if not p.address:
                self.set_global_value(p.label, p.value)
        for k in range(n):
            problem.apply(k)
            m = problem.datasets[k].model
            if k < len(e.datasets):
                e.datasets[k]["bg"] = e.background_from_model(m, k)
        # values of the contributions (shared objects): those of the current data set; the scale rows from its model
        cur = min(e.current_ds, n - 1) if e.datasets else 0
        problem.apply(cur)
        m = problem.datasets[cur].model
        e.overrides = overrides
        for p, s_ in zip(e.models(), m.scales):
            p.scale_row.set_value(s_, emit=False)
        if e.datasets:
            e._load_bg(e.current_ds)
        else:
            e.bg_panel.set_state(e.background_from_model(m))
        e.after_fit()

    # ------------------------------------------------- combining the speed-ups
    def cache_requested(self):
        """The cache box as the user set it (the fixed grid ticks it without the user asking for it)."""
        return self._cache_before if self.grid.isChecked() else self.cache.isChecked()

    def _grid_toggled(self, on):
        """The fixed grid stores its form factors in the cache: tick and lock the cache box meanwhile."""
        if on:
            self._cache_before = self.cache.isChecked()
            self.cache.setChecked(True)
            self.cache.setEnabled(False)
            self.cache.setToolTip("switched on by the fixed size grid, which keeps its form factors in the cache")
        else:
            self.cache.setEnabled(True)
            self.cache.setChecked(self._cache_before)
            self.cache.setToolTip(
                "remember the intensity of every contribution and the form factor on the integration nodes during the "
                "fit: a change of the size distribution, a scale or another contribution does not recompute them. "
                "The automatic integration range is rounded outwards to a 5 % geometric grid while fitting."
            )
        self._coarse_note()

    def _coarse_note(self, *_):
        both = self.grid.isChecked() and self.coarse.isChecked()
        note = (
            "\n\nWith the fixed size grid this only helps when form-factor parameters (length, thickness, ...) are "
            "fitted too: for distribution parameters alone the grid is already cheap, and the second stage would build "
            "a second, finer grid."
        )
        self.coarse.setToolTip(self._coarse_tip + (note if self.grid.isChecked() else ""))
        if both:
            self._message("coarse to fine plus fixed grid: useful only if form-factor parameters are fitted")

    # ---------------------------------------------------------- speed analysis
    def _model_q(self):
        """q values used for timing and for the node check: the data (inside the fit range) or the curve shown."""
        d = self.explorer.data
        qs = [np.asarray(x["q"], float) for x in self._datasets() if x.get("domain", "q") == "q"]
        if d is not None and qs:
            q = np.concatenate(qs)
            rng = self.q_range()
            if rng is not None:
                q = q[(q >= rng[0]) & (q <= rng[1])]
            if q.size:
                return q
        return self.explorer._q()

    def _show_text(self, text):
        self.result.setPlainText(text)
        self.tabs.setCurrentWidget(self.result_page)

    def _profile(self):
        if self._thread is not None or not self.explorer.has_model():
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            q = self._model_q()
            self.refresh_table()
            res = profiling.profile_model(self.explorer.build_model(), q)
            text = profiling.format_profile(res, n_free=len(self._selection) or None)
        except Exception as exc:  # noqa: BLE001 -- shown in the panel
            self._message(f"{type(exc).__name__}: {exc}", error=True)
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self._show_text(text)
        self._message(f"one evaluation: {res['total'] * 1e3:.3g} ms")

    def _check_nodes(self):
        if self._thread is not None or not self.explorer.has_model():
            return
        e = self.explorer
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            q = self._model_q()
            results = []
            for i, c in enumerate(e.build_model().contributions):
                if c.sd is not None:
                    label = f"contribution {i + 1} ({c.ff.name} over {c.sd.name})"
                    results.append((label, integration.suggest_n_x(c, q)))
        except Exception as exc:  # noqa: BLE001 -- shown in the panel
            self._message(f"{type(exc).__name__}: {exc}", error=True)
            return
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if not results:
            self._message("no contribution has a size distribution", error=True)
            return
        self._show_text(integration.format_node_check(results))
        found = [r["n_x"] for _l, r in results if r["n_x"] is not None]
        current = e.integration["n_x"]
        if not found or len(found) < sum(1 for _l, r in results if not r.get("note")):
            self._message("node check done (see Result tab)")
            return
        n = max(found)
        if n == current:
            self._message(f"n_x = {current} is already the smallest sufficient value")
            return
        answer = QtWidgets.QMessageBox.question(
            self, "Integration nodes", f"n_x = {n} is enough (now {current}). Use it in the integration settings?"
        )
        if answer == QtWidgets.QMessageBox.StandardButton.Yes:
            e.integration = {**e.integration, "n_x": int(n)}
            for p in e.panels():
                p.apply_integration(e.integration)
            e._schedule()
            self._message(f"n_x = {n} in use (Settings > Integration to change)")

    # ------------------------------------------------------------------ export
    def _dist_power(self):
        """The weight p of N(x) x^p set in the explorer's size-distribution dock (default 3 without an explorer dock)."""
        box = getattr(self.explorer, "dist_xpow", None)
        try:
            return float(box.value())
        except (AttributeError, TypeError, ValueError):
            return export.DISTRIBUTION_POWER

    def _export(self):
        if self._summary is None or self._problem is None:
            return
        filters = {}
        if export.have_xlsx():
            filters["Excel workbook (*.xlsx)"] = ".xlsx"
        if export.have_matplotlib():
            filters["PDF summary page (*.pdf)"] = ".pdf"
            filters["PNG picture (*.png)"] = ".png"
        filters["CSV files (*.csv)"] = ".csv"
        name = re.sub(r"\W+", "_", str(self._problem.datasets[0].name)).strip("_") or "fit"
        fn, chosen = QtWidgets.QFileDialog.getSaveFileName(
            self, "Export fit result", name + "_fit" + next(iter(filters.values())), ";;".join(filters)
        )
        if not fn:
            return
        suffix = filters.get(chosen, ".csv")
        ext = fn[fn.rfind("."):].lower() if "." in fn.replace("\\", "/").rsplit("/", 1)[-1] else ""
        if ext not in (".xlsx", ".pdf", ".png", ".csv", ".svg"):
            fn += suffix
            ext = suffix
        try:
            if ext == ".xlsx":
                export.save_xlsx(fn, self._summary, self._problem, dist_power=self._dist_power())
                done = fn
            elif ext == ".csv":
                done = ", ".join(p.replace("\\", "/").rsplit("/", 1)[-1] for p in export.save_csv(fn, self._summary, self._problem, dist_power=self._dist_power()))
            else:
                export.save_figure(fn, self._summary, self._problem, dist_power=self._dist_power())
                done = fn
        except Exception as exc:  # noqa: BLE001 -- missing package, file in use, ...
            self._message(f"{type(exc).__name__}: {exc}", error=True)
            return
        self._message(f"saved {done}")

    def _copy_image(self):
        if self._summary is None or self._problem is None:
            return
        try:
            png = export.figure_bytes(self._summary, self._problem, "png", dpi=150, dist_power=self._dist_power())
            image = QtGui.QImage.fromData(png, "PNG")
            QtWidgets.QApplication.clipboard().setImage(image)
        except Exception as exc:  # noqa: BLE001 -- matplotlib missing
            self._message(f"{type(exc).__name__}: {exc}", error=True)
            return
        self._message("summary image copied to the clipboard")

    def _restore(self):
        """Back to the values before the last fit."""
        if self._before is not None:
            self.explorer.restore(self._before)

    def _undo(self):
        self._restore()
        self.undo_btn.setEnabled(False)
        self._message("parameters restored")



def sesans_dialog(parent, fn, length_unit="nm"):
    """Ask how to read a SESANS file: units (as printed in it or corrected), thickness, quantity to fit.
    Returns the options of :meth:`FitPanel.load_sesans_file` or None (cancelled)."""
    from ..core.sesans_io import load_sesans

    try:
        info = load_sesans(fn, length_unit=length_unit)
    except Exception as exc:  # noqa: BLE001 -- shown in the dialog
        info, err = None, f"{type(exc).__name__}: {exc}"
    else:
        err = ""
    dlg = QtWidgets.QDialog(parent)
    dlg.setWindowTitle(f"SESANS data: {os.path.basename(fn)}")
    form = QtWidgets.QFormLayout(dlg)
    units = ["A", "nm", "um", "m"]
    shown = {"A": "Å", "nm": "nm", "um": "µm", "m": "m"}

    def unit_combo(found):
        cb = QtWidgets.QComboBox()
        for u in units:
            cb.addItem(shown[u] + ("   (as in the file)" if found and u == _norm_unit(found) else ""), u)
        i = cb.findData(_norm_unit(found)) if found else -1
        cb.setCurrentIndex(max(i, 0))
        return cb

    fu = info.file_units if info is not None else {}
    d_unit, l_unit = unit_combo(fu.get("delta")), unit_combo(fu.get("wavelength"))
    d_unit.setToolTip("unit of the spin-echo lengths in the file (some files print a wrong one)")
    l_unit.setToolTip("unit of the wavelengths in the file")
    thick = QtWidgets.QLineEdit("" if info is None or not np.isfinite(info.thickness) else f"{info.thickness:g}")
    thick.setToolTip("sample thickness in cm (needed for P/P0)")
    obs = QtWidgets.QComboBox()
    obs.addItem("G(δ) − G(0) = ln(P/P0)/(λ²t)   (SASfit H{…}/2π)", "G")
    obs.addItem("P/P0   (SASfit Exp(H{…}/2π) with λ²t)", "P")
    if info is not None:
        cols = ", ".join(f"{r}: {t}" for r, t in info.columns.items())
        form.addRow(QtWidgets.QLabel(f"{info.delta.size} points; columns {cols}"))
        lam = info.wavelength
        if np.all(np.isfinite(lam)):
            form.addRow("wavelengths", QtWidgets.QLabel(f"{lam.min():g} … {lam.max():g} {shown.get(length_unit, length_unit)}"))
    if err:
        form.addRow(QtWidgets.QLabel(err))
    form.addRow("spin-echo length unit in the file", d_unit)
    form.addRow("wavelength unit in the file", l_unit)
    form.addRow("thickness [cm]", thick)
    form.addRow("fit and show", obs)
    form.addRow(QtWidgets.QLabel(f"lengths are converted to {shown.get(length_unit, length_unit)} "
                                 "(the unit of the q axis of the explorer)"))
    bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.StandardButton.Ok
                                    | QtWidgets.QDialogButtonBox.StandardButton.Cancel)
    bb.accepted.connect(dlg.accept)
    bb.rejected.connect(dlg.reject)
    form.addRow(bb)
    if dlg.exec() != QtWidgets.QDialog.DialogCode.Accepted:
        return None
    t = thick.text().strip().replace(",", ".")
    return {"delta_unit": d_unit.currentData(), "wavelength_unit": l_unit.currentData(),
            "thickness_cm": float(t) if t else None, "observable": obs.currentData()}


def _norm_unit(u):
    u = (u or "").strip().lower()
    return {"å": "A", "a": "A", "ang": "A", "angstrom": "A", "µm": "um", "μm": "um", "micron": "um"}.get(u, u)
