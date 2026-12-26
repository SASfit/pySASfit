# -*- coding: utf-8 -*-
"""The "0: OZ solver" tab: one-component Ornstein-Zernike solver with closures.

Qt port of the solver panel of pyOZgui's Tk ``oZgui.py`` (itself the Python
equivalent of SASfit's Tcl ``sasfit_OZ_solver.tcl``). Layout and behaviour are
unchanged:

  - left panel:  potential + closure dropdowns, parameter entries built by
                 introspecting the ``setXXXPotential()`` methods of
                 oZfixpointOperator (a new potential appears automatically),
                 volume fraction, solver, verification, deflation, x-axis
                 scale and threshold, grid size, points per sigma, maximum
                 iterations, label, calculate/interrupt/clear/delete,
                 Save/Load (.oz JSON), export of the selected/last run
                 (ASCII, CSV, Excel, PNG, clipboard) and the run history;
  - right panel: S(Q), g(r), c(r), Gamma(r), h(r), U(r)/kT, B(r), y(r),
                 f(r) plot tabs (one per curve of the original 9 BLT graph
                 tabs) and a Log tab that shows every status message and
                 everything printed to stdout/stderr.

The calculation itself is ``ozLib.solve()`` -- identical results to scripts
that call it directly. The solve runs in a worker thread; results and log
text reach the GUI thread through a queue drained by a QTimer (Qt widgets,
like Tk, must only be touched from the GUI thread).
"""

import datetime
import inspect
import json
import os
import queue
import re
import sys
import threading
import traceback

import numpy as np
from PySide6 import QtCore, QtWidgets

from . import qtkit
from .qtkit import askdirectory, askopenfilename, asksaveasfilename, showerror, showinfo, showwarning
from .. import ozLib
from ..ozLib import (CLOSURE_SETTERS, SOLVER_CLASSES, isMannSolver, isMulticomponentPotential,
                     multicomponentCapableClosures, resolveSolverName)
from ..oZfixpointOperator import DEFAULT_POINTS_PER_SIGMA
from ..picardOZsolver import PicardOZsolver
from ..sign_convention import strength_hint
from ...core import settings as prefs

_HAVE_SUNDIALS4PY = ozLib._HAVE_SUNDIALS4PY

# Curves shown, one tab each: (tab label, key in ozLib's OZResult.curves, ylabel)
CURVE_TABS = [
    ("S(Q*sigma)", "Sq", "$S(Q\\sigma)$"),
    ("g(r)", "gr", "g(r)"),
    ("c(r)", "cr", "c(r)"),
    ("Gamma(r)", "gamma", "Γ(r)"),
    ("h(r)", "hr", "h(r)"),
    ("U(r)/kT", "Ur", "U(r) / kT"),
    ("B(r)", "Br", "B(r)"),
    ("y(r)", "yr", "y(r)"),
    ("f(r)", "fr", "f(r)"),
]

# Grid-size exponent n (gridsize = 2**n - 1) clamp range, as in the C/Tcl OZ
# solver GUI (sasfit_oz_tclcmd.c): the floor keeps the DST-I transform
# meaningfully sized, the ceiling guards against an astronomically large grid.
MIN_GRID_EXPONENT = 4
MAX_GRID_EXPONENT = 20


class RunResult:
    """One computed curve set in the run history."""

    def __init__(self, label, r, q, potential, closure, phi, solver=None, mannAlpha=None, converged=True):
        self.label = label
        self.converged = converged  # False: last iterate at the iteration limit, not a solution
        self.solver = solver
        self.mannAlpha = mannAlpha  # damping a of the Picard / Mann solver, else None
        self.r = r
        self.q = q
        self.potential = potential
        self.closure = closure
        self.phi = phi
        self.curves = {}  # name -> y array, keys matching CURVE_TABS[*][1]


class StreamRedirector:
    """File-like object that tees writes into a queue (drained on the GUI thread
    into the Log tab) and to the original stream, so the many diagnostic
    print()s inside the solver modules reach the GUI even without a console."""

    def __init__(self, targetQueue, alsoWriteTo=None):
        self._queue = targetQueue
        self._alsoWriteTo = alsoWriteTo

    def write(self, text):
        if self._alsoWriteTo is not None:
            try:
                self._alsoWriteTo.write(text)
            except Exception:
                pass
        if text:
            self._queue.put(("log", text))

    def flush(self):
        if self._alsoWriteTo is not None:
            try:
                self._alsoWriteTo.flush()
            except Exception:
                pass

    def __getattr__(self, name):  # isatty, encoding, ...
        return getattr(self._alsoWriteTo, name)


def plt_colors():
    import matplotlib.pyplot as plt

    return plt.rcParams["axes.prop_cycle"].by_key()["color"]


class OZSolverTab(QtWidgets.QWidget):
    """Left control panel + right plot notebook of the one-component OZ solver."""

    def __init__(self, parent=None, redirect_output=True):
        super().__init__(parent)
        self.runs = []  # list of RunResult, oldest first
        self.colors = plt_colors()
        self.solver = None  # currently-running OZsolver instance
        self.worker = None
        self.resultQueue = queue.Queue()
        self._poller = qtkit.QueuePoller(self, self.resultQueue, self._handleQueueItem)

        # stdout/stderr -> Log tab (tee'd to the real streams). Restored in
        # restoreOutput(), which the main window calls when it closes.
        self._origStdout, self._origStderr = sys.stdout, sys.stderr
        self._redirected = False
        if redirect_output:
            sys.stdout = StreamRedirector(self.resultQueue, alsoWriteTo=sys.stdout)
            sys.stderr = StreamRedirector(self.resultQueue, alsoWriteTo=sys.stderr)
            self._redirected = True

        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        lay.addWidget(splitter)
        splitter.addWidget(self._buildLeftPanel())
        splitter.addWidget(self._buildRightPanel())
        splitter.setStretchFactor(1, 1)

    def restoreOutput(self):
        if self._redirected:
            sys.stdout, sys.stderr = self._origStdout, self._origStderr
            self._redirected = False

    # ------------------------------------------------------------------
    def _buildLeftPanel(self):
        inner, g = qtkit.grid()
        inner.setContentsMargins(6, 6, 6, 6)
        row = 0

        def put(text, widget, span=False):
            nonlocal row
            if span:
                g.addWidget(widget, row, 0, 1, 2)
            else:
                g.addWidget(QtWidgets.QLabel(text), row, 0, QtCore.Qt.AlignmentFlag.AlignRight)
                g.addWidget(widget, row, 1, QtCore.Qt.AlignmentFlag.AlignLeft)
            row += 1

        # Potential names discovered by introspection: add a setXXXPotential()
        # method to oZfixpointOperator.py and it appears here automatically.
        self.probe = PicardOZsolver(port=0)
        self.potentialNames = sorted(self.probe.getAvailablePotentialNames())
        self.potentialVar = qtkit.StringVar(value="HardSphere")
        self.potentialCombo = qtkit.combo(self.potentialVar, self.potentialNames, width=22,
                                          on_select=self._onPotentialChanged)
        put("Potential:", self.potentialCombo)

        self.potParamsHost, self.potParamsGrid = qtkit.grid()
        put("", self.potParamsHost, span=True)
        self.potParamVars = []
        self._rebuildPotentialParams()

        self.closureVar = qtkit.StringVar(value="Percus-Yevick")
        self.closureCombo = qtkit.combo(self.closureVar, list(CLOSURE_SETTERS), width=22,
                                        on_select=self._rebuildClosureParam)
        put("Closure:", self.closureCombo)
        # Shown only while a polydisperse potential is selected: how many
        # closures are hidden and why.
        self.closureNoteVar = qtkit.StringVar(value="")
        put("", qtkit.label(var=self.closureNoteVar, color="grey", wrap=250), span=True)

        self.closureParamHost = QtWidgets.QWidget()
        self.closureParamGrid = QtWidgets.QGridLayout(self.closureParamHost)
        self.closureParamGrid.setContentsMargins(0, 0, 0, 0)
        put("", self.closureParamHost, span=True)
        self.closureParamVar = None
        self._rebuildClosureParam()

        self.phiVar = qtkit.StringVar(value="0.3")
        put("Volume fraction φ:", qtkit.entry(self.phiVar, 10))

        g.addWidget(QtWidgets.QLabel("Solver:"), row, 0, 1, 2)
        row += 1
        self.solverVar = qtkit.StringVar(value=next(iter(SOLVER_CLASSES)))
        solverWidth = max(len(name) for name in SOLVER_CLASSES) + 2
        put("", qtkit.combo(self.solverVar, list(SOLVER_CLASSES), width=solverWidth), span=True)

        # PICARD / MANN DAMPING a: x <- (1-a) x + a T(x). a = 1 is plain Picard;
        # a < 1 is Mann's iteration, slower but convergent where Picard is
        # not. Greyed for the other solvers, which control their own step and
        # would ignore the value.
        self.mannAlphaVar = qtkit.StringVar(value=repr(float(prefs.get("oz.solve.mann_alpha"))))
        mannTip = ("Damping a of the Picard / Mann iteration, x ← (1−a)·x + a·T(x), 0 < a ≤ 1.\n"
                   "a = 1: plain Picard (fastest, diverges for dense or strongly attractive states,\n"
                   "e.g. hard spheres above φ ≈ 0.42).\n"
                   "a < 1: Mann's iteration, about 1/a times more iterations but convergent where\n"
                   "Picard oscillates or diverges; typical 0.2–0.8.\n"
                   "The iteration limit is N/a, N = Preferences → Ornstein–Zernike →\n"
                   "'default max. iterations (Picard)' (the limit for a = 1).\n"
                   "Used only by the Picard / Mann solver; as a verifier it uses the preference\n"
                   "'verification: damping a' instead.")
        self.mannAlphaEntry = qtkit.entry(self.mannAlphaVar, 10, tooltip=mannTip)
        self.mannAlphaLabel = QtWidgets.QLabel("damping a:")
        self.mannAlphaLabel.setToolTip(mannTip)
        g.addWidget(self.mannAlphaLabel, row, 0, QtCore.Qt.AlignmentFlag.AlignRight)
        g.addWidget(self.mannAlphaEntry, row, 1, QtCore.Qt.AlignmentFlag.AlignLeft)
        row += 1
        # The iteration limit is not entered here: it comes from the
        # preferences (accelerated solvers / Picard), and for Picard / Mann it
        # is scaled by 1/a. This line shows the limit that will apply.
        self.iterLimitVar = qtkit.StringVar(value="")
        self.iterLimitLabel = qtkit.label(var=self.iterLimitVar, color="grey", wrap=250)
        self.iterLimitLabel.setToolTip(
            "Iteration limit of the next calculation. Set in Settings → Preferences → Ornstein–Zernike\n"
            "('default max. iterations'). Picard / Mann uses N/a, N being the Picard limit (a = 1).")
        put("", self.iterLimitLabel, span=True)
        self.solverVar.trace_add("write", lambda *_: self._syncMannAlpha())
        self.mannAlphaVar.trace_add("write", lambda *_: self._syncMannAlpha())
        from ...core.settings_dialog import on_saved
        on_saved(self._syncMannAlpha)   # the limits are preferences
        self._syncMannAlpha()

        # VERIFICATION, on by default: a converged residual is not evidence the
        # answer is right; a second solve is the only check that catches a
        # solver landing on a different root. Costs about eight times the work.
        self.verifyVar = qtkit.BooleanVar(value=True)
        put("", qtkit.check(self.verifyVar, "verify against a second solver"), span=True)

        # DEFLATION as a count of retries: zero (accept whatever the solver
        # returns) is as meaningful as a larger number.
        self.deflateVar = qtkit.StringVar(value="0")
        put("deflate if S(Q)<0:", qtkit.combo(self.deflateVar, ["0", "1", "2", "3"], width=4))

        self.xScaleVar = qtkit.StringVar(value="symlog")
        put("X-axis scale:", qtkit.combo(self.xScaleVar, ["symlog", "linear", "log", "asinh"], width=22,
                                         on_select=self._replot))

        # "auto": linthresh/linear_width from the smallest positive x plotted;
        # a number gives a visibly distinct linear region instead.
        self.xThresholdVar = qtkit.StringVar(value="auto")
        put("Symlog/asinh threshold:", qtkit.entry(self.xThresholdVar, 10, on_return=self._replot,
                                                   on_focus_out=self._replot))

        self.gridPointsVar = qtkit.StringVar(value="auto")
        self.gridSizeLabelVar = qtkit.StringVar(value="")
        put("Gridsize (2^n - 1), n:", qtkit.hbox(qtkit.entry(self.gridPointsVar, 10),
                                                  qtkit.label(var=self.gridSizeLabelVar, color="grey")))
        self.gridPointsVar.trace_add("write", self._updateGridSizeLabel)
        self._updateGridSizeLabel()

        # Gridsize sets the total array (with points per sigma: the real-space
        # range); points per sigma sets the near-contact resolution. Increasing
        # n at fixed points per sigma extends the range -- needed for slowly
        # decaying potentials (small-kappa Yukawa/DLVO tails).
        self.pointsPerSigmaVar = qtkit.StringVar(value="auto")
        self.pointsPerSigmaLabelVar = qtkit.StringVar(value="")
        put("Points per σ:", qtkit.hbox(qtkit.entry(self.pointsPerSigmaVar, 10),
                                         qtkit.label(var=self.pointsPerSigmaLabelVar, color="grey")))
        self.pointsPerSigmaVar.trace_add("write", self._updatePointsPerSigmaLabel)
        self.gridPointsVar.trace_add("write", self._updatePointsPerSigmaLabel)
        self._updatePointsPerSigmaLabel()

        # Empty by default so the auto label "<n>: <potential>, <closure>, phi=.."
        # applies from the first calculation on.
        self.labelVar = qtkit.StringVar(value="")
        put("Label:", qtkit.entry(self.labelVar, 22))

        self.calcBtn = qtkit.button("calculate", self._onCalculate)
        self.interruptBtn = qtkit.button("interrupt", self._onInterrupt, enabled=False)
        put("", qtkit.hbox(self.calcBtn, self.interruptBtn, qtkit.button("clear all", self._onClear),
                           qtkit.button("delete last", self._onDeleteLast)), span=True)
        from ...core import pycode
        put("", qtkit.hbox(qtkit.button("Save...", self._onSaveAll), qtkit.button("Load...", self._onLoadAll),
                           pycode.button(self.python_code, self)), span=True)

        g.addWidget(QtWidgets.QLabel("Export selected/last run:"), row, 0, 1, 2)
        row += 1
        self.exportFormatVar = qtkit.StringVar(value="ASCII")
        self._exportDispatch = {
            "ASCII": self._onExportASCII,
            "CSV": self._onExportCSV,
            "Excel": self._onExportExcel,
            "PNG (all tabs)": self._onExportPNG,
            "Copy to clipboard": self._onCopyToClipboard,
        }
        put("", qtkit.hbox(qtkit.combo(self.exportFormatVar, list(self._exportDispatch), width=16),
                           qtkit.button("Export", self._onExportSelected)), span=True)

        g.addWidget(QtWidgets.QLabel("Run history:"), row, 0, 1, 2)
        row += 1
        self.historyList = QtWidgets.QListWidget()
        self.historyList.setMinimumHeight(140)
        put("", self.historyList, span=True)

        # Every statusVar.set() is time-stamped into the Log tab by this trace.
        self.statusVar = qtkit.StringVar(value="ready")
        self.statusVar.trace_add("write", self._onStatusChanged)
        put("", qtkit.label(var=self.statusVar, color="blue", wrap=300), span=True)
        g.setRowStretch(row, 1)
        g.setColumnStretch(1, 1)
        return qtkit.scroll_area(inner, min_width=inner.sizeHint().width() + 30)

    def _updateGridSizeLabel(self, *args):
        # Mirrors updateOZgridsizeLabel in sasfit_OZ_solver.tcl (same clamp
        # range, same message shape).
        text = self.gridPointsVar.get().strip().lower()
        if text == "auto":
            self.gridSizeLabelVar.set(f"= {2**12 - 1} points (auto, n=12)")
            return
        try:
            n = int(text)
        except ValueError:
            self.gridSizeLabelVar.set("(enter an integer n, e.g. 12, or 'auto')")
            return
        nClamped = min(max(n, MIN_GRID_EXPONENT), MAX_GRID_EXPONENT)
        gridsize = 2**nClamped - 1
        if nClamped != n:
            self.gridSizeLabelVar.set(f"= {gridsize} points (n will be clamped to {nClamped})")
        else:
            self.gridSizeLabelVar.set(f"= {gridsize} points")

    def _gridSize(self):
        """Grid size N the next calculation uses (auto: 2^12 - 1)."""
        try:
            n = int(self.gridPointsVar.get().strip())
        except ValueError:
            n = 12
        return 2**min(max(n, MIN_GRID_EXPONENT), MAX_GRID_EXPONENT) - 1

    def _updatePointsPerSigmaLabel(self, *args):
        """Shows the value 'auto' stands for, and the real-space range N/pps
        in diameters that follows from it with the current grid size."""
        if not hasattr(self, "pointsPerSigmaLabelVar"):
            return
        text = self.pointsPerSigmaVar.get().strip().lower()
        if text == "auto":
            pps, prefix = DEFAULT_POINTS_PER_SIGMA, f"= {DEFAULT_POINTS_PER_SIGMA} (auto),"
        else:
            try:
                pps = int(text)
                if pps <= 0:
                    raise ValueError
            except ValueError:
                self.pointsPerSigmaLabelVar.set("(enter an integer > 0, or 'auto')")
                return
            prefix = ""
        rng = self._gridSize() / pps
        self.pointsPerSigmaLabelVar.set((prefix + " " if prefix else "") + f"r up to {rng:.4g} σ")
        # (range = grid size / points per sigma, in hard-sphere diameters)

    @staticmethod
    def _clearLayout(lay):
        while lay.count():
            item = lay.takeAt(0)
            w = item.widget()
            if w is not None:
                w.deleteLater()

    def _rebuildPotentialParams(self, probe=None):
        probe = probe or self.probe
        self._clearLayout(self.potParamsGrid)
        self.potParamVars = []
        methodName = "set" + self.potentialVar.get() + "Potential"
        spec = inspect.getfullargspec(getattr(probe, methodName))
        argNames = spec[0][1:]
        # Seed each box with the SETTER'S OWN default where it has one (e.g.
        # chargeExponent = 2.0), not a blanket 1.0 that would silently change
        # the model. A default of None (e.g. meanDiameter) falls back to 1.0,
        # which for that argument IS the hard-sphere diameter in reduced units.
        nDefaults = len(spec.defaults) if spec.defaults else 0
        firstWithDefault = len(argNames) - nDefaults
        for i, name in enumerate(argNames):
            initial = "1.0"
            if i >= firstWithDefault:
                value = spec.defaults[i - firstWithDefault]
                if isinstance(value, (int, float)) and not isinstance(value, bool):
                    initial = repr(float(value))
                elif isinstance(value, bool):
                    initial = str(value)
            var = qtkit.StringVar(value=initial)
            label, box = QtWidgets.QLabel(name + ":"), qtkit.entry(var, 10)
            hint = strength_hint(self.potentialVar.get(), i)
            if hint:
                #Sign convention A, stated where the number is typed.
                label.setText(name + " (+ = attr.):")
                label.setToolTip(hint)
                box.setToolTip(hint)
            self.potParamsGrid.addWidget(label, i, 0, QtCore.Qt.AlignmentFlag.AlignRight)
            self.potParamsGrid.addWidget(box, i, 1, QtCore.Qt.AlignmentFlag.AlignLeft)
            self.potParamVars.append(var)
        if not argNames:
            self.potParamsGrid.addWidget(QtWidgets.QLabel("(no parameters)"), 0, 0)

    def _mannAlpha(self):
        """The damping a from the field; ValueError unless 0 < a <= 1."""
        a = float(self.mannAlphaVar.get())
        if not 0.0 < a <= 1.0:
            raise ValueError("damping a must satisfy 0 < a ≤ 1")
        return a

    def _iterationLimit(self, mannAlpha=None):
        """(limit, text) of the next calculation, from the preferences."""
        if isMannSolver(self.solverVar.get()):
            n = int(PicardOZsolver.DEFAULT_MAX_ITERATIONS)
            a = 1.0 if mannAlpha is None else mannAlpha
            lim = PicardOZsolver.mannIterationLimit(n, a)
            return lim, (f"iteration limit {lim}" + ("" if a == 1.0 else f" = {n}/a") + " (Preferences)")
        cls = SOLVER_CLASSES[resolveSolverName(self.solverVar.get())][0]
        lim = int(cls.DEFAULT_MAX_ITERATIONS)
        return lim, f"iteration limit {lim} (Preferences)"

    def _syncMannAlpha(self):
        """Damping field enabled only for the Picard / Mann solver; validates
        0 < a <= 1 and shows the iteration limit that will apply."""
        on = isMannSolver(self.solverVar.get())
        self.mannAlphaEntry.setEnabled(on)
        self.mannAlphaLabel.setEnabled(on)
        if not hasattr(self, "iterLimitVar"):
            return
        a, ok = None, True
        if on:
            try:
                a = self._mannAlpha()
            except ValueError:
                ok = False
        self.mannAlphaEntry.setStyleSheet("" if ok else "background: #ffd0d0")
        if ok:
            self.iterLimitVar.set(self._iterationLimit(a)[1])
        else:
            self.iterLimitVar.set("damping a must satisfy 0 < a ≤ 1")

    def _onPotentialChanged(self, probe=None):
        """Rebuild the potential's parameter fields AND narrow the closure list:
        a polydisperse potential cannot be combined with closures that need a
        one-component reference solve (ozLib.MULTICOMPONENT_INCAPABLE_CLOSURES)."""
        self._rebuildPotentialParams(probe)
        self._refreshClosureChoices()

    def _refreshClosureChoices(self):
        allNames = list(CLOSURE_SETTERS.keys())
        if isMulticomponentPotential(self.potentialVar.get()):
            allowed = multicomponentCapableClosures()
            hidden = len(allNames) - len(allowed)
            self.closureNoteVar.set(
                f"{hidden} closures hidden: they need a one-component reference solve or are hard-sphere specific."
            )
        else:
            allowed = allNames
            self.closureNoteVar.set("")
        qtkit.set_combo_values(self.closureCombo, allowed, self.closureVar)
        # A closure no longer offered falls back to Percus-Yevick rather than
        # leaving a stale name in the box.
        if self.closureVar.get() not in allowed:
            previous = self.closureVar.get()
            self.closureVar.set("Percus-Yevick")
            self.statusVar.set(f"'{previous}' is not available for a polydisperse potential; switched to Percus-Yevick")
            self._rebuildClosureParam()

    def _rebuildClosureParam(self):
        self._clearLayout(self.closureParamGrid)
        closureName = self.closureVar.get()
        _, needsParam = CLOSURE_SETTERS[closureName]
        self.closureParamVar = None
        self.closureParamEntry = None
        self.closureParam2Var = None
        self.closureParam2Entry = None
        # Recreated every time so _onCalculate can read it unconditionally.
        self.findConsistentVar = qtkit.BooleanVar(value=False)
        g = self.closureParamGrid
        if needsParam:
            self.closureParamVar = qtkit.StringVar(value="1.0")
            self.closureParamEntry = qtkit.entry(self.closureParamVar, 10)
            g.addWidget(QtWidgets.QLabel("α / η:"), 0, 0, QtCore.Qt.AlignmentFlag.AlignRight)
            g.addWidget(self.closureParamEntry, 0, 1, QtCore.Qt.AlignmentFlag.AlignLeft)
        # A second closure scalar (Extended Rogers-Young's quadratic
        # coefficient a), declared generically in ozLib.SECOND_CLOSURE_PARAM.
        extra = ozLib.secondClosureParam(closureName)
        if extra is not None:
            name, default, description = extra
            self.closureParam2Var = qtkit.StringVar(value=repr(float(default)))
            self.closureParam2Entry = qtkit.entry(self.closureParam2Var, 10)
            g.addWidget(QtWidgets.QLabel(name + ":"), 1, 0, QtCore.Qt.AlignmentFlag.AlignRight)
            g.addWidget(self.closureParam2Entry, 1, 1, QtCore.Qt.AlignmentFlag.AlignLeft)
            g.addWidget(qtkit.label(description, color="grey", wrap=240), 2, 0, 1, 2)
        # Closures that can search for the parameter making the compressibility
        # and virial routes agree (Rogers & Young's consistency idea). The
        # manual entry is disabled (not hidden) while the search is on.
        if closureName in ozLib.CONSISTENT_PARAMETER_CLOSURES:

            def onToggleConsistent():
                if self.closureParamEntry is not None:
                    self.closureParamEntry.setEnabled(not self.findConsistentVar.get())

            g.addWidget(qtkit.check(self.findConsistentVar, "find thermodynamically consistent value",
                                    command=onToggleConsistent), 3, 0, 1, 2)

    # ------------------------------------------------------------------
    def _buildRightPanel(self):
        self.notebook = qtkit.PlotTabs()
        for tabLabel, key, ylabel in CURVE_TABS:
            ax = self.notebook.add_plot(tabLabel, key)
            ax.set_xlabel(r"$Q\sigma$" if key == "Sq" else r"$r/\sigma$")
            ax.set_ylabel(ylabel)
            ax.set_xscale("symlog", linthresh=1.0)
        self.axes = self.notebook.axes
        self.canvases = self.notebook.canvases
        self._buildLogTab()
        return self.notebook

    def _buildLogTab(self):
        page = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(page)
        lay.setContentsMargins(2, 2, 2, 2)
        lay.addWidget(qtkit.hbox(qtkit.button("Clear log", self._onClearLog),
                                 qtkit.button("Save log...", self._onSaveLog)))
        self.logText = qtkit.text_view(mono=False, wrap=True)
        lay.addWidget(self.logText, 1)
        self.notebook.addTab(page, "Log")

    def _appendLog(self, text):
        # GUI thread only (status trace, or the queue poller).
        cursor = self.logText.textCursor()
        cursor.movePosition(cursor.MoveOperation.End)
        cursor.insertText(text)
        self.logText.setTextCursor(cursor)
        self.logText.ensureCursorVisible()

    def _onStatusChanged(self, *_traceArgs):
        timestamp = datetime.datetime.now().strftime("%H:%M:%S")
        self._appendLog(f"[{timestamp}] {self.statusVar.get()}\n")

    def _onClearLog(self):
        self.logText.clear()

    def _onSaveLog(self):
        content = self.logText.toPlainText()
        if not content.strip():
            showinfo("nothing to save", "the log is empty")
            return
        path = asksaveasfilename(defaultextension=".txt", filetypes=[("ASCII text", "*.txt"), ("All files", "*.*")],
                                 initialfile="oz_log.txt", title="Save log")
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8") as f:
                f.write(content)
        except OSError as e:
            showerror("save failed", str(e))

    # ------------------------------------------------------------------
    def _solveArguments(self):
        """Keyword arguments of ozLib.solve() from the controls and the preferences (also the script of "Copy
        Python code"); a bad entry raises ValueError with the message for the user."""
        try:
            phi = float(self.phiVar.get())
            potArgs = [float(v.get()) for v in self.potParamVars]
        except ValueError:
            raise ValueError("potential parameters and phi must be numbers") from None

        # "auto" keeps ozLib.solve()'s default grid (4095 points, 100 per
        # sigma); an integer n means gridsize = 2**n - 1 (clamped).
        gridKwargs = {}
        gridPointsText = self.gridPointsVar.get().strip().lower()
        if gridPointsText != "auto":
            try:
                parsedN = int(gridPointsText)
                nClamped = min(max(parsedN, MIN_GRID_EXPONENT), MAX_GRID_EXPONENT)
                gridKwargs["numberOfRadialSamplingPoints"] = 2**nClamped - 1
            except ValueError:
                pass
        pointsPerSigmaText = self.pointsPerSigmaVar.get().strip().lower()
        if pointsPerSigmaText != "auto":
            try:
                parsedHsp = int(pointsPerSigmaText)
                if parsedHsp > 0:
                    gridKwargs["hardSphereDiameterInPoints"] = parsedHsp
            except ValueError:
                pass

        potentialName = self.potentialVar.get()
        closureName = self.closureVar.get()
        _, needsParam = CLOSURE_SETTERS[closureName]
        closureParam = None
        closureParam2 = None
        findConsistent = self.findConsistentVar.get()
        if needsParam and not findConsistent:
            try:
                closureParam = float(self.closureParamVar.get())
            except ValueError:
                raise ValueError("closure parameter must be a number") from None
        # The second closure scalar is read even with the consistency search
        # on: the search determines alpha, not a.
        if self.closureParam2Var is not None:
            try:
                closureParam2 = float(self.closureParam2Var.get())
            except ValueError:
                extra = ozLib.secondClosureParam(closureName)
                raise ValueError(f"closure parameter '{extra[0]}' must be a number") from None

        solverName = resolveSolverName(self.solverVar.get())
        mannAlpha = None
        if isMannSolver(solverName):
            try:
                mannAlpha = self._mannAlpha()
            except ValueError:
                raise ValueError("damping a must be a number with 0 < a ≤ 1") from None
        # Deflation on an unphysical root (S(Q) < 0) with THE SAME solver.
        try:
            deflateAttempts = int(self.deflateVar.get())
        except ValueError:
            deflateAttempts = 0
        tt = prefs.get("oz.solve.transform_type")
        return dict(potential=potentialName, phi=phi, potentialArgs=potArgs,
                    closure=closureName, closureParam=closureParam,
                    closureParam2=closureParam2, findConsistentParameter=findConsistent,
                    solver=solverName, maxIterations=None,
                    deflateOnUnphysical=deflateAttempts, verify=bool(self.verifyVar.get()),
                    verifyTolerance=prefs.get("oz.solve.verify_tolerance"),
                    transformType=None if tt == "auto" else int(tt),
                    mannAlpha=mannAlpha, verifyMannAlpha=prefs.get("oz.solve.verify_mann_alpha"),
                    residualTolerance=prefs.get("oz.solve.residual_tolerance"), **gridKwargs)

    def python_code(self):
        """Script: the same ozLib.solve() call as "calculate", with the solver preferences ("Copy Python code")."""
        from ...core.pycode import Script, call, prefs_lines

        kw = self._solveArguments()
        kw.pop("maxIterations", None)
        sc = Script("pyOZsolver", f"{kw['potential']}, {kw['closure']}, phi = {kw['phi']:g}")
        sc.comment("solver defaults from Settings -> Preferences (iteration limits, convergence, Anderson depths, ...)")
        sc.add(*prefs_lines("oz.solvers", "oz.consistency", "numerics.deflation", "numerics.msa", "numerics.rmsa",
                            apply="apply_solver_settings()"))
        sc.imp("from pysasfit.oz import ozLib", "from pysasfit.oz.preferences import apply_solver_settings")
        sc.comment("the Ornstein-Zernike solve")
        sc.add("try:", "    " + call("result = ozLib.solve", indent=4, **kw),
               "except ozLib.VerificationUnavailable as exc:   # no independent verifier converged",
               "    print(exc)",
               "    result = exc.result                         # the unverified result, as the GUI shows it",
               "print('converged:', result.converged, ' physical:', getattr(result, 'physical', True),",
               "      ' residual:', getattr(result, 'residual', None))")
        sc.add_plot("fig, axes = plt.subplots(1, 3, figsize=(13, 4))",
                    "axes[0].plot(result.q, result.Sq)",
                    "axes[0].set_xlabel('Q sigma')", "axes[0].set_ylabel('S(Q)')",
                    "axes[1].plot(result.r, result.gr)", "axes[1].set_xlabel('r / sigma')", "axes[1].set_ylabel('g(r)')",
                    "axes[2].plot(result.r, result.cr)", "axes[2].set_xlabel('r / sigma')", "axes[2].set_ylabel('c(r)')",
                    "for ax in axes:", "    ax.set_xscale('symlog', linthresh=1.0)", "fig.tight_layout()")
        return sc.text()

    def _onCalculate(self):
        if self.worker is not None and self.worker.is_alive():
            showinfo("busy", "a calculation is already running")
            return
        try:
            kw = self._solveArguments()
        except ValueError as exc:
            showerror("input error", str(exc))
            return
        potentialName, closureName, phi = kw["potential"], kw["closure"], kw["phi"]
        solverName, mannAlpha = kw["solver"], kw["mannAlpha"]
        autoLabel = f"{len(self.runs)+1}: {potentialName}, {closureName}, phi={phi:.3g}"
        if mannAlpha is not None and mannAlpha < 1.0:
            autoLabel += f", Mann a={mannAlpha:g}"
        label = self.labelVar.get() or autoLabel

        self.calcBtn.setEnabled(False)
        self.interruptBtn.setEnabled(True)
        self.statusVar.set("calculating...")

        def work():
            try:

                def captureSolverInstance(solverInstance):
                    # lets "interrupt" reach the live solver
                    self.solver = solverInstance

                unverified = None
                try:
                    result = ozLib.solve(onSolverCreated=captureSolverInstance, **kw)
                except ozLib.VerificationUnavailable as exc:
                    # No independent verifier converged: show the result, marked
                    # as unverified, instead of discarding it.
                    result, unverified = exc.result, str(exc)
                # A new name: assigning to `label` here would make it local to
                # work() and raise UnboundLocalError on every calculation.
                runLabel = label if result.converged else label + " [NOT CONVERGED]"
                if not getattr(result, "physical", True):
                    runLabel += " [S(Q)<0]"
                if unverified:
                    runLabel += " [UNVERIFIED]"
                run = RunResult(runLabel, result.r, result.q, potentialName, closureName, phi,
                                solver=solverName, mannAlpha=result.mannAlpha, converged=result.converged)
                run.maxIter = result.iterationLimit
                run.finalRelativeProgress = result.finalRelativeProgress
                run.curves = result.curves
                run.unverified = unverified
                run.minSq = getattr(result, "minSq", None)
                run.residual = getattr(result, "residual", None)
                run.convergenceMessage = getattr(result, "convergenceMessage", None)
                self.resultQueue.put(("done", run))
            except Exception:
                self.resultQueue.put(("error", traceback.format_exc()))

        self.worker = threading.Thread(target=work, daemon=True)
        self.worker.start()

    def _handleQueueItem(self, item):
        kind, payload = item
        if kind == "done":
            self._onCalculateDone(payload)
        elif kind == "log":
            self._appendLog(payload)
        else:
            self._onCalculateError(payload)

    def _onCalculateDone(self, run):
        self.runs.append(run)
        self.historyList.addItem(run.label)
        self._replot()
        self.calcBtn.setEnabled(True)
        self.interruptBtn.setEnabled(False)
        self.statusVar.set(f"done: {run.label}")
        self.labelVar.set("")
        if getattr(run, "minSq", None) is not None and not run.minSq >= 0.0:
            showwarning("unphysical result",
                        f"min S(Q) = {run.minSq:.4g} < 0. S(Q) cannot be negative: the solver converged to a "
                        "root of the closure equations that does not describe a fluid (a negative-"
                        "compressibility branch, or a state past the spinodal). The curves are shown, "
                        "marked [S(Q)<0], but they are not a physical solution.\n\n"
                        "Set 'deflate if S(Q)<0' to 1–3 to search for a physical root with the same "
                        "solver, or use a fixed-point solver (SUNDIALS Fixed-Point, scipy Anderson, "
                        "Picard / Mann); Newton–Krylov methods are drawn to these roots near a fold.")
        if getattr(run, "unverified", None):
            showwarning("not verified",
                        "No independent solver converged to check this result, so it is shown "
                        "unverified (marked [UNVERIFIED]).\n\n" + run.unverified + "\n\n"
                        "Verifiers: Biggs–Andrews, then Picard / Mann with damping a = "
                        f"{prefs.get('oz.solve.verify_mann_alpha'):g}; a verifier of the same algorithm "
                        "family as the chosen solver is skipped. Raise 'default max. iterations (Picard)' "
                        "or lower 'verification: damping a' in Settings → Preferences → Ornstein–Zernike.")
        if not run.converged:
            # The curves are still shown (marked in the label): they show where
            # the iteration stopped. They are not a solution and change with
            # the damping and the iteration limit.
            if run.mannAlpha is not None:
                hint = ("Raise 'default max. iterations (Picard)' in Settings → Preferences → "
                        "Ornstein–Zernike; Picard / Mann runs up to that value / a. If it still does not "
                        "converge (it oscillates), lower the damping a (hard spheres PY at φ = 0.53: "
                        "a ≤ 0.6 converges, a ≥ 0.7 does not)")
            else:
                hint = ("Raise 'default max. iterations' in Settings → Preferences → Ornstein–Zernike, "
                        "or choose another solver")
            prog = getattr(run, "finalRelativeProgress", None)
            msg = getattr(run, "convergenceMessage", None) or ""
            if "residual" in msg:
                # The solver claimed success; the independent residual check refused it.
                showwarning("not converged",
                            msg + "\n\nThe curves drawn are not a solution. Try another solver (a fixed-point "
                            "method such as Picard / Mann with damping), a less extreme state point, or "
                            "check 'independent residual check' in Settings → Preferences → Ornstein–Zernike.")
                return
            showwarning("not converged",
                        f"{run.solver} stopped at the iteration limit ({getattr(run, 'maxIter', '?')})"
                        + (f" with relative progress {prog:.2e}" if prog is not None else "")
                        + " instead of reaching the convergence criterion.\n\n"
                        "The curves drawn are the last iterate, not a solution: they change with the "
                        f"iteration limit{' and the damping' if run.mannAlpha is not None else ''}.\n\n"
                        + hint + ".")

    def _onCalculateError(self, tb):
        self.calcBtn.setEnabled(True)
        self.interruptBtn.setEnabled(False)
        self.statusVar.set("error (see Log tab)")
        print(tb)
        showerror("calculation failed", tb.strip().splitlines()[-1])

    def _onInterrupt(self):
        if self.solver is not None:
            self.solver.isInterrupted = True
        self.statusVar.set("interrupt requested...")

    def _onClear(self):
        self.runs = []
        self.historyList.clear()
        self._replot()
        self.statusVar.set("cleared")

    def _onDeleteLast(self):
        if self.runs:
            self.runs.pop()
            self.historyList.takeItem(self.historyList.count() - 1)
            self._replot()

    def _onSaveAll(self):
        if not self.runs:
            showinfo("nothing to save", "run at least one calculation first")
            return
        path = asksaveasfilename(defaultextension=".oz",
                                 filetypes=[("Ornstein-Zernike GUI data", "*.oz"), ("All files", "*.*")],
                                 title="Save all plots")
        if not path:
            return
        data = {
            "format": "sasfit_oz_gui_save_v1",
            "runs": [
                {
                    "label": run.label,
                    "potential": run.potential,
                    "closure": run.closure,
                    "phi": run.phi,
                    "solver": run.solver,
                    "mannAlpha": run.mannAlpha,
                    "converged": run.converged,
                    "r": np.asarray(run.r).tolist(),
                    "q": np.asarray(run.q).tolist() if run.q is not None else None,
                    "curves": {name: np.asarray(arr).tolist() for name, arr in run.curves.items()},
                }
                for run in self.runs
            ],
        }
        try:
            # allow_nan (default) is relied on: B(r)/y(r) contain NaN inside the core.
            with open(path, "w", encoding="utf-8") as f:
                json.dump(data, f)
            self.statusVar.set(f"saved {len(self.runs)} run(s) to {path}")
        except OSError as e:
            showerror("save failed", str(e))

    def _onLoadAll(self):
        path = askopenfilename(filetypes=[("Ornstein-Zernike GUI data", "*.oz"), ("All files", "*.*")],
                               title="Load plots")
        if not path:
            return
        try:
            with open(path, "r") as f:
                data = json.load(f)
            if data.get("format") != "sasfit_oz_gui_save_v1":
                showerror("load failed", "unrecognised file format")
                return
            for runData in data["runs"]:
                qArr = np.array(runData["q"]) if runData.get("q") is not None else None
                solver = runData.get("solver")  # absent in files written before it was saved
                run = RunResult(runData["label"], np.array(runData["r"]), qArr, runData["potential"],
                                runData["closure"], runData["phi"],
                                solver=resolveSolverName(solver) if solver else None,
                                mannAlpha=runData.get("mannAlpha"),
                                converged=runData.get("converged", True))
                run.curves = {name: np.array(arr) for name, arr in runData["curves"].items()}
                self.runs.append(run)
                self.historyList.addItem(run.label)
            self._replot()
            self.statusVar.set(f"loaded {len(data['runs'])} run(s) from {path}")
        except (OSError, json.JSONDecodeError, KeyError) as e:
            showerror("load failed", str(e))

    def _getSelectedOrLastRun(self):
        items = self.historyList.selectedItems()
        if items:
            return self.runs[self.historyList.row(items[0])]
        if self.runs:
            return self.runs[-1]
        return None

    def _buildTableText(self, run, delimiter, commentedHeader):
        # One column per curve; r[i] and q[i] are the same transform grid point
        # in real and reciprocal space. q and S(Q) are named "qsigma"/"Sqsigma"
        # since both are dimensionless Q*sigma quantities.
        keys = [key for _, key, _ in CURVE_TABS]
        headerNames = ["Sqsigma" if key == "Sq" else key for key in keys]
        header = delimiter.join(["r", "qsigma"] + headerNames)
        lines = [("# " if commentedHeader else "") + header]
        for i in range(len(run.r)):
            row = [f"{run.r[i]:.10g}", f"{run.q[i]:.10g}" if run.q is not None else ""]
            for key in keys:
                y = run.curves.get(key)
                val = y[i] if y is not None else float("nan")
                row.append(f"{val:.10g}")
            lines.append(delimiter.join(row))
        return "\n".join(lines) + "\n"

    def _writeTable(self, path, run, delimiter, commentedHeader):
        with open(path, "w", encoding="utf-8") as f:
            f.write(self._buildTableText(run, delimiter, commentedHeader))

    def _onExportSelected(self):
        handler = self._exportDispatch.get(self.exportFormatVar.get())
        if handler is not None:
            handler()

    def _onExportASCII(self):
        run = self._getSelectedOrLastRun()
        if run is None:
            showinfo("nothing to export", "run at least one calculation first")
            return
        path = asksaveasfilename(defaultextension=".txt", filetypes=[("ASCII text", "*.txt"), ("All files", "*.*")],
                                 initialfile=run.label + ".txt", title="Export as ASCII")
        if not path:
            return
        try:
            self._writeTable(path, run, delimiter="\t", commentedHeader=True)
            self.statusVar.set(f"exported '{run.label}' to {path} (ASCII)")
        except OSError as e:
            showerror("export failed", str(e))

    def _onCopyToClipboard(self):
        run = self._getSelectedOrLastRun()
        if run is None:
            showinfo("nothing to copy", "run at least one calculation first")
            return
        # Tab-separated without '#' header: pastes cleanly into spreadsheets.
        qtkit.clipboard_set(self._buildTableText(run, delimiter="\t", commentedHeader=False))
        self.statusVar.set(f"copied '{run.label}' to clipboard ({len(run.r)} rows, tab-separated)")

    def _onExportCSV(self):
        run = self._getSelectedOrLastRun()
        if run is None:
            showinfo("nothing to export", "run at least one calculation first")
            return
        path = asksaveasfilename(defaultextension=".csv", filetypes=[("CSV", "*.csv"), ("All files", "*.*")],
                                 initialfile=run.label + ".csv", title="Export as CSV")
        if not path:
            return
        try:
            self._writeTable(path, run, delimiter=",", commentedHeader=False)
            self.statusVar.set(f"exported '{run.label}' to {path} (CSV)")
        except OSError as e:
            showerror("export failed", str(e))

    def _onExportExcel(self):
        run = self._getSelectedOrLastRun()
        if run is None:
            showinfo("nothing to export", "run at least one calculation first")
            return
        try:
            import openpyxl
        except ImportError:
            showerror("missing dependency", "Excel export needs the 'openpyxl' package.\n"
                                            "Install it with: pip install openpyxl")
            return
        path = asksaveasfilename(defaultextension=".xlsx",
                                 filetypes=[("Excel workbook", "*.xlsx"), ("All files", "*.*")],
                                 initialfile=run.label + ".xlsx", title="Export as Excel")
        if not path:
            return
        try:
            wb = openpyxl.Workbook()
            ws = wb.active
            ws.title = re.sub(r"[\\/*?:\[\]]", "_", run.label)[:31] or "OZ data"
            keys = [key for _, key, _ in CURVE_TABS]
            headerNames = ["Sqsigma" if key == "Sq" else key for key in keys]
            ws.append(["r", "qsigma"] + headerNames)
            for i in range(len(run.r)):
                row = [float(run.r[i]), float(run.q[i]) if run.q is not None else None]
                for key in keys:
                    y = run.curves.get(key)
                    val = float(y[i]) if y is not None else None
                    # openpyxl cannot write NaN: empty cell instead
                    row.append(None if (val is not None and val != val) else val)
                ws.append(row)
            wb.save(path)
            self.statusVar.set(f"exported '{run.label}' to {path} (Excel)")
        except OSError as e:
            showerror("export failed", str(e))

    def _onExportPNG(self):
        if not self.runs:
            showinfo("nothing to export", "run at least one calculation first")
            return
        directory = askdirectory(title="Choose a folder for the PNG files (one per tab)")
        if not directory:
            return
        saved = []
        try:
            for tabLabel, key, ylabel in CURVE_TABS:
                fname = os.path.join(directory, f"oz_{key}.png")
                self.axes[key].figure.savefig(fname, dpi=150, bbox_inches="tight")
                saved.append(fname)
            self.statusVar.set(f"saved {len(saved)} PNG file(s) to {directory}")
        except OSError as e:
            showerror("export failed", str(e))

    def _replot(self):
        xScale = self.xScaleVar.get()
        manualThreshold = None
        thresholdText = self.xThresholdVar.get().strip().lower()
        if thresholdText != "auto":
            try:
                parsedThreshold = float(thresholdText)
                if parsedThreshold > 0:
                    manualThreshold = parsedThreshold
            except ValueError:
                pass

        for tabLabel, key, ylabel in CURVE_TABS:
            ax = self.axes[key]
            ax.clear()
            ax.set_xlabel(r"$Q\sigma$" if key == "Sq" else r"$r/\sigma$")
            ax.set_ylabel(ylabel)
            xMinPositive = None
            for i, run in enumerate(self.runs):
                y = run.curves.get(key)
                if y is None:
                    continue
                color = self.colors[i % len(self.colors)]
                # S(Q) lives on the q grid, everything else on the r grid.
                x = run.q if key == "Sq" and run.q is not None else run.r
                ax.plot(x, y, label=run.label, color=color, linewidth=1.2)
                positive = x[x > 0]
                if positive.size:
                    xMinPositive = positive.min() if xMinPositive is None else min(xMinPositive, positive.min())
            threshold = manualThreshold if manualThreshold is not None else (xMinPositive if xMinPositive else 1.0)
            if xScale == "symlog":
                ax.set_xscale("symlog", linthresh=threshold)
            elif xScale == "asinh":
                # smooth linear-to-log transition (SASfit's historical arcsinh axis)
                ax.set_xscale("asinh", linear_width=threshold)
            else:
                ax.set_xscale(xScale)
            if ax.get_legend_handles_labels()[0]:                  # not for a curve that no run provides
                ax.legend(fontsize=8)
            self.canvases[key].draw_idle()
