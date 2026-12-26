"""pyCADsas window: small-angle scattering from CAD models (STL, STEP).

    python -m pysasfit.cad [model.stl | model.step]
    pysasfit-cad [model]

Also the "pyCADsas" tab of the pySASfit launcher.

Panels (View menu; each can be moved, stacked or detached, :mod:`pysasfit.core.docking`):

Input        the model file (drop a file on the window, or Open…), its units and, for STEP, the tessellation
             tolerance of curved faces; contrast and volume fraction; q range of the orientation average;
             orientation and detector of the 2D pattern
Model        shaded 3D view (drag = rotate, wheel = zoom, r = reset), shown in the orientation of the
             2D pattern (beam along z) if "Show model in this orientation" is on
I(q)         orientation-averaged intensity (Wuttke's polyhedron form factor, :mod:`pysasfit.cad.formfactor`)
2D pattern   detector image of one orientation (small-angle limit), colour map and range above the image
Model info   size, volume, R_g, faces, voids, warnings, and which STEP reader read the file

Nothing is calculated before a "Calculate" button is pressed (a long calculation runs in the background and can be
cancelled). Lengths are in nm, q in nm^-1. How STEP files are read: Settings → Preferences → pyCADsas and
Settings → STEP readers… (:mod:`pysasfit.cad.io`).
"""
from __future__ import annotations

import gc
import json
import os
import sys
import time
import traceback

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure

from ..core import settings as prefs
from ..core.docking import DockMixin, plot_panel
from ..resources import tool_icon
from . import formfactor as ff
from . import io, viewer

__all__ = ["MainWindow", "main"]

Dock = QtCore.Qt.DockWidgetArea

UNITS = ["nm", "Å", "µm", "mm", "m"]
UNIT_KEYS = {"Å": "A", "µm": "um"}
FILTER = "CAD models (*.stl *.step *.stp);;STL (*.stl);;STEP (*.step *.stp);;all files (*)"
DEFAULT_CMAP = "cet_L20"                 # = pysasfit.core.colormaps.DEFAULT (2026-12-22, was magma)


# Python's cyclic garbage collector may run in ANY thread. If it ran in a calculation thread it would free dead Qt
# objects (windows, canvases) there, which crashes Qt. So the collector is switched off while a worker runs, after
# collecting the pending garbage in the GUI thread. A counter serves several windows / workers at once.
_GC = {"n": 0, "was_enabled": True}


def _gc_pause():
    if _GC["n"] == 0:
        gc.collect()                          # here, in the GUI thread
        _GC["was_enabled"] = gc.isenabled()
        gc.disable()
    _GC["n"] += 1


def _gc_resume(*_):
    _GC["n"] = max(0, _GC["n"] - 1)
    if _GC["n"] == 0 and _GC["was_enabled"]:
        gc.enable()


def _own_warnings(caught):
    """Messages of the RuntimeWarnings of the calculation, each once. ``warnings.catch_warnings`` is not thread-safe:
    in a worker thread it also records warnings of the GUI thread (deprecations of Qt / matplotlib), dropped here."""
    out = []
    for x in caught:
        m = str(x.message)
        if issubclass(x.category, RuntimeWarning) and m not in out:
            out.append(m)
    return out


def _session_path():
    return os.path.join(os.path.dirname(prefs.settings_path()), "cad_session.json")


def _spin(lo, hi, value, step=0.1, decimals=3, tip=None):
    s = QtWidgets.QDoubleSpinBox()
    s.setRange(lo, hi)
    s.setDecimals(decimals)
    s.setSingleStep(step)
    s.setValue(value)
    s.setKeyboardTracking(False)
    s.setStepType(QtWidgets.QAbstractSpinBox.StepType.AdaptiveDecimalStepType)
    if tip:
        s.setToolTip(tip)
    return s


class _Job(QtCore.QThread):
    """Runs ``fn(progress)`` in a thread; ``progress(i, n)`` returns False once cancelled."""

    done = QtCore.Signal(object)
    failed = QtCore.Signal(str)
    progress = QtCore.Signal(int, int)

    def __init__(self, fn, parent=None):
        super().__init__(parent)
        self._fn = fn
        self._cancel = False

    def cancel(self):
        self._cancel = True

    def _progress(self, i, n):
        self.progress.emit(int(i), int(n))
        return not self._cancel

    def run(self):
        try:
            self.done.emit(self._fn(self._progress))
        except InterruptedError:
            self.failed.emit("")
        except Exception:  # noqa: BLE001 -- shown in the window
            self.failed.emit(traceback.format_exc())


class StepReadersDialog(QtWidgets.QDialog):
    """Which STEP readers are found; tries them on a STEP file."""

    def __init__(self, parent=None, step_file=""):
        super().__init__(parent)
        self.setWindowTitle("pyCADsas – STEP readers")
        self.resize(760, 420)
        self.step_file = step_file
        lay = QtWidgets.QVBoxLayout(self)
        lab = QtWidgets.QLabel(
            "STEP files are read with OpenCASCADE. Any one of these readers is enough; <i>automatic</i> uses the "
            "first that works, in this order. Paths and the choice: Settings → Preferences → pyCADsas.")
        lab.setWordWrap(True)
        lay.addWidget(lab)
        self.table = QtWidgets.QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["reader", "found", "where / what is missing"])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        lay.addWidget(self.table, 1)
        self.result = QtWidgets.QPlainTextEdit()
        self.result.setReadOnly(True)
        self.result.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
        self.result.setPlaceholderText("Test: reads a STEP file with every reader that is found")
        lay.addWidget(self.result, 1)
        row = QtWidgets.QHBoxLayout()
        b = QtWidgets.QPushButton("Test…" if not step_file else f"Test with {os.path.basename(step_file)}")
        b.setToolTip("Read a STEP file with every reader that is found and compare the volumes")
        b.clicked.connect(self.test)
        row.addWidget(b)
        b = QtWidgets.QPushButton("Preferences…")
        b.clicked.connect(self._prefs)
        row.addWidget(b)
        row.addStretch(1)
        b = QtWidgets.QPushButton("Close")
        b.clicked.connect(self.accept)
        row.addWidget(b)
        lay.addLayout(row)
        self.refresh()

    def refresh(self):
        rows = io.step_readers()
        chosen = str(prefs.get("cad.step.reader") or "auto")
        self.table.setRowCount(len(rows))
        for i, (name, ok, detail) in enumerate(rows):
            label = io.READER_LABELS.get(name, name) + ("   ← chosen" if chosen == name else "")
            for j, txt in enumerate((label, "yes" if ok else "no", str(detail))):
                it = QtWidgets.QTableWidgetItem(txt)
                if j == 1:
                    it.setForeground(QtGui.QColor("#1a7f37" if ok else "#b42318"))
                self.table.setItem(i, j, it)
        self.table.resizeColumnsToContents()
        self.table.horizontalHeader().setSectionResizeMode(2, QtWidgets.QHeaderView.ResizeMode.Stretch)

    def _prefs(self):
        from ..core.settings_dialog import open_preferences
        open_preferences(self, "cad")
        self.refresh()

    def test(self):
        path = self.step_file
        if not path:
            path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "STEP file to test", "",
                                                            "STEP (*.step *.stp);;all files (*)")
            if not path:
                return
        lines = [f"file: {path}"]
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            for name, ok, _detail in io.step_readers():
                if not ok:
                    lines.append(f"{name:10s} not found")
                    continue
                t0 = time.time()
                try:
                    v, t = io.read_step(path, reader=name)
                    P = io.Polyhedron.from_mesh(v, t)
                    lines.append(f"{name:10s} OK   {len(t):8d} triangles   volume {P.volume:.6g} (file units³)   "
                                 f"{time.time() - t0:.1f} s")
                except Exception as exc:  # noqa: BLE001 -- the point of the test
                    lines.append(f"{name:10s} FAILED: {str(exc).strip()}")
                self.result.setPlainText("\n".join(lines))
                QtWidgets.QApplication.processEvents()
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        self.result.setPlainText("\n".join(lines))


class BodiesPanel(QtWidgets.QWidget):
    """Bodies of the model with their SLDs: tree of bodies (and their voids), solvent SLD.

    Columns: name (editable; the check box shows / hides the body in the Model panel), SLD in 10⁻⁶ Å⁻² (editable;
    a void without a value is filled with the solvent), volume. Double-click a name or an SLD to edit it. Selecting
    rows highlights the bodies in the Model panel; clicking a body there selects its row."""

    changed = QtCore.Signal()          # SLDs, names, priorities or the solvent changed
    selection = QtCore.Signal(list)    # selected surface indices
    visibility = QtCore.Signal()
    overlaps_requested = QtCore.Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.model = None
        self._filling = False
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(QtWidgets.QLabel("solvent SLD / 10⁻⁶ Å⁻²"))
        self.solvent = _spin(-1e3, 1e3, 0.0, 0.1, 4, "SLD of the solvent (around the particle and in the voids "
                                                        "that have no SLD of their own)")
        self.solvent.valueChanged.connect(self._solvent_changed)
        row.addWidget(self.solvent)
        row.addStretch(1)
        lay.addLayout(row)
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setColumnCount(4)
        self.tree.setHeaderLabels(["body", "SLD / 10⁻⁶ Å⁻²", "priority", "V / nm³"])
        self.tree.headerItem().setToolTip(2, "where bodies overlap partly, the body with the highest priority sets the "
                                             "SLD; equal priorities share the mean SLD")
        self.tree.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.tree.setRootIsDecorated(True)
        self.tree.setToolTip("check box: show / hide; double-click the name or the SLD to edit; select rows to "
                             "highlight the bodies in the Model panel (Display above the 3D view)")
        self.tree.header().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.tree.itemDoubleClicked.connect(self._edit)
        self.tree.itemChanged.connect(self._item_changed)
        self.tree.itemSelectionChanged.connect(self._selection_changed)
        self.tree.setMinimumHeight(60)
        top = QtWidgets.QWidget()
        tl = QtWidgets.QVBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.addWidget(self.tree, 1)
        self.split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        self.split.setChildrenCollapsible(False)
        self.split.addWidget(top)
        lay.addWidget(self.split, 1)
        lay = tl                                       # the buttons below the table, then the overlaps
        row = QtWidgets.QHBoxLayout()
        self.set_sld = _spin(-1e3, 1e3, 1.0, 0.1, 4, "SLD for the selected bodies / voids")
        b = QtWidgets.QPushButton("Set SLD of selection")
        b.setToolTip("give the selected bodies (and voids) this SLD")
        b.clicked.connect(self._set_selected)
        row.addWidget(self.set_sld)
        row.addWidget(b)
        b = QtWidgets.QPushButton("Show all")
        b.clicked.connect(self._show_all)
        row.addWidget(b)
        row.addStretch(1)
        lay.addLayout(row)
        self.note = QtWidgets.QLabel("")
        self.note.setWordWrap(True)
        self.note.setStyleSheet("color: #b42318;")
        lay.addWidget(self.note)

        g = QtWidgets.QGroupBox("Overlaps")
        g.setToolTip("Bodies that overlap partly (not one inside the other). First check whether an overlap is only "
                     "an artefact of the tessellation of curved faces; real overlaps get the SLD of the body with the "
                     "highest priority (equal priorities: the mean).")
        v = QtWidgets.QVBoxLayout(g)
        row = QtWidgets.QHBoxLayout()
        self.check_btn = QtWidgets.QPushButton("Check overlaps")
        self.check_btn.setToolTip("compute the common parts of touching / overlapping bodies")
        self.check_btn.clicked.connect(lambda: self.overlaps_requested.emit())
        row.addWidget(self.check_btn)
        row2 = QtWidgets.QHBoxLayout()
        self.engine = QtWidgets.QComboBox()
        for key, text in (("auto", "automatic"), ("brep", "B-rep (STEP, exact)"), ("manifold", "manifold3d (mesh)"),
                          ("python", "other Python"), ("sampling", "sampling (depth only)")):
            self.engine.addItem(text, key)
        self.engine.setToolTip("B-rep: OpenCASCADE booleans on the STEP solids; exact volumes, so overlaps that exist "
                               "only in the tessellation have volume 0. manifold3d: booleans on the meshes; "
                               "tessellation slivers appear as very thin parts. Other Python: either of them in the "
                               "Python of Preferences → pyCADsas. Sampling: penetration depths only, no correction.")
        row.addWidget(self.engine)
        row.addStretch(1)
        row2.addWidget(QtWidgets.QLabel("artefact if thinner than / nm"))
        self.artefact = _spin(0.0, 1e6, 0.0, 0.01, 4, "overlaps with a smaller mean thickness 2V/A count as "
                              "tessellation artefacts and are not resolved (the effect on I(q) is negligible for "
                              "thickness << 1/q_max); default 2 × STEP tolerance × size of the model")
        self.artefact.valueChanged.connect(self._artefact_changed)
        row2.addWidget(self.artefact)
        row2.addStretch(1)
        v.addLayout(row)
        v.addLayout(row2)
        self.ov_tree = QtWidgets.QTreeWidget()
        self.ov_tree.setColumnCount(5)
        self.ov_tree.setHeaderLabels(["bodies (✓ resolve)", "V / nm³", "thickness / nm", "verdict", "SLD there"])
        self.ov_tree.setRootIsDecorated(False)
        self.ov_tree.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.ExtendedSelection)
        self.ov_tree.header().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.ov_tree.setToolTip("✓: resolve with the priorities (the SLD of the highest priority there); without ✓ the "
                                "SLDs of both bodies add up in the common part. Select a row to see the common part "
                                "in the Model panel (red).")
        self.ov_tree.itemChanged.connect(self._ov_changed)
        self.ov_tree.itemSelectionChanged.connect(self._ov_selection)
        self.ov_tree.setMinimumHeight(50)
        v.addWidget(self.ov_tree, 1)
        self.ov_status = QtWidgets.QLabel("not checked")
        self.ov_status.setWordWrap(True)
        self.ov_status.setStyleSheet("color: gray;")
        v.addWidget(self.ov_status)
        self.split.addWidget(g)
        self.split.setStretchFactor(0, 3)
        self.split.setStretchFactor(1, 2)

    # ---------------------------------------------------------------- filling
    def set_model(self, model):
        self.model = model
        self._filling = True
        try:
            self.solvent.setValue(model.solvent if model is not None else 0.0)
            self.tree.clear()
            if model is None:
                return
            for b, body in enumerate(model.bodies):
                it = QtWidgets.QTreeWidgetItem([body.name, f"{body.sld:g}", str(body.priority),
                                                f"{model.body_volume(b):.5g}"])
                it.setData(0, QtCore.Qt.ItemDataRole.UserRole, ("body", b))
                it.setFlags(it.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsEditable)
                it.setCheckState(0, QtCore.Qt.CheckState.Checked if body.visible else QtCore.Qt.CheckState.Unchecked)
                p = model.surfaces[body.surfaces[0]].parent
                if p >= 0:
                    it.setToolTip(0, f"inside {model.surfaces[p].name}: replaces its SLD there")
                self.tree.addTopLevelItem(it)
                for k in body.surfaces:
                    sf = model.surfaces[k]
                    if sf.kind != "void":
                        continue
                    c = QtWidgets.QTreeWidgetItem([sf.name, "" if sf.sld is None else f"{sf.sld:g}", "",
                                                   f"{sf.volume:.5g}"])
                    c.setData(0, QtCore.Qt.ItemDataRole.UserRole, ("void", k))
                    c.setFlags(c.flags() | QtCore.Qt.ItemFlag.ItemIsEditable)
                    c.setToolTip(1, "empty: filled with the solvent")
                    it.addChild(c)
                it.setExpanded(True)
            other = [w for w in model.warnings if "seem to overlap" not in w]
            self.note.setText("\n".join(other))
            self.note.setVisible(bool(other))
            for col in (1, 2, 3):
                self.tree.resizeColumnToContents(col)
        finally:
            self._filling = False
        self.fill_overlaps()

    def set_colours(self, colours):
        """Colour squares (per surface rgb) in front of the names."""
        if self.model is None:
            return
        self._filling = True
        try:
            for it in self._items():
                kind, k = it.data(0, QtCore.Qt.ItemDataRole.UserRole)
                surf = self.model.bodies[k].surfaces[0] if kind == "body" else k
                c = QtGui.QColor.fromRgbF(*[float(x) for x in colours[surf]])
                pm = QtGui.QPixmap(12, 12)
                pm.fill(c)
                it.setIcon(0, QtGui.QIcon(pm))
        finally:
            self._filling = False

    def fill_overlaps(self):
        """Table of the overlaps of the model (after Check overlaps)."""
        m = self.model
        self._filling = True
        try:
            self.ov_tree.clear()
            if m is None or not m.overlap_engine:
                if m is not None and m.partial_overlaps:
                    pairs = ", ".join(" & ".join(m.bodies[b].name for b in p) for p in m.partial_overlaps)
                    self.ov_status.setText(f"seem to overlap partly: {pairs}. Check overlaps: tessellation artefact "
                                           "or real overlap (then resolved with the priorities)")
                    self.ov_status.setStyleSheet("color: #b42318;")
                else:
                    self.ov_status.setText("not checked")
                    self.ov_status.setStyleSheet("color: gray;")
                return
            self.ov_status.setStyleSheet("color: gray;")
            if not m.overlaps:
                self.ov_status.setText(f"no overlaps ({m.overlap_engine})")
                return
            for i, o in enumerate(m.overlaps):
                art = m.is_artefact(i)
                if o.engine == "sampling":
                    size, thick = "?", f"{o.depth:.3g} (depth)"
                else:
                    size, thick = f"{o.volume:.4g}", f"{o.thickness:.3g}"
                verdict = ("touching (B-rep volume 0)" if o.engine == "brep" and o.surface < 0 and art else
                           "tessellation artefact" if art else "real overlap")
                it = QtWidgets.QTreeWidgetItem([" & ".join(m.bodies[b].name for b in o.members), size, thick, verdict,
                                                f"{m.overlap_sld(o.members):g}" if m.resolved(i) else
                                                "–" if o.surface < 0 and o.engine != "sampling" else "sum"])
                it.setData(0, QtCore.Qt.ItemDataRole.UserRole, i)
                if o.surface >= 0:
                    it.setFlags(it.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
                    it.setCheckState(0, QtCore.Qt.CheckState.Checked if o.include else QtCore.Qt.CheckState.Unchecked)
                else:
                    it.setToolTip(0, "no common volume to resolve" if o.engine != "sampling" else
                                  "sampling cannot resolve overlaps: install manifold3d, or OCP for STEP files")
                it.setForeground(3, QtGui.QColor("#1a7f37" if art else "#b42318"))
                self.ov_tree.addTopLevelItem(it)
            n_real = sum(1 for i in range(len(m.overlaps)) if not m.is_artefact(i))
            self.ov_status.setText(f"{len(m.overlaps)} overlap(s), {n_real} real, engine: {m.overlap_engine}")
            for col in range(1, 5):
                self.ov_tree.resizeColumnToContents(col)
        finally:
            self._filling = False

    def _ov_changed(self, it, col):
        if self._filling or self.model is None or col != 0:
            return
        i = it.data(0, QtCore.Qt.ItemDataRole.UserRole)
        self.model.overlaps[i].include = it.checkState(0) == QtCore.Qt.CheckState.Checked
        # not rebuilt here: clearing the table would delete the item whose signal is being handled
        self._filling = True
        try:
            m = self.model
            it.setText(4, f"{m.overlap_sld(m.overlaps[i].members):g}" if m.resolved(i) else "sum")
        finally:
            self._filling = False
        QtCore.QTimer.singleShot(0, self.fill_overlaps)          # sub-/super-sets may change too
        self.changed.emit()

    def _ov_selection(self):
        if self._filling or self.model is None:
            return
        sel = []
        for it in self.ov_tree.selectedItems():
            o = self.model.overlaps[it.data(0, QtCore.Qt.ItemDataRole.UserRole)]
            if o.surface >= 0:
                sel.append(o.surface)
            else:
                for b in o.members:
                    sel += list(self.model.bodies[b].surfaces)
        if sel:
            self.tree.clearSelection()
            self.selection.emit(sorted(set(sel)))

    def _artefact_changed(self, v):
        if self._filling or self.model is None:
            return
        self.model.artefact_thickness = float(v)
        for i, o in enumerate(self.model.overlaps):
            o.include = not self.model.is_artefact(i)
        self.fill_overlaps()
        self.changed.emit()

    def _items(self):
        out = []
        for i in range(self.tree.topLevelItemCount()):
            it = self.tree.topLevelItem(i)
            out.append(it)
            out += [it.child(j) for j in range(it.childCount())]
        return out

    def surfaces_of(self, it):
        kind, k = it.data(0, QtCore.Qt.ItemDataRole.UserRole)
        return list(self.model.bodies[k].surfaces) if kind == "body" else [k]

    def select_surface(self, k):
        """Select the row of surface k (-1: clear the selection)."""
        self.tree.clearSelection()
        if self.model is None or k < 0:
            return
        sf = self.model.surfaces[k]
        for it in self._items():
            kind, i = it.data(0, QtCore.Qt.ItemDataRole.UserRole)
            if (kind == "void" and i == k) or (kind == "body" and sf.kind == "solid" and i == sf.body):
                it.setSelected(True)
                self.tree.scrollToItem(it)
                return

    # ---------------------------------------------------------------- editing
    def _edit(self, it, col):
        kind, _k = it.data(0, QtCore.Qt.ItemDataRole.UserRole)
        if col == 1 or (col in (0, 2) and kind == "body"):
            self.tree.editItem(it, col)

    def _item_changed(self, it, col):
        if self._filling or self.model is None:
            return
        kind, k = it.data(0, QtCore.Qt.ItemDataRole.UserRole)
        if col == 0 and kind == "body":
            body = self.model.bodies[k]
            vis = it.checkState(0) == QtCore.Qt.CheckState.Checked
            name = it.text(0).strip() or body.name
            if vis != body.visible:
                body.visible = vis
                self.visibility.emit()
            if name != body.name:
                body.name = name
                for i in body.surfaces:
                    if self.model.surfaces[i].kind == "solid":
                        self.model.surfaces[i].name = name
                self.changed.emit()
            return
        if col == 2 and kind == "body":
            try:
                self.model.bodies[k].priority = int(float(it.text(2).strip()))
            except ValueError:
                pass
            self._filling = True
            it.setText(2, str(self.model.bodies[k].priority))
            self._filling = False
            self.fill_overlaps()
            self.changed.emit()
            return
        if col != 1:
            return
        txt = it.text(1).strip().replace(",", ".")
        try:
            v = None if txt == "" else float(txt)
        except ValueError:
            v = "bad"
        self._filling = True
        try:
            if kind == "body":
                if v is None or v == "bad":
                    it.setText(1, f"{self.model.bodies[k].sld:g}")
                    return
                self.model.bodies[k].sld = v
            else:
                if v == "bad":
                    sv = self.model.surfaces[k].sld
                    it.setText(1, "" if sv is None else f"{sv:g}")
                    return
                self.model.surfaces[k].sld = v
        finally:
            self._filling = False
        self.changed.emit()

    def _set_selected(self):
        if self.model is None:
            return
        v = self.set_sld.value()
        self._filling = True
        try:
            for it in self.tree.selectedItems():
                kind, k = it.data(0, QtCore.Qt.ItemDataRole.UserRole)
                if kind == "body":
                    self.model.bodies[k].sld = v
                else:
                    self.model.surfaces[k].sld = v
                it.setText(1, f"{v:g}")
        finally:
            self._filling = False
        self.changed.emit()

    def _show_all(self):
        if self.model is None:
            return
        for b in self.model.bodies:
            b.visible = True
        self.set_model(self.model)
        self.visibility.emit()

    def _solvent_changed(self, v):
        if self._filling or self.model is None:
            return
        self.model.solvent = float(v)
        self.changed.emit()

    def _selection_changed(self):
        if self._filling or self.model is None:
            return
        sel = []
        for it in self.tree.selectedItems():
            sel += self.surfaces_of(it)
        self.selection.emit(sorted(set(sel)))


class SlicePanel(QtWidgets.QWidget):
    """Cross section of the model: the SLD of the calculation in a plane (Model.slice), with the cut outlines.

    Axis x, y or z of the model, or ⟂ beam (the orientation of the 2D pattern: the plane is the detector plane at
    the depth chosen). The colours are those of the bodies in the Model panel (SLD colours); white: outside the
    particle. The plane is shown in the Model panel (amber frame)."""

    changed = QtCore.Signal()          # plane moved: the 3D view shows it

    def __init__(self, window):
        super().__init__()
        self.win = window
        self.fig = Figure(figsize=(5, 4.5), layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.axis = QtWidgets.QComboBox()
        for text, key in (("x", "x"), ("y", "y"), ("z", "z"), ("⟂ beam", "beam")):
            self.axis.addItem(text, key)
        self.axis.setCurrentIndex(2)
        self.axis.setToolTip("normal of the cutting plane: an axis of the model, or the beam of the 2D pattern "
                             "(then the slice is seen as on the detector)")
        self.slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        self.slider.setRange(-500, 500)
        self.slider.setToolTip("position of the plane along its normal")
        self.pos = _spin(-1e6, 1e6, 0.0, 0.1, 3, "position of the plane along its normal, nm (0 = centre of the "
                                                    "model)")
        self.pix = QtWidgets.QSpinBox()
        self.pix.setRange(50, 1200)
        self.pix.setSingleStep(50)
        self.pix.setValue(300)
        self.pix.setToolTip("pixels per side")
        self.outlines = QtWidgets.QCheckBox("outlines")
        self.outlines.setChecked(True)
        self.matrix = QtWidgets.QCheckBox("solvent")
        self.matrix.setChecked(True)
        self.matrix.setToolTip("colour the region outside the particle with the solvent SLD (Bodies & SLDs panel)")
        self.show_plane = QtWidgets.QCheckBox("plane in 3D")
        self.show_plane.setChecked(True)
        self.show_plane.setToolTip("show the cutting plane in the Model panel")
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(QtWidgets.QLabel("normal"))
        bar.addWidget(self.axis)
        bar.addWidget(self.slider, 1)
        bar.addWidget(self.pos)
        bar2 = QtWidgets.QHBoxLayout()
        bar2.addWidget(QtWidgets.QLabel("pixels"))
        bar2.addWidget(self.pix)
        bar2.addWidget(self.outlines)
        bar2.addWidget(self.matrix)
        bar2.addWidget(self.show_plane)
        bar2.addStretch(1)
        self.panel = plot_panel(self.canvas, self, bars=(bar, bar2))
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.panel)
        self._timer = QtCore.QTimer(self, singleShot=True, interval=60)
        self._timer.timeout.connect(self.draw)
        self._syncing = False
        self.slider.valueChanged.connect(self._slider_moved)
        self.pos.valueChanged.connect(self._pos_changed)
        for w in (self.axis, self.pix):
            w.currentIndexChanged.connect(self.request) if isinstance(w, QtWidgets.QComboBox) else \
                w.valueChanged.connect(self.request)
        self.outlines.toggled.connect(self.request)
        self.matrix.toggled.connect(self.request)
        self.show_plane.toggled.connect(lambda _c: self.changed.emit())
        self.last = None

    # ---------------------------------------------------------------- plane
    def _half(self):
        M = self.win.P
        return 1.02 * M.rmax if M is not None else 1.0

    def _slider_moved(self, v):
        if self._syncing:
            return
        self._syncing = True
        self.pos.setValue(v / 500.0 * self._half())
        self._syncing = False
        self.request()

    def _pos_changed(self, x):
        if self._syncing:
            return
        self._syncing = True
        self.slider.setValue(int(round(np.clip(x / self._half(), -1, 1) * 500)))
        self._syncing = False
        self.request()

    def basis(self):
        key = self.axis.currentData()
        if key == "beam":
            R = self.win._rotation()                 # particle r -> R r; lab z = beam
            return R.T[:, 0], R.T[:, 1], R.T[:, 2]   # detector x, y and beam in model coordinates
        # the positive model axes in the plane: x -> (y, z), y -> (x, z), z -> (x, y)
        e = {"x": 0, "y": 1, "z": 2}[key]
        iu, iv = {0: (1, 2), 1: (0, 2), 2: (0, 1)}[e]
        return np.eye(3)[iu], np.eye(3)[iv], np.eye(3)[e]

    def corners(self):
        if self.win.P is None or not self.show_plane.isChecked():
            return None
        u, v, n = self.basis()
        h = self._half()
        c = self.pos.value() * n
        return np.array([c - h * u - h * v, c + h * u - h * v, c + h * u + h * v, c - h * u + h * v])

    def request(self, *_):
        self._timer.start()
        self.changed.emit()

    # ---------------------------------------------------------------- drawing
    def draw(self):
        M = self.win.P
        self.fig.clear()
        ax = self.fig.add_subplot()
        if M is None:
            ax.set_axis_off()
            ax.text(0.5, 0.5, "Open a model first", ha="center", va="center", color="gray", transform=ax.transAxes)
            self.canvas.draw_idle()
            return
        from matplotlib.collections import LineCollection
        from matplotlib.colors import ListedColormap, Normalize
        basis = self.basis()
        sl = M.slice(offset=self.pos.value(), n=self.pix.value(), half=self._half(), basis=basis,
                     solvent=self.matrix.isChecked())
        self.last = sl
        cmap_name, lo, hi = self.win.sld_range()
        import matplotlib
        base = matplotlib.colormaps.get_cmap(cmap_name)
        if hi - lo < 1e-12 * max(1.0, abs(hi)):
            cm, norm = ListedColormap([base(0.6)]), Normalize(lo - 1, hi + 1)
        else:
            cm, norm = ListedColormap(base(np.linspace(0.12, 0.88, 256))), Normalize(lo, hi)
        cm = cm.with_extremes(bad=(1, 1, 1, 0))
        im = ax.imshow(np.ma.masked_invalid(sl["rho"]), origin="lower", extent=sl["extent"], cmap=cm, norm=norm,
                       interpolation="nearest")
        self.fig.colorbar(im, ax=ax, label="SLD / 10⁻⁶ Å⁻²", fraction=0.046)
        if self.outlines.isChecked():
            cols = self.win._colours()
            sel = self.win.mv.selected if self.win.mv is not None else set()
            for k, seg in sl["segments"].items():
                if k in sel:
                    ax.add_collection(LineCollection(seg, colors=[viewer.HIGHLIGHT], linewidths=2.0, zorder=4))
                else:
                    ax.add_collection(LineCollection(seg, colors=[tuple(0.55 * np.asarray(cols[k]))],
                                                     linewidths=0.8, zorder=3))
        if len(sl["gaps"]):                      # the cut passes through a hole of a surface: mark its ends
            ax.plot(sl["gaps"][:, 0], sl["gaps"][:, 1], "x", color="red", ms=6, mew=1.5, zorder=5)
        names = {"x": ("y", "z"), "y": ("x", "z"), "z": ("x", "y"), "beam": ("detector x", "detector y")}
        key = self.axis.currentData()
        ax.set_xlabel(f"{names[key][0]} / nm")
        ax.set_ylabel(f"{names[key][1]} / nm")
        ax.set_aspect("equal")
        ax.set_title(("⟂ beam" if key == "beam" else f"{key}") + f" = {self.pos.value():.4g} nm", fontsize=10)
        if sl["open_surfaces"]:
            ax.set_xlabel(ax.get_xlabel() + "      red x: hole in the surface (not closed) – the fill there is unreliable",
                          color="red", fontsize=8)
        rho, (u0, u1, v0, v1) = sl["rho"], sl["extent"]

        def fmt(x, y):
            n = rho.shape[0]
            i, j = int((y - v0) / (v1 - v0) * n), int((x - u0) / (u1 - u0) * n)
            if 0 <= i < n and 0 <= j < n and np.isfinite(rho[i, j]):
                where = "" if sl["inside"][i, j] else " (solvent)"
                return f"{x:.3g}, {y:.3g} nm   SLD {rho[i, j]:.4g}{where}"
            return f"{x:.3g}, {y:.3g} nm   outside"
        ax.format_coord = fmt
        self.canvas.draw_idle()

    # ---------------------------------------------------------------- session
    def state(self):
        return {"axis": self.axis.currentData(), "pos": self.pos.value(), "pix": self.pix.value(),
                "outlines": self.outlines.isChecked(), "solvent": self.matrix.isChecked(), "show_plane": self.show_plane.isChecked()}

    def apply_state(self, st):
        if not isinstance(st, dict):
            return
        i = self.axis.findData(st.get("axis"))
        if i >= 0:
            self.axis.setCurrentIndex(i)
        try:
            self.pix.setValue(int(st.get("pix", self.pix.value())))
            self.pos.setValue(float(st.get("pos", 0.0)))
        except (TypeError, ValueError):
            pass
        self.outlines.setChecked(bool(st.get("outlines", True)))
        self.matrix.setChecked(bool(st.get("solvent", True)))
        self.show_plane.setChecked(bool(st.get("show_plane", True)))


class MainWindow(DockMixin, QtWidgets.QMainWindow):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("pyCADsas – small-angle scattering from CAD models")
        self.setWindowIcon(tool_icon("pyCADsas"))
        self.setAcceptDrops(True)
        self.P = None                      # Polyhedron
        self.path = ""
        self.reader_used = ""              # STEP reader of the loaded file
        self.curve = None                  # (q, form2, I) of the last calculation
        self.pattern = None                # (qmax, image) of the last 2D calculation
        self.mv = None                     # ModelView
        self._job = None                   # the calculation in progress
        self._threads = []                 # every worker thread until it has really finished

        self._build_menus()
        self._build_input()
        self._build_plots()
        self.info_text = QtWidgets.QPlainTextEdit()
        self.info_text.setReadOnly(True)
        self.info_text.setLineWrapMode(QtWidgets.QPlainTextEdit.LineWrapMode.WidgetWidth)
        self.info_text.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
        self.info_text.setPlaceholderText("Open an STL or STEP file (or drop it on the window)")
        self._add_dock("input", "Input", self.input_panel, Dock.LeftDockWidgetArea)
        self._add_dock("model", "Model", self.model_panel, Dock.RightDockWidgetArea)
        self._add_dock("iq", "I(q)", self.iq_panel, Dock.RightDockWidgetArea)
        self._add_dock("pattern", "2D pattern", self.pat_panel, Dock.RightDockWidgetArea)
        self.bodies_panel = BodiesPanel()
        self.bodies_panel.changed.connect(self._slds_changed)
        self.bodies_panel.selection.connect(self._select_surfaces)
        self.bodies_panel.visibility.connect(self._visibility_changed)
        self.bodies_panel.overlaps_requested.connect(self.check_overlaps)
        self._add_dock("bodies", "Bodies & SLDs", self.bodies_panel, Dock.RightDockWidgetArea)
        self._add_dock("info", "Model info", self.info_text, Dock.RightDockWidgetArea)
        self.slice_panel = SlicePanel(self)
        self.slice_panel.changed.connect(self._update_plane)
        self._add_dock("slice", "Slice", self.slice_panel, Dock.RightDockWidgetArea)
        self.splitDockWidget(self.docks["model"], self.docks["iq"], QtCore.Qt.Orientation.Horizontal)
        self.splitDockWidget(self.docks["model"], self.docks["bodies"], QtCore.Qt.Orientation.Vertical)
        self.tabifyDockWidget(self.docks["bodies"], self.docks["info"])
        self.docks["bodies"].raise_()
        self.tabifyDockWidget(self.docks["iq"], self.docks["pattern"])
        self.tabifyDockWidget(self.docks["iq"], self.docks["slice"])
        self.docks["slice"].visibilityChanged.connect(self._slice_visibility)
        self.docks["iq"].raise_()
        self._finish_docks()
        self._layout_restored = False
        QtCore.QTimer.singleShot(0, self._initial_sizes)     # once the window has its size
        self.hide_stray_tab_bars()          # Qt leaves an empty tab bar after tabifying at start
        self.resize(1450, 900)

        self.progress = QtWidgets.QProgressBar()
        self.progress.setMaximumWidth(220)
        self.progress.hide()
        self.cancel_btn = QtWidgets.QPushButton("Cancel")
        self.cancel_btn.hide()
        self.cancel_btn.clicked.connect(self._cancel)
        self.statusBar().addPermanentWidget(self.progress)
        self.statusBar().addPermanentWidget(self.cancel_btn)

        self._q_auto_changed()
        self._draw_empty()
        self.statusBar().showMessage("Open an STL or STEP file (or drop it here)")

    # ------------------------------------------------------------------ construction
    def _build_menus(self):
        m = self.menuBar().addMenu("&File")
        a = m.addAction("&Open model…", self.on_open)
        a.setShortcut(QtGui.QKeySequence.StandardKey.Open)
        a = m.addAction("&Reload", self.reload)
        a.setShortcut(QtGui.QKeySequence("F5"))
        m.addSeparator()
        m.addAction("Save I(q) as &text…", self.save_curve)
        m.addAction("Save &figure of the active panel…", self.save_figure)
        from ..core import pycode
        pycode.install(self, self.python_code, menu=m,
                       status=lambda t: self.statusBar().showMessage(t, 5000))
        from ..core.settings_dialog import add_preferences_menu
        add_preferences_menu(self, "cad")
        from ..core.qtmenus import find_menu
        smenu = find_menu(self, "Settings")
        if smenu is not None:
            act = QtGui.QAction("STEP &readers…", self)
            act.setToolTip("Which ways of reading STEP files (OpenCASCADE) are found; test them on a file")
            act.triggered.connect(self.show_step_readers)
            smenu.addAction(act)
            self.step_readers_action = act
        self.menuBar().addMenu("&View")

    def _build_input(self):
        box = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(box)

        g = QtWidgets.QGroupBox("Model")
        f = QtWidgets.QFormLayout(g)
        row = QtWidgets.QHBoxLayout()
        self.open_btn = QtWidgets.QPushButton("Open…")
        self.open_btn.setToolTip("Open an STL or STEP file (or drop it on the window)")
        self.open_btn.clicked.connect(self.on_open)
        self.reload_btn = QtWidgets.QPushButton("Reload")
        self.reload_btn.setToolTip("read the file again with the units and tolerances below (F5)")
        self.reload_btn.clicked.connect(self.reload)
        row.addWidget(self.open_btn)
        row.addWidget(self.reload_btn)
        f.addRow(row)
        self.file_label = QtWidgets.QLabel("(no file)")
        self.file_label.setWordWrap(True)
        self.file_label.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        f.addRow(self.file_label)
        self.unit = QtWidgets.QComboBox()
        self.unit.addItems(UNITS)
        self.unit.setToolTip("unit of the coordinates in the CAD file (STEP files are handed out in mm by "
                             "OpenCASCADE: with 'nm' one mm of the drawing is one nm)")
        f.addRow("Coordinates in", self.unit)
        self.factor = _spin(1e-9, 1e9, 1.0, 0.1, 6, "extra factor (1 = none), e.g. to scale a model drawn in other units")
        f.addRow("× factor", self.factor)
        self.deflection = _spin(1e-5, 0.1, 3e-3, 1e-4, 5,
                                "STEP: tessellation tolerance of curved faces relative to the bounding-box diagonal")
        f.addRow("STEP tolerance", self.deflection)
        self.angular = _spin(0.01, 1.0, 0.2, 0.01, 3, "STEP: largest angle between neighbouring facets (rad)")
        f.addRow("STEP angle / rad", self.angular)
        self.repair = QtWidgets.QCheckBox("repair STEP (loose surfaces → solids)")
        self.repair.setToolTip("Parts that the STEP file holds as loose surfaces (screws, nuts, ...) are sewn together, "
                               "their holes closed with caps and made solids. Needs OCP (Python reader). The caps "
                               "are approximations: check the model. Click Reload to apply.")
        f.addRow(self.repair)
        self.reader_label = QtWidgets.QLabel()
        self.reader_label.setWordWrap(True)
        self.reader_label.setStyleSheet("color: gray;")
        self.reader_label.setToolTip("Settings → STEP readers… shows every way of reading STEP files that is found")
        f.addRow(self.reader_label)
        self._show_reader()
        lay.addWidget(g)

        g = QtWidgets.QGroupBox("Concentration (dilute particles)")
        f = QtWidgets.QFormLayout(g)
        self.phi = _spin(1e-9, 1.0, 0.01, 0.01, 6, "volume fraction of the particle material (all bodies)")
        f.addRow("Volume fraction φ", self.phi)
        lab = QtWidgets.QLabel("SLDs of the bodies and of the solvent: panel Bodies & SLDs")
        lab.setWordWrap(True)
        lab.setStyleSheet("color: gray;")
        f.addRow(lab)
        lay.addWidget(g)

        g = QtWidgets.QGroupBox("I(q), orientation average")
        f = QtWidgets.QFormLayout(g)
        self.q_auto = QtWidgets.QCheckBox("range from the size of the particle")
        self.q_auto.setChecked(True)
        self.q_auto.toggled.connect(self._q_auto_changed)
        f.addRow(self.q_auto)
        self.qmin = _spin(1e-6, 1e3, 0.01, 0.01, 5, "nm⁻¹")
        self.qmax = _spin(1e-6, 1e3, 1.0, 0.1, 5, "nm⁻¹")
        self.nq = QtWidgets.QSpinBox()
        self.nq.setRange(5, 5000)
        self.nq.setValue(200)
        self.max_order = QtWidgets.QSpinBox()
        self.max_order.setRange(30, 2000)
        self.max_order.setValue(300)
        self.max_order.setToolTip("largest order of the orientation quadrature; a warning is shown when it limits q")
        f.addRow("q min / nm⁻¹", self.qmin)
        f.addRow("q max / nm⁻¹", self.qmax)
        f.addRow("points", self.nq)
        f.addRow("max. quadrature order", self.max_order)
        self.calc_btn = QtWidgets.QPushButton("Calculate I(q)")
        self.calc_btn.clicked.connect(self.calculate_iq)
        f.addRow(self.calc_btn)
        lay.addWidget(g)

        g = QtWidgets.QGroupBox("2D pattern (one orientation)")
        f = QtWidgets.QFormLayout(g)
        self.alpha = _spin(-360, 360, 0.0, 5, 1, "rotation about z, applied last (degrees)")
        self.beta = _spin(-360, 360, 0.0, 5, 1, "rotation about y (degrees)")
        self.gamma = _spin(-360, 360, 0.0, 5, 1, "rotation about x, applied first (degrees)")
        f.addRow("α (z) / °", self.alpha)
        f.addRow("β (y) / °", self.beta)
        f.addRow("γ (x) / °", self.gamma)
        for s in (self.alpha, self.beta, self.gamma):
            s.valueChanged.connect(self._orientation_changed)
        self.show_rot = QtWidgets.QCheckBox("Show model in this orientation")
        self.show_rot.setToolTip("rotates the particle in the Model panel; the axis triad is the laboratory frame, "
                                 "the beam runs along z")
        self.show_rot.toggled.connect(self._orientation_changed)
        f.addRow(self.show_rot)
        self.p_auto = QtWidgets.QCheckBox("q max from the size of the particle")
        self.p_auto.setChecked(True)
        self.p_auto.toggled.connect(self._q_auto_changed)
        f.addRow(self.p_auto)
        self.pqmax = _spin(1e-6, 1e3, 0.5, 0.1, 5, "half width of the detector image, nm⁻¹")
        f.addRow("q max / nm⁻¹", self.pqmax)
        self.pix = QtWidgets.QSpinBox()
        self.pix.setRange(32, 1024)
        self.pix.setSingleStep(32)
        self.pix.setValue(192)
        f.addRow("pixels", self.pix)
        self.pat_btn = QtWidgets.QPushButton("Calculate 2D pattern")
        self.pat_btn.clicked.connect(self.calculate_pattern)
        f.addRow(self.pat_btn)
        lay.addWidget(g)
        lay.addStretch(1)
        self.input_panel = box

    def _canvas(self, size=(5, 4)):
        fig = Figure(figsize=size, layout="constrained")
        return fig, FigureCanvasQTAgg(fig)

    def _build_plots(self):
        # model (3D view)
        self.fig_model, self.canvas_model = self._canvas((5, 5))
        self.canvas_model.setFocusPolicy(QtCore.Qt.FocusPolicy.StrongFocus)     # key 'r' of the model view
        bar = QtWidgets.QHBoxLayout()
        b = QtWidgets.QToolButton()
        b.setText("Reset view")
        b.setToolTip("back to the starting view direction and zoom (key r)")
        b.clicked.connect(self._reset_view)
        bar.addWidget(b)
        self.view_mode = QtWidgets.QComboBox()
        for key, text in viewer.MODES.items():
            self.view_mode.addItem(text, key)
        self.view_mode.setCurrentIndex(1)
        self.view_mode.setToolTip("how the selected bodies (rows of Bodies & SLDs, or click a body here) are "
                                  "shown against the others")
        self.view_mode.currentIndexChanged.connect(self._update_view)
        self.outline = QtWidgets.QCheckBox("outline")
        self.outline.setChecked(True)
        self.outline.setToolTip("edges and silhouette of the selection drawn on top of everything, so it is found "
                                "also inside or behind other bodies")
        self.outline.toggled.connect(self._update_view)
        self.sld_cmap = QtWidgets.QComboBox()
        from ..core import colormaps
        colormaps.fill_combo(self.sld_cmap, current=colormaps.DEFAULT)
        self.sld_cmap.setToolTip("colours of the bodies from their SLDs (equal SLDs, equal colours); the range is "
                                 "that of all SLDs including the solvent")
        self.sld_cmap.currentIndexChanged.connect(self._recolour)
        bar.addWidget(self.view_mode)
        bar.addWidget(self.outline)
        bar.addStretch(1)
        bar2 = QtWidgets.QHBoxLayout()
        bar2.addWidget(QtWidgets.QLabel("SLD colours"))
        bar2.addWidget(self.sld_cmap)
        hint = QtWidgets.QLabel("drag: rotate · wheel: zoom · click: select")
        hint.setStyleSheet("color: gray;")
        bar2.addWidget(hint)
        bar2.addStretch(1)
        self.model_panel = plot_panel(self.canvas_model, self, bars=(bar, bar2))
        # I(q)
        self.fig_iq, self.canvas_iq = self._canvas()
        self.yscale = QtWidgets.QComboBox()
        self.yscale.addItems(["I(q) / cm⁻¹", "P(q) = ⟨|F|²⟩ / V²"])
        self.yscale.setToolTip("absolute intensity (volume fraction and contrast of the Input panel) or the "
                               "normalised form factor P(q), P(0) = 1")
        self.yscale.currentIndexChanged.connect(self._draw_curve)
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(QtWidgets.QLabel("plot"))
        bar.addWidget(self.yscale)
        bar.addStretch(1)
        self.iq_panel = plot_panel(self.canvas_iq, self, bars=(bar,))
        # 2D pattern
        self.fig_pat, self.canvas_pat = self._canvas((5, 4.5))
        self.cmap = QtWidgets.QComboBox()
        from ..core import colormaps
        colormaps.fill_combo(self.cmap, current=DEFAULT_CMAP)
        self.cmap.setToolTip("colour map of the detector image")
        self.cmap.currentIndexChanged.connect(self._draw_pattern)
        self.decades = _spin(1, 12, 6, 1, 0, "intensity range of the colour scale (decades below the maximum)")
        self.decades.valueChanged.connect(self._draw_pattern)
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(QtWidgets.QLabel("colour map"))
        bar.addWidget(self.cmap)
        bar.addWidget(QtWidgets.QLabel("decades"))
        bar.addWidget(self.decades)
        bar.addStretch(1)
        self.pat_panel = plot_panel(self.canvas_pat, self, bars=(bar,))
        self._figures = {"model": self.fig_model, "iq": self.fig_iq, "pattern": self.fig_pat}

    def _initial_sizes(self):
        """Panel sizes at the first start (a restored session brings its own)."""
        if self._layout_restored:
            return
        try:
            self.resizeDocks([self.docks["input"], self.docks["model"], self.docks["iq"]], [340, 520, 590],
                             QtCore.Qt.Orientation.Horizontal)
            self.resizeDocks([self.docks["model"], self.docks["bodies"]], [470, 380], QtCore.Qt.Orientation.Vertical)
        except RuntimeError:                  # window already deleted
            pass

    # ------------------------------------------------------------------ small helpers
    def _show_reader(self):
        chosen = str(prefs.get("cad.step.reader") or "auto")
        used = f"; last file read with: {self.reader_used}" if self.reader_used else ""
        self.reader_label.setText(f"STEP reader: {chosen}{used}")

    def _q_auto_changed(self, *_):
        for s in (self.qmin, self.qmax):
            s.setEnabled(not self.q_auto.isChecked())
        self.pqmax.setEnabled(not self.p_auto.isChecked())
        self._apply_auto()

    def _apply_auto(self):
        if self.P is None:
            return
        r = self.P.rmax
        if self.q_auto.isChecked():
            self.qmin.setValue(0.05 / r)
            self.qmax.setValue(30.0 / r)
        if self.p_auto.isChecked():
            self.pqmax.setValue(12.0 / r)

    def _rotation(self):
        return ff.rotation_matrix(self.alpha.value(), self.beta.value(), self.gamma.value())

    def _orientation_changed(self, *_):
        if self.mv is not None:
            self.mv.set_orientation(self._rotation() if self.show_rot.isChecked() else np.eye(3))
        if self.slice_panel.axis.currentData() == "beam":
            self._refresh_slice()

    def _reset_view(self):
        if self.mv is not None:
            self.mv.azim, self.mv.elev, self.mv.zoom = self.mv.azim0, self.mv.elev0, 1.0
            self.mv.redraw()

    def _busy(self, text, cancellable=False, fraction=True):
        for w in (self.open_btn, self.reload_btn, self.calc_btn, self.pat_btn):
            w.setEnabled(False)
        self.statusBar().showMessage(text)
        self.progress.setRange(0, 100 if fraction else 0)
        self.progress.setValue(0)
        self.progress.show()
        self.cancel_btn.setVisible(cancellable)

    def _idle(self, text=""):
        for w in (self.open_btn, self.reload_btn, self.calc_btn, self.pat_btn):
            w.setEnabled(True)
        self.progress.hide()
        self.cancel_btn.hide()
        self.statusBar().showMessage(text)
        self._job = None

    def _cancel(self):
        if self._job is not None:
            self._job.cancel()

    def _run(self, fn, done, text, cancellable=True, fraction=True):
        self._busy(text, cancellable, fraction)
        job = _Job(fn, self)
        job.progress.connect(lambda i, n: self.progress.setValue(int(100 * i / max(n, 1))))
        job.done.connect(done)
        job.failed.connect(self._failed)
        job.finished.connect(lambda j=job: self._thread_done(j))
        job.finished.connect(_gc_resume)      # plain function: runs even if this window is gone by then
        self._job = job
        self._threads.append(job)
        _gc_pause()
        job.start()

    def _thread_done(self, job):
        # the thread object is only released after run() has returned (QThread must not be destroyed while running)
        if job in self._threads:
            self._threads.remove(job)
        job.deleteLater()

    def _failed(self, tb):
        if not tb:
            self._idle("cancelled")
            return
        self._idle("failed")
        lines = tb.strip().splitlines()
        # the last line of the traceback, or the whole message of an exception with several lines
        first = next((i for i in range(len(lines) - 1, -1, -1)
                      if lines[i] and not lines[i].startswith(" ") and ":" in lines[i]
                      and lines[i].split(":", 1)[0].replace(".", "").isidentifier()), len(lines) - 1)
        box = QtWidgets.QMessageBox(self)
        box.setIcon(QtWidgets.QMessageBox.Icon.Critical)
        box.setWindowTitle("pyCADsas")
        box.setText("\n".join(lines[first:])[:3000])
        box.setDetailedText(tb)
        if "STEP" in tb:
            b = box.addButton("STEP readers…", QtWidgets.QMessageBox.ButtonRole.HelpRole)
            b.clicked.connect(lambda: QtCore.QTimer.singleShot(0, self.show_step_readers))
        box.addButton(QtWidgets.QMessageBox.StandardButton.Ok)
        box.exec()

    # ------------------------------------------------------------------ loading
    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        for u in e.mimeData().urls():
            p = u.toLocalFile()
            if os.path.splitext(p)[1].lower() in (".stl", ".step", ".stp"):
                self.open_file(p)
                return

    def on_open(self):
        start = os.path.dirname(self.path) if self.path else ""
        p, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open CAD model", start, FILTER)
        if p:
            self.open_file(p)

    def reload(self):
        if self.path:
            self.open_file(self.path)

    def _scale_args(self):
        u = self.unit.currentText()
        return dict(unit=UNIT_KEYS.get(u, u), scale=self.factor.value())

    def open_file(self, path, sld_state=None):
        """Read a STL / STEP file (in the background) and show it. ``sld_state``: SLDs, names and visibility of the
        bodies to put back (sessions, Reload), used when the number of bodies matches."""
        if not os.path.isfile(path):
            QtWidgets.QMessageBox.warning(self, "pyCADsas", f"{path}: no such file")
            return False
        kw = self._scale_args()
        kw.update(deflection=self.deflection.value(), angular=self.angular.value())
        if self.repair.isChecked():
            kw["repair"] = True
        is_step = os.path.splitext(path)[1].lower() in (".step", ".stp")
        if sld_state is None and self.P is not None and os.path.abspath(path) == os.path.abspath(self.path):
            sld_state = self.P.sld_state()                    # Reload keeps the SLDs
        if sld_state is None:
            sld_state = {"solvent": self.bodies_panel.solvent.value()}

        def work(_progress):
            import warnings
            t0 = time.time()
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                M = io.load_model(path, **kw)
            return M, _own_warnings(w), (io.last_step_reader if is_step else ""), time.time() - t0

        def done(res):
            M, warns, reader, dt = res
            M.apply_sld_state(sld_state)
            legacy = getattr(self, "_legacy_sld", None)
            if legacy is not None:
                M.set_sld([legacy] * len(M.bodies))
                self._legacy_sld = None
            self.P, self.path, self.reader_used = M, path, reader
            self.load_time, self.load_warnings = dt, warns
            self.curve = self.pattern = None
            self.file_label.setText(path)
            self._show_reader()
            self.bodies_panel._filling = True
            self.bodies_panel.artefact.setValue(2.0 * self.deflection.value() * M.dmax)
            self.bodies_panel._filling = False
            M.artefact_thickness = self.bodies_panel.artefact.value()
            self.bodies_panel.set_model(M)
            self._show_info()
            self._apply_auto()
            self._draw_model()
            self._draw_empty(curve=True, pattern=True)
            self.docks["model"].raise_()
            self._idle(("; ".join(warns) if warns else
                        f"{os.path.basename(path)} loaded: {M.n_bodies} bodies, {M.n_cavities} voids"))
            ov = getattr(self, "_pending_overlaps", None)
            if ov is not None:                                    # the last session had checked them
                self._pending_overlaps = None
                QtCore.QTimer.singleShot(0, lambda: self.check_overlaps(restore=ov))

        self._run(work, done, f"reading {os.path.basename(path)} …", cancellable=False, fraction=False)
        return True

    def _show_info(self):
        M = self.P
        if M is None:
            self.info_text.clear()
            return
        info = [os.path.basename(self.path), "", M.summary()]
        if self.reader_used:
            info += ["", f"STEP read with: {io.READER_LABELS.get(self.reader_used, self.reader_used)}  "
                         f"({getattr(self, 'load_time', 0):.1f} s), tolerance {self.deflection.value():g}, "
                         f"angle {self.angular.value():g} rad"]
        notes = getattr(self, "overlap_notes", [])
        if notes and M.overlap_engine:
            info += ["", "overlap analysis: " + "; ".join(notes)]
        warns = getattr(self, "load_warnings", [])
        if warns:
            info += [""] + [f"WARNING: {w}" for w in warns]
        self.info_text.setPlainText("\n".join(info))

    # ------------------------------------------------------------------ bodies, SLDs, highlighting
    def _sld_values(self):
        return [self.P.region_sld(k) for k in range(len(self.P.surfaces))]

    def _colours(self):
        real = [k for k, sf in enumerate(self.P.surfaces) if sf.kind != "overlap"]
        _cm, lo, hi = self.sld_range()                        # range of the shown bodies (and the solvent)
        vals = [self.P.region_sld(k) for k in real]
        cols, _rng = viewer.sld_colours(vals, self.sld_cmap.currentText() or DEFAULT_CMAP, lo, hi)
        out = np.zeros((len(self.P.surfaces), 3))
        out[real] = cols
        for k, sf in enumerate(self.P.surfaces):
            if sf.kind == "overlap":                              # common parts: red, resolved; orange, not
                out[k] = (0.84, 0.15, 0.16) if self.P.resolved(sf.overlap) else (0.96, 0.55, 0.10)
        return out

    def sld_range(self):
        """(colour map, lowest, highest SLD) of the colours of the bodies (3D view and Slice panel)."""
        shown = [k for k, sf in enumerate(self.P.surfaces) if sf.kind != "overlap" and self.P.surface_visible(k)]
        vals = [self.P.region_sld(k) for k in shown] + [self.P.solvent]
        return self.sld_cmap.currentText() or DEFAULT_CMAP, float(np.min(vals)), float(np.max(vals))

    def _slice_shown(self):
        d = self.docks.get("slice")
        return d is not None and (d.isVisible() and not d.visibleRegion().isEmpty() or "slice" in self.detached)

    def _slice_visibility(self, visible):
        if visible:
            self.slice_panel.request()
        self._update_plane()

    def _update_plane(self, *_):
        if self.mv is not None:
            self.mv.set_plane(self.slice_panel.corners() if self._slice_shown() else None)

    def _refresh_slice(self):
        if self.P is not None and self._slice_shown():
            self.slice_panel.request()

    def _recolour(self, *_):
        if self.P is None or self.mv is None:
            return
        cols = self._colours()
        self.bodies_panel.set_colours(cols)
        self.mv.set_colours(cols, redraw=False)
        self.mv.set_legend([(f"{b.name}  {b.sld:g}", tuple(cols[b.surfaces[0]])) for b in self.P.bodies
                            if b.visible] if len(self.P.bodies) > 1 else [])
        self.mv.redraw()
        self._refresh_slice()

    def _update_view(self, *_):
        if self.mv is None:
            return
        self.mv.set_display(mode=self.view_mode.currentData(), outline=self.outline.isChecked(),
                            visible=self._visible())

    def _visibility_changed(self):
        self._update_view()
        self._slds_changed()                     # hidden bodies do not scatter: F(0), V, legend, slice change

    def _visible(self):
        M = self.P
        return [all(M.bodies[b].visible for b in M.overlaps[sf.overlap].members) if sf.kind == "overlap"
                else M.bodies[sf.body].visible for sf in M.surfaces]

    def check_overlaps(self, restore=None):
        """Common parts of overlapping bodies (in the background); ``restore``: include flags of the last session."""
        if not self._need_model():
            return
        snap = self.P.snapshot()
        kw = dict(path=self.path, deflection=self.deflection.value(), angular=self.angular.value(),
                  scale=io._scale_from(self._scale_args()["scale"], self._scale_args()["unit"]),
                  engine=self.bodies_panel.engine.currentData(),
                  artefact_thickness=self.bodies_panel.artefact.value())

        def work(_progress):
            engine, notes = io.find_overlaps(snap, **kw)
            return snap, engine, notes

        def done(res):
            snap_, engine, notes = res
            M = self.P
            M.clear_overlaps()
            M.surfaces.extend(sf for sf in snap_.surfaces if sf.kind == "overlap")
            M.overlaps = snap_.overlaps
            M.overlap_engine, M.artefact_thickness = snap_.overlap_engine, snap_.artefact_thickness
            M._rmax = None
            if isinstance(restore, dict):
                inc = {tuple(m): bool(v) for m, v in restore.get("include", [])}
                for o in M.overlaps:
                    if o.members in inc and o.surface >= 0:
                        o.include = inc[o.members]
            self.overlap_notes = notes
            self.bodies_panel.fill_overlaps()
            self._draw_model()
            self._show_info()
            self._idle(f"overlaps: {len(M.overlaps)} found ({engine})" + (": " + "; ".join(notes) if notes else ""))

        self._run(work, done, "checking overlaps …", cancellable=False, fraction=False)

    def _select_surfaces(self, surfaces):
        if self.mv is not None:
            self.mv.set_display(selected=surfaces)
        self._refresh_slice()

    def _picked(self, k):
        self.bodies_panel.select_surface(k)
        if k < 0 and self.mv is not None:
            self.mv.set_display(selected=[])
        elif k >= 0:
            sf = self.P.surfaces[k]
            what = sf.name if sf.kind == "void" else self.P.bodies[sf.body].name
            sld = self.P.region_sld(k)
            self.statusBar().showMessage(f"{what}: SLD {sld:g} × 10⁻⁶ Å⁻²", 6000)

    def _slds_changed(self):
        QtCore.QTimer.singleShot(0, self.bodies_panel.fill_overlaps)   # never inside an item's own signal
        self._recolour()
        self._show_info()
        if self.curve is not None or self.pattern is not None:
            self.statusBar().showMessage("SLDs changed: press Calculate to update I(q) / the 2D pattern", 8000)

    def show_step_readers(self):
        step = self.path if os.path.splitext(self.path)[1].lower() in (".step", ".stp") else ""
        StepReadersDialog(self, step).exec()
        self._show_reader()

    # ------------------------------------------------------------------ drawing
    def _draw_empty(self, curve=True, pattern=True):
        for fig, text, on in ((self.fig_iq, "Calculate I(q)", curve), (self.fig_pat, "Calculate 2D pattern", pattern)):
            if on:
                fig.clear()
                ax = fig.add_subplot()
                ax.set_axis_off()
                ax.text(0.5, 0.5, text if self.P is not None else "Open a model first", ha="center", va="center",
                        color="gray", transform=ax.transAxes)
                fig.canvas.draw_idle()
        if self.P is None:
            self.fig_model.clear()
            ax = self.fig_model.add_subplot()
            ax.set_axis_off()
            ax.text(0.5, 0.5, "Open an STL or STEP file", ha="center", va="center", color="gray",
                    transform=ax.transAxes)
            self.canvas_model.draw_idle()

    def _draw_model(self):
        fig = self.fig_model
        fig.clear()
        ax = fig.add_subplot()
        self.mv = viewer.plot_model(self.P, ax, size=520)
        fig._modelview = self.mv
        self.mv.on_pick = self._picked
        self.mv.set_orientation(self._rotation() if self.show_rot.isChecked() else np.eye(3))
        self.mv.set_display(mode=self.view_mode.currentData(), outline=self.outline.isChecked(),
                            visible=self._visible(), redraw=False)
        self._recolour()
        self._update_plane()
        self.mv._resized()
        self.canvas_model.draw_idle()

    def _draw_curve(self, *_):
        if self.curve is None:
            return
        q, form2, I = self.curve
        fig = self.fig_iq
        fig.clear()
        ax = fig.add_subplot()
        if self.yscale.currentIndex() == 0:
            viewer.plot_iq(q, I, ax)
        else:
            viewer.plot_iq(q, form2 / self._f0sq(), ax, ylabel="P(q) = ⟨|F|²⟩ / F(0)²")
        rg = self.curve_rg
        if np.isfinite(rg) and rg > 0:
            ax.axvline(np.pi / rg, color=viewer.ORANGE, ls=":", lw=1)
            ax.text(np.pi / rg, ax.get_ylim()[0], r"  $\pi/R_g$", color=viewer.ORANGE, va="bottom", fontsize=8)
        ax.set_title(f"V = {self.P.volume:.4g} nm³,  R$_g$ = {rg:.4g} nm" if np.isfinite(rg) else
                     f"V = {self.P.volume:.4g} nm³,  F(0) = 0 (matched)", fontsize=10)
        self.canvas_iq.draw_idle()

    def _f0sq(self):
        """F(0)² of the calculated curve (P(q) normalisation); falls back to (sum |c| V)² at the match point."""
        f0 = self.curve_f0
        return f0 * f0 if abs(f0) > 1e-12 else max(self.curve_norm, 1e-300)

    def _draw_pattern(self, *_):
        if self.pattern is None:
            return
        qmax, img, euler = self.pattern
        fig = self.fig_pat
        fig.clear()
        ax = fig.add_subplot()
        viewer.plot_pattern2d(qmax, img, ax, vmin_decades=self.decades.value(),
                              cmap=self.cmap.currentText() or DEFAULT_CMAP)
        ax.set_title("α, β, γ = {:g}°, {:g}°, {:g}°   (beam ∥ z)".format(*euler), fontsize=10)
        self.canvas_pat.draw_idle()

    # ------------------------------------------------------------------ calculations
    def _need_model(self, calc=False):
        if self.P is None:
            QtWidgets.QMessageBox.information(self, "pyCADsas", "Open an STL or STEP file first.")
            return False
        if calc and self.P.volume <= 0:
            QtWidgets.QMessageBox.information(self, "pyCADsas", "No body is shown: tick at least one body in "
                                                                "Bodies & SLDs (hidden bodies do not scatter).")
            return False
        return True

    def _apply_backend(self):
        """CPU or GPU (Preferences → pyCADsas → Calculation); a GPU that cannot be used falls back to the CPU."""
        name = str(prefs.get("cad.compute.backend") or "auto")
        prec = str(prefs.get("cad.compute.precision") or "double")
        try:
            ff.set_backend(name, prec)
        except (RuntimeError, ValueError):
            ff.set_backend("auto", prec)          # the GPU is not usable here: CPU, reported in the status line
        return ff.backend_info()

    def calculate_iq(self):
        if not self._need_model(calc=True):
            return
        where = self._apply_backend()
        P, phi, drho = self.P.snapshot(), self.phi.value(), 1.0      # the SLDs are in the model
        q = np.geomspace(self.qmin.value(), max(self.qmax.value(), self.qmin.value() * 1.01), self.nq.value())
        cap = self.max_order.value()

        def work(progress):
            import warnings
            t0 = time.perf_counter()
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                form2 = ff.powder_average(P, q, max_order=cap, progress=progress)
            return q, form2, ff.to_cm1(P, form2, phi, drho), _own_warnings(w), time.perf_counter() - t0

        def done(res):
            q, form2, I, warns, dt = res
            self.curve = (q, form2, I)
            self.curve_f0, self.curve_rg = P.forward, P.rg
            self.curve_norm = float(sum(abs(c) * sf.volume for c, sf in zip(P.coefficients(), P.surfaces))) ** 2
            self.curve_sld = P.sld_state()
            self._draw_curve()
            self.docks["iq"].raise_()
            self._idle(warns[0] if warns else f"I(q) calculated in {dt:.2f} s on {where}")

        self._run(work, done, "calculating I(q) …")

    def calculate_pattern(self):
        if not self._need_model(calc=True):
            return
        P, phi, drho, R = self.P.snapshot(), self.phi.value(), 1.0, self._rotation()
        qmax, n = self.pqmax.value(), self.pix.value()
        euler = (self.alpha.value(), self.beta.value(), self.gamma.value())
        where = self._apply_backend()

        def work(progress):
            t0 = time.perf_counter()
            g = np.linspace(-qmax, qmax, n)
            qx, qy = np.meshgrid(g, g)
            img = np.empty_like(qx)
            chunk = max(1, n // 16)
            for r0 in range(0, n, chunk):
                if progress(r0, n) is False:
                    raise InterruptedError
                img[r0:r0 + chunk] = ff.intensity_2d(P, qx[r0:r0 + chunk], qy[r0:r0 + chunk], rotation=R,
                                                     phi=phi, drho=drho)
            return qmax, img, euler, time.perf_counter() - t0

        def done(res):
            self.pattern = res[:3]
            self._draw_pattern()
            self.docks["pattern"].raise_()
            self._idle(f"2D pattern calculated in {res[3]:.2f} s on {where}")

        self._run(work, done, "calculating the 2D pattern …")

    # ------------------------------------------------------------------ files out
    def save_curve(self):
        if self.curve is None:
            QtWidgets.QMessageBox.information(self, "pyCADsas", "Calculate I(q) first.")
            return
        p, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save I(q)", os.path.splitext(self.path)[0] + "_Iq.txt",
                                                     "text (*.txt *.dat);;all files (*)")
        if not p:
            return
        q, form2, I = self.curve
        st = getattr(self, "curve_sld", self.P.sld_state())
        slds = ", ".join(f"{b['name']}={b['sld']:g}" for b in st["bodies"])
        voids = [v for v in st["voids"]]
        np.savetxt(p, np.column_stack([q, I, form2 / self._f0sq()]),
                   header=f"q[1/nm]  I[1/cm] (phi={self.phi.value():g})  P(q)=<|F|^2>/F(0)^2\n"
                          f"file={self.path} V={self.P.volume:.8g} nm^3 Rg={self.curve_rg:.8g} nm\n"
                          f"SLD [1e-6/A^2]: solvent={st['solvent']:g}, {slds}"
                          + (f", voids={voids}" if voids else ""), encoding="utf-8")
        self.statusBar().showMessage(f"saved {p}", 6000)

    def save_figure(self):
        name = self.active_panel() if hasattr(self, "active_panel") else None
        if name not in self._figures:
            name = next((n for n in ("iq", "pattern", "model") if not self.docks[n].visibleRegion().isEmpty()),
                        "iq")
        p, _ = QtWidgets.QFileDialog.getSaveFileName(self, f"Save figure ({self.docks[name].windowTitle()})", "",
                                                     "PNG (*.png);;PDF (*.pdf);;SVG (*.svg)")
        if p:
            self._figures[name].savefig(p, dpi=200)
            self.statusBar().showMessage(f"saved {p}", 6000)

    def python_code(self):
        from ..core import pycode
        if self.P is None:
            raise ValueError("Open an STL or STEP file first.")
        kw = self._scale_args()
        sc = pycode.Script("pyCADsas", "orientation-averaged I(q) and a 2D pattern of a CAD model")
        sc.imp("import numpy as np", "import pysasfit.cad as cad")
        load = dict(unit=kw["unit"], scale=kw["scale"])
        if os.path.splitext(self.path)[1].lower() in (".step", ".stp"):
            load.update(deflection=self.deflection.value(), angular=self.angular.value())
            if self.repair.isChecked():
                load["repair"] = True
            if self.reader_used:
                load["reader"] = self.reader_used
        sc.add(pycode.call("P = cad.load_model", pycode.Code(pycode.path_lit(self.path)), **load))
        st = self.P.sld_state()
        sc.comment("scattering length densities in 1e-6 A^-2: solvent, bodies (in the order of P.bodies), voids "
                   "(None = solvent). A body inside another body replaces its SLD there.")
        sc.add(f"P.solvent = {pycode.lit(st['solvent'])}")
        sc.add("# bodies: " + ", ".join(b["name"] for b in st["bodies"]))
        sc.add(pycode.call("P.set_sld", [b["sld"] for b in st["bodies"]]))
        if st["voids"]:
            sc.add(pycode.call("P.set_void_sld", st["voids"]))
        if not all(b["visible"] for b in st["bodies"]):
            sc.add("# hidden bodies take no part in the calculation")
            sc.add(pycode.call("P.set_visible", [b["visible"] for b in st["bodies"]]))
        if any(b["priority"] for b in st["bodies"]):
            sc.add(pycode.call("P.set_priority", [b["priority"] for b in st["bodies"]]))
        M = self.P
        if M.overlap_engine and M.overlap_engine != "none":
            sc.comment("common parts of partly overlapping bodies: the body with the highest priority sets the SLD "
                       "there (equal priorities: the mean); thinner than artefact_thickness = tessellation artefact")
            sc.add(pycode.call("engine, notes = cad.io.find_overlaps", pycode.Code("P"),
                               pycode.Code(pycode.path_lit(self.path)), deflection=self.deflection.value(),
                               angular=self.angular.value(),
                               scale=io._scale_from(kw["scale"], kw["unit"]), engine=M.overlap_engine,
                               artefact_thickness=M.artefact_thickness))
            for i, o in enumerate(M.overlaps):
                if o.surface >= 0 and o.include == M.is_artefact(i):          # changed by hand
                    sc.add(f"P.overlaps[{i}].include = {o.include}   # " + " & ".join(M.bodies[b].name
                                                                                    for b in o.members))
        sc.add("print(P.summary())")
        sc.comment("orientation average, I(q) in 1/cm (q in 1/nm); drho=1 because the SLDs are in the model")
        sc.add(f"q = np.geomspace({self.qmin.value():.6g}, {self.qmax.value():.6g}, {self.nq.value()})")
        sc.add(pycode.call("I = cad.intensity_1d", pycode.Code("P"), pycode.Code("q"), phi=self.phi.value(),
                           drho=1.0, max_order=self.max_order.value()))
        sc.comment("2D pattern of one orientation, beam along z: R = Rz(alpha) Ry(beta) Rx(gamma)")
        sc.add(pycode.call("R = cad.rotation_matrix", self.alpha.value(), self.beta.value(), self.gamma.value()))
        sc.add(f"g = np.linspace(-{self.pqmax.value():.6g}, {self.pqmax.value():.6g}, {self.pix.value()})",
               "qx, qy = np.meshgrid(g, g)")
        sc.add(pycode.call("I2 = cad.intensity_2d", pycode.Code("P"), pycode.Code("qx"), pycode.Code("qy"),
                           rotation=pycode.Code("R"), phi=self.phi.value(), drho=1.0))
        sc.imp("from pysasfit.cad import viewer")
        sc.add_plot("fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.4), layout='constrained')",
                    "viewer.plot_iq(q, I, a1)",
                    pycode.call("viewer.plot_pattern2d", pycode.Code(f"{self.pqmax.value():.6g}"), pycode.Code("I2"),
                                pycode.Code("a2"), vmin_decades=self.decades.value(),
                                cmap=self.cmap.currentText() or DEFAULT_CMAP))
        return sc.text()

    def copy_python(self):
        """Kept for scripts and older callers: the File menu entry is "Copy Python code" (Ctrl+Shift+C)."""
        self.copy_python_action.trigger()

    # ------------------------------------------------------------------ session
    def state(self):
        return {"file": self.path, "unit": self.unit.currentText(), "factor": self.factor.value(),
                "deflection": self.deflection.value(), "angular": self.angular.value(),
                "repair": self.repair.isChecked(), "phi": self.phi.value(), "q_auto": self.q_auto.isChecked(),
                "qmin": self.qmin.value(), "qmax": self.qmax.value(), "nq": self.nq.value(),
                "max_order": self.max_order.value(), "yscale": self.yscale.currentIndex(),
                "euler": [self.alpha.value(), self.beta.value(), self.gamma.value()],
                "show_rot": self.show_rot.isChecked(), "p_auto": self.p_auto.isChecked(),
                "pqmax": self.pqmax.value(), "pix": self.pix.value(), "decades": self.decades.value(),
                "cmap": self.cmap.currentText(), "dock_state": self.dock_state(),
                "slds": self.P.sld_state() if self.P is not None else {"solvent": self.bodies_panel.solvent.value()},
                "view_mode": self.view_mode.currentData(), "outline": self.outline.isChecked(),
                "overlaps": self._overlap_state(), "slice": self.slice_panel.state(),
                "sld_cmap": self.sld_cmap.currentText()}

    def _overlap_state(self):
        M = self.P
        st = {"engine": self.bodies_panel.engine.currentData(), "artefact": self.bodies_panel.artefact.value()}
        if M is not None and M.overlap_engine:
            st["checked"] = True
            st["include"] = [[list(o.members), o.include] for o in M.overlaps]
        return st

    def apply_state(self, st, load=True):
        def put(widget, key, conv=lambda v: v):
            if key in st:
                try:
                    widget.setValue(conv(st[key]))
                except (TypeError, ValueError):
                    pass
        if st.get("unit") in UNITS:
            self.unit.setCurrentText(st["unit"])
        self.repair.setChecked(bool(st.get("repair", False)))
        for w, k in ((self.factor, "factor"), (self.deflection, "deflection"), (self.angular, "angular"),
                     (self.phi, "phi"), (self.qmin, "qmin"), (self.qmax, "qmax"),
                     (self.pqmax, "pqmax"), (self.decades, "decades")):
            put(w, k, float)
        for w, k in ((self.nq, "nq"), (self.max_order, "max_order"), (self.pix, "pix")):
            put(w, k, int)
        if isinstance(st.get("euler"), list) and len(st["euler"]) == 3:
            for w, v in zip((self.alpha, self.beta, self.gamma), st["euler"]):
                w.setValue(float(v))
        for w, k in ((self.q_auto, "q_auto"), (self.p_auto, "p_auto"), (self.show_rot, "show_rot")):
            if k in st:
                w.setChecked(bool(st[k]))
        if "yscale" in st:
            self.yscale.setCurrentIndex(int(st["yscale"]) % 2)
        if st.get("cmap"):
            from ..core import colormaps
            if self.cmap.findText(st["cmap"]) < 0:
                colormaps.fill_combo(self.cmap, current=st["cmap"], extra=[st["cmap"]])
            else:
                self.cmap.setCurrentText(st["cmap"])
        i = self.view_mode.findData(st.get("view_mode"))
        if i >= 0:
            self.view_mode.setCurrentIndex(i)
        if "outline" in st:
            self.outline.setChecked(bool(st["outline"]))
        if st.get("sld_cmap") and self.sld_cmap.findText(st["sld_cmap"]) >= 0:
            self.sld_cmap.setCurrentText(st["sld_cmap"])
        self.slice_panel.apply_state(st.get("slice"))
        ovs = st.get("overlaps") or {}
        i = self.bodies_panel.engine.findData(ovs.get("engine"))
        if i >= 0:
            self.bodies_panel.engine.setCurrentIndex(i)
        self._pending_overlaps = ovs if ovs.get("checked") else None
        slds = st.get("slds")
        if not isinstance(slds, dict) and "drho" in st:          # session of the version with one contrast
            try:
                slds = {"solvent": 0.0, "all": float(st["drho"])}
            except (TypeError, ValueError):
                slds = None
        if isinstance(slds, dict):
            try:
                self.bodies_panel.solvent.blockSignals(True)
                self.bodies_panel.solvent.setValue(float(slds.get("solvent", 0.0)))
            except (TypeError, ValueError):
                pass
            finally:
                self.bodies_panel.solvent.blockSignals(False)
        if st.get("dock_state"):
            try:
                self._layout_restored = bool(self.restore_dock_state(st["dock_state"]))
            except Exception:  # noqa: BLE001 -- a layout, not worth an error
                pass
        f = st.get("file")
        if load and f and os.path.isfile(f):
            if isinstance(slds, dict) and "all" in slds:
                n = slds["all"]
                self.open_file(f)
                self._legacy_sld = n                              # applied when the file is loaded
            else:
                self.open_file(f, sld_state=slds if isinstance(slds, dict) else None)
        return True

    def save_session(self):
        try:
            p = _session_path()
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w", encoding="utf-8") as fh:
                json.dump(self.state(), fh, indent=1)
        except (OSError, TypeError, ValueError):
            pass

    def restore_session(self):
        try:
            with open(_session_path(), encoding="utf-8") as fh:
                st = json.load(fh)
            return self.apply_state(st)
        except Exception:  # noqa: BLE001 -- a broken session must not stop the tool
            return False

    def forget_session(self):
        try:
            os.remove(_session_path())
        except OSError:
            pass

    def shutdown(self):
        for job in list(self._threads):
            job.cancel()
            job.wait(15000)
        self.save_session()

    def closeEvent(self, event):
        self.shutdown()
        super().closeEvent(event)


def main(argv=None):
    argv = sys.argv if argv is None else argv
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(argv)
    try:
        from ..core.tabstyle import apply_tab_style
        apply_tab_style(app)
    except Exception:  # noqa: BLE001
        pass
    app.setWindowIcon(tool_icon("pyCADsas"))
    w = MainWindow()
    w.show()
    if len(argv) > 1 and os.path.isfile(argv[1]):
        w.open_file(argv[1])
    else:
        w.restore_session()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
