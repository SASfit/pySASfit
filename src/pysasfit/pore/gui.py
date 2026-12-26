"""pyPOREsas window: porosity from the scattering invariant and from contrast variation.

    pysasfit-pore [series.pores | data files ...]
    python -m pysasfit.pore.gui [series.pores | data files ...]

Also the "pyPOREsas" tab of the pySASfit launcher. Panels (View menu; each can be moved, stacked or detached)::

    Curves       data files with the SLD (or D2O content) of the pore filling and the background treatment
    Analysis     model, matrix SLD, q range, Porod window, scale error, wavelength and thickness; Calculate
    I(q)         curves with their Porod law and background
    Contrast     mean square SLD fluctuation of every curve against the solvent SLD, with the fitted parabola
    Partials     S(q) of the open and closed pores; without closed pores the curves divided by their contrast
    Texture      two-dimensional patterns of oriented pores: axis, components, S(q) along and across the axis
    SESANS       files with the largest angles on the detector, data with the fit, comparison of the wavelengths
    Sample shape the body in the beam and its effect on SESANS
    3D model     representative pore structure (the 3D panel of pySASmorph)
    Pore analysis  mercury intrusion, pore size distribution and tortuosity of the 3D model (the first two
                 need PoreSpy)
    Results      porosities with their error budget, warnings
    Log

q in 1/nm, I in 1/cm, SLD in 1e10 cm^-2.
"""
from __future__ import annotations

import json
import os
import sys
import threading
import traceback

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from ..core import settings as prefs  # noqa: E402
from ..core.docking import DockMixin, adapt_fonts, plot_panel  # noqa: E402
from ..resources import tool_icon  # noqa: E402
from . import series as S  # noqa: E402
from .core import D2O_SLD, H2O_SLD, MODELS, Curve, Options, analyse, d2o_sld  # noqa: E402
from .msas import NORMS  # noqa: E402
from .sesans import Sesans, SesansSet  # noqa: E402
from .texture import TEXTURES  # noqa: E402

__all__ = ["MainWindow", "main"]

Dock = QtCore.Qt.DockWidgetArea
Checked, Unchecked = QtCore.Qt.CheckState.Checked, QtCore.Qt.CheckState.Unchecked
COLS = ["use", "curve", "SLD filling", "% D₂O", "background", "points"]
WINE, GOLD, INK, STEEL = "#7B2041", "#D9A520", "0.25", "#2F7FA8"
NO_MODEL = "There is no 3D model: see the panels Analysis and 3D model."


def _num(text, default=None):
    try:
        return float(str(text).replace(",", ".").strip())
    except ValueError:
        return default


class _Signals(QtCore.QObject):
    built = QtCore.Signal(object, object)
    analysed = QtCore.Signal(object, object)
    step = QtCore.Signal(str)


class MainWindow(DockMixin, QtWidgets.QMainWindow):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("pyPOREsas – porosity from the invariant and contrast variation")
        self.setWindowIcon(tool_icon("pyPOREsas"))
        self.curves = []
        self.result = None
        self.structure = None
        self._busy = False
        self._signals = _Signals()
        self._signals.built.connect(self._on_built)
        self._signals.analysed.connect(self._on_analysed)
        self._signals.step.connect(lambda t: self.pore_text.setPlainText(t))
        self.pores = None
        self._pores_busy = False
        self._then_pores = False                              # analyse the pores when the 3D model is ready
        self._build_menus()
        self._build_curves()
        self._build_options()
        self.iq_canvas, self.iq_panel = self._plot()
        self.contrast_canvas, self.contrast_panel = self._plot()
        self.partial_canvas, self.partial_panel = self._plot()
        self.texture_canvas, self.texture_panel = self._plot()
        self._build_3d()
        self._build_pore_analysis()
        from .shape_panel import ShapePanel
        self.shape_panel = ShapePanel(self._plot, self._show, self._mean_sld, self._scattering_for_plan,
                                      lambda: next((c.sesans for c in self.curves if c.use and c.sesans is not None), None))
        self.shape_panel.changed.connect(self._shape_changed)
        from .sesans_panel import SesansPanel
        self.sesans_panel = SesansPanel(self._plot, self._show, lambda: self.curves, lambda: self.result, self.on_add_sesans)
        self.sesans_panel.changed.connect(self._sesans_changed)
        mono = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont)
        self.results = QtWidgets.QPlainTextEdit()
        self.log_view = QtWidgets.QPlainTextEdit()
        for w in (self.results, self.log_view, self.pore_text):
            w.setReadOnly(True)
            w.setFont(mono)
            w.setLineWrapMode(QtWidgets.QPlainTextEdit.LineWrapMode.NoWrap)
        self.pore_text.setLineWrapMode(QtWidgets.QPlainTextEdit.LineWrapMode.WidgetWidth)
        L, R = Dock.LeftDockWidgetArea, Dock.RightDockWidgetArea
        self._add_dock("curves", "Curves", self.curve_widget, L)
        self._add_dock("analysis", "Analysis", self.option_widget, L)
        self._add_dock("results", "Results", self.results, L)
        self._add_dock("log", "Log", self.log_view, L)
        self._add_dock("iq", "I(q)", self.iq_panel, R)
        self._add_dock("contrast", "Contrast", self.contrast_panel, R)
        self._add_dock("partials", "Partials", self.partial_panel, R)
        self._add_dock("texture", "Texture", self.texture_panel, R)
        self._add_dock("pores", "Pore analysis", self.pore_widget, R)
        self._add_dock("sesans", "SESANS", self.sesans_panel, R)
        self._add_dock("shape", "Sample shape", self.shape_panel, R)
        self._add_dock("view3d", "3D model", self.model_widget, R)
        d, H, V = self.docks, QtCore.Qt.Orientation.Horizontal, QtCore.Qt.Orientation.Vertical
        self.splitDockWidget(d["curves"], d["iq"], H)
        self.splitDockWidget(d["curves"], d["analysis"], V)
        self.splitDockWidget(d["analysis"], d["results"], V)
        self.tabifyDockWidget(d["results"], d["log"])
        self.splitDockWidget(d["iq"], d["view3d"], V)
        self.splitDockWidget(d["iq"], d["contrast"], H)
        self.tabifyDockWidget(d["view3d"], d["partials"])
        self.tabifyDockWidget(d["view3d"], d["texture"])
        self.tabifyDockWidget(d["view3d"], d["pores"])
        self.tabifyDockWidget(d["view3d"], d["sesans"])
        self.tabifyDockWidget(d["view3d"], d["shape"])
        d["results"].raise_()
        d["view3d"].raise_()
        self._finish_docks()
        self.resize(1450, 900)
        self._sized = False
        self.hide_stray_tab_bars()
        self.set_options(Options(scale_error=float(prefs.get("pore.scale_error")),
                                 porod_start=float(prefs.get("pore.porod_start")),
                                 ms_warning=float(prefs.get("pore.ms_warning"))))
        self._show_empty()

    def _plot(self):
        c = FigureCanvasQTAgg(Figure(figsize=(5, 4), layout="constrained"))
        return c, plot_panel(c, self)

    def showEvent(self, event):
        super().showEvent(event)
        if not self._sized:
            self._sized = True
            QtCore.QTimer.singleShot(0, self._initial_sizes)

    def _initial_sizes(self):
        if getattr(self, "_session_layout", False):
            return
        w, h, d = max(self.width(), 900), max(self.height(), 600), self.docks
        H, V = QtCore.Qt.Orientation.Horizontal, QtCore.Qt.Orientation.Vertical
        self.resizeDocks([d["curves"], d["iq"], d["contrast"]], [int(0.36 * w), int(0.32 * w), int(0.32 * w)], H)
        self.resizeDocks([d["curves"], d["analysis"], d["results"]], [int(0.20 * h), int(0.46 * h), int(0.34 * h)], V)
        self.resizeDocks([d["iq"], d["view3d"]], [int(0.48 * h), int(0.52 * h)], V)
        self._start_layout = self.saveState()

    # ------------------------------------------------------------------ construction
    def _build_menus(self):
        from ..core import pycode
        from ..core.settings_dialog import add_preferences_menu

        m = self.menuBar().addMenu("&File")
        a = m.addAction("&Add curves…", self.on_add)
        a.setShortcut(QtGui.QKeySequence("Ctrl+L"))
        m.addAction("Add 2D patterns (oriented pores)…", self.on_add_2d)
        m.addAction("Add SESANS data to the selected curve…", lambda: self.on_add_sesans())
        m.addAction("Remove SESANS data of the selected curve", self.remove_sesans)
        m.addSeparator()
        m.addAction("Open series…", self.on_open_series)
        m.addAction("Save series…", self.on_save_series)
        ex = m.addMenu("Examples")
        ex.addAction("Porous glass CPG20: air and D₂O (measured)", lambda: self.load_example("CPG20"))
        ex.addAction("Seven H₂O/D₂O contrasts with closed pores (simulated)", lambda: self.load_example("simulated"))
        ex.addAction("Multiple scattering: air and D₂O (simulated)", lambda: self.load_example("multiple"))
        ex.addAction("Coarse pores with SESANS data (simulated)", lambda: self.load_example("sesans"))
        ex.addAction("Coarse pores, time-of-flight SESANS in three settings (simulated)", lambda: self.load_example("tof"))
        ex.addAction("Coarse pores, SESANS on a cylinder (simulated)", lambda: self.load_example("cylinder"))
        ex.addAction("Oriented pores: 2D patterns, five contrasts (simulated)", lambda: self.load_example("texture"))
        ex.addAction("Oriented coarse pores: multiple scattering, SESANS in four directions (simulated)",
                     lambda: self.load_example("texture_sesans"))
        m.addSeparator()
        m.addAction("Export results…", self.on_export_results)
        m.addAction("Export 3D structure (VTK, TIFF, npy)…", self.on_export_structure)
        m.addAction("Export pore analysis…", self.on_export_pores)
        pycode.install(self, self.python_code, menu=m)
        add_preferences_menu(self, "pore")
        self.menuBar().addMenu("&View")

    def _build_curves(self):
        w = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(w)
        lay.setContentsMargins(4, 4, 4, 4)
        self.table = QtWidgets.QTableWidget(0, len(COLS))
        self.table.setHorizontalHeaderLabels(COLS)
        for i, tip in enumerate(("use this curve", "name", "SLD of the pore filling in 1e10 cm⁻² (air: 0)",
                                 "volume fraction of D₂O of a water mixture; sets the SLD "
                                 f"({H2O_SLD} … {D2O_SLD})",
                                 "fit: flat background fitted together with the Porod law; a number (1/cm) is "
                                 "subtracted; 0 for curves without background", "points and q range")):
            self.table.horizontalHeaderItem(i).setToolTip(tip)
        self.table.verticalHeader().setVisible(False)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.itemChanged.connect(self._cell_changed)
        lay.addWidget(self.table, 1)
        from ..core.flowlayout import FlowLayout
        row = FlowLayout()
        b = QtWidgets.QPushButton("Add…")
        b.setToolTip("Add data files: columns q, I [, dI] (Ctrl+L)")
        b.clicked.connect(self.on_add)
        row.addWidget(b)
        b = QtWidgets.QPushButton("2D…")
        b.setToolTip("Add two-dimensional patterns of an oriented sample: NXcanSAS (.h5), .npz or text q_x q_y I [dI]")
        b.clicked.connect(self.on_add_2d)
        row.addWidget(b)
        b = QtWidgets.QPushButton("SESANS…")
        b.setToolTip("SESANS data (.ses) of the same sample and filling for the selected curve: the part of the invariant "
                     "below its first point, and τ")
        b.clicked.connect(lambda: self.on_add_sesans())
        row.addWidget(b)
        b = QtWidgets.QPushButton("Remove")
        b.clicked.connect(self.remove_selected)
        row.addWidget(b)
        row.addWidget(QtWidgets.QLabel("q in the files"))
        self.unit = QtWidgets.QComboBox()
        self.unit.addItem("1/nm", 1.0)
        self.unit.addItem("1/Å", 10.0)
        self.unit.setToolTip("unit of q in files that are added")
        row.addWidget(self.unit)
        lay.addLayout(row)
        self.curve_widget = w

    def _build_options(self):
        w = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(w)
        lay.setContentsMargins(4, 4, 4, 4)
        f = QtWidgets.QFormLayout()
        self.model = QtWidgets.QComboBox()
        for k, t in MODELS.items():
            self.model.addItem(t, k)
        self.model.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.model.setMinimumContentsLength(18)
        self.model.currentIndexChanged.connect(self._model_changed)
        f.addRow("model", self.model)

        def edit(tip, width=80):
            e = QtWidgets.QLineEdit()
            e.setMaximumWidth(width)
            e.setToolTip(tip)
            return e

        def line(*ws):
            h = QtWidgets.QHBoxLayout()
            for x in ws:
                h.addWidget(QtWidgets.QLabel(x) if isinstance(x, str) else x)
            h.addStretch(1)
            return h

        self.e_rho = edit("SLD of the solid in 1e10 cm⁻² (amorphous SiO₂ of 2.2 g/cm³: 3.47). Used as it is by the model "
                          "with a known matrix; with two contrasts it only has to be roughly right (which side of the "
                          "solvents the matrix is on)")
        f.addRow("SLD of the solid", line(self.e_rho, "10¹⁰ cm⁻²"))
        self.branch = QtWidgets.QComboBox()
        self.branch.addItem("solid > 50 % (φ < 0.5)", True)
        self.branch.addItem("open pores > 50 % (φ > 0.5)", False)
        self.branch.setToolTip("φ and 1 − φ give the same invariant: the scattering cannot decide")
        f.addRow("majority", self.branch)
        self.e_qmin, self.e_qmax = edit("empty: all points"), edit("empty: all points")
        f.addRow("q range", line(self.e_qmin, "…", self.e_qmax, "1/nm"))
        self.e_porod = edit("The Porod law K/q⁴ (+ background) is fitted above this q. Empty: a fixed fraction of the "
                            "largest q of each curve (Preferences)")
        self.scan = QtWidgets.QCheckBox("vary it for the error")
        self.scan.setToolTip("Repeats the analysis with the window starting at 0.7 to 1.4 times this q; the largest "
                             "change is the systematic error 'Porod'")
        f.addRow("Porod law from q =", line(self.e_porod, "1/nm", self.scan))
        self.e_scale = edit("Relative error of the absolute scale (calibration, thickness), common to all curves", 60)
        f.addRow("scale error", line(self.e_scale, "%"))
        self.e_lam = edit("for the estimate and the correction of multiple scattering", 60)
        self.e_thick = edit("sample thickness, for the estimate and the correction of multiple scattering", 60)
        f.addRow("wavelength, thickness", line(self.e_lam, "nm,", self.e_thick, "mm"))
        self.ms = QtWidgets.QCheckBox("correct")
        self.ms.setToolTip("Calculates the single scattering from every curve or 2D pattern before the invariant")
        self.ms_norm = QtWidgets.QComboBox()
        self.ms_norm.addItem("divided by T (direct beam)", "transmission")
        self.ms_norm.addItem("per neutron not absorbed", "incident")
        self.ms_norm.setToolTip("How the absolute scale of the data was made. Transmission: divided by the measured transmission "
                                "of the direct beam, which already contains the neutrons lost by small-angle scattering (usual "
                                "in SANS). Per neutron not absorbed: normalised to all neutrons that are not absorbed. The two "
                                "change the porosity in opposite directions; Results shows both")
        self._narrow(self.ms_norm)
        f.addRow("multiple scattering", line(self.ms, self.ms_norm))
        self.texture = QtWidgets.QComboBox()
        for k, t in TEXTURES.items():
            self.texture.addItem(t, k)
        self.texture.setToolTip("Only for 2D patterns. The symmetry axis lies in the detector plane; long pores scatter across, "
                                "flat pores along their axis. The pattern alone cannot tell which it is")
        self._narrow(self.texture)
        self.texture.currentIndexChanged.connect(self._model_changed)
        self.e_axis = edit("angle of the axis from q_x towards q_y", 50)
        f.addRow("oriented pores", line(self.texture, self.e_axis, "°"))
        lay.addLayout(f)
        from ..core import pycode
        from ..core.flowlayout import FlowLayout
        row = FlowLayout()
        self.calc_button = QtWidgets.QPushButton("Calculate")
        self.calc_button.setShortcut(QtGui.QKeySequence("Ctrl+R"))
        self.calc_button.setToolTip("Invariants and porosity (Ctrl+R)")
        self.calc_button.clicked.connect(lambda: self.calculate())
        row.addWidget(self.calc_button)
        row.addWidget(pycode.button(self.python_code, self))
        lay.addLayout(row)
        self.status = QtWidgets.QLabel("")
        self.status.setWordWrap(True)
        lay.addWidget(self.status)
        lay.addStretch(1)
        self.option_widget = w

    @staticmethod
    def _narrow(box):
        box.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        box.setMinimumContentsLength(22)

    def _build_3d(self):
        from ..core.flowlayout import FlowLayout
        from ..morph.view3d_gl import MorphGLView

        w = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        row = FlowLayout()
        self.build_button = QtWidgets.QPushButton("Build 3D model")
        self.build_button.clicked.connect(lambda: self.build())
        row.addWidget(self.build_button)
        self.n_box = QtWidgets.QComboBox()
        for n in (64, 96, 128, 192, 256):
            self.n_box.addItem(f"{n}³ voxels", n)
        self.n_box.setCurrentIndex(max(0, self.n_box.findData(int(prefs.get("pore.voxels")))))
        row.addWidget(self.n_box)
        self.seed = QtWidgets.QSpinBox()
        self.seed.setRange(1, 999999)
        self.seed.setPrefix("realisation ")
        row.addWidget(self.seed)
        self.e_phi3d = QtWidgets.QLineEdit()
        self.e_phi3d.setMaximumWidth(90)
        self.e_phi3d.setPlaceholderText("φ fitted")
        self.e_phi3d.setToolTip("Open porosity of the 3D model. Empty: the fitted one; a number, e.g. from mercury "
                                "intrusion, is used instead (the scattering fixes the shape of the structure factor)")
        row.addWidget(self.e_phi3d)
        self.one_field = QtWidgets.QCheckBox("one field")
        self.one_field.setToolTip("Open and closed pores from two cuts of one Gaussian field (as pySASmorph). Off: closed "
                                  "pores from their own field, usually closer to the data")
        row.addWidget(self.one_field)
        lay.addLayout(row)
        self.view3d = MorphGLView()
        lay.addWidget(self.view3d, 1)
        self.model_text = QtWidgets.QLabel("")
        self.model_text.setWordWrap(True)
        lay.addWidget(self.model_text)
        self.model_widget = w

    def _build_pore_analysis(self):
        from ..core.flowlayout import FlowLayout
        from .analysis import INSTALL, porespy_version

        w = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        row = FlowLayout()
        self.pore_button = QtWidgets.QPushButton("Analyse pores")
        self.pore_button.setToolTip("Mercury intrusion, pore size distribution and tortuosity of the open pores of the 3D model "
                                    "(built first if necessary)")
        self.pore_button.clicked.connect(lambda: self.analyse_pores())
        row.addWidget(self.pore_button)
        self.pore_tau = QtWidgets.QCheckBox("tortuosity")
        self.pore_tau.setChecked(True)
        self.pore_tau.setToolTip("Diffusion through the voxels along x, y and z: a few seconds for 128³, half a minute for "
                                 "256³ voxels. Calculated without PoreSpy")
        row.addWidget(self.pore_tau)
        self.pore_voxels = QtWidgets.QComboBox()
        self.pore_voxels.addItem("fine voxels", None)
        self.pore_voxels.addItem("voxels of the 3D model", 1)
        self.pore_voxels.setToolTip("Throats are only a few voxels wide. Fine: the voxels are divided, along the surface of "
                                    "the same structure, as far as the largest box of the Preferences allows (256³: about a "
                                    "minute)")
        row.addWidget(self.pore_voxels)
        row.addWidget(QtWidgets.QLabel("measured diameter"))
        self.e_hg = QtWidgets.QLineEdit()
        self.e_hg.setMaximumWidth(60)
        self.e_hg.setToolTip("Median pore diameter from mercury intrusion in nm, drawn for comparison")
        self.e_hg.editingFinished.connect(self.draw_pores)
        row.addWidget(self.e_hg)
        row.addWidget(QtWidgets.QLabel("nm"))
        lay.addLayout(row)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        self.pore_canvas, panel = self._plot()
        split.addWidget(panel)
        self.pore_text = QtWidgets.QPlainTextEdit()
        split.addWidget(self.pore_text)
        split.setSizes([600, 400])
        # with the wrapping row of controls the scroll area would otherwise take the preferred height of the plot
        split.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Ignored)
        split.setMinimumHeight(140)
        lay.addWidget(split, 1)
        self.pore_text.setPlainText("Build the 3D model, then press Analyse pores." if porespy_version() else
                                    INSTALL + "\n\nThen restart pySASfit. Without PoreSpy only the tortuosity is calculated.")
        self.pore_widget = w

    # ------------------------------------------------------------------ curves
    def add_curve(self, c):
        self.curves.append(c)
        self._fill_table()
        self._stale()

    def _fill_table(self):
        t = self.table
        t.blockSignals(True)
        t.setRowCount(len(self.curves))
        for r, c in enumerate(self.curves):
            it = QtWidgets.QTableWidgetItem("")
            it.setFlags(QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsEnabled
                        | QtCore.Qt.ItemFlag.ItemIsSelectable)
            it.setCheckState(Checked if c.use else Unchecked)
            t.setItem(r, 0, it)
            f = (c.rho - H2O_SLD) / (D2O_SLD - H2O_SLD)
            water = -1e-6 <= f <= 1 + 1e-6 and abs(c.rho) > 1e-9
            texts = [c.name, f"{c.rho:.4g}", f"{100 * f:.4g}" if water else "", "fit" if c.background is None else
                     f"{c.background:.6g}", (f"2D, {c.pattern.I.size} pixels" if c.pattern is not None else
                                              f"{c.q.size} points") + f", {c.q.min():.3g} … {c.q.max():.3g} 1/nm"
                     + (f" + SESANS {c.sesans.delta[0]:.3g} … {c.sesans.delta[-1]:.3g} nm" if c.sesans else "")
                     + (f", {len(c.sesans.parts)} files" if isinstance(c.sesans, Sesans) and c.sesans.parts else "")
                     + (" at " + ", ".join(f"{a:g}°" for a in c.sesans.directions()) if isinstance(c.sesans, SesansSet) else "")]
            for i, s in enumerate(texts, start=1):
                it = QtWidgets.QTableWidgetItem(s)
                if i == 5:
                    it.setFlags(it.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                if i == 1 and c.path:
                    it.setToolTip(c.path)
                t.setItem(r, i, it)
        t.blockSignals(False)

    def _cell_changed(self, item):
        c, col = self.curves[item.row()], item.column()
        if col == 0:
            c.use = item.checkState() == Checked
        elif col == 1:
            c.name = item.text()
        elif col in (2, 3):
            v = _num(item.text())
            if v is not None:
                c.rho = v if col == 2 else float(d2o_sld(v / 100))
        elif col == 4:
            c.background = _num(item.text())                  # "fit", empty or any text: fitted
        self._fill_table()
        self._stale()

    def on_add(self):
        paths, _ = QtWidgets.QFileDialog.getOpenFileNames(self, "Add curves (q, I [, dI])", "",
                                                          "Data (*.dat *.txt *.csv *.xy *.asc);;All files (*)")
        for p in paths:
            self.load_file(p)

    def load_file(self, path, rho=None):
        """Add a data file. Without ``rho`` the SLD is guessed from the name (air/dry/empty, D2O, H2O, 60D2O)."""
        if str(path).lower().endswith(".pores"):
            return self.open_series(path)
        guess, why = _guess_sld(os.path.basename(str(path))) if rho is None else (rho, "")
        try:
            c = Curve.load(path, guess, q_scale=self.unit.currentData())
        except Exception as exc:  # noqa: BLE001
            QtWidgets.QMessageBox.critical(self, "Add curve", f"{path}:\n{exc}")
            return False
        self.log(f"curve {path}, SLD {guess:.4g} {why}".rstrip())
        self.add_curve(c)
        return True

    def on_add_2d(self):
        paths, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Add 2D patterns", "", "2D data (*.h5 *.hdf5 *.hdf *.nxs *.npz *.dat *.txt);;All files (*)")
        for p in paths:
            self.load_pattern(p)

    def load_pattern(self, path, rho=None):
        """Add a two-dimensional pattern (q from the units of an NXcanSAS file, otherwise as set below the table)."""
        guess, why = _guess_sld(os.path.basename(str(path))) if rho is None else (rho, "")
        nx = str(path).lower().endswith((".h5", ".hdf5", ".hdf", ".nxs"))
        try:
            c = Curve.load_2d(path, guess, q_scale=None if nx else self.unit.currentData())
        except Exception as exc:  # noqa: BLE001
            QtWidgets.QMessageBox.critical(self, "Add 2D pattern", f"{path}:\n{exc}")
            return False
        self.log(f"2D pattern {path}, SLD {guess:.4g} {why}".rstrip())
        self.add_curve(c)
        return True

    def _selected_curve(self):
        rows = {i.row() for i in self.table.selectedIndexes()}
        if len(rows) == 1:
            return self.curves[rows.pop()]
        return self.curves[0] if len(self.curves) == 1 else None

    def on_add_sesans(self, curve=None):
        c = curve or self._selected_curve()
        if c is None:
            QtWidgets.QMessageBox.information(self, "SESANS", "Select the curve (one row of the table) that was measured on "
                                              "the same sample with the same filling.")
            return
        paths, _ = QtWidgets.QFileDialog.getOpenFileNames(self, f"SESANS data for {c.name}", "",
                                                          "SESANS (*.ses *.sesans *.dat *.txt);;All files (*)")
        if not paths:
            return
        from .sesans_panel import SesansDialog
        dlg = SesansDialog(self, paths[0], "nm", len(paths) - 1)
        if dlg.exec() != QtWidgets.QDialog.DialogCode.Accepted:
            return
        angle = None
        if c.pattern is not None:
            angle, ok = QtWidgets.QInputDialog.getDouble(
                self, "SESANS of an oriented sample", "Direction of the spin-echo length in the frame of the 2D pattern,\n"
                "from q_x towards q_y (degrees). Files of every direction are needed,\nat least two, better 0, 30, 60 and 90° "
                "to the axis of the pores.", 0.0, -360.0, 360.0, 1)
            if not ok:
                return
        for p in paths:
            if not self.attach_sesans(c, p, angle, **{k: v for k, v in dlg.options().items() if v is not None}):
                break

    def attach_sesans(self, curve, path, angle=None, **options):
        """Add a SESANS file to those of ``curve`` (a file that is there already is read again); ``options``: units, thickness and
        largest angles that replace those of the file. For a pattern of oriented pores with the direction ``angle`` [deg] of its
        spin-echo length."""
        from .sesans_panel import assemble, files
        try:
            new = Sesans.load(path, angle=angle, **options)
            curve.sesans = assemble([s for s in files(curve.sesans) if s.path != new.path] + [new], curve.pattern is not None)
        except Exception as exc:  # noqa: BLE001
            QtWidgets.QMessageBox.critical(self, "SESANS", f"{path}:\n{exc}")
            return False
        self.log(f"SESANS {path} for {curve.name}, detector {new.detector_text()}"
                 + ("" if angle is None else f", direction {angle:g}°"))
        self._sesans_changed()
        return True

    def _sesans_changed(self):
        self._fill_table()
        self._stale()

    def remove_sesans(self):
        c = self._selected_curve()
        if c is not None and c.sesans is not None:
            c.sesans = None
            self._sesans_changed()

    def remove_selected(self):
        rows = {i.row() for i in self.table.selectedIndexes()}
        if rows:
            self.curves = [c for r, c in enumerate(self.curves) if r not in rows]
            self._fill_table()
            self._stale()

    # ------------------------------------------------------------------ series
    def on_open_series(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open series", "", "pyPOREsas series (*.pores);;All files (*)")
        if path:
            self.open_series(path)

    def open_series(self, path):
        try:
            curves, options = S.load_series(path)
        except Exception as exc:  # noqa: BLE001
            QtWidgets.QMessageBox.critical(self, "Open series", f"{path}:\n{exc}")
            return False
        self.set_series(curves, options)
        self.log(f"series {path}: {len(curves)} curves")
        return True

    def set_series(self, curves, options=None):
        self.curves = list(curves)
        if options is not None:
            self.set_options(options)
        self._fill_table()
        self._stale()
        self.draw_curves()

    def on_save_series(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save series", "series.pores", "pyPOREsas series (*.pores)")
        if path:
            S.save_series(path, self.curves, self.options())
            self.log(f"written: {path}")

    def load_example(self, name):
        if name == "simulated":
            self.set_series(S.simulated_series(), Options(scale_error=0.02))
            self.log("simulated series: open porosity 0.30, closed porosity 0.05, SLD of the solid 3.47")
            return True
        made = {"multiple": (S.simulated_multiple_scattering, "open porosity 0.35, multiple scattering τ = 0.6 (air), 0.4 (D2O)"),
                "sesans": (S.simulated_coarse_pores, "open porosity 0.30, correlation length 400 nm, SESANS data"),
                "tof": (S.simulated_time_of_flight, "open porosity 0.30, correlation length 100 nm, SESANS with 0.25 to 1 nm in "
                        "three overlapping settings on a detector of ±4.8 × ±6.3 mrad"),
                "cylinder": (S.simulated_cylinder, "as before, but SESANS measured on a cylinder of 1 mm and reduced as a flat "
                             "plate of 1 mm"),
                "texture_sesans": (S.simulated_texture_sesans, "open porosity 0.30 (stretched × 3), τ = 1, "
                                   "SESANS at 0, 30, 60 and 90° to the axis"),
                "texture": (S.simulated_texture, "open porosity 0.30 (stretched × 3 along the axis at 30°), closed 0.05 (round)")}
        if name in made:
            f, text = made[name]
            curves, o = f()
            o.scale_error = 0.02
            self.set_series(curves, o)
            self.log("simulated series: " + text + ", SLD of the solid 3.47")
            return True
        p = S.example_path()
        if p is None:
            QtWidgets.QMessageBox.information(self, "Example", "The example data are in the source checkout only: "
                                              "examples/pores")
            return False
        return self.open_series(p)

    # ------------------------------------------------------------------ options
    def options(self):
        q = lambda e: _num(e.text()) or None  # noqa: E731
        d = Options()
        return Options(model=self.model.currentData(), rho_solid=_num(self.e_rho.text(), d.rho_solid),
                       solid_majority=bool(self.branch.currentData()), q_min=q(self.e_qmin), q_max=q(self.e_qmax),
                       q_porod=q(self.e_porod), porod_start=self._porod_start, scan=self.scan.isChecked(),
                       scale_error=(_num(self.e_scale.text(), 0.0) or 0.0) / 100,
                       wavelength=_num(self.e_lam.text(), d.wavelength),
                       thickness=_num(self.e_thick.text(), 10 * d.thickness) / 10, ms_warning=self._ms_warning,
                       ms_correct=self.ms.isChecked(), ms_norm=self.ms_norm.currentData(), ms_low=self._ms_low,
                       texture=self.texture.currentData(), axis_deg=_num(self.e_axis.text(), 0.0), lmax=self._lmax,
                       shape=self.shape_panel.option(), detector=self.sesans_panel.use.isChecked())

    def set_options(self, o):
        t = lambda v: "" if v is None else f"{v:.6g}"  # noqa: E731
        self._porod_start, self._ms_warning, self._lmax = o.porod_start, o.ms_warning, o.lmax
        self._ms_low = o.ms_low
        self.ms.setChecked(o.ms_correct)
        self.ms_norm.setCurrentIndex(max(0, self.ms_norm.findData(o.ms_norm)))
        self.texture.setCurrentIndex(max(0, self.texture.findData(o.texture)))
        self.model.setCurrentIndex(max(0, self.model.findData(o.model)))
        self.branch.setCurrentIndex(0 if o.solid_majority else 1)
        self.scan.setChecked(o.scan)
        for e, v in ((self.e_rho, o.rho_solid), (self.e_qmin, o.q_min), (self.e_qmax, o.q_max), (self.e_porod, o.q_porod),
                     (self.e_scale, 100 * o.scale_error), (self.e_lam, o.wavelength), (self.e_thick, 10 * o.thickness),
                     (self.e_axis, o.axis_deg)):
            e.setText(t(v))
        self.shape_panel.set_option(o.shape)
        self.sesans_panel.use.setChecked(o.detector)
        self.e_porod.setPlaceholderText(f"{o.porod_start:g}·q_max")
        self._model_changed()

    def _model_changed(self, *_):
        self.e_rho.setEnabled(self.model.currentData() != "closed")
        self.e_axis.setEnabled(self.texture.currentData() == "angle")

    def _mean_sld(self):
        """Mean SLD of the sample for the plots of the sample shape: from the result, or the solid without pores."""
        r = self.result
        if r is None:
            return _num(self.e_rho.text(), Options().rho_solid)
        return (1 - r.phi_open - max(r.phi_closed, 0)) * r.rho_solid + r.phi_open * r.curves[0].rho

    def _scattering_for_plan(self):
        """(scattering events per neutron and mm at a wavelength of 1 nm, correlation length [nm] or None) of the first curve of the
        result."""
        r = self.result
        if r is None:
            return None
        o, s = r.options, r.curves[0].sesans
        d = r.sesans[0] if r.sesans else None
        size = None
        if d:                                                  # exponential correlation: half of the plateau at 1.257 times the length
            s = next(iter(s.directions().values())) if isinstance(s, SesansSet) else s
            y = -s.projection.fit / s.plateau()[0]
            size = float(np.interp(0.5, y, s.delta)) / 1.257 if y[0] < 0.5 < y[-1] else None
        return (d["tau"][0] if d else r.tau[0]) / (10 * o.thickness) / o.wavelength**2, size

    def _shape_changed(self):
        self._stale()

    # ------------------------------------------------------------------ calculation
    def _stale(self):
        self.result = None
        self.calc_button.setText("Calculate *")
        self.sesans_panel.refresh()

    def calculate(self):
        """Analyse the curves; returns the :class:`~pysasfit.pore.core.Result` or None."""
        try:
            r = analyse(self.curves, self.options())
        except Exception as exc:  # noqa: BLE001 -- show, don't crash
            self.result = None
            self.status.setText(f"<span style='color:#c8283c'>{exc}</span>")
            self.log(f"analysis failed: {exc}")
            return None
        self.result = r
        self.calc_button.setText("Calculate")
        self.results.setPlainText(r.report())
        e = r.errors
        txt = f"open porosity <b>{r.phi_open:.3f}</b> ± {e['phi_open']['total']:.3f}"
        if r.model == "closed":
            txt += f", closed <b>{r.phi_closed:.3f}</b> ± {e['phi_closed']['total']:.3f}"
        if r.warnings:
            txt += f" <span style='color:#c8283c'>({len(r.warnings)} warning{'s' * (len(r.warnings) > 1)}, see Results)</span>"
        self.status.setText(txt)
        self.log(f"{MODELS[r.model]}: open {r.phi_open:.4f}, closed {r.phi_closed:.4f}, solid {r.rho_solid:.3f}")
        self.draw_curves()
        self.draw_contrast()
        self.draw_partials()
        self.draw_texture()
        self.shape_panel.draw()
        self.sesans_panel.refresh()
        return r

    def build(self, wait=False):
        """Build the 3D model (in a thread; ``wait``: in this one, for scripts and tests)."""
        if self._busy:
            return None
        r = self.result or self.calculate()
        if r is None:
            return None
        kw = self._build_args()
        self._busy = True
        self.build_button.setEnabled(False)
        self.model_text.setText("building …")

        def work():
            from .model3d import build
            try:
                return build(r, **kw), None
            except Exception as exc:  # noqa: BLE001
                return None, (str(exc) or type(exc).__name__) + "\n" + traceback.format_exc()

        if wait:
            self._on_built(*work())
            return self.structure
        threading.Thread(target=lambda: self._signals.built.emit(*work()), daemon=True).start()
        return None

    def _build_args(self):
        kw = {"n": self.n_box.currentData(), "seed": self.seed.value()}
        phi = _num(self.e_phi3d.text())
        if phi is not None:
            kw["phi_open"] = phi
        if self.one_field.isChecked():
            kw["two_fields"] = False
        return kw

    def _on_built(self, st, err):
        self._busy = False
        self.build_button.setEnabled(True)
        then, self._then_pores = self._then_pores, False
        if err:
            self.model_text.setText(f"<span style='color:#c8283c'>{err.splitlines()[0]}</span>")
            self.log("3D model failed: " + err)
            if then:
                self.pore_text.setPlainText(NO_MODEL)
            return
        self.structure = st
        text = st.report()
        first = self.view3d.view is not None and self.view3d.result is None
        self.view3d.set_result(st, "nm")
        if first:                                             # the pores, not the solid around them
            self.view3d.phase.setCurrentIndex(max(0, self.view3d.phase.findText("open pores")))
        self.model_text.setText(text.splitlines()[2])
        self.model_text.setToolTip(text)
        self.log("3D model\n   " + text.replace("\n", "\n   "))
        if self.pores is not None:                            # belongs to the previous model
            self.pores = None
            self.pore_text.setPlainText("New 3D model: press Analyse pores.")
            self.draw_pores()
        self.draw_curves()
        if then:
            self.analyse_pores()

    def analyse_pores(self, wait=False):
        """Mercury intrusion, pore sizes and tortuosity of the 3D model, which is built first if there is none (in a thread;
        ``wait``: in this one)."""
        if self._pores_busy:
            return None
        if self.structure is None and (self._busy or not wait):
            self.build()                                       # goes on in _on_built
            self._then_pores = self._busy
            self.pore_text.setPlainText("building the 3D model …" if self._busy else NO_MODEL)
            return None
        st = self.structure or self.build(wait=True)
        if st is None:
            self.pore_text.setPlainText(NO_MODEL)
            return None
        kw = self._pore_args()
        self._pores_busy = True
        self.pore_button.setEnabled(False)

        def work(step):
            from .analysis import analyse_pores
            try:
                r = analyse_pores(st, progress=step, **kw)
                r.structure = st
                return r, None
            except Exception as exc:  # noqa: BLE001
                return None, (str(exc) or type(exc).__name__) + "\n" + traceback.format_exc()

        if wait:
            self._on_analysed(*work(None))
            return self.pores
        threading.Thread(target=lambda: self._signals.analysed.emit(*work(self._signals.step.emit)), daemon=True).start()
        return None

    def _pore_args(self):
        """Arguments of :func:`pysasfit.pore.analysis.analyse_pores` that differ from its defaults."""
        from .analysis import ANGLE, GAMMA

        kw = {} if self.pore_tau.isChecked() else {"tau": False}
        if self.pore_voxels.currentData():
            kw["finer"] = 1
        elif int(prefs.get("pore.fine_voxels")) != 256:
            kw["largest"] = int(prefs.get("pore.fine_voxels"))
        for k, default in (("gamma", GAMMA), ("angle", ANGLE)):
            v = float(prefs.get("pore.hg_" + k))
            if v != default:
                kw[k] = v
        return kw

    def _on_analysed(self, res, err):
        self._pores_busy = False
        self.pore_button.setEnabled(True)
        self.pores = res
        if err:
            self.pore_text.setPlainText(err.splitlines()[0])
            self.log("pore analysis failed: " + err)
            self.draw_pores()
            return
        old = getattr(res, "structure", None) is not self.structure
        self.pore_text.setPlainText(("! The 3D model has changed since this analysis.\n" if old else "") + res.report())
        self.log("pore analysis\n   " + res.report().replace("\n", "\n   "))
        self.draw_pores()

    # ------------------------------------------------------------------ plots
    @staticmethod
    def _show(canvas):
        adapt_fonts(canvas.figure)
        canvas.draw_idle()

    def _show_empty(self):
        for c, t in ((self.iq_canvas, "add curves (Curves → Add…, File → Examples)"),
                     (self.contrast_canvas, "press Calculate"), (self.partial_canvas, "press Calculate"),
                     (self.texture_canvas, "for 2D patterns of oriented pores (Curves → 2D…)"),
                     (self.pore_canvas, "press Analyse pores")):
            ax = c.figure.add_subplot(111)
            ax.set_axis_off()
            ax.text(0.5, 0.5, t, ha="center", va="center", color="0.5", transform=ax.transAxes)

    def _colours(self, curves):
        from matplotlib import colormaps
        lo, hi = H2O_SLD, D2O_SLD
        return [colormaps["viridis"](0.9 * np.clip((c.rho - lo) / (hi - lo), 0, 1)) for c in curves]

    def draw_curves(self):
        fig = self.iq_canvas.figure
        fig.clear()
        ax = fig.add_subplot(111)
        r = self.result
        curves = r.curves if r else [c for c in self.curves if c.use]
        for i, (c, col) in enumerate(zip(curves, self._colours(curves))):
            ax.errorbar(c.q, c.I, c.dI, fmt="o", ms=2.5, color=col, elinewidth=0.6, label=f"{c.name} ({c.rho:.3g})", zorder=1)
            if r:
                v = r.invariants[i]
                if r.options.ms_correct:
                    q, y, _s = r.single[i]
                    m = y > 0
                    ax.plot(q[m], y[m], "-", color=col, lw=1.6, zorder=2, label="single scattering" if i == 0 else None)
                if r.sesans[i]:
                    (q, y), e = r.sesans[i]["low"], r.sesans[i]["low_error"]
                    a = np.flatnonzero(~(e < 0.3 * y))         # below the last such point the data do not say anything
                    m = slice(a[-1] + 1 if a.size else 0, None)
                    ax.fill_between(q[m], (y - e)[m], (y + e)[m], color=GOLD, alpha=0.25, lw=0, zorder=1)
                    ax.plot(q[m], y[m], ":", color=GOLD, lw=1.6, zorder=2, label="from SESANS" if i == 0 else None)
                q = np.geomspace(v.q_porod, 1.6 * c.q[-1], 60)
                ax.plot(q, v.porod / q**4 + v.background, "-", color=WINE, lw=1.2, zorder=3,
                        label="Porod law + background" if i == 0 else None)
            st = self.structure
            if r and st is not None and getattr(st, "result", None) is r and i < len(st.model):
                qm, Im = st.model[i]
                ax.plot(qm, Im + r.invariants[i].background, "--", color=INK, lw=1, zorder=2, label="3D model" if i == 0 else None)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("q (1/nm)")
        ax.set_ylabel("I (1/cm)")
        if curves:
            ax.legend(fontsize="x-small" if len(curves) < 5 else "xx-small", loc="lower left", labelspacing=0.3, framealpha=0.6)
        ax.grid(True, alpha=0.25)
        self._show(self.iq_canvas)

    def draw_contrast(self):
        fig = self.contrast_canvas.figure
        fig.clear()
        ax, r = fig.add_subplot(111), self.result
        lo, hi = min(r.rho.min(), 0, r.rho_match) - 0.6, max(r.rho.max(), r.rho_match) + 0.6
        x = np.linspace(lo, hi, 300)
        ax.plot(x, r.parabola(x), "-", color=WINE, lw=1.8, label="fit")
        e = r.options.scale_error * r.variance
        ax.errorbar(r.rho, r.variance, np.hypot(e, r.variance_sigma), fmt="o", color=INK, ms=5, capsize=2,
                    label="curves (with scale error)")
        ax.axvline(r.rho_match, color="0.6", lw=0.8, ls=":")
        if r.model == "closed":
            ax.axhline(r.parabola(r.rho_match), color=GOLD, lw=1.4, ls="--", label="closed pores")
        ax.set_xlim(lo, hi)
        ax.set_ylim(min(0, 1.1 * r.parabola(r.rho_match)), None)
        ax.set_xlabel("SLD of the pore filling ($10^{10}$ cm$^{-2}$)")
        ax.set_ylabel(r"$\langle\Delta\rho^2\rangle$ ($10^{20}$ cm$^{-4}$)")
        t = f"open {r.phi_open:.3f} ± {r.errors['phi_open']['total']:.3f}"
        if r.model == "closed":
            t += f", closed {r.phi_closed:.3f} ± {r.errors['phi_closed']['total']:.3f}"
        ax.set_title(t, fontsize="small")
        ax.legend(fontsize="x-small")
        ax.grid(True, alpha=0.25)
        self._show(self.contrast_canvas)

    def draw_texture(self):
        fig, r = self.texture_canvas.figure, self.result
        fig.clear()
        tx = [(c, c.texture) for c in r.curves if c.texture is not None]
        if not tx:
            ax = fig.add_subplot(111)
            ax.set_axis_off()
            ax.text(0.5, 0.5, "for 2D patterns of oriented pores (Curves → 2D…)", ha="center", va="center", color="0.5",
                    transform=ax.transAxes)
            self._show(self.texture_canvas)
            return
        a1, a2, a3 = fig.subplots(1, 3)
        c = max(tx, key=lambda x: np.max(x[0].I))[0]
        p = c.pattern
        z = np.log10(np.maximum(p.I, 1e-3 * np.max(p.I)) * np.hypot(p.qx, p.qy) ** 2)
        a1.scatter(p.qx, p.qy, c=z, s=2, marker="s", cmap="viridis", linewidths=0, rasterized=True)
        t, qm = np.radians(r.axis), 1.05 * p.q.max()
        a1.plot([-qm * np.cos(t), qm * np.cos(t)], [-qm * np.sin(t), qm * np.sin(t)], "-", color=WINE, lw=1.5)
        a1.set_aspect("equal")
        a1.set_title(f"{c.name}: q² I, axis {r.axis:.1f}°", fontsize="small")
        a1.set_xlabel("$q_x$ (1/nm)")
        a1.set_ylabel("$q_y$ (1/nm)")
        for (c, x), col in zip(tx, self._colours([c for c, _x in tx])):
            v = r.invariants[next(i for i, d in enumerate(r.curves) if d is c)]
            y = x.Il[:, 0] - v.background
            m = y > 3 * c.dI
            if x.ls.size > 1:
                a2.plot(c.q[m], x.Il[m, 1] / y[m], "-", color=col, lw=1, label=c.name)
        a2.axhline(0, color="0.6", lw=0.8)
        a2.set_xscale("log")
        a2.set_xlabel("q (1/nm)")
        a2.set_title("$I_2/I_0$ (0: isotropic)", fontsize="small")
        a2.legend(fontsize="xx-small")
        from .model3d import partials
        try:
            s = partials(r)
        except ValueError:
            s = None
        if s is not None and s.ls is not None:
            for w, col, lab in (("oo", WINE, "open"), ("cc", GOLD, "closed")):
                if getattr(s, w + "_l") is None:
                    continue
                for mu, ls, d in ((1.0, "-", "along"), (0.0, "--", "across")):
                    y = s.direction(w, mu)
                    n = int(np.argmax(y <= 0)) if np.any(y <= 0) else y.size      # beyond: below the resolved orders
                    a3.plot(s.q[:n], y[:n], ls, color=col, lw=1.2, label=f"{lab}, {d} the axis")
            a3.set_xscale("log")
            a3.set_yscale("log")
            a3.legend(fontsize="xx-small")
        a3.set_xlabel("q (1/nm)")
        a3.set_title("S(q) (nm³)", fontsize="small")
        for ax in (a2, a3):
            ax.grid(True, alpha=0.25)
        self._show(self.texture_canvas)

    def draw_pores(self):
        """Mercury curve and pore sizes: volume above a diameter, and the distributions (each divided by its maximum: the
        mercury curve is often a steep step)."""
        fig, p = self.pore_canvas.figure, self.pores
        fig.clear()
        curves = [] if p is None or p.d is None else [
            (s, w, col, f"{name}, median {m:.3g} nm") for s, w, col, name, m in (
                (p.thickness, "thickness", WINE, "pores", p.thickness_median),
                (p.intruded, "intruded", STEEL, "mercury", p.mercury_median)) if np.any(s > 0)]
        if not curves:
            ax = fig.add_subplot(111)
            ax.set_axis_off()
            if p is None:
                ax.text(0.5, 0.5, "press Analyse pores", ha="center", va="center", color="0.5", transform=ax.transAxes)
            self._show(self.pore_canvas)
            return
        a1, a2 = fig.subplots(1, 2, sharex=True)
        for s, w, col, lab in curves:
            a1.step(np.append(1.05 * p.d[0], p.d), 100 * np.append(0, s), where="post", color=col, lw=1.8)
            e, y = p.distribution(w, 1.12)
            a2.stairs(y / y.max(), e, color=col, lw=1.8, label=lab)
            a2.stairs(y / y.max(), e, color=col, alpha=0.12, fill=True)
        hg = _num(self.e_hg.text())
        if hg and hg > 0:
            for ax in (a1, a2):
                ax.axvline(hg, color=INK, lw=1.2, ls="--", label=f"measured, {hg:.3g} nm")
        a1.set_xscale("log")
        lo = min(p._at(p.d, s, 0.98 * s[-1]) for s, _w, _col, _lab in curves)
        a1.set_xlim(0.8 * min(lo, hg or lo), 1.1 * max(p.d[0], hg or 0))
        a1.set_ylim(0, 103)
        a2.set_ylim(0, 1.08)
        a1.set_ylabel("open pores ≥ diameter (%)")
        a2.set_ylabel("dV/dlog d (maximum = 1)")
        fig.legend(*a2.get_legend_handles_labels(), loc="outside lower center", ncol=2, fontsize="x-small", frameon=False)
        minor = lambda digits: lambda v, _p: f"{v:g}" if f"{v:.0e}"[0] in digits else ""  # noqa: E731
        for ax in (a1, a2):
            ax.set_xlabel("diameter (nm)")
            ax.grid(True, which="both", alpha=0.2)
            ax.xaxis.set_major_formatter("{x:g}")
            ax.xaxis.set_minor_formatter(minor("235"))
            ax.tick_params(axis="x", which="both", length=4, pad=3)
        from .analysis import washburn
        top = a1.twiny()
        top.set_xscale("log")
        top.set_xlabel("mercury pressure (MPa)")
        top.xaxis.set_major_formatter("{x:g}")
        top.xaxis.set_minor_formatter(minor("25"))
        follow = lambda ax: top.set_xlim(washburn(np.array(ax.get_xlim()), p.gamma, p.angle))  # noqa: E731
        a1.callbacks.connect("xlim_changed", follow)
        follow(a1)
        top.tick_params(which="both", length=4, pad=3)
        self._show(self.pore_canvas)

    def draw_partials(self):
        from .model3d import partials
        fig = self.partial_canvas.figure
        fig.clear()
        ax, r = fig.add_subplot(111), self.result
        try:
            p = partials(r)
        except ValueError as exc:
            ax.set_axis_off()
            ax.text(0.5, 0.5, str(exc), ha="center", va="center", color="0.5", transform=ax.transAxes, wrap=True)
            self._show(self.partial_canvas)
            return
        if r.model == "closed":
            for y, col, lab in ((p.oo, WINE, "open pores, S_oo"), (p.cc, GOLD, "closed pores, S_cc")):
                m = y > 0
                ax.plot(p.q[m], y[m], ".-", color=col, ms=4, lw=0.8, label=lab)
            ax.set_title("partial structure factors", fontsize="small")
        else:
            for y, n, col in zip(p.ratio, p.names, self._colours(r.curves)):
                ax.plot(p.q, y, "o", ms=3, color=col, label=n)
            ax.plot(p.q, p.oo, "-", color=WINE, lw=1.2, label="weighted mean")
            ax.set_title("(I − B)/contrast²: the same for all curves if only the pores scatter", fontsize="small")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("q (1/nm)")
        ax.set_ylabel("S(q) (nm³)")
        ax.legend(fontsize="x-small")
        ax.grid(True, alpha=0.25)
        self._show(self.partial_canvas)

    # ------------------------------------------------------------------ export and Python code
    def on_export_results(self):
        if self.result is None:
            QtWidgets.QMessageBox.information(self, "Export results", "Press Calculate first.")
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export results", "porosity.txt", "Text (*.txt)")
        if path:
            self.export_results(path)

    def export_results(self, path):
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("pyPOREsas\n\n" + self.result.report() + "\n")
            if self.structure is not None:
                fh.write("\n3D model\n" + self.structure.report() + "\n")
            if self.pores is not None:
                fh.write("\nPore analysis of the 3D model\n" + self.pores.report() + "\n")
        self.log(f"written: {path}")

    def on_export_structure(self):
        if self.structure is None:
            QtWidgets.QMessageBox.information(self, "Export 3D structure", "Build the 3D model first.")
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export 3D structure", "pores.vtk",
                                                        "VTK (*.vtk);;TIFF stack (*.tif);;NumPy (*.npy)")
        if path:
            self.export_structure(path)

    def export_structure(self, path):
        """Labels 0 solid, 1 open pore, 2 closed pore (.vtk for ParaView, .tif, .npy)."""
        from ..morph.export import write_labels
        write_labels(self.structure, path)
        self.log(f"written: {path}")

    def on_export_pores(self):
        if self.pores is None:
            QtWidgets.QMessageBox.information(self, "Export pore analysis", "Press Analyse pores first.")
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export pore analysis", "pore_analysis.txt", "Text (*.txt)")
        if path:
            self.export_pores(path)

    def export_pores(self, path):
        """Report and the curves as columns (without PoreSpy the report only)."""
        p = self.pores
        head = p.report() + "\n"
        if p.d is None:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(head)
        else:
            head += ("\ndiameter (nm)  mercury pressure (MPa)  share entered by mercury  share of spheres of at least this "
                     "diameter")  # fmt: skip
            np.savetxt(path, np.column_stack([p.d, p.pressure(), p.intruded, p.thickness]), fmt="%.6g", header=head,
                       encoding="utf-8")
        self.log(f"written: {path}")

    def python_code(self):
        from ..core import pycode
        if not self.curves:
            raise ValueError("no curves loaded")
        sc = pycode.Script("pyPOREsas", "porosity from the scattering invariant")
        sc.imp("import numpy as np", "from pysasfit.pore import Curve, Options, analyse")
        sc.comment("curves: q in 1/nm, I in 1/cm, SLD of the pore filling in 1e10 cm^-2; background None = fitted")
        sc.add("curves = [")
        for c in self.curves:
            if not c.use:
                continue
            if c.pattern is not None:
                kw = {"name": c.name, "background": c.background}
                if c.path:
                    if c.q_scale:
                        kw["q_scale"] = c.q_scale
                    head = f"    Curve.load_2d({pycode.path_lit(c.path)}, {c.rho!r}, "
                else:
                    sc.imp("from pysasfit.pore.series import unpack_pattern")
                    text = S.pack(qx=c.pattern.qx, qy=c.pattern.qy, I=c.pattern.I, sigma=c.pattern.sigma)
                    head = f"    Curve.from_pattern(unpack_pattern({text!r}), {c.rho!r}, "
                sc.add(head + ", ".join(f"{k}={v!r}" for k, v in kw.items()) + "),")
            elif c.path:
                kw = {"name": c.name, "background": c.background}
                if c.q_scale != 1.0:
                    kw["q_scale"] = c.q_scale
                sc.add(f"    Curve.load({pycode.path_lit(c.path)}, {c.rho!r}, "
                       + ", ".join(f"{k}={v!r}" for k, v in kw.items()) + "),")
            else:
                sc.add("    Curve(np.array(" + pycode.lit(c.q.tolist(), 8) + "),",
                       "          np.array(" + pycode.lit(c.I.tolist(), 8) + "),",
                       "          np.array(" + pycode.lit(c.dI.tolist(), 8) + "),",
                       f"          {c.rho!r}, {c.name!r}, {c.background!r}),")
        sc.add("]")
        for i, c in enumerate([c for c in self.curves if c.use]):
            if c.sesans is None:
                continue
            sc.imp("from pysasfit.pore import Sesans")

            def text(z):
                if z.parts:
                    return "Sesans.join([" + ", ".join(text(p) for p in z.parts) + "])"
                a = "" if z.angle is None else f", angle={float(z.angle)!r}"
                if z.acceptance is not None and not z.path:
                    a += f", acceptance={pycode.lit(z.angles())}"
                if z.path:
                    return (f"Sesans.load({pycode.path_lit(z.path)}" + a
                            + "".join(f", {k}={v!r}" for k, v in z.load_options.items()) + ")")
                return "Sesans(" + ", ".join(
                    "np.array(" + pycode.lit(v.tolist(), 4) + ")" for v in (z.delta, z.G, z.dG)) + a + (
                    "" if z.wavelength is None or z.thickness is None else
                    f", wavelength={pycode.lit(np.asarray(z.wavelength, float).tolist())}, thickness={float(z.thickness)!r}") + ")"

            if isinstance(c.sesans, SesansSet):
                sc.imp("from pysasfit.pore import SesansSet")
                sc.add(f"curves[{i}].sesans = SesansSet([")
                for z in c.sesans.sets:
                    sc.add("    " + text(z) + ",")
                sc.add("])")
            else:
                sc.add(f"curves[{i}].sesans = " + text(c.sesans))
        o = pycode.nondefault(self.options().to_dict(), Options().to_dict())
        sc.add(pycode.call("options = Options", **o), "res = analyse(curves, options)", "print(res.report())")
        if self.structure is not None:
            sc.imp("from pysasfit.pore.model3d import build")
            sc.add(pycode.call("structure = build", pycode.Code("res"), **self._build_args()), "print(structure.report())")
            if self.pores is not None:
                sc.imp("from pysasfit.pore.analysis import analyse_pores")
                sc.add(pycode.call("pores = analyse_pores", pycode.Code("structure"), **self._pore_args()),
                       "print(pores.report())")
        sc.add_plot("fig, ax = plt.subplots()", "x = np.linspace(res.rho.min() - 0.5, res.rho.max() + 0.5, 200)",
                    "ax.plot(x, res.parabola(x))", "ax.errorbar(res.rho, res.variance, res.variance_sigma, fmt='o')",
                    "ax.set_xlabel('SLD of the pore filling (1e10 cm^-2)')", "ax.set_ylabel('<drho^2> (1e20 cm^-4)')")
        return sc.text()

    # ------------------------------------------------------------------ session
    def log(self, text):
        import datetime
        self.log_view.appendPlainText(f"[{datetime.datetime.now():%H:%M:%S}] {text}")

    @staticmethod
    def _session_path():
        return os.path.join(os.path.dirname(prefs.settings_path()), "pore_session.json")

    def session_state(self):
        return {"series": S.series_dict(self.curves, self.options()), "n": self.n_box.currentData(),
                "seed": self.seed.value(), "phi3d": self.e_phi3d.text(), "hg": self.e_hg.text(),
                "pore_tau": self.pore_tau.isChecked(), "pore_voxels": self.pore_voxels.currentData(),
                "one_field": self.one_field.isChecked(), "shape_panel": self.shape_panel.state(),
                "view3d": self.view3d.state(), "dock_state": self.dock_state()}

    def apply_state(self, st):
        """Put back curves and settings; nothing is calculated (Calculate does)."""
        curves, options, missing = S.from_dict(st["series"])
        self.set_series(curves, options)
        for p in missing:
            self.log(f"file of the last session not found: {p}")
        self.n_box.setCurrentIndex(max(0, self.n_box.findData(st.get("n"))))
        self.seed.setValue(int(st.get("seed", 1)))
        self.e_phi3d.setText(st.get("phi3d", ""))
        self.one_field.setChecked(bool(st.get("one_field")))
        self.e_hg.setText(st.get("hg", ""))
        self.pore_tau.setChecked(bool(st.get("pore_tau", True)))
        self.pore_voxels.setCurrentIndex(max(0, self.pore_voxels.findData(st.get("pore_voxels"))))
        self.view3d.set_state(st.get("view3d"))
        self.shape_panel.set_state(st.get("shape_panel"))

    def save_session(self):
        try:
            p = self._session_path()
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w", encoding="utf-8") as fh:
                json.dump(self.session_state(), fh, indent=1)
        except (OSError, TypeError, ValueError):
            pass

    def restore_session(self):
        try:
            with open(self._session_path(), encoding="utf-8") as fh:
                st = json.load(fh)
        except (OSError, ValueError):
            return False
        try:
            self.apply_state(st)
            self._session_layout = bool(self.restore_dock_state(st.get("dock_state")))
        except Exception:  # noqa: BLE001 -- a broken session must not stop the tool
            self.log("last session could not be restored:\n" + traceback.format_exc())
            return False
        return True

    def forget_session(self):
        try:
            os.remove(self._session_path())
        except OSError:
            pass

    def shutdown(self):
        self.save_session()

    def closeEvent(self, event):
        self.save_session()
        super().closeEvent(event)


def _guess_sld(name):
    """(SLD, explanation) from a file name: air / dry / empty, D2O, H2O, or a D2O percentage such as 60D2O."""
    import re

    low = name.lower()
    # 60D2O, 60%D2O, 60%_D2O; not CPG10_D2O (a sample number)
    m = re.search(r"(\d+(?:\.\d+)?)(?:\s*(?:%|pc|percent)[_\- ]*)?d2o", low)
    if m and float(m.group(1)) <= 100:
        return float(d2o_sld(float(m.group(1)) / 100)), "(from the file name)"
    if re.search(r"(^|[^a-z])(air|dry|empty|vac|vacuum)([^a-z]|$)", low):
        return 0.0, "(from the file name)"
    if "d2o" in low:
        return D2O_SLD, "(from the file name)"
    if "h2o" in low:
        return H2O_SLD, "(from the file name)"
    return 0.0, "(not recognised in the file name: set it in the table)"


def main(argv=None):
    argv = sys.argv if argv is None else argv
    QtCore.QCoreApplication.setAttribute(QtCore.Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(argv)
    app.setWindowIcon(tool_icon("pyPOREsas"))
    w = MainWindow()
    w.show()
    files = [a for a in argv[1:] if os.path.isfile(a)]
    if files:
        for f in files:
            w.load_file(f)
    else:
        w.restore_session()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
