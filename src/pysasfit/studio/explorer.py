"""Interactive model explorer for pysasfit.studio (in the spirit of the SasModels explorer app).

Plots a SASfit model on a log-log plot and lets you change every parameter with a slider or by typing
a value. The model is a **mixture**: a sum of contributions, each with its own scale factor, plus a
background

    I(q) = sum_i  scale_i * I_i(q)  +  background  +  A * q**(-alpha)

(the power-law term is off while A = 0; with a size distribution the amplitude N of the distribution is the scale of
the contribution).

and each contribution is a form factor, optionally integrated over a size distribution and multiplied by
a structure factor (:class:`pysasfit.studio.ScatteringContribution`, manual ch. 4). Contributions are
tabs: "Add" makes a new one, "Copy" duplicates the current one (for mixtures of the same shape in
different sizes), "Remove" drops it. Start with

    pysasfit-studio explore [ff_sphere] [--sq sq_hardsphere] [--sd sd_LogNorm] [--add ff_cylinder,sd_LogNorm]
    pysasfit-explorer ff_sphere --sq sq_hardsphere
    python -m pysasfit.studio.explorer

or from Python / IPython (``%gui qt``)::

    from pysasfit.studio.explorer import explore
    explore("ff_sphere", sq="sq_hardsphere", extra=[("ff_cylinder", "sd_LogNorm", None)])

The curve shown is exactly what :class:`~pysasfit.studio.ModelFunction` evaluates; the "Copy Python" button
puts the code to reproduce it on the clipboard. The "Fit" panel (View menu) fits the mixture to a data set.

The functions are chosen from cascading menus structured like those of SASfit: the group
files ``*.def`` in the ``def`` subfolder of the plugin directory define the tree, the plugin
headers say where each function belongs (:mod:`pysasfit.studio.groups`); "Find…" searches
all functions by label, name or group.

SASfit functions carry no units: use consistent ones (radius in nm <-> q in
1/nm). The unit selector only changes the axis label.

The "Transform" box is SASfit's transform menu: the curve and the fit can be the intensity I(q), the SESANS signal
G(δ)-G(0) or P/P0 at spin-echo lengths δ (``.ses`` files), or the intensity with multiple small-angle scattering
(MSAS) of a sample of given thickness (:mod:`pysasfit.studio.hankel`). Every data set has its own transform settings
(SESANS files bring theirs); the box shows those of the current data set.

The "Resolution" box smears the model with the q resolution of the data set before it is compared with the data: the
standard deviation of q at every point (4th column of the file, used when it is there) or a constant σ_q/q.

Requires PySide6 and matplotlib (``pip install pysasfit[gui]``).
"""

from __future__ import annotations

import argparse
import copy
import os
import sys
import time
import warnings

import numpy as np
from PySide6 import QtCore, QtGui, QtWidgets

import matplotlib

matplotlib.use("QtAgg")
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT  # noqa: E402
from matplotlib.figure import Figure  # noqa: E402

from . import groups, headers, integration, paths, project  # noqa: E402
from .contribution_panel import APPROACHES, ROLE_TITLES, ROLES, ContributionPanel, is_dummy  # noqa: E402,F401
from .fit_panel import FitPanel  # noqa: E402
from .functions import _PYTHON_FUNCTIONS, function  # noqa: E402
from .integration_dialog import IntegrationDialog  # noqa: E402
from .library import (  # noqa: E402
    DEFAULT_PRECISION,
    SASfitLibraryNotFound,
    configure_precision,
    reset_library,
    user_precision,
)
from .param_row import ParameterRow, clear_layout, slider_range  # noqa: E402,F401
from .background_panel import BackgroundPanel, corr_parameters, full_state  # noqa: E402
from .background_panel import model_kwargs as background_kwargs  # noqa: E402
from .model import ModelFunction  # noqa: E402
from . import multidata  # noqa: E402
from .transform_panel import LENGTH_OF_Q_UNIT, TransformBox, build_transform, default_settings, domain_of  # noqa: E402
from .polarisation_panel import PolarisationBox, build_polarisation  # noqa: E402
from ..resources import tool_icon  # noqa: E402
from ..core.docking import DockMixin  # noqa: E402
from ..core.resolution import PointResolution, dq_problem  # noqa: E402
from ..core.resolution_box import ResolutionBox, build_resolution, describe  # noqa: E402
from ..core.resolution_box import default_settings as default_resolution  # noqa: E402

__all__ = ["ModelExplorer", "ParameterRow", "explore", "main"]

FF_TYPES = ("ff", "peak", "peaks")
MODES = [("P*S", "PS"), ("P  (no structure factor)", "P"), ("S  (structure factor only)", "S")]
Q_UNITS = ["1/nm", "1/Å", "1/m"]


def sasview_enabled():
    """The SasView models (sasmodels) are offered in the menus (setting ``sasmodels``, default on)."""
    v = paths.get_setting("sasmodels")
    return True if v is None else bool(v)


def _entries():
    if sasview_enabled():
        from . import sasmodels_bridge

        try:
            sasmodels_bridge.register_all()
        except Exception:  # noqa: BLE001 -- sasmodels broken: the SASfit functions alone
            pass
    else:
        for name in [n for n in _PYTHON_FUNCTIONS if n.startswith(("ff_sv_", "sq_sv_", "sd_sv_"))]:
            _PYTHON_FUNCTIONS.pop(name, None)
    from . import ports

    try:  # the Python ports of the SASfit plugins: menu tree "py plugin ports"
        ports.register_aliases()
    except Exception:  # noqa: BLE001 -- the SASfit functions alone
        pass
    try:  # Python plugin files sasstudio_<name>.py of the plugin folders
        from .functions import register_plugin_files

        register_plugin_files()
    except Exception:  # noqa: BLE001
        pass
    cat = dict(headers.catalogue())
    for name, impl in _PYTHON_FUNCTIONS.items():  # functions registered at run time
        cat[name] = impl[0]
    return cat


def _scrolled(widget):
    """``widget`` in a frameless scroll area: its panel then has no large minimum size, so the window
    fits a laptop screen; a panel made narrower than its content scrolls."""
    sc = QtWidgets.QScrollArea()
    sc.setWidget(widget)
    sc.setWidgetResizable(True)
    sc.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
    return sc


# --------------------------------------------------------------------------- SASfit installation
class InstallationDialog(QtWidgets.QDialog):
    """Choose the folder of a local SASfit installation (libsasfit and the plugin libraries)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("SASfit installation")
        self.setMinimumWidth(680)
        ext = paths.LIB_EXT
        lay = QtWidgets.QVBoxLayout(self)
        intro = QtWidgets.QLabel(
            f"Folder of a local SASfit installation containing libsasfit.{ext} and the plugin libraries "
            f"(plugins/libsasfit_*.{ext}). A folder chosen here takes precedence over the "
            "environment variables listed below."
        )
        intro.setWordWrap(True)
        lay.addWidget(intro)

        row = QtWidgets.QHBoxLayout()
        self.edit = QtWidgets.QLineEdit(paths.chosen_lib_dir() or "")
        self.edit.setPlaceholderText("empty: use the environment variables / bundled libraries")
        browse = QtWidgets.QPushButton("Browse…")
        browse.clicked.connect(self._browse)
        row.addWidget(self.edit, 1)
        row.addWidget(browse)
        lay.addLayout(row)

        self.check = QtWidgets.QLabel()
        self.check.setWordWrap(True)
        lay.addWidget(self.check)
        self.remember = QtWidgets.QCheckBox("Remember this folder (next sessions and scripts use it too)")
        self.remember.setChecked(True)
        lay.addWidget(self.remember)

        gb = QtWidgets.QGroupBox("Search order  (-> = in use)")
        gl = QtWidgets.QVBoxLayout(gb)
        self.sources = QtWidgets.QLabel()
        self.sources.setFont(QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.SystemFont.FixedFont))
        self.sources.setTextInteractionFlags(QtCore.Qt.TextInteractionFlag.TextSelectableByMouse)
        gl.addWidget(self.sources)
        lay.addWidget(gb)

        self.buttons = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.StandardButton.Ok | QtWidgets.QDialogButtonBox.StandardButton.Cancel
        )
        env = self.buttons.addButton("Use environment variable", QtWidgets.QDialogButtonBox.ButtonRole.ActionRole)
        env.setToolTip("forget the chosen folder; use PYSASFIT_SASFIT_LIB / SASFIT_LOCATION / bundled libraries")
        env.clicked.connect(self._use_environment)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        lay.addWidget(self.buttons)

        self.edit.textChanged.connect(self._validate)
        self._validate()

    def path(self):
        """The folder entered ('' = use the environment / bundled libraries)."""
        return self.edit.text().strip().strip('"')

    def _browse(self):
        start = self.path() or os.path.expanduser("~")
        d = QtWidgets.QFileDialog.getExistingDirectory(self, "SASfit installation folder", start)
        if d:
            self.edit.setText(os.path.normpath(d))

    def _use_environment(self):
        self.edit.clear()
        self.accept()

    def _validate(self):
        text = self.path()
        ok = self.buttons.button(QtWidgets.QDialogButtonBox.StandardButton.Ok)
        if not text:
            self.check.setStyleSheet("")
            self.check.setText("No folder chosen: the environment variables / bundled libraries are used.")
            ok.setEnabled(True)
        else:
            found = paths.find_lib_dir(text)
            if found:
                n = paths.count_plugin_libs(found)
                self.check.setStyleSheet("color: #1b7a2b;")
                self.check.setText(f"✔ libsasfit.{paths.LIB_EXT} found in {found}  ({n} plugin libraries)")
                ok.setEnabled(True)
            else:
                self.check.setStyleSheet("color: #b00020;")
                self.check.setText(
                    f"✘ no libsasfit.{paths.LIB_EXT} in this folder (also looked in lib, bin and sasfit_lib)."
                )
                ok.setEnabled(False)
        self.sources.setText(paths.describe_lib_dir_sources(paths.lib_dir_sources(chosen=text or None)))


# --------------------------------------------------------------------------- main window
SLOW_STEP_S = 0.3  # a drawing step in the window's thread slower than this is named in the status line


class _CalcThread(QtCore.QThread):
    """Runs one curve calculation (a closure without Qt objects) outside the window's thread."""

    done = QtCore.Signal(object)  # the result or the exception

    def __init__(self, fn, parent=None):
        super().__init__(parent)
        self.fn = fn
        self.result = None

    def run(self):
        try:
            res = self.fn()
        except Exception as exc:  # noqa: BLE001 -- shown in the status line
            res = exc
        self.result = res
        self.done.emit(res)


def _copy_contribution(c):
    """A copy of a contribution for a background calculation: own parameter vectors, shared (read-only) functions."""
    c2 = copy.copy(c)
    for name in ("ff_p", "sd_p", "sq_p"):
        v = getattr(c, name, None)
        if v is not None:
            setattr(c2, name, np.array(v, dtype=float, copy=True))
    if hasattr(c2, "cache"):
        c2.cache = None
    if hasattr(c2, "_grid"):
        c2._grid = None
    return c2


def _background_code_kwargs(bg):
    """Keyword arguments of ModelFunction for a background dictionary, without the defaults (Copy Python)."""
    kw = background_kwargs(bg)
    out = {"background": kw["background"]}
    if kw["bg_A"]:
        out.update(bg_A=kw["bg_A"], bg_alpha=kw["bg_alpha"])
    if kw.get("bg_corr"):
        out["bg_corr"] = kw["bg_corr"]
        if kw.get("bg_corr_p"):
            out["bg_corr_p"] = [float(v) for v in kw["bg_corr_p"]]
        if kw.get("bg_corr_target", "background") != "background":
            out["bg_corr_target"] = kw["bg_corr_target"]
    return out


def _background_part(model, q):
    """The background of ``model`` at ``q`` as it is in the total (subtract from data): constant + power law times
    the correction; the offset of G(δ) - G(0) with SESANS; None for SESANS P/P0 (no such part)."""
    try:
        if getattr(model, "domain", "q") == "delta":
            return np.full(np.shape(q), model._offset()) if model.is_linear else None
        return np.broadcast_to(np.asarray(model._background(np.asarray(q, dtype=float)), dtype=float), np.shape(q))
    except Exception:  # noqa: BLE001 -- e.g. a correction parameter outside its domain
        return None


def _copy_model(m):
    m2 = copy.copy(m)
    if getattr(m, "_bg_corr_p", None) is not None:
        m2._bg_corr_p = np.array(m._bg_corr_p, dtype=float, copy=True)
    m2.contributions = [_copy_contribution(c) for c in m.contributions]
    m2.scales = list(m.scales)
    if hasattr(m, "active"):
        m2.active = list(m.active)
    return m2


class ModelExplorer(DockMixin, QtWidgets.QMainWindow):
    """Panels (2026-11-07, as pySASred / pySASmorph): Model, I(q), Fit and Size distributions; each can be
    moved, stacked as tabs, detached into its own window (button in its title bar) and hidden (View menu)."""

    def __init__(self, ff="ff_sphere", sd=None, sq=None, qmin=0.01, qmax=1.0, extra=(), parent=None):
        super().__init__(parent)
        self.setWindowTitle("pySASfit model explorer")
        self.setWindowIcon(tool_icon("pySASstudio"))
        self.resize(1180, 920)
        from . import sasmodels_bridge

        sasmodels_bridge.set_length_unit("nm")  # the q unit shown first (Q_UNITS[0]); _units_changed follows the combo
        self._sv_unit = "nm"
        self._entries = _entries()
        self._defs = groups.load_groups()
        self.integration = integration.load_settings()  # size-distribution integral (scipy / Gauss-Legendre)
        self.project_path = None  # file of the project last opened / saved
        self.datasets = []  # data sets shown with the model and fitted: dicts q, I, sigma, name, bg, artists
        self.current_ds = 0  # the data set whose background the rows show (and whose contributions are drawn dotted)
        self.overrides = {}  # data set -> {address: value}: values of parameters fitted separately per data set
        self._tr_global = default_settings()  # transform settings without data (with data: per data set)
        self._pol_global = None  # polarisation setting without data (with data: per data set "polarisation")
        self._res_global = default_resolution()  # q resolution without data (with data: per data set "resolution")
        self._res_objs = {}  # data set (or "g") -> (settings, resolution object): keeps the smearing matrices
        self._tr_objs = {}  # data set (or "g") -> (settings key, transform object): keeps the weight matrices
        self._ranges = {}  # domain ("q" / "delta") -> (min text, max text) of the curve
        self._shown_domain = "q"
        self._single = None  # MSAS: (x, single-scattering curve) of the last redraw
        self._linked_rows = []  # parameter rows set by a link to a global parameter (not editable)
        self.show_sliders = False
        self._busy = False  # a fit is running: the parameters must not change
        self._res_visible = False
        self._part_lines = []  # one dotted line per contribution
        self._cache = {}
        self._last = None
        self._held = []
        self._timer = QtCore.QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(40)  # debounce slider drags
        self._timer.timeout.connect(self._on_timer)
        #BACKGROUND CALCULATION. The automatic recalculation (and Calculate) run in a worker thread on a copy of the
        #model, so that choosing a slow function or typing does not freeze the window. One calculation at a time:
        #changes during a calculation are collected and calculated once afterwards; a result made obsolete by a change
        #of the model's structure is dropped. Every calculation in the window's own thread (_compute, build_model,
        #the 2D map, a fit) first waits for the running one (the SASfit library is not thread safe).
        self._calc = None  # running _CalcThread (curve or 2D map)
        self._shut = False  # shut down (window closed / launcher closing): no new background calculation
        self._calc_again = False  # changes arrived during the running calculation
        self._map_pending = False  # the 2D map waits for its turn
        self._struct_gen = 0  # incremented when contributions/functions change
        self._calc_t0 = 0.0
        self._build_ui(qmin, qmax)
        self._initial(ff, sd, sq, extra)
        from . import console  # View > Python terminal (off by default)

        console.install(self, {"explorer": self})

    # ------------------------------------------------------------------ UI
    def _menu_tree(self, role):
        """Menu tree of the functions of a role: groups from the .def files, functions from the headers."""
        types = FF_TYPES if role == "ff" else (role,)
        return groups.build_menu(self._entries.values(), types, self._defs)

    def _build_ui(self, qmin, qmax):
        menu = self.menuBar().addMenu("&File")
        for text, key, slot in (
            ("&Open project…", "Ctrl+O", self._open_project),
            ("&Save project", "Ctrl+S", self._save_project),
            ("Save project &as…", "Ctrl+Shift+S", self._save_project_as),
        ):
            act = menu.addAction(text)
            act.setShortcut(key)
            act.triggered.connect(slot)
        act = menu.addAction("Export subtracted data…")
        act.setToolTip("the data minus the contributions ticked 'subtract from data' (q, I − subtracted, sigma, σ_q, I)")
        act.triggered.connect(lambda: self.export_subtracted())
        from ..core import pycode
        pycode.install(self, self.python_code, status=lambda m: self._status(m))
        menu = self.menuBar().addMenu("&Settings")
        act = menu.addAction("SASfit &installation…")
        act.setShortcut("Ctrl+L")
        act.triggered.connect(self._choose_installation)
        from . import sasmodels_bridge

        act = menu.addAction("SasView models (sasmodels)")
        act.setCheckable(True)
        act.setChecked(sasview_enabled())
        act.setEnabled(sasmodels_bridge.available())
        act.setToolTip("offer the models of SasView (pip install sasmodels) next to the SASfit functions, in the "
                       "SASfit convention P = (Δρ V F)²" if sasmodels_bridge.available() else
                       "pip install sasmodels to get the SasView models")  # fmt: skip
        act.toggled.connect(self._sasview_toggled)
        self.sasview_action = act
        act = menu.addAction("&Integration…")
        act.setShortcut("Ctrl+I")
        act.setToolTip("integration strategy of the SASfit library and of the size-distribution integral (scipy)")
        act.triggered.connect(self._choose_integration)

        # ---- left (a dock that can be detached): background, contributions (tabs)
        left = QtWidgets.QWidget()
        lv = QtWidgets.QVBoxLayout(left)

        inst = QtWidgets.QHBoxLayout()
        self.lib_label = QtWidgets.QLabel()
        self.lib_label.setSizePolicy(QtWidgets.QSizePolicy.Policy.Ignored, QtWidgets.QSizePolicy.Policy.Preferred)
        self.lib_label.setMinimumWidth(50)
        change = QtWidgets.QPushButton("SASfit installation…")
        change.setToolTip("choose the folder of a local SASfit installation (libsasfit + plugin libraries)")
        change.clicked.connect(self._choose_installation)
        inst.addWidget(self.lib_label, 1)
        inst.addWidget(change)
        lv.addLayout(inst)

        gbox = QtWidgets.QGroupBox("Mixture:  I(q) = Σ scale_i · I_i(q) + background  (tab 0)")
        gl = QtWidgets.QVBoxLayout(gbox)
        gl.setSpacing(2)
        # the background: its own tab "0: background" in front of the contributions (background_panel.py)
        self.bg_panel = BackgroundPanel(sliders=self.show_sliders)
        self.bg_row, self.bgA_row, self.bgalpha_row = self.bg_panel.rows()
        self.bg_panel.changed.connect(self._schedule)
        self.bg_panel.fit_changed.connect(lambda: self.fit_panel.refresh_table())
        self.bg_panel.structure_changed.connect(self._bg_structure_changed)
        show = QtWidgets.QHBoxLayout()
        self.mode_combo = QtWidgets.QComboBox()
        for text, data in MODES:
            self.mode_combo.addItem(text, data)
        self.mode_combo.setToolTip("P*S: the model; P: without the structure factors; S: structure factor of the current tab")
        self.mode_combo.currentIndexChanged.connect(self._schedule)
        self.show_parts = QtWidgets.QCheckBox("show contributions")
        self.show_parts.setChecked(True)
        self.show_parts.setToolTip("dotted curves: scale_i · I_i(q) of the individual contributions")
        self.show_parts.toggled.connect(self._schedule)
        show.addWidget(QtWidgets.QLabel("show"))
        show.addWidget(self.mode_combo)
        show.addWidget(self.show_parts)
        show.addStretch(1)
        gl.addLayout(show)
        dsrow = QtWidgets.QHBoxLayout()
        self.ds_label = QtWidgets.QLabel("the background (tab 0) is that of data set")
        self.ds_combo = QtWidgets.QComboBox()
        self.ds_combo.setToolTip(
            "several data sets: every data set has its own background (and its own values of parameters fitted "
            "separately per data set); the background tab shows that of this data set, its contributions are drawn dotted"
        )
        self.ds_combo.currentIndexChanged.connect(self._ds_changed)
        dsrow.addWidget(self.ds_label)
        dsrow.addWidget(self.ds_combo, 1)
        self.ds_widgets = (self.ds_label, self.ds_combo)
        for w in self.ds_widgets:
            w.setVisible(False)
        gl.addLayout(dsrow)
        lv.addWidget(gbox)
        self.transform_box = TransformBox()
        self.transform_box.changed.connect(self._transform_edited)
        lv.addWidget(self.transform_box)
        self.resolution_box = ResolutionBox(from_file=True)
        self.resolution_box.changed.connect(self._resolution_edited)
        self.resolution_box.file_wanted.connect(self._choose_dq_file)
        lv.addWidget(self.resolution_box)
        self.polarisation_box = PolarisationBox()
        self.polarisation_box.changed.connect(self._polarisation_edited)
        lv.addWidget(self.polarisation_box)

        self.tabs = QtWidgets.QTabWidget()
        self.tabs.addTab(self.bg_panel, "0: background")
        self.tabs.setTabToolTip(0, "the background: constant, power law, correction factor C(q) (not a contribution:\n"
                                   "no size distribution, no structure factor, no resolution smearing)")
        self._last_panel = None
        self.tabs.currentChanged.connect(self._tab_changed)
        self.tabs.currentChanged.connect(self._schedule)
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(QtWidgets.QLabel("Contributions:"))
        for text, slot, tip in (
            ("Add", lambda: self.add_contribution(), "add a contribution to the mixture"),
            ("Copy", self._copy_contribution, "duplicate the current contribution (same functions, parameters, scale)"),
            ("Remove", self._remove_contribution, "remove the current contribution"),
        ):
            b = QtWidgets.QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(slot)
            bar.addWidget(b)
        bar.addStretch(1)
        lv.addLayout(bar)
        lv.addWidget(self.tabs, 1)
        self._left = left                         # frozen while a fit runs
        # a small screen: the panel scrolls instead of a wide window
        self.model_dock = self._add_dock("model", "Model", left, QtCore.Qt.DockWidgetArea.LeftDockWidgetArea,
                                         scrollable=True)

        # ---- right: plot and controls
        right = QtWidgets.QWidget()
        rv = QtWidgets.QVBoxLayout(right)
        self.fig = Figure(figsize=(6, 4), layout="constrained")
        self._gs = self.fig.add_gridspec(2, 1, height_ratios=[1, 1e-3], hspace=0.05)  # residuals appear with data
        self.ax = self.fig.add_subplot(self._gs[0])
        self.ax_res = self.fig.add_subplot(self._gs[1], sharex=self.ax)
        self.canvas = FigureCanvasQTAgg(self.fig)
        rv.addWidget(NavigationToolbar2QT(self.canvas, self))
        rv.addWidget(self.canvas, 1)
        (self.line,) = self.ax.plot([qmin, qmax], [1.0, 1.0], lw=1.8)  # placeholder: a log axis needs data to draw
        (self.bg_line,) = self.ax.plot([], [], ls="--", lw=1.2, color="0.45", zorder=2, label="background")
        self.bg_line.set_visible(False)
        # the model without the contributions subtracted from the data (dashed, colour of the model)
        (self.rest_line,) = self.ax.plot([], [], ls="--", lw=1.4, color="C0", zorder=3, label="model − subtracted")
        self.rest_line.set_visible(False)
        self._subtracted = {}  # data set -> (q, I - subtracted, sigma, label) of the last calculation (export)
        (self.single_line,) = self.ax.plot([], [], ls="-.", lw=1.2, color="0.35", zorder=2, label="single scattering")
        self.single_line.set_visible(False)
        self.ax.grid(True, which="both", alpha=0.25)
        (self.res_line,) = self.ax_res.plot([], [], "o", ms=2.5, color="C0")
        self.ax_res.axhline(0.0, color="0.5", lw=0.8)
        self.ax_res.set_ylabel("Δ/σ")
        self.ax_res.grid(True, which="both", alpha=0.25)
        self.ax_res.set_visible(False)

        self.qmin = QtWidgets.QLineEdit(f"{qmin:g}")
        self.qmax = QtWidgets.QLineEdit(f"{qmax:g}")
        for e in (self.qmin, self.qmax):
            e.setFixedWidth(80)
            e.editingFinished.connect(self._schedule)
        self.units = QtWidgets.QComboBox()
        self.units.addItems(Q_UNITS)
        self.units.setToolTip("Label only: SASfit functions are unit-agnostic, use consistent units.")
        self.units.currentIndexChanged.connect(self._update_labels)
        self.units.currentIndexChanged.connect(self._units_changed)
        self.units.currentIndexChanged.connect(
            lambda *_: self.transform_box.set_length_unit(LENGTH_OF_Q_UNIT.get(self.units.currentText(), "")))
        self.npoints = QtWidgets.QSpinBox()
        self.npoints.setRange(10, 5000)
        self.npoints.setValue(200)
        self.npoints.setToolTip("number of q points")
        self.npoints.editingFinished.connect(self._schedule)
        self.logx = QtWidgets.QCheckBox("log q")
        self.logy = QtWidgets.QCheckBox("log I")
        self.autoscale = QtWidgets.QCheckBox("autoscale")
        for c in (self.logx, self.logy, self.autoscale):
            c.setChecked(True)
        self.logx.toggled.connect(self._on_scales)
        self.logy.toggled.connect(self._on_scales)
        self.autoscale.toggled.connect(self._schedule)
        #AUTO-CALCULATE AND AN EXPLICIT CALCULATE BUTTON. On by default, so
        #nothing changes for models that are cheap to evaluate; turn it off
        #for one that takes seconds and the plot updates only when asked.
        #The button's label gains an asterisk while a change is outstanding,
        #so a stale curve is never passed off as current.
        self._autocalc = True
        self._pending = False
        self.autocalc = QtWidgets.QCheckBox("auto-calculate")
        self.autocalc.setChecked(True)
        self.autocalc.toggled.connect(self._on_autocalc)
        self.calc_btn = QtWidgets.QPushButton("Calculate")
        self.calc_btn.clicked.connect(self._calc_button)
        from ..core.flowlayout import flow_bar
        rv.addWidget(flow_bar(                    # wraps to two rows in a narrow window
            "Q min:", self.qmin, self.units, "Q max:", self.qmax,
            "points:", self.npoints, self.logx, self.logy, self.autoscale,
            self.autocalc, self.calc_btn,
        ))  # fmt: skip

        button_list = []
        for text, slot, tip in (
            ("Hold", self._hold, "keep the current curve as a grey reference"),
            ("Clear held", self._clear_held, "remove the reference curves"),
            ("Reset parameters", self._reset, "current contribution: default parameters of its functions, scale 1; background 0"),
            ("Suggest from data", self._suggest, "current contribution: lengths of the form factor scaled to the q range of "
             "the data (largest length ~ 2/q_mid), then the scale (or I0) set so that the model meets the data at low q"),
            ("Export…", self._export, "save q, I(q) and the parameters as a text file"),
            ("Copy Python", self._copy_python, "copy code that reproduces the curve"),
        ):
            b = QtWidgets.QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(slot)
            button_list.append(b)
        rv.addWidget(flow_bar(*button_list))
        self.status = QtWidgets.QLabel("")
        self.status.setWordWrap(True)
        rv.addWidget(self.status)
        rv.setContentsMargins(2, 2, 2, 2)
        self.plot_dock = self._add_dock("plot", "I(q)", right, QtCore.Qt.DockWidgetArea.RightDockWidgetArea)
        self._on_scales()

        self.fit_panel = FitPanel(self)
        self.fit_dock = self._add_dock("fit", "Fit", self.fit_panel, QtCore.Qt.DockWidgetArea.BottomDockWidgetArea,
                                       scrollable=True)
        self._build_distribution_dock()
        H, V = QtCore.Qt.Orientation.Horizontal, QtCore.Qt.Orientation.Vertical
        self.splitDockWidget(self.model_dock, self.plot_dock, H)
        self.splitDockWidget(self.plot_dock, self.fit_dock, V)      # first: the fit panel spans plot and distributions
        self.splitDockWidget(self.plot_dock, self.dist_dock, H)
        from .map_panel import MapPanel

        self.map_panel = MapPanel(self)
        self.map_dock = self._add_dock("map", "2D map", self.map_panel, QtCore.Qt.DockWidgetArea.RightDockWidgetArea)
        self.tabifyDockWidget(self.plot_dock, self.map_dock)
        self.plot_dock.raise_()
        view = self.menuBar().addMenu("&View")
        act = view.addAction("&Sliders")
        self.sliders_action = act
        act.setCheckable(True)
        act.setToolTip("show a slider next to every parameter field")
        act.toggled.connect(self._set_sliders)
        view.addSeparator()
        self.extra_view_actions = [act]           # also in the View menu of the pySASfit launcher
        self._build_plugins_menu()
        self._build_help_menu()
        self._finish_docks()                      # panel entries, border, arrangement in the View menu
        self.hide_stray_tab_bars()

    def _build_help_menu(self):
        """Help menu: extended help (reference sheets, manual) in the web browser; the quick help stays in the tooltips
        and the grey brief lines. ``self.extra_help_actions`` can be shown by a host window (launcher) as well."""
        from . import help as _help

        menu = self.menuBar().addMenu("&Help")
        act_f = menu.addAction("Help on the function under the mouse\tF1")
        act_f.setToolTip("F1 over a function button, its menu entry or its parameters opens its reference sheet")
        act_f.triggered.connect(self._help_current)
        act_r = menu.addAction("Function reference sheets")
        act_r.triggered.connect(lambda: _help.open_reference())
        act_m = menu.addAction("pySASstudio manual")
        act_m.triggered.connect(lambda: _help.open_manual())
        self.extra_help_actions = [act_f, act_r, act_m]

    # ------------------------------------------------------------- plugins
    def _build_plugins_menu(self):
        """Plugins menu: the plugin wizard (Python plugins with one or several functions), reloading edited plugin
        files, and the SasView plugin models (marketplace download, model files, folders)."""
        from . import sasmodels_bridge

        menu = self.menuBar().addMenu("&Plugins")
        act = menu.addAction("&New plugin…")
        act.setToolTip("plugin wizard: write a Python plugin with form factors, structure factors and size distributions")
        act.triggered.connect(lambda: self._new_plugin())
        menu.addAction("Edit plugin…").triggered.connect(lambda: self._edit_plugin())
        act = menu.addAction("&Reload plugins")
        act.setShortcut("Ctrl+Shift+R")
        act.setToolTip("read the Python plugin files and the SasView plugin models again (after editing them)")
        act.triggered.connect(lambda: self.reload_plugins(report=True))
        menu.addAction("Open Python plugin folder").triggered.connect(
            lambda: self._open_folder(paths.user_plugin_dir(create=True)))
        menu.addSeparator()
        sv = sasmodels_bridge.available()
        acts = [menu.addAction("SasView &marketplace…"), menu.addAction("Add SasView plugin model file…"),
                menu.addAction("Open SasView plugin folder")]  # fmt: skip
        acts[0].triggered.connect(lambda: self._marketplace())
        acts[1].triggered.connect(lambda: self._add_sasview_file())
        acts[2].triggered.connect(lambda: self._open_folder(paths.sasview_download_dir(create=True)))
        for a in acts:
            a.setEnabled(sv)
            if not sv:
                a.setToolTip("pip install sasmodels to use SasView models")
        self.plugins_menu = menu

    def _new_plugin(self, plugin=None, folder=None):
        from .plugin_wizard import PluginWizard

        dlg = PluginWizard(self, plugin=plugin, folder=folder, on_written=lambda _files: self.reload_plugins())
        dlg.show()
        self._wizard = dlg  # keep a reference (non-modal)

    def _edit_plugin(self):
        from . import plugin_template

        fn, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Plugin written by the wizard", paths.user_plugin_dir(),
                                                      "Wizard descriptions (*.wizard.json)")  # fmt: skip
        if not fn:
            return
        try:
            plugin = plugin_template.load(fn)
        except Exception as exc:  # noqa: BLE001
            self._error(exc)
            return
        self._new_plugin(plugin, os.path.dirname(fn))

    def reload_plugins(self, report=False):
        """Read the Python plugin files and the SasView plugin models again; the menus and the model follow.
        ``report``: show the files that could not be loaded (otherwise only in the status bar)."""
        from . import sasmodels_bridge
        from .functions import plugin_files, register_plugin_files

        errors = []
        old = {n for names in plugin_files().values() for n in names} | set(sasmodels_bridge.plugin_models())
        register_plugin_files(reload=True, errors=errors)
        if sasview_enabled():
            try:
                sasmodels_bridge.register_plugin_models(reload=True, errors=errors)
            except Exception as exc:  # noqa: BLE001
                errors.append(("SasView plugin models", str(exc)))
        new = {n for names in plugin_files().values() for n in names} | set(sasmodels_bridge.plugin_models())
        for name in old | new:
            self._cache.pop(name, None)
        self._refresh_catalogue()
        msg = f"plugins: {len(new)} functions" + (f", {len(errors)} file(s) with errors" if errors else "")
        self._status(msg)
        if errors and report:
            QtWidgets.QMessageBox.warning(self, "Plugins", "These files could not be loaded:\n\n" + "\n\n".join(
                f"{f}:\n  {m}" for f, m in errors))  # fmt: skip
        return errors

    def _open_folder(self, path):
        QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(path))

    def _marketplace(self):
        from .marketplace_dialog import MarketplaceDialog

        dlg = MarketplaceDialog(self, on_downloaded=lambda _files: self.reload_plugins(report=True))
        dlg.show()
        dlg.load()
        self._market = dlg

    def _add_sasview_file(self):
        """Copy SasView plugin model files (.py and their .c sources) into the SasView plugin download folder."""
        import shutil

        files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, "SasView plugin model files", "",
                                                          "SasView models (*.py *.c *.h)")  # fmt: skip
        if not files:
            return
        target = paths.sasview_download_dir(create=True)
        for fn in files:
            dst = os.path.join(target, os.path.basename(fn))
            if os.path.abspath(fn) != os.path.abspath(dst):
                if os.path.exists(dst) and QtWidgets.QMessageBox.question(
                        self, "SasView plugin models", f"{dst} exists. Replace it?") != QtWidgets.QMessageBox.StandardButton.Yes:  # fmt: skip
                    continue
                shutil.copy2(fn, dst)
        self.reload_plugins(report=True)

    def _help_current(self):
        """Help menu entry: the form factor of the model panel shown (else its structure factor)."""
        from . import help as _help

        pk, name = _help.find_function(QtWidgets.QApplication.widgetAt(QtGui.QCursor.pos()))
        if not name:
            panel = self.current_panel()
            pk = panel.picker.get("ff") if panel is not None else None
            name = pk.current() if pk is not None else None
            if not name and panel is not None:
                pk = panel.picker.get("sq")
                name = pk.current() if pk is not None else None
        if name:
            _help.open_function(name, pk.info_of(name) if hasattr(pk, "info_of") else None)
        else:
            _help.open_reference()

    # ------------------------------------------------- size distributions
    def _build_distribution_dock(self):
        """Dock with a plot of the size distribution N(x) of every contribution that has one."""
        w = QtWidgets.QWidget()
        v = QtWidgets.QVBoxLayout(w)
        v.setContentsMargins(2, 2, 2, 2)
        self.dist_fig = Figure(figsize=(4, 3), layout="constrained")
        self.dist_ax = self.dist_fig.add_subplot(111)
        self.dist_canvas = FigureCanvasQTAgg(self.dist_fig)
        v.addWidget(NavigationToolbar2QT(self.dist_canvas, w))
        v.addWidget(self.dist_canvas, 1)
        row = QtWidgets.QHBoxLayout()
        self.dist_logx = QtWidgets.QCheckBox("log x")
        self.dist_logx.toggled.connect(self._schedule)
        self.dist_xpow = QtWidgets.QDoubleSpinBox()
        self.dist_xpow.setRange(-6.0, 12.0)
        self.dist_xpow.setDecimals(2)
        self.dist_xpow.setSingleStep(1.0)
        self.dist_xpow.setValue(3.0)
        self.dist_xpow.setToolTip("plot N(x) * x^p: p = 0 number distribution, 3 volume-like, 6 what the intensity sees at low q")
        self.dist_xpow.valueChanged.connect(self._schedule)
        row.addWidget(self.dist_logx)
        row.addWidget(QtWidgets.QLabel("N(x) · x^p, p ="))
        row.addWidget(self.dist_xpow)
        for p, text in ((0, "p=0"), (3, "p=3"), (6, "p=6")):
            b = QtWidgets.QPushButton(text)
            b.setFixedWidth(46)
            b.clicked.connect(lambda _c=False, p=p: self.dist_xpow.setValue(p))
            row.addWidget(b)
        row.addStretch(1)
        v.addLayout(row)
        self.dist_dock = self._add_dock("dist", "Size distributions", w, QtCore.Qt.DockWidgetArea.RightDockWidgetArea)
        self.dist_dock.visibilityChanged.connect(lambda _v: self._schedule())

    @staticmethod
    def _sd_range(c):
        """x range for plotting the size distribution of contribution ``c``."""
        try:
            lo, hi = c.support()
        except TypeError:
            lo, hi = c.support(0.0)
        if not (np.isfinite(lo) and np.isfinite(hi) and hi > lo):
            raise ValueError("no usable size range")
        return max(lo / 2.0, hi * 1e-4), hi * 1.5

    def _update_distributions(self):
        if not self.dist_dock.isVisible():
            return
        ax = self.dist_ax
        ax.clear()
        k, lab = float(self.dist_xpow.value()), ""
        n = 0
        for i, p in enumerate(self.models()):
            c = p.contrib
            if c.sd is None:
                continue
            try:
                lo, hi = self._sd_range(c)
                x = np.geomspace(lo, hi, 400) if self.dist_logx.isChecked() else np.linspace(lo, hi, 400)
                y = np.asarray(c.sd.evaluate_p(x, c.sd_p), dtype=float) * x**k
            except Exception:  # noqa: BLE001 -- a distribution that cannot be drawn is left out
                continue
            ax.plot(x, y, color=f"C{i + 1}", label=f"{i + 1}: {c.sd.name}")
            try:
                lab = c.ff.parameter_names[c.distributed]
            except Exception:  # noqa: BLE001
                lab = lab or "x"
            n += 1
        if n:
            ax.set_xlabel(lab or "x")
            ax.set_ylabel("N(x)" if not k else f"N(x) · x^{k:g}")
            ax.grid(True, which="both", alpha=0.25)
            if self.dist_logx.isChecked():
                ax.set_xscale("log")
            ax.legend(fontsize=8)
        else:
            ax.text(0.5, 0.5, "no contribution has a size distribution", ha="center", va="center", transform=ax.transAxes)
            ax.set_axis_off()
        self.dist_canvas.draw_idle()

    def _update_background(self, q):
        """Dashed grey line: constant background + A q^-alpha (only when there is one; of the current data set)."""
        try:
            bg = ModelFunction([], **self.bg_panel.model_kwargs())._background(np.asarray(q, dtype=float))
        except Exception:  # noqa: BLE001 -- e.g. a correction parameter outside its domain while typing
            bg = 0.0
        show = (self.mode_combo.currentData() != "S" and bool(np.any(np.asarray(bg) != 0))
                and self._shown_domain == "q")
        if show:
            self.bg_line.set_data(q, np.broadcast_to(bg, np.shape(q)))
        self.bg_line.set_visible(show)

    # -------------------------------------------------------------- project
    def _open_project(self):
        fn, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Open project", self.project_path or "", f"pySASfit studio project (*{project.SUFFIX});;All files (*)"
        )
        if fn:
            self.open_project(fn)

    def open_project(self, path):
        """Replace the session by a saved project."""
        try:
            project.load(self, path)
        except Exception as exc:  # noqa: BLE001 -- unreadable file, functions missing in this installation ...
            self._error(exc)
            return False
        self.project_path = str(path)
        self.setWindowTitle(f"pySASfit model explorer - {os.path.basename(path)}")
        self._status(f"project {path} loaded")
        return True

    def save_project(self, path):
        try:
            self.project_path = project.save(self, path)
        except OSError as exc:
            self._error(exc)
            return False
        self.setWindowTitle(f"pySASfit model explorer - {os.path.basename(self.project_path)}")
        self._status(f"project saved to {self.project_path}")
        return True

    def _save_project(self):
        if self.project_path:
            self.save_project(self.project_path)
        else:
            self._save_project_as()

    def _save_project_as(self):
        fn, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save project", self.project_path or f"project{project.SUFFIX}", f"pySASfit studio project (*{project.SUFFIX})"
        )
        if fn:
            self.save_project(fn)

    # --------------------------------------------------------------- status
    def _status(self, text, error=False):
        self.status.setStyleSheet("color: #b00020;" if error else "")
        self.status.setText(text)

    def _error(self, exc):
        if isinstance(exc, SASfitLibraryNotFound):
            self._status(
                "SASfit libraries not found. Choose the folder of a local SASfit installation with the "
                "'SASfit installation…' button (Ctrl+L), or set PYSASFIT_SASFIT_LIB.",
                error=True,
            )
            return
        self._status(f"{type(exc).__name__}: {exc}", error=True)

    # ------------------------------------------------------- SASfit installation
    def _update_installation_label(self):
        d = paths.lib_dir()
        if d:
            key = paths.lib_dir_source()
            how = {"gui": "chosen folder", "bundled": "bundled"}.get(key, f"environment variable {key}")
            self.lib_label.setText(f"SASfit: {d}  ({how})")
        else:
            self.lib_label.setText("SASfit: not found")
        self.lib_label.setStyleSheet("" if d else "color: #b00020;")
        self.lib_label.setToolTip(paths.describe_lib_dir_sources())

    def _choose_installation(self):
        dlg = InstallationDialog(self)
        if dlg.exec() == QtWidgets.QDialog.DialogCode.Accepted:
            self.set_installation(dlg.path(), save=dlg.remember.isChecked())

    def set_installation(self, path, save=False):
        """Use the SASfit installation in ``path`` ('' = environment variable / bundled) and reload the models."""
        try:
            paths.set_lib_dir(path or None, save=save or not path)
        except OSError as exc:
            QtWidgets.QMessageBox.warning(
                self, "SASfit installation", f"The folder could not be saved ({exc}).\nIt is used for this session only."
            )
        reset_library()
        self._cache.clear()
        self._refresh_catalogue()

    # ------------------------------------------------------- integration
    def _choose_integration(self):
        from . import hankel

        dlg = IntegrationDialog({**DEFAULT_PRECISION, **user_precision()}, self.integration, self, hankel=hankel.defaults())
        if dlg.exec() != QtWidgets.QDialog.DialogCode.Accepted:
            return
        self._apply_integration(dlg.sasfit_result(), dlg.scipy_result(), save=dlg.remember.isChecked(),
                                hankel_settings=dlg.hankel_result())

    def _apply_integration(self, sasfit, scipy_settings, save=False, hankel_settings=None):
        """Use these libsasfit settings, size-distribution integration settings and Hankel-transform defaults and
        redraw."""
        from . import hankel

        try:
            configure_precision(save=save, **sasfit)
            if hankel_settings:
                hankel.set_defaults(**hankel_settings)
                self._tr_objs = {}  # the transforms are rebuilt with the new defaults
                self.transform_box._update_visible()
            if save:
                integration.save_settings(scipy_settings)
                if hankel_settings:
                    hankel.save_settings(hankel.defaults())
        except OSError as exc:
            QtWidgets.QMessageBox.warning(
                self, "Integration", f"The settings could not be saved ({exc}).\nThey are used for this session only."
            )
        except (ValueError, KeyError, TypeError) as exc:
            self._error(exc)
            return
        self.integration = {**integration.DEFAULTS, **scipy_settings}
        for p in self.panels():
            p.apply_integration(self.integration)
        self._schedule()

    def _refresh_catalogue(self):
        """Re-read the function lists after the library folder changed and rebuild the current model."""
        self._entries = _entries()
        self._defs = groups.load_groups()  # the .def files live next to the plugins and may have changed
        for p in self.panels():
            p.refresh_catalogue()
        self._last = None
        self._clear_held()
        self._update_installation_label()

    def _refresh_menus(self):
        """New function lists in the menus (SasView models on/off, other length unit); the contributions stay."""
        self._entries = _entries()
        for p in self.panels():
            for role in ROLES:
                p.picker[role].set_menu(self._menu_tree(role))
        for name, f in list(self._cache.items()):  # parameter texts and defaults of the SasView models
            if name in _PYTHON_FUNCTIONS:
                f.info = _PYTHON_FUNCTIONS[name][0]

    def _sasview_toggled(self, on):
        paths.set_setting("sasmodels", bool(on))
        used = [p for p in self.panels() for f in p.funcs.values() if f is not None and f.name.startswith(("ff_sv_", "sq_sv_", "sd_sv_"))]
        if not on and used:
            self._status("SasView models are used in the model: they stay until replaced; the menus no longer offer them")
        self._refresh_menus()

    def _units_changed(self, *_):
        """The q unit changed: the SasView models take q and their length parameters in that unit from now on.
        Values already entered are kept as numbers (as for the SASfit functions, whose units are not known)."""
        from . import sasmodels_bridge

        new = LENGTH_OF_Q_UNIT.get(self.units.currentText(), "nm")
        new = {"Å": "A"}.get(new, new)
        if new == getattr(self, "_sv_unit", "nm"):
            return
        sasmodels_bridge.set_length_unit(new)
        self._sv_unit = new
        if sasview_enabled():
            self._refresh_menus()
        used = any(f is not None and f.name.startswith(("ff_sv_", "sq_sv_", "sd_sv_")) for p in self.panels() for f in p.funcs.values())
        if used:
            self._status(f"SasView models: q and length parameters are now read in {self.units.currentText()} / "
                         f"{LENGTH_OF_Q_UNIT.get(self.units.currentText(), '')}; the values entered are not converted")
        self._schedule()

    def _resolve(self, name):
        return name if name in self._entries else headers.info(name).name

    def _function(self, name):
        if name not in self._cache:
            self._cache[name] = function(name, errors="warn")
        return self._cache[name]

    # ------------------------------------------------------- contributions
    def panels(self):
        """The contribution panels in tab order (the background tab "0" is not one of them)."""
        return [w for w in (self.tabs.widget(i) for i in range(self.tabs.count())) if isinstance(w, ContributionPanel)]

    def _tab_changed(self, _i):
        w = self.tabs.currentWidget()
        if isinstance(w, ContributionPanel):
            self._last_panel = w

    def background_tab_shown(self):
        return self.tabs.currentWidget() is self.bg_panel

    def current_contribution_index(self):
        """Index of the contribution shown, -1 for the background tab (projects)."""
        w = self.tabs.currentWidget()
        ps = self.panels()
        return ps.index(w) if w in ps else -1

    def set_current_contribution(self, i):
        ps = self.panels()
        if i < 0:
            self.tabs.setCurrentWidget(self.bg_panel)
        elif i < len(ps):
            self.tabs.setCurrentWidget(ps[i])

    def models(self):
        """The contributions that can be evaluated, in tab order (index i = contribution i of the model)."""
        return [p for p in self.panels() if p.contrib is not None]

    def current_panel(self):
        """The contribution shown; on the background tab the one shown last (structure factor mode, Copy Python)."""
        w = self.tabs.currentWidget()
        if isinstance(w, ContributionPanel):
            return w
        ps = self.panels()
        if self._last_panel in ps:
            return self._last_panel
        return ps[0] if ps else None

    def has_model(self):
        return bool(self.models())

    def _initial(self, ff, sd, sq, extra=()):
        self._update_installation_label()
        auto, self._autocalc = getattr(self, "_autocalc", True), False   # nothing calculated at the start:
        try:                                                              # Calculate (marked "Calculate *")
            self.add_contribution(ff, sd, sq)
            for item in extra:
                self.add_contribution(*item)
        finally:
            self._autocalc = auto
        if not self._entries:
            self._status("No SASfit functions found. Run 'pysasfit-studio status' to check the installation.", True)

    def add_contribution(self, ff="ff_sphere", sd=None, sq=None, copy_from=None):
        """Add a contribution (a tab) to the mixture; ``copy_from``: another panel to take the values from."""
        panel = ContributionPanel(self, ff, sd, sq)
        panel.changed.connect(self._schedule)
        panel.structure_changed.connect(self._structure_changed)
        panel.fit_toggled.connect(lambda role, name, on, p=panel: self._fit_toggled(p, role, name, on))
        if copy_from is not None:
            panel.copy_from(copy_from)
        self.tabs.addTab(panel, "")
        self.tabs.setCurrentWidget(panel)
        self._structure_changed()
        return panel

    def _copy_contribution(self):
        if self.background_tab_shown():
            self._status("the background is not a contribution: choose the tab of a contribution to copy", error=True)
            return
        p = self.current_panel()
        if p is not None and p.contrib is not None:
            names = p.names
            self.add_contribution(names["ff"], names["sd"], names["sq"], copy_from=p)

    def _remove_contribution(self):
        if self.background_tab_shown():
            self._status("the background cannot be removed (switch it off in its tab)", error=True)
            return
        if len(self.panels()) <= 1:
            self._status("the mixture needs at least one contribution", error=True)
            return
        i = self.tabs.currentIndex()
        w = self.tabs.widget(i)
        self.tabs.removeTab(i)
        w.deleteLater()
        self._structure_changed()

    def _structure_changed(self):
        """Contributions or their functions changed: tab titles, plot title, fit table."""
        multi = len(self.datasets) > 1
        self.tabs.setTabText(self.tabs.indexOf(self.bg_panel), "0: " + self.bg_panel.label())
        for i, p in enumerate(self.panels()):
            ds = p.datasets_text()
            self.tabs.setTabText(self.tabs.indexOf(p), f"{i + 1}: {p.label()}" + (f"  [{ds}]" if multi and ds != "all" else "")
                                 + ("" if p.enabled() else " (off)") + ("  −" if p.subtracted() else ""))
            for w in (p.ds_label, p.ds_edit):
                w.setVisible(multi or ds != "all")
        self.mode_combo.setEnabled(any(p.contrib is not None and p.contrib.sq is not None for p in self.panels()))
        self._update_labels()
        self.fit_panel.refresh_table()
        self._struct_gen += 1
        self._schedule()

    def _reset(self):
        p = self.current_panel()
        if p is not None:
            p.reset()
        self.bg_row.set_value(0.0, emit=False)
        self.bgA_row.set_value(0.0, emit=False)
        self.bgalpha_row.set_value(4.0, emit=False)
        if self.bg_panel.corr_name():  # the correction: its defaults
            defaults = {n: d for n, d, _b in corr_parameters(self.bg_panel.corr_name())}
            for r in self.bg_panel.corr_rows:
                r.set_value(defaults.get(r.name, r.value), emit=False)
        self._schedule()

    def _suggest(self):
        """Lengths of the current form factor scaled to the q range of the data, then the intensity matched at low q."""
        from .ports.params import params_from_info, scale_lengths

        p = self.current_panel()
        if p is None or p.contrib is None:
            return
        d = self.datasets[self.current_ds] if self.datasets else None
        if d is None or d.get("domain", "q") != "q":
            try:
                q = self._q()
            except ValueError:
                return
            I = None
        else:
            q, I = np.asarray(d["q"], float), np.asarray(d["I"], float)
        c = p.contrib
        f = p.funcs["ff"]
        try:
            from . import ports

            prm = ports.get(f.name).params
        except KeyError:
            prm = params_from_info(f.info)
        vec = c.vector("ff")
        skip = c.distributed if c.sd is not None else -1
        old = vec[skip] if skip >= 0 else None
        scale_lengths(prm, vec, q)
        if skip >= 0:
            vec[skip] = old  # integrated over the size distribution
        msg = "lengths scaled to the q range"
        if I is not None:
            low = q <= np.quantile(q, 0.1)
            try:
                model = np.median(np.asarray(c.intensity(q[low]), float))
            except Exception:  # noqa: BLE001
                model = np.nan
            target = np.median(I[low & np.isfinite(I)]) if np.any(low) else np.nan
            if np.isfinite(model) and model > 0 and np.isfinite(target) and target > 0:
                ratio = target / model
                if c.sd is None:
                    p.scale_row.set_value(ratio)  # c.intensity is without the scale
                    msg += f", scale = {ratio:.3g}"
                else:
                    k = c.amplitude_index()
                    if k is not None:
                        c.sd_p[k] *= ratio
                        msg += f", N x {ratio:.3g}"
        p.sync_rows()
        self._status(f"Suggested values for {f.name}: {msg}")
        self._schedule()

    # ------------------------------------------------------------------ plot
    def showEvent(self, event):
        self._shut = False                     # shown again after a close
        super().showEvent(event)
        if not getattr(self, "_sized", False):
            self._sized = True
            QtCore.QTimer.singleShot(0, self._default_dock_sizes)

    # ------------------------------------------------------------------ panel layout of the last session
    @staticmethod
    def _layout_path():
        from ..core import settings as prefs
        return os.path.join(os.path.dirname(prefs.settings_path()), "studio_layout.json")

    @staticmethod
    def _session_path():
        from ..core import settings as prefs
        return os.path.join(os.path.dirname(prefs.settings_path()), "studio_session" + project.SUFFIX)

    def save_session(self):
        """Keep the panel arrangement (moved, stacked, detached, hidden panels) and the work itself -- the
        model with its parameters, the data sets, the fit settings -- for the next start."""
        import json
        try:
            p = self._layout_path()
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w", encoding="utf-8") as fh:
                json.dump({"dock_state": self.dock_state()}, fh)
        except (OSError, TypeError, ValueError):
            pass
        if self._busy or not self.panels():      # a fit is running / nothing to keep: keep the last session
            return
        try:
            d = project.to_dict(self)
            d["project_path"] = self.project_path
            tmp = self._session_path() + ".tmp"
            with open(tmp, "w", encoding="utf-8") as fh:
                json.dump(d, fh)
            os.replace(tmp, self._session_path())        # never a half-written session
        except Exception:  # noqa: BLE001 -- the session is a convenience
            pass

    def restore_session(self, content=True):
        """The last session: panel arrangement, model, parameters, data sets and fit settings. Nothing is
        calculated: the curve is computed when Calculate is pressed (the button shows ``Calculate *``).
        ``content=False``: the panel arrangement only (a model or project was asked for)."""
        import json
        ok = False
        d = None
        if content:
            try:
                with open(self._session_path(), encoding="utf-8") as fh:
                    d = json.load(fh)
            except (OSError, ValueError):
                d = None
        if d:
            auto, self._autocalc = getattr(self, "_autocalc", True), False     # restored, not calculated
            try:
                project.load_dict(self, d)
                self.project_path = d.get("project_path") or None
                if self.project_path:
                    self.setWindowTitle(f"pySASfit model explorer - {os.path.basename(self.project_path)}")
                self._status("last session restored (model and data); press Calculate to compute the curve")
                ok = True
            except Exception as exc:  # noqa: BLE001 -- e.g. functions missing in this SASfit installation
                self._status(f"last session not restored: {type(exc).__name__}: {exc}", error=True)
            finally:
                self._autocalc = auto
            self._timer.stop()
            self._pending = True
            if hasattr(self, "calc_btn"):
                self.calc_btn.setText("Calculate *")
            self._show_data_only()
        try:
            with open(self._layout_path(), encoding="utf-8") as fh:
                st = json.load(fh).get("dock_state")
        except (OSError, ValueError, AttributeError):
            return ok
        self._sized = True                    # no default sizes over the restored arrangement
        return bool(self.restore_dock_state(st)) or ok

    def _show_data_only(self):
        """Scale the plot to the data of the restored session (the model curve is not calculated yet)."""
        try:
            if self.datasets:
                self.ax.relim()
                self.ax.autoscale_view()
            self.canvas.draw_idle()
        except Exception:  # noqa: BLE001 -- a drawing nicety
            pass

    def forget_session(self):
        for p in (self._layout_path(), self._session_path()):
            try:
                os.remove(p)
            except OSError:
                pass

    def shutdown(self):
        """Called by the pySASfit launcher when it closes, and by closeEvent: no new background calculation, a
        running one is waited for, then the session is saved. The calculation threads belong to the window, and one
        still running when the window is destroyed aborts Python. Before 2026-12-24 the launcher did not wait (only
        closeEvent did), and a calculation started by the debounce timer after the close could still run: crashes
        in the clean-up of the GUI tests (tests/conftest.py), now and then."""
        self._shut = True
        self._timer.stop()
        self.wait_calc()
        self._timer.stop()                     # wait_calc may have started it for collected changes
        self.save_session()

    def closeEvent(self, event):
        self.shutdown()
        super().closeEvent(event)

    def _default_dock_sizes(self):
        """Start sizes in proportion to the window, so that the I(q) plot keeps a useful size on a laptop
        (1600 × 1000: model 560, plot ≈ 650, size distributions 390; the fit panel a third of the height)."""
        W, H = max(self.width(), 900), max(self.height(), 600)
        try:
            self.resizeDocks([self.model_dock, self.dist_dock],
                             [int(min(max(0.35 * W, 420), 640)), int(min(max(0.24 * W, 280), 460))],
                             QtCore.Qt.Orientation.Horizontal)
            self.resizeDocks([self.fit_dock], [int(min(max(0.32 * H, 220), 420))], QtCore.Qt.Orientation.Vertical)
        except Exception:  # noqa: BLE001 -- a layout nicety
            pass

    def _on_scales(self, *_):
        self.ax.set_xscale("log" if self.logx.isChecked() else "linear")
        if self.logy.isChecked():
            self.ax.set_yscale("log", nonpositive="mask")
        else:
            self.ax.set_yscale("linear")
        self._update_labels()
        self._schedule()

    def _update_labels(self, *_):
        unit = self.units.currentText()
        kind = self._tr_settings(None).get("kind", "none") if hasattr(self, "transform_box") else "none"
        if getattr(self, "_shown_domain", "q") == "delta":
            label = f"spin-echo length δ ({LENGTH_OF_Q_UNIT.get(unit, unit)})"
        else:
            label = f"q ({unit})"
        shown, hidden = (self.ax_res, self.ax) if self._res_visible else (self.ax, self.ax_res)
        shown.set_xlabel(label)
        hidden.set_xlabel("")
        self.ax.set_ylabel({"sesans": "G(δ) − G(0)", "sesans_p": "P/P0", "msas": "I(q)  [MSAS]"}
                           .get(kind, "I(q)"))
        titles = []
        for p in self.panels():
            parts = [p.funcs[r].info.label for r in ("sd", "ff", "sq") if p.funcs[r] is not None]
            if parts:
                titles.append(" · ".join(parts))
        if titles:
            title = "  +  ".join(titles)
            self.setWindowTitle(f"pySASfit model explorer - {title}")
            self.ax.set_title(title, fontsize=10)
        self.canvas.draw_idle()

    def _schedule(self, *_):
        #AUTOMATIC RECALCULATION IS OPTIONAL. Every parameter change funnels
        #through here -- sliders, spin boxes, the Q range, the tab selection,
        #contribution panels -- and starts a 40 ms debounce. That is right
        #for a sphere and wrong for anything expensive: a model taking
        #seconds per curve makes the interface unusable, since each keystroke
        #queues another full calculation.
        #
        #With auto-calculate off the request is remembered rather than
        #dropped, so pressing Calculate afterwards redraws once with
        #everything that changed in the meantime.
        if not getattr(self, "_autocalc", True):
            self._pending = True
            if hasattr(self, "calc_btn"):
                #Say so, rather than leaving the plot silently stale. A
                #curve that no longer matches the controls is worse than a
                #slow one.
                self.calc_btn.setText("Calculate *")
            return
        if not self._busy:
            self._calc_again = True  # the curve is wanted (now or after the running calculation)
            self._timer.start()

    def _on_autocalc(self, on):
        """Auto-calculate toggled: catch up immediately when switched on."""
        self._autocalc = bool(on)
        if self._autocalc:
            self._calc_button()

    def _calc_button(self, *_):
        """Calculate (button): now, in the background."""
        self._pending = False
        if hasattr(self, "calc_btn"):
            self.calc_btn.setText("Calculate")
        if not self._busy:
            self._start_calc()

    def calculating(self):
        """A background calculation is running."""
        return self._calc is not None

    def wait_calc(self):
        """Wait for a running background calculation and draw its result (before any calculation in the window's
        thread). Changes collected meanwhile are calculated later (debounce timer), not now."""
        th = self._calc
        if th is None:
            return
        if th.isRunning():
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
            try:
                th.wait()
            finally:
                QtWidgets.QApplication.restoreOverrideCursor()
        self._calc_done(th, th.job, th.result, restart=False)  # the queued signal is ignored afterwards

    def _on_timer(self):
        """Debounce timer: the curve if something changed, then a waiting 2D map."""
        self._start_next()

    def queue_map(self):
        """The 2D map wants an update: calculated in the background after the curve (one calculation at a time)."""
        self._map_pending = True
        if self._calc is None and not self._busy and not self._timer.isActive():
            self._start_next()

    def map_model_copy(self):
        """``(model, intensity)`` for the 2D map: a copy of the mixture and I(q) of it in the plot mode (no Qt)."""
        mode = self.mode_combo.currentData()
        model = _copy_model(self.model_for(None))
        model.resolution = None  # the map shows the model itself, not smeared
        if mode == "S":
            p = self.current_panel()
            c = p.contrib if p is not None else None
            if c is None or c.sq is None:
                raise ValueError("the current contribution has no structure factor")
            sq, sq_p = c.sq, np.array(c.sq_p, dtype=float, copy=True)
            return model, lambda q: np.asarray(sq.evaluate_p(q, sq_p), dtype=float)
        return model, lambda q: self._compute_model(q, model, mode)[0]

    def _start_next(self):
        """After a calculation: the curve first (changes collected), then the 2D map."""
        if self._busy or self._calc is not None or self._shut:
            return
        if self._calc_again:
            self._start_calc()
        elif self._map_pending and hasattr(self, "map_panel"):
            self._map_pending = False
            try:
                job = self.map_panel.make_job()
            except Exception as exc:  # noqa: BLE001 -- shown in the panel
                self.map_panel.note.setText(f"{type(exc).__name__}: {exc}")
                return
            if job is None:
                return
            job["kind"], job["struct_gen"], job["pairs"] = "map", self._struct_gen, []
            th = _CalcThread(job["run"], self)
            th.job = job
            th.done.connect(lambda res, job=job, th=th: self._calc_done(th, job, res))
            self._calc = th
            self.map_panel.note.setText("calculating the 2D map …")
            th.start()

    def _start_calc(self):
        """Start the calculation of the curve in the background (or remember to do so after the running one)."""
        if not self.has_model() or self._busy or self._shut:
            return
        if self._calc is not None:
            self._calc_again = True
            return
        self._calc_again = False
        self._calc_t0 = time.perf_counter()
        try:
            job = self._make_job(background=True)
        except Exception as exc:  # noqa: BLE001 -- keep the last good curve on screen
            self._status(f"{type(exc).__name__}: {exc}", error=True)
            return
        job["kind"] = "curve"
        th = _CalcThread(job["run"], self)
        th.job = job
        th.done.connect(lambda res, job=job, th=th: self._calc_done(th, job, res))
        self._calc = th
        self._status("calculating …")
        th.start()

    def _calc_done(self, th, job, res, restart=True):
        if self._calc is not th:
            return
        th.wait()
        th.deleteLater()
        self._calc = None
        if job.get("kind") == "map":
            if job["struct_gen"] == self._struct_gen and not self._busy:
                job["finish"](res)
            else:
                self._map_pending = True  # obsolete: again with the new model
        elif job["struct_gen"] == self._struct_gen and not self._busy:
            for live, cp in job["pairs"]:
                live.last_integration = getattr(cp, "last_integration", None)
            if isinstance(res, Exception):
                self._status(f"{type(res).__name__}: {res}", error=True)
            else:
                self._finish(job, res, self._calc_t0)
        if (self._calc_again or self._map_pending) and not self._busy:
            if restart:
                self._start_next()
            else:
                self._timer.start()

    def _force_calc(self, *_):
        """Calculate now, whatever the auto setting."""
        self._pending = False
        if hasattr(self, "calc_btn"):
            self.calc_btn.setText("Calculate")
        if not self._busy:
            self._redraw()

    def _q(self):
        try:
            lo, hi = float(self.qmin.text()), float(self.qmax.text())
        except ValueError:
            raise ValueError("Q min and Q max must be numbers") from None
        if not hi > lo:
            raise ValueError("Q max must be larger than Q min")
        n = self.npoints.value()
        if self.logx.isChecked():
            if lo <= 0:
                raise ValueError("Q min must be > 0 for a logarithmic q axis")
            return np.geomspace(lo, hi, n)
        return np.linspace(lo, hi, n)

    def _compute(self, q, k=None):
        """``(total, parts)``: I(q) of the model of data set ``k`` (None: the whole mixture) and scale_i * I_i(q) of every
        contribution (None for a contribution not assigned to data set ``k``)."""
        self.wait_calc()
        if k is not None:
            model = self.model_for(k)
            with multidata.overridden(model, self.overrides_for(k)):
                return self._compute_model(q, model)
        mode = self.mode_combo.currentData()
        if mode == "S":  # structure factor of the current contribution alone: no scale, no background
            p = self.current_panel()
            c = p.contrib if p is not None else None
            if c is None or c.sq is None:
                raise ValueError("the current contribution has no structure factor")
            return np.asarray(c.sq.evaluate_p(q, c.sq_p), dtype=float), []
        return self._compute_model(q, self.model_for(None))

    def _compute_model(self, q, model, mode=None):
        """``(total, parts)`` of ``model`` at ``q``: P*S or P (structure factors left out), with its transform.

        The parts are scale_i * I_i(q) (MSAS: the single scattering of each contribution; SESANS G(δ)-G(0): the
        transform of each contribution; SESANS P/P0: none). ``mode``: None = the plot mode of the window. Uses no Qt
        object when ``mode`` is given (background calculation)."""
        if mode is None:
            mode = self.mode_combo.currentData()
        if mode == "S":
            return self._compute(q)
        removed = []
        if mode == "P":  # without the structure factors
            for c in model.contributions:
                if getattr(c, "sq", None) is not None:
                    removed.append((c, c.sq))
                    c.sq = None
        try:
            t = model.transform
            n = len(model.contributions)
            if t is not None and t.domain == "delta":
                total = np.asarray(model.intensity(q), dtype=float)
                if model.is_linear:
                    comps, _bg = model.components(q)
                    parts = [sc * v if model.is_active(i) else None
                             for i, (sc, v) in enumerate(zip(model.scales, comps))]  # fmt: skip
                else:
                    parts = [None] * n
                return total, parts
            parts = []
            x, W = model.smearing(q)  # q resolution of the data set
            for i, (sc, c) in enumerate(zip(model.scales, model.contributions)):
                if not model.is_active(i):
                    parts.append(None)
                    continue
                with model._pol_active():  # polarised neutrons: the quantity of the data set
                    v = sc * model._contribution_intensity(c, x)
                parts.append(v if W is None else W @ v)
            pf = model.particle_factor(q) if hasattr(model, "particle_factor") else None
            if pf is not None:  # correction factor C(q) on the whole model: also on the parts shown
                parts = [None if pt is None else pt * pf for pt in parts]
            if t is not None:  # MSAS: the total with multiple scattering, the parts are single scattering
                return np.asarray(model.intensity(q), dtype=float), parts
            total = np.zeros(np.shape(q)) + model._background(q)
            for pt in parts:
                if pt is not None:
                    total = total + pt
            return total, parts
        finally:
            for c, sq in removed:
                c.sq = sq

    def _power_term(self, q):
        A = self.bgA_row.value
        return A * np.asarray(q, dtype=float) ** (-self.bgalpha_row.value) if A else 0.0

    def _redraw(self):
        """Calculate and draw now, in the window's thread (the automatic recalculation runs in the background)."""
        if not self.has_model() or self._busy:
            return
        self.wait_calc()
        t0 = time.perf_counter()
        try:
            job = self._make_job(background=False)
            res = job["run"]()
        except Exception as exc:  # noqa: BLE001 -- keep the last good curve on screen
            self._status(f"{type(exc).__name__}: {exc}", error=True)
            return
        self._finish(job, res, t0)

    def _make_job(self, background):
        """Everything the calculation needs, read from the controls now. ``background``: copies of the models (the
        controls may change them while the calculation runs) and a ``run`` that touches no Qt object."""
        self._apply_links_to_rows()
        q = self._q()
        full = self._data_q() is not None
        mode = self.mode_combo.currentData()
        dom = self._shown_domain
        cur = self.current_ds
        pairs = []

        def snap(m):
            if not background:
                return m
            m2 = _copy_model(m)
            pairs.extend(zip(m.contributions, m2.contributions))
            return m2

        if mode == "S":  # structure factor of the current contribution alone: no scale, no background
            p = self.current_panel()
            c = p.contrib if p is not None else None
            if c is None or c.sq is None:
                raise ValueError("the current contribution has no structure factor")
            sq, sq_p = c.sq, np.array(c.sq_p, dtype=float, copy=True)

            def compute_model(qq, _model, _mode):
                return np.asarray(sq.evaluate_p(qq, sq_p), dtype=float), []
        else:
            compute_model = self._compute_model
        if not self.datasets:
            model = snap(self.model_for(None)) if mode != "S" else None

            def run():
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    I, parts = compute_model(q, model, mode)
                bgc = _background_part(model, q) if model is not None else None
                return {"I": I, "parts": parts, "curves": {}, "Id": None, "caught": caught, "Dparts": None,
                        "bg_curve": bgc}  # fmt: skip
        else:
            sets = []
            for k, d in enumerate(self.datasets):
                sets.append((k, d.get("domain", "q"), np.asarray(d["q"], float), snap(self.model_for(k)),
                             dict(self.overrides_for(k))))  # fmt: skip

            def run():
                curves, Id, parts, Dparts, bgc = {}, [], [], [], None
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    for k, domain, dq, model, ov in sets:
                        with multidata.overridden(model, ov):
                            if domain == dom:
                                qq = np.concatenate([q, dq]) if full else q
                                both, pk = compute_model(qq, model, mode)
                                curves[k] = both[: q.size]
                                Id.append(both[q.size:] if full else None)
                                # the contributions and the background at the data points (subtract from data)
                                Dparts.append(([None if p is None else p[q.size:] for p in pk],
                                               _background_part(model, dq)) if full else None)  # fmt: skip
                                if k == cur:
                                    bgc = _background_part(model, q)
                            else:  # a data set on the other axis (q or δ): only its points, for chi²
                                curves[k] = None
                                Id.append(compute_model(dq, model, mode)[0] if full else None)
                                Dparts.append(None)
                                pk = []
                        if k == cur:
                            parts = [None if p is None else p[: q.size] for p in pk]
                return {"I": curves[cur], "parts": parts, "curves": curves, "Id": Id, "caught": caught,
                        "Dparts": Dparts, "bg_curve": bgc}  # fmt: skip

        return {"q": q, "run": run, "pairs": pairs, "struct_gen": self._struct_gen}

    def _finish(self, job, res, t0):
        """Draw the result of a calculation (window's thread)."""
        q, I, parts, curves, Id, caught = job["q"], res["I"], res["parts"], res["curves"], res["Id"], res["caught"]
        if self.logy.isChecked() and not np.any(I > 0):  # matplotlib cannot draw a log axis without positive values
            self._status("no positive values to show on the logarithmic I axis (switch 'log I' off)", error=True)
            return
        self._last = (q, I)
        shown = [k for k, d in enumerate(self.datasets) if d.get("domain", "q") == self._shown_domain]
        multi = len(shown) > 1
        self.line.set_data(q, I)
        self.line.set_visible(not multi)
        for k, d in enumerate(self.datasets):
            self._set_points_visible(d, k in shown)
            if multi and curves.get(k) is not None:
                if d.get("line") is None:
                    (d["line"],) = self.ax.plot([], [], lw=1.6, color=self._colour(k), zorder=3)
                d["line"].set_data(q, curves[k])
                d["line"].set_visible(True)
            elif d.get("line") is not None:
                d["line"].set_visible(False)
        self._update_single(q, parts)
        if multi or self.single_line.get_visible():
            hs = [h for h in self.ax.get_lines() + [d["artist"] for d in self.datasets if d.get("artist") is not None]
                  if self._artist_visible(h) and not str(h.get_label()).startswith("_")]
            if hs:
                self.ax.legend(handles=hs, fontsize=8, loc="best")
        elif self.ax.get_legend() is not None:
            self.ax.get_legend().remove()
        t_calc = time.perf_counter() - t0
        slow = []  # steps in the window's thread that took long (shown in the status line)

        def step(name, fn, *a):
            ts = time.perf_counter()
            out = fn(*a)
            dt = time.perf_counter() - ts
            if dt > SLOW_STEP_S:
                slow.append(f"{name} {dt:.2f} s")
            return out

        step("parts", self._update_parts, q, parts)
        sub_note = step("subtracted", self._update_subtracted, q, I, parts, res.get("Dparts"), res.get("bg_curve"))
        step("background", self._update_background, q)
        step("size distributions", self._update_distributions)
        fit_note = step("residuals", self._update_residuals, Id)
        if sub_note:
            fit_note = f"{fit_note}; {sub_note}" if fit_note else sub_note
        step("fit table", self.fit_panel.refresh_values)
        if self.autoscale.isChecked():
            self.ax.relim(visible_only=True)
            self.ax.autoscale_view()
        self.canvas.draw_idle()
        if hasattr(self, "map_panel"):
            self.map_panel.request()
        msg = f"{q.size} points in {t_calc * 1e3:.0f} ms"
        if slow:
            msg += " - window busy: " + ", ".join(slow)
        infos = [p.contrib.last_integration for p in self.models() if p.contrib.sd is not None and p.contrib.last_integration]
        if infos:
            msg += f" ({infos[0]['method']}, {sum(i['neval'] for i in infos)} evaluations of the form factor)"
        if fit_note:
            msg += f" - {fit_note}"
        msg += self._transform_note() + self._resolution_note()
        bad = int(np.count_nonzero(~np.isfinite(I)))
        if bad:
            msg += f" - {bad} non-finite values"
        if caught:
            msg += f" - warning: {caught[0].message}"
        self._status(msg, error=bool(bad))

    def _update_parts(self, q, parts):
        """Dotted curve of every contribution (only for a mixture; with several data sets those of the current one)."""
        show = self.show_parts.isChecked() and sum(p is not None for p in parts) > 1
        while len(self._part_lines) < len(parts):
            k = len(self._part_lines)
            (ln,) = self.ax.plot([], [], ls=":", lw=1.2, color=f"C{k + 1}", zorder=2)
            self._part_lines.append(ln)
        for k, ln in enumerate(self._part_lines):
            if show and k < len(parts) and parts[k] is not None:
                ln.set_data(q, parts[k])
                ln.set_visible(True)
            else:
                ln.set_visible(False)

    # ------------------------------------------------------------- transform (SASfit: I(Q), SESANS, MSAS)
    def _tr_settings(self, k=None):
        """Transform settings of data set ``k`` (None: the current one; without data those of the box)."""
        if k is None:
            k = self.current_ds if self.datasets else None
        if k is None or not 0 <= k < len(self.datasets):
            return self._tr_global
        return self.datasets[k].setdefault("transform", default_settings())

    def domain(self, k=None):
        """``"q"`` or ``"delta"`` (SESANS) of data set ``k`` (None: the current one / the box without data)."""
        return domain_of(self._tr_settings(k))

    def transform_for(self, k=None):
        """The :mod:`~pysasfit.studio.hankel` transform of data set ``k`` (None: current / box), or None for I(q).
        The object is kept while the settings stay the same, so its weight matrices are reused."""
        if k is None and self.datasets:
            k = self.current_ds
        d = self.datasets[k] if k is not None and 0 <= k < len(self.datasets) else None
        s = self._tr_settings(k)
        ses = d.get("sesans") if d is not None else None
        lam = ses.get("lam") if ses else None
        key = repr(sorted(s.items())) + (f"|{id(lam)}|{d['q'].size}" if lam is not None else "")
        slot = "g" if d is None else id(d)
        old = self._tr_objs.get(slot)
        if old is not None and old[0] == key:
            return old[1]
        t = build_transform(s, lam, d["q"] if lam is not None else None)
        self._tr_objs[slot] = (key, t)
        return t

    @staticmethod
    def _file_lambda(d):
        lam = (d or {}).get("sesans", {}) or {}
        lam = lam.get("lam") if isinstance(lam, dict) else None
        if lam is None or not np.size(lam) or not np.all(np.isfinite(lam)):
            return None
        return float(np.min(lam)), float(np.max(lam))

    def set_transform(self, kind=None, k=None, **settings):
        """Set the transform of data set ``k`` (None: current / without data): ``kind`` (``"none"``, ``"sesans"``,
        ``"sesans_p"``, ``"msas"``) and settings (``thickness``, ``wavelength``, ``norm``, ...)."""
        if k is not None and k != self.current_ds:
            s = self._tr_settings(k)
            new = {**s, **settings, **({"kind": kind} if kind else {})}
            if domain_of(new) != self.datasets[k].get("domain", "q"):
                raise ValueError(f"data set {k + 1}: the transform does not fit its data (q or spin-echo lengths)")
            s.update(new)
            if self.datasets[k].get("sesans"):
                self._apply_observable(k)
            self._schedule()
            return
        cur = {**self._tr_settings(None), **settings, **({"kind": kind} if kind else {})}
        self.transform_box.set_settings(cur, self._file_lambda(self.datasets[self.current_ds] if self.datasets else None))
        if not self._transform_edited():
            raise ValueError(self.status.text())

    def _transform_edited(self, *_):
        """The transform box changed: store its settings (current data set / without data), switch the axis."""
        try:
            new = self.transform_box.settings()
        except ValueError as exc:
            self._status(str(exc), error=True)
            return False
        old = self._tr_settings(None)
        d = self.datasets[self.current_ds] if self.datasets else None
        if d is not None and domain_of(new) != d.get("domain", "q"):
            what = "SESANS data (spin-echo lengths)" if d.get("domain") == "delta" else "q-dependent data"
            self.transform_box.set_settings(old, self._file_lambda(d))
            self._status(f"data set {self.current_ds + 1} holds {what}: its transform must be "
                         + ("H{…}/2π or Exp(λ²t·H{…}/2π)" if d.get("domain") == "delta" else "1 or MSAS"), error=True)
            return False
        old.clear()
        old.update(new)
        if d is not None and d.get("sesans"):
            self._apply_observable(self.current_ds)
        if domain_of(new) != self._shown_domain:
            self._set_domain(domain_of(new))
        self._show_resolution()
        self._update_labels()
        self._schedule()
        return True

    def _apply_observable(self, k):
        """A SESANS data set shows G(δ)-G(0) or P/P0, as its transform asks."""
        d = self.datasets[k]
        obs = "P" if self._tr_settings(k).get("kind") == "sesans_p" else "G"
        y, sig = d["sesans"][obs]
        if d.get("observable") != obs:
            d["I"], d["sigma"], d["observable"] = np.asarray(y, float), np.asarray(sig, float), obs
            self._draw_dataset_points(k)

    # ------------------------------------------------------------- q resolution
    def _res_settings(self, k=None):
        """Resolution settings of data set ``k`` (None: the current one; without data those of the box)."""
        if k is None:
            k = self.current_ds if self.datasets else None
        if k is None or not 0 <= k < len(self.datasets):
            return self._res_global
        return self.datasets[k].setdefault("resolution", default_resolution())

    def resolution_for(self, k=None):
        """The q resolution of data set ``k`` (None: current / box) as an object of :mod:`pysasfit.core.resolution`, or
        None (also with SESANS). It is kept while the settings stay the same, so its smearing matrices are reused."""
        if self.domain(k) == "delta":
            return None
        if k is None and self.datasets:
            k = self.current_ds
        d = self.datasets[k] if k is not None and 0 <= k < len(self.datasets) else None
        s = self._res_settings(k)
        if s["kind"] == "none":
            return None
        key, slot = tuple(sorted(s.items())), "g" if d is None else id(d)
        if self._res_objs.get(slot, (None,))[0] != key:
            self._res_objs[slot] = (key, build_resolution(s, *((None, None) if d is None else (d["q"], d.get("dq")))))
        return self._res_objs[slot][1]

    def set_resolution(self, kind=None, k=None, dq=None, **values):
        """Set the q resolution of data set ``k`` (None: current / without data): ``kind`` ``"none"``, ``"column"`` (σ_q of
        every point, the 4th column of the data) or ``"relative"`` (constant σ_q/q), and values (``percent``, ``fwhm``).
        ``dq``: σ_q of every point for a data set that has no such column. ValueError if the data set has none."""
        if k is None and self.datasets:
            k = self.current_ds
        d = self.datasets[k] if k is not None and 0 <= k < len(self.datasets) else None
        if d is not None and d.get("domain") == "delta":
            raise ValueError("SESANS data: their resolution is set in the Transform box")
        if dq is not None:
            if d is None:
                raise ValueError("dq belongs to the points of a data set: load data first")
            dq = np.broadcast_to(np.asarray(dq, float), d["q"].shape).copy()
        new = {**self._res_settings(k), **values, **({"kind": kind} if kind else {})}
        have = dq if dq is not None else (d or {}).get("dq")
        build_resolution(new, None if d is None else d["q"], have)  # raises for impossible settings
        if dq is not None:
            d["dq"], d["dq_from_file"] = dq, False
        if d is None:
            self._res_global = new
        else:
            d["resolution"] = new
            self._res_objs.pop(id(d), None)
        self._show_resolution()
        self._schedule()

    def load_dq(self, path, k=None):
        """σ_q of data set ``k`` (None: the current one) from the 4th column of a data file, e.g. in a project saved
        without it: the values at the same q, interpolated for other q. ValueError if the file does not fit."""
        from ..core.io import load_data

        d = self.datasets[self.current_ds if k is None else k]
        try:
            scale = float(self.fit_panel.q_scale.text().replace(",", "."))
        except ValueError:
            scale = 1.0
        q, _I, _s, dq = load_data(path, q_scale=scale)
        name = os.path.basename(str(path))
        problem = dq_problem(q, dq)
        if problem:
            raise ValueError(f"{name}: {problem}")
        if d["q"].min() < 0.99 * q.min() or d["q"].max() > 1.01 * q.max():
            raise ValueError(f"{name} covers q = {q.min():.4g} … {q.max():.4g}, the data set {d['q'].min():.4g} … "
                             f"{d['q'].max():.4g}: another file, or another unit of q (q × in the Fit panel)?")
        self.set_resolution("column", k, dq=PointResolution(dq, q=q).sigma(d["q"]))

    def _choose_dq_file(self):
        fn, _ = QtWidgets.QFileDialog.getOpenFileName(self, "σ_q (4th column) from a data file", "",
                                                      "Data files (*.dat *.txt *.csv *.*);;All files (*)")  # fmt: skip
        if fn:
            try:
                self.load_dq(fn)
            except (ValueError, OSError) as exc:
                self._status(str(exc), error=True)

    def _show_resolution(self):
        """The settings of the current data set (without data: those of the window) in the box; none for SESANS."""
        d = self.datasets[self.current_ds] if self.datasets else None
        self.resolution_box.set_settings(self._res_settings(None), *((d["q"], d.get("dq")) if d is not None else ()))
        self.resolution_box.setVisible(self.domain(None) != "delta")

    def _resolution_edited(self, *_):
        new = self.resolution_box.settings()
        if self.datasets:
            self.datasets[self.current_ds]["resolution"] = new
        else:
            self._res_global = new
        self._schedule()

    def _resolution_note(self):
        """Status text of the resolution of the current data set."""
        if self.mode_combo.currentData() == "S" or self.resolution_for(None) is None:
            return ""
        d = self.datasets[self.current_ds] if self.datasets else {}
        return f" - smeared, {describe(self._res_settings(None), d.get('q'), d.get('dq')).split(', ')[0]}"

    # ------------------------------------------------------------- polarised neutrons
    def _pol_settings(self, k=None):
        """Polarisation settings of data set ``k`` (None: current / without data); None = not polarised."""
        if k is None:
            k = self.current_ds if self.datasets else None
        if k is None or not 0 <= k < len(self.datasets):
            return self._pol_global
        return self.datasets[k].get("polarisation")

    def polarisation_for(self, k=None):
        """The :class:`~pysasfit.studio.polarisation.Polarisation` of data set ``k`` (None: current / box) or None."""
        return build_polarisation(self._pol_settings(k))

    def set_polarisation(self, quantity=None, k=None, **values):
        """Set what data set ``k`` (None: current / without data) measures: ``quantity`` ("none", "unpolarised",
        "off", "on", "plus", "minus", "difference", "pp", "mm", "pm", "mp") and values (``P``, ``f``, ``P_f``,
        ``form``, ``flipper_off_is_plus``, ``psi_H``, ``average``, ``source``)."""
        old = self._pol_settings(k) or {}
        new = {**old, **values, **({"quantity": quantity} if quantity else {})}
        if new.get("quantity") in (None, "none"):
            new = None
        else:
            new = build_polarisation(new).to_dict()
            src = dict(new.get("source") or {})
            for name in ("P", "f", "P_f"):
                if name in values and "source" not in values:
                    src[name] = "entered"
            new["source"] = src
        if k is None and self.datasets:
            k = self.current_ds
        if k is None or not 0 <= k < len(self.datasets):
            self._pol_global = new
        else:
            self.datasets[k]["polarisation"] = new
        if k is None or k == (self.current_ds if self.datasets else None):
            self.polarisation_box.set_settings(new)
        self._schedule()

    def _polarisation_edited(self, *_):
        try:
            new = self.polarisation_box.settings()
        except ValueError as exc:
            self._status(str(exc), error=True)
            return False
        if self.datasets:
            self.datasets[self.current_ds]["polarisation"] = new
        else:
            self._pol_global = new
        self._schedule()
        return True

    def _load_tr(self, k=None):
        """Show the transform of data set ``k`` (None: without data) in the box; switch the axis if needed."""
        d = self.datasets[k] if k is not None and 0 <= k < len(self.datasets) else None
        if hasattr(self, "polarisation_box"):
            self.polarisation_box.set_settings(self._pol_settings(k))
        s = self._tr_settings(k) if d is not None else self._tr_global
        self.transform_box.set_settings(s, self._file_lambda(d))
        if domain_of(s) != self._shown_domain:
            self._set_domain(domain_of(s))
        self._show_resolution()
        self._update_labels()

    def _set_domain(self, new):
        """The x axis changes between q and the spin-echo length δ: each keeps its own range (and log I)."""
        old = self._shown_domain
        self._ranges[old] = (self.qmin.text(), self.qmax.text(), self.logy.isChecked())
        self._shown_domain = new
        xs = [d["q"] for d in self.datasets if d.get("domain", "q") == new]
        if new in self._ranges:
            lo, hi, logy = self._ranges[new]
        elif xs:
            allx = np.concatenate(xs)
            lo, hi, logy = f"{allx.min() * 0.9:.3g}", f"{allx.max() * 1.1:.3g}", new == "q"
        else:
            lo, hi, logy = ("0.01", "1", True) if new == "q" else ("10", "1e4", False)
        self.qmin.setText(lo)
        self.qmax.setText(hi)
        self.logy.blockSignals(True)
        self.logy.setChecked(bool(logy))
        self.logy.blockSignals(False)
        self._on_scales()

    @staticmethod
    def _artist_visible(a):
        if hasattr(a, "get_children") and not hasattr(a, "get_visible"):
            return any(c.get_visible() for c in a.get_children())
        if hasattr(a, "lines") and isinstance(getattr(a, "lines"), tuple):  # ErrorbarContainer
            line = a.lines[0]
            return line is not None and line.get_visible()
        return a.get_visible()

    @staticmethod
    def _set_points_visible(d, visible):
        a = d.get("artist")
        if a is None:
            return
        for c in a.get_children():
            c.set_visible(visible)

    # ------------------------------------------------------- subtract from data
    def subtraction_selected(self):
        """``(indices, background)``: the contributions (model index) and whether the background are subtracted."""
        idx = [i for i, p in enumerate(self.models()) if p.subtracted()]
        return idx, self.bg_panel.subtracted()

    def subtraction_label(self):
        idx, bg = self.subtraction_selected()
        names = [f"c{i + 1}" for i in idx] + (["background"] if bg else [])
        return ", ".join(names)

    def _remove_subtracted(self, d):
        a = d.get("sub")
        if a is not None:
            a.remove()
            d["sub"] = None

    def _update_subtracted(self, q, I, parts, dparts, bg_curve):
        """Open symbols: every data set minus the contributions (and the background) ticked "subtract from data";
        dashed: the model of the curve without them. Display only (the fit uses the data). Returns a status note."""
        idx, use_bg = self.subtraction_selected()
        self._subtracted = {}
        if not idx and not use_bg:
            for d in self.datasets:
                self._remove_subtracted(d)
            self.rest_line.set_visible(False)
            return ""
        label = self.subtraction_label()
        notes = []

        def removed(pp, bgv, n):
            out = np.zeros(n)
            for i in idx:
                if i >= len(pp) or pp[i] is None:
                    return None  # not available (e.g. SESANS P/P0)
                out = out + pp[i]
            if use_bg:
                if bgv is None:
                    return None
                out = out + bgv
            return out

        # dashed: the model without the subtracted parts (the curve of the data set shown)
        rest = removed(parts, bg_curve, np.size(q)) if parts is not None else None
        if rest is not None and self.mode_combo.currentData() == "PS":
            self.rest_line.set_data(q, np.asarray(I, float) - rest)
            self.rest_line.set_label(f"model − {label}")
            self.rest_line.set_visible(True)
        else:
            self.rest_line.set_visible(False)
        hidden = 0
        for k, d in enumerate(self.datasets):
            self._remove_subtracted(d)
            dp = dparts[k] if dparts is not None and k < len(dparts) else None
            if dp is None or d.get("domain", "q") != self._shown_domain:
                continue
            sub = removed(dp[0], dp[1], np.size(d["q"]))
            if sub is None:
                notes.append(f"{d['name']}: the subtracted parts are not available here")
                continue
            Is = np.asarray(d["I"], float) - sub
            self._subtracted[k] = (np.asarray(d["q"], float), Is, np.asarray(d["sigma"], float), label)
            err = np.where(np.isfinite(d["sigma"]) & (d["sigma"] > 0), d["sigma"], 0.0)
            col = self._colour(k)
            d["sub"] = self.ax.errorbar(
                d["q"], Is, yerr=err, fmt="o", ms=3.5, mfc="none", mec=col, mew=0.9, color=col, ecolor="0.8",
                elinewidth=0.6, zorder=1, label=f"{d['name']} − {label}",
            )  # fmt: skip
            if self.logy.isChecked():
                hidden += int(np.count_nonzero(~(Is > 0) & np.isfinite(Is)))
        if not self.datasets:
            notes.append("subtract from data: load data to see them")
        if hidden:
            notes.append(f"{hidden} subtracted points ≤ 0 not shown on the log axis")
        return "; ".join(notes)

    def export_subtracted(self, path=None):
        """Write the data minus the subtracted contributions (q, I − subtracted, sigma, σ_q, I) of every data set to text
        files; ``path``: a file (one data set) or a folder; None asks. Returns the files written. The 4th column is the
        q resolution as in every data file (0: not known)."""
        if not self._subtracted:
            self._status("nothing subtracted: tick 'subtract from data' in a contribution or the background tab, with "
                         "data loaded", error=True)  # fmt: skip
            return []
        if path is None:
            if len(self._subtracted) == 1:
                k = next(iter(self._subtracted))
                base = os.path.splitext(self.datasets[k]["name"])[0] + "_subtracted.dat"
                path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export subtracted data", base,
                                                                "Text (*.dat *.txt);;All files (*)")  # fmt: skip
            else:
                path = QtWidgets.QFileDialog.getExistingDirectory(self, "Folder for the subtracted data sets")
            if not path:
                return []
        out = []
        for k, (qd, Is, sd, label) in self._subtracted.items():
            d = self.datasets[k]
            fn = path if not os.path.isdir(path) else os.path.join(
                path, os.path.splitext(os.path.basename(d["name"]))[0] + "_subtracted.dat")
            header = (f"{d['name']} minus {label} (pySASstudio model explorer, values of the model at the time of the "
                      f"export)\nq I_subtracted sigma sigma_q I_data")  # fmt: skip
            res = self.resolution_for(k)  # as used for the model, in standard deviations
            np.savetxt(fn, np.column_stack([qd, Is, sd, np.zeros(qd.size) if res is None else res.sigma(qd),
                                            np.asarray(d["I"], float)]), header=header, encoding="utf-8")  # fmt: skip
            out.append(fn)
        self._status(f"subtracted data written: {', '.join(os.path.basename(f) for f in out)}")
        return out

    def _update_single(self, q, parts):
        """MSAS: the single-scattering curve (dash-dotted) next to the one with multiple scattering."""
        kind = self._tr_settings(None).get("kind")
        show = kind == "msas" and self.mode_combo.currentData() != "S" and any(p is not None for p in parts)
        if show:
            single = sum(p for p in parts if p is not None) + ModelFunction(
                [], **self.bg_panel.model_kwargs())._background(np.asarray(q, dtype=float))
            self.single_line.set_data(q, single)
        self.single_line.set_visible(bool(show))

    def _transform_note(self):
        """Status text of the transform of the current data set (Σt of MSAS); the Q points and their error go to the box."""
        t = self.transform_for(None)
        if t is None:
            return ""
        info, points = getattr(t, "info", {}), ""
        if info:
            points = f"{info['points']} points of I(Q)"
            if np.isfinite(info["error"]):
                points += f", estimated error {100 * info['error']:.1g} %"
            if not info["complete"]:
                points += "; I(Q) falls too slowly for a complete G(0): set the largest Q or θ of the detector"
        if t.kind == "msas" and t.last_tau is not None:
            tau = t.last_tau
            self.transform_box.show_info(f"Σt = λ²t·G(0) = {tau:.4g}:  single scattering {tau * np.exp(-tau):.3g}, "
                                         f"multiple {1 - np.exp(-tau) - tau * np.exp(-tau):.3g} of the beam" + (f"  ({points})" if points else ""))
            return f" - MSAS: Σt = {tau:.3g}"
        if t.kind != "msas":
            self.transform_box.show_numerics(points)
        return ""

    # ------------------------------------------------------------ data, fit
    @property
    def data(self):
        """The first data set (dict q, I, sigma, name) or None."""
        return self.datasets[0] if self.datasets else None

    def set_data(self, q, I, sigma, name="data"):
        """Show one data set with the model (replaces the data sets; see :meth:`add_dataset` for several)."""
        self.clear_data()
        return self.add_dataset(q, I, sigma, name)

    def add_dataset(self, q, I, sigma, name="data", bg=None, transform=None, sesans=None, polarisation=None, dq=None,
                    resolution=None):  # fmt: skip
        """Add a data set (shown with its model curve and fitted together with the others); returns its index.

        ``transform``: its transform settings (see :mod:`pysasfit.studio.transform_panel`; default: those shown,
        if they fit the data). ``sesans``: a SESANS data set -- ``q`` are spin-echo lengths and the dictionary holds
        ``{"G": (y, sigma), "P": (y, sigma), "lam": wavelengths}`` (I, sigma are those of the transform's observable).
        ``polarisation``: what the data set measures with polarised neutrons (settings of
        :mod:`pysasfit.studio.polarisation_panel`; default: from the file, :func:`pysasfit.studio.polarisation.from_file`,
        else not polarised). ``dq``: the q resolution of every point (4th column of the file, standard deviation).
        ``resolution``: how the model is smeared (settings of :mod:`pysasfit.core.resolution_box`; default: with
        ``dq`` if there is a usable one, else the constant σ_q/q of the data set shown if it has one, else not).
        """
        q, I = np.asarray(q, float), np.asarray(I, float)
        sigma = np.full(q.shape, np.nan) if sigma is None else np.asarray(sigma, float)
        dq = None if dq is None or sesans else np.broadcast_to(np.asarray(dq, float), q.shape)
        ok = np.isfinite(q) & np.isfinite(I) & (q > 0)
        if not ok.any():
            raise ValueError("no data points with q > 0")
        q, I, sigma = q[ok], I[ok], sigma[ok]
        dq = None if dq is None else dq[ok]
        domain = "delta" if sesans else "q"
        cur, usable = self._res_settings(None), not dq_problem(q, dq)
        if resolution is not None:
            res = {**default_resolution(), **dict(resolution)}
            if res["kind"] == "column" and not usable:
                res["kind"] = "none"
        elif usable:
            res = default_resolution("column", fwhm=cur["kind"] == "column" and cur["fwhm"])
        else:
            res = dict(cur) if cur["kind"] == "relative" and domain == "q" else default_resolution()
        if sesans:
            sesans = dict(sesans)
            for key in ("G", "P"):
                if sesans.get(key) is not None:
                    sesans[key] = tuple(np.asarray(v, float)[ok] for v in sesans[key])
            if sesans.get("lam") is not None:
                sesans["lam"] = np.asarray(sesans["lam"], float)[ok]
        if transform is not None:
            tr = {**default_settings(), **dict(transform)}
        elif domain == "delta":
            tr = default_settings("sesans")
        else:
            cur = self._tr_settings(None)
            tr = dict(cur) if domain_of(cur) == "q" else default_settings()
        if domain_of(tr) != domain:
            raise ValueError("the transform does not fit the data (SESANS needs spin-echo lengths, I(q) and MSAS q)")
        k = len(self.datasets)
        if k == 0:
            first = self.bg_panel.state()
        else:
            self._store_bg()
            first = dict(self.datasets[self.current_ds]["bg"])
        if bg is not None:
            bg = self._global_bg_settings(full_state(bg))
        if bg is not None and k == self.current_ds:
            self.bg_panel.set_state(bg)
        d = {"q": q, "I": I, "sigma": sigma, "name": os.path.basename(str(name)), "bg": dict(bg or first), "path": str(name),
             "artist": None, "line": None, "res": None, "domain": domain, "transform": tr, "sesans": sesans,
             "dq": dq, "dq_from_file": os.path.isfile(str(name)), "resolution": res}  # fmt: skip
        if polarisation is None and os.path.isfile(str(name)):
            from .polarisation import from_file

            found = from_file(str(name))
            polarisation = found.to_dict() if found is not None else None
        d["polarisation"] = dict(polarisation) if polarisation else None
        if sesans:
            d["observable"] = "P" if tr["kind"] == "sesans_p" else "G"
        self.datasets.append(d)
        for j in range(len(self.datasets)):  # colours and legend labels depend on the number of data sets
            self._draw_dataset_points(j)
        all_q = np.concatenate([x["q"] for x in self.datasets if x.get("domain", "q") == domain])
        rng = (f"{all_q.min() * 0.9:.3g}", f"{all_q.max() * 1.1:.3g}")  # the curve covers the data
        if domain == self._shown_domain:
            self.qmin.setText(rng[0])
            self.qmax.setText(rng[1])
        else:
            self._ranges[domain] = (*rng, domain == "q")
        if k == 0 or domain != self._shown_domain:  # show the new data set (its axis, its transform)
            if k != self.current_ds:
                self._store_bg()
                self.current_ds = k
                self._load_bg(k)
            self._load_tr(k)
        self._refresh_ds_combo()
        self.fit_panel.refresh_datasets()
        self._structure_changed()
        return k

    def _colour(self, k):
        return "0.25" if len(self.datasets) == 1 else f"C{k % 10}"

    def _draw_dataset_points(self, k):
        d = self.datasets[k]
        if d["artist"] is not None:
            d["artist"].remove()
        err = np.where(np.isfinite(d["sigma"]) & (d["sigma"] > 0), d["sigma"], 0.0)
        d["artist"] = self.ax.errorbar(
            d["q"], d["I"], yerr=err, fmt="o", ms=3, color=self._colour(k), ecolor="0.7", elinewidth=0.8, zorder=1,
            label=d["name"] if len(self.datasets) > 1 else None,
        )
        self.line.set_zorder(3)

    def remove_dataset(self, k):
        """Remove data set ``k`` (index from 0)."""
        if not 0 <= k < len(self.datasets):
            return
        self._store_bg()
        d = self.datasets.pop(k)
        self._tr_objs.pop(id(d), None)
        self._res_objs.pop(id(d), None)
        for key in ("artist", "line", "res", "sub"):
            if d.get(key) is not None:
                d[key].remove()
        self.overrides = {(j if j < k else j - 1): v for j, v in self.overrides.items() if j != k}
        for j in range(len(self.datasets)):  # colours follow the position
            self._draw_dataset_points(j)
            for key in ("line", "res", "sub"):
                if self.datasets[j].get(key) is not None:
                    self.datasets[j][key].remove()
                    self.datasets[j][key] = None
        self.current_ds = min(self.current_ds, max(len(self.datasets) - 1, 0))
        if self.datasets:
            self._load_bg(self.current_ds)
            self._load_tr(self.current_ds)
        else:
            self._show_residuals(False)
            self._load_tr(None)
        self._refresh_ds_combo()
        self.fit_panel.refresh_datasets()
        self.canvas.draw_idle()
        self._structure_changed()

    def clear_data(self):
        while self.datasets:
            self.remove_dataset(len(self.datasets) - 1)
        self.overrides = {}
        self._show_residuals(False)
        self._refresh_ds_combo()
        self.canvas.draw_idle()
        self._schedule()

    # background of the data sets: the rows show that of the current data set
    def _store_bg(self):
        if self.datasets and 0 <= self.current_ds < len(self.datasets):
            self.datasets[self.current_ds]["bg"] = self.bg_panel.state()

    def _global_bg_settings(self, bg):
        """``bg`` with the settings that are the same for all data sets: on/off, kind and target of the correction
        (its parameter values, e.g. the transmission, stay those of the data set)."""
        cur = self.bg_panel.state()
        out = full_state(bg)
        if out["bg_corr"] != cur["bg_corr"]:
            out["bg_corr_p"] = cur["bg_corr_p"]
        for key in ("bg_on", "bg_corr", "bg_corr_target"):
            out[key] = cur[key]
        return out

    def _load_bg(self, k):
        self.bg_panel.set_state(self._global_bg_settings(self.datasets[k]["bg"]))

    def background_of(self, k=None):
        """The background dictionary of data set ``k`` (None: the one shown), see :mod:`.background_panel`."""
        if k is None or not self.datasets or k == self.current_ds:
            return self.bg_panel.state()
        return self._global_bg_settings(self.datasets[k]["bg"])

    def background_from_model(self, model, k=None):
        """The background dictionary of data set ``k`` with the (fitted) values of ``model``: constant and power law
        only while the background is on (off, the model has 0), and the parameters of the correction."""
        bg = self.background_of(k)
        if bg["bg_on"]:
            bg.update(background=float(model.background), bg_A=float(model.bg_A), bg_alpha=float(model.bg_alpha))
        if bg["bg_corr"] and getattr(model, "bg_corr", None) is not None and bg["bg_corr_p"]:
            bg["bg_corr_p"] = [float(v) for v in model.bg_corr_p[: len(bg["bg_corr_p"])]]
        return bg

    def _bg_structure_changed(self):
        """On/off or the kind of correction changed: the same for all data sets; new fit table and tab title."""
        for d in self.datasets:
            d["bg"] = self._global_bg_settings(d["bg"])
        self._structure_changed()

    def _refresh_ds_combo(self):
        self.ds_combo.blockSignals(True)
        self.ds_combo.clear()
        for k, d in enumerate(self.datasets):
            self.ds_combo.addItem(f"{k + 1}: {d['name']}", k)
        self.ds_combo.setCurrentIndex(self.current_ds if self.datasets else -1)
        self.ds_combo.blockSignals(False)
        for w in self.ds_widgets:
            w.setVisible(len(self.datasets) > 1)

    def _ds_changed(self, i):
        if i < 0 or i == self.current_ds or i >= len(self.datasets):
            return
        self._store_bg()
        self.current_ds = i
        self._load_bg(i)
        self._load_tr(i)
        self._schedule()

    # model of a data set
    def model_for(self, k=None):
        """:class:`~pysasfit.studio.ModelFunction` of data set ``k`` (contributions assigned to it, its background);
        ``None``: the whole mixture with the background rows. The contributions are the live objects."""
        ms = self.models()
        n = len(self.datasets)
        active = [p.active_for(k, n) for p in ms]
        if all(active):
            active = None
        bg = self.background_of(k)
        return ModelFunction(
            [p.contrib for p in ms], scales=[p.scale_row.value for p in ms], active=active,
            transform=self.transform_for(k), polarisation=self.polarisation_for(k), resolution=self.resolution_for(k),
            **background_kwargs(bg),
        )  # fmt: skip

    def overrides_for(self, k):
        """``{address: value}`` that differ in data set ``k`` from the rows: parameters fitted separately per data
        set and links to global parameters that hold only in some data sets."""
        out = dict(self.overrides.get(k, {})) if k is not None else {}
        if k is None:
            return out
        try:
            links, glob = self.fit_panel.links(), self.fit_panel.global_values()
        except ValueError:
            return out
        amap = self.label_map()
        for ln in links:
            if ln.datasets is not None and k in ln.datasets and ln.target in amap and ln.names <= set(glob):
                try:
                    out[amap[ln.target]] = ln.value(glob)
                except (ValueError, ZeroDivisionError, OverflowError):
                    pass
        return out

    def label_map(self):
        """parameter label -> fit address (also ``c1.ff.R`` with a single contribution, and the address itself)."""
        out = {}
        single = len(self.models()) == 1
        for address, label, _lo, _hi in self.parameter_entries():
            out[label] = address
            out[address] = address
            if single and not label.startswith(("background", "bg.")):
                out["c1." + label] = address
        return out

    def _apply_links_to_rows(self):
        """Links to global parameters that hold in all data sets: the row takes factor * P and cannot be edited."""
        released = list(self._linked_rows)
        for r in released:
            r.set_editable(True)
        self._linked_rows = []
        if released:  # rows that a panel keeps disabled for its own reasons (distributed parameter, …)
            for p in self.panels():
                if p.contrib is not None:
                    p._update_enabled()
        try:
            links, glob = self.fit_panel.links(), self.fit_panel.global_values()
        except ValueError as exc:
            self.fit_panel.link_message(str(exc), error=True)
            return
        amap = self.label_map()
        bad = []
        model = self.model_for(None)
        from .fitting import locate

        for ln in links:
            if ln.target not in amap:
                bad.append(f"unknown parameter '{ln.target}'")
                continue
            missing = ln.names - set(glob)
            if missing:
                bad.append(f"unknown global parameter {', '.join(sorted(missing))}")
                continue
            if ln.datasets is not None:
                continue
            address = amap[ln.target]
            row = self._row(address)
            try:
                v = ln.value(glob)
            except (ValueError, ZeroDivisionError, OverflowError) as exc:
                bad.append(f"{ln.text}: {exc}")
                continue
            if row is None:
                continue
            if not (address.startswith(("scale.", "bg.corr.")) or address in ("background", "bg.A", "bg.alpha")):
                locate(model, address)[1](v)          # the parameter vector of the contribution
            row.set_value(v, emit=False)
            row.set_editable(False, f"{ln.target} {ln.describe()} (global parameter, Fit panel)")
            self._linked_rows.append(row)
        self.fit_panel.link_message("; ".join(bad), error=bool(bad))

    def _data_q(self):
        """q values of the data if the curve shown is the full model (so residuals make sense), else None."""
        if self.data is None or not self.has_model():
            return None
        if self.mode_combo.currentData() != "PS" and any(p.contrib.sq is not None for p in self.models()):
            return None
        return self.data["q"]

    def _show_residuals(self, show):
        if show == self._res_visible:
            return
        self._res_visible = show
        self.ax_res.set_visible(show)
        self._gs.set_height_ratios([4, 1] if show else [1, 1e-3])
        self.ax.tick_params(labelbottom=not show)
        self._update_labels()

    def _update_residuals(self, Id):
        """Residuals (model - data) / sigma below the plot; ``Id``: model at the data points of every data set
        (list, None where the curve is not the full model). Returns the chi² note for the status line."""
        if not self.datasets:
            self._show_residuals(False)
            return ""
        if Id is None or all(x is None for x in Id):
            self._show_residuals(False)
            return "residuals: the curve shown is not the full model"
        try:
            rng = self.fit_panel.q_range()
        except ValueError:
            rng = None
        tot, n = 0.0, 0
        self.res_line.set_data([], [])
        for k, (d, Ik) in enumerate(zip(self.datasets, Id)):
            if Ik is None:
                continue
            with np.errstate(invalid="ignore", divide="ignore"):
                r = (Ik - d["I"]) / d["sigma"]
            r = np.where(np.isfinite(r), r, np.nan)
            if d.get("res") is None:
                (d["res"],) = self.ax_res.plot([], [], "o", ms=2.5, color=self._colour(k) if len(self.datasets) > 1 else "C0")
            d["res"].set_data(d["q"], r)
            d["res"].set_visible(d.get("domain", "q") == self._shown_domain)
            inside = np.isfinite(r) & ((d["q"] >= rng[0]) & (d["q"] <= rng[1]) if rng else True)
            tot += float(np.sum(r[inside] ** 2))
            n += int(np.count_nonzero(inside))
        self._show_residuals(True)
        self.ax_res.relim(visible_only=True)
        self.ax_res.autoscale_view(scalex=False)
        if not n:
            return ""
        return f"chi²/n = {tot / n:.4g} ({n} points" + (f", {len(self.datasets)} data sets)" if len(self.datasets) > 1 else ")")

    def set_busy(self, busy):
        """A fit is running (``True``): freeze the model controls; ``False``: redraw."""
        if busy:
            self.wait_calc()
        self._busy = bool(busy)
        self._left.setEnabled(not busy)
        self.menuBar().setEnabled(not busy)
        if not busy:
            self._schedule()

    def _set_sliders(self, on):
        self.show_sliders = bool(on)
        self.bg_panel.set_sliders(on)
        for p in self.panels():
            p.set_sliders(on)

    def _fit_toggled(self, panel, role, name, on):
        """A fit box or bound next to a parameter changed: the fit panel shows the selection."""
        self.fit_panel.refresh_table()

    def _row(self, address):
        """The parameter row of a fit address (see :meth:`parameter_entries`)."""
        if address in ("background", "bg.A", "bg.alpha") or address.startswith("bg.corr."):
            return self.bg_panel.row_of(address)
        ms = self.models()
        if address.startswith("scale."):
            return ms[int(address[6:])].scale_row
        i, role, name = address.split(".", 2)
        return next((r for r in ms[int(i)].param_rows[role] if r.name == name), None)

    def fit_selection(self):
        """``[(address, label, lower text, upper text)]`` of the parameters ticked for fitting."""
        out = []
        for address, label, _lo, _hi in self.parameter_entries():
            row = self._row(address)
            if row is not None and row.is_fit():
                out.append((address, label, *row.bounds_text()))
        return out

    # What the fit panel needs: the model, its parameters, a way back.
    def build_model(self):
        """A :class:`~pysasfit.studio.ModelFunction` of the mixture (the contributions are the live objects; with data
        sets the background of the current one). Waits for a running background calculation (the caller evaluates
        it in the window's thread)."""
        self.wait_calc()
        return self.model_for(None)

    def parameter_entries(self):
        """``[(address, label, default lower, default upper)]`` of all parameters of the mixture (fit addresses)."""
        ms = self.models()
        multi = len(ms) > 1
        out = list(self.bg_panel.addresses())  # background (while on) and the parameters of its correction
        for i, p in enumerate(ms):
            if not p.enabled():
                continue  # switched off: not fitted (its number stays, so the addresses of the others do not change)
            pre = f"c{i + 1}." if multi else ""
            has_sd = p.funcs["sd"] is not None
            if not has_sd:  # with a size distribution its amplitude N is the scale
                out.append((f"scale.{i}", pre + "scale", "0", ""))
            for role in ROLES:
                f = p.funcs[role]
                if f is None:
                    continue
                vec = p.contrib.vector(role)
                for k, par in enumerate(f.info.parameters[: len(vec)]):
                    if (has_sd and role == "ff" and k == p.contrib.distributed) or is_dummy(par.name):
                        continue  # integrated over the distribution / not used by the function
                    lo, hi = par.bounds
                    out.append((
                        f"{i}.{role}.{par.name}", f"{pre}{role}.{par.name}",
                        f"{lo:g}" if np.isfinite(lo) else "", f"{hi:g}" if np.isfinite(hi) else "",
                    ))  # fmt: skip
        return out

    def value_of(self, address):
        """Current value of a fit address (see :meth:`parameter_entries`)."""
        if address in ("background", "bg.A", "bg.alpha") or address.startswith("bg.corr."):
            row = self.bg_panel.row_of(address)
            if row is None:
                raise KeyError(f"no background parameter '{address}'")
            return row.value
        ms = self.models()
        if address.startswith("scale."):
            return ms[int(address[6:])].scale_row.value
        i, role, name = address.split(".", 2)
        p = ms[int(i)]
        return float(p.contrib.vector(role)[p.funcs[role].parameter_names.index(name)])

    def snapshot(self):
        """All parameter values, to come back to with :meth:`restore`."""
        self._store_bg()
        return {
            "background": self.bg_row.value, "bg_A": self.bgA_row.value, "bg_alpha": self.bgalpha_row.value,
            "bg_state": self.bg_panel.state(),
            "ds_bg": [dict(d["bg"]) for d in self.datasets],
            "overrides": {k: dict(v) for k, v in self.overrides.items()},
            "globals": self.fit_panel.global_table_values(),
            "items": [
                (p, p.scale_row.value, {r: p.contrib.vector(r).copy() for r in ROLES if p.contrib.vector(r) is not None})
                for p in self.models()
            ],
        }

    def restore(self, snap):
        for p, scale, vecs in snap["items"]:
            if p.contrib is None:
                continue
            for role, v in vecs.items():
                vec = p.contrib.vector(role)
                if vec is not None and vec.shape == v.shape:
                    vec[:] = v
            p.scale_row.set_value(scale, emit=False)
        self.bg_row.set_value(snap["background"], emit=False)
        self.bgA_row.set_value(snap.get("bg_A", 0.0), emit=False)
        self.bgalpha_row.set_value(snap.get("bg_alpha", 4.0), emit=False)
        if "bg_state" in snap:
            self.bg_panel.set_state(snap["bg_state"])
        for d, bg in zip(self.datasets, snap.get("ds_bg", [])):
            d["bg"] = dict(bg)
        self.overrides = {k: dict(v) for k, v in snap.get("overrides", {}).items()}
        if "globals" in snap:
            self.fit_panel.set_global_table_values(snap["globals"])
        self.after_fit()

    def apply_model_values(self, model):
        """Take the scales and the background of a (fitted) model built by :meth:`build_model`."""
        for p, s in zip(self.models(), model.scales):
            p.scale_row.set_value(s, emit=False)
        self.bg_panel.set_state(self.background_from_model(model))
        self.after_fit()

    def after_fit(self):
        """The parameter vectors changed (fit, undo): bring the sliders along and redraw."""
        for p in self.panels():
            p.sync_rows()
        self.fit_panel.refresh_values()
        self._schedule()

    # --------------------------------------------------------------- curves
    def _hold(self):
        if self._last is not None:
            (ln,) = self.ax.plot(*self._last, color="0.6", lw=1.2, ls="--")
            self._held.append(ln)
            self.canvas.draw_idle()

    def _clear_held(self):
        for ln in self._held:
            ln.remove()
        self._held.clear()
        self.canvas.draw_idle()

    # ----------------------------------------------------------- export, code
    def _transform_code(self, k=None, lam=None, delta=None):
        """``make_transform(...)`` of the transform of data set ``k`` (None: current / box) as code, or None.
        ``lam``/``delta``: names of the variables with λ per spin-echo length (λ from a SESANS file)."""
        from ..core.pycode import call, Code

        s = self._tr_settings(k)
        kind = s.get("kind", "none")
        if kind == "none":
            return None
        kw = {"thickness": float(s["thickness"])}
        if kind in ("sesans", "sesans_p"):
            d = self.datasets[k if k is not None else self.current_ds] if self.datasets else None
            if s.get("lambda_from_file", True) and lam and self._file_lambda(d) is not None:
                kw["wavelength"], kw["wavelength_delta"] = Code(lam), Code(delta)
            else:
                kw["wavelength"] = float(s["wavelength"])
            mode = s.get("accept") or ("q" if s.get("q_accept") else "none")
            if mode == "q" and s.get("q_accept"):
                kw["q_accept"] = float(s["q_accept"])
            elif mode == "theta" and s.get("theta_max"):
                kw["theta_max"] = float(s["theta_max"])
        else:
            kw["wavelength"] = float(s["wavelength"])
            kw["norm"] = s.get("norm", "incident")
        if s.get("method"):  # otherwise the default of Settings → Integration… → Hankel transform
            kw["method"] = s["method"]
        if s.get("n_points"):
            kw["n_points"] = int(s["n_points"])
        if s.get("per_decade"):
            kw["per_decade"] = int(s["per_decade"])
        return call("make_transform", kind, **kw)

    def _resolution_code(self, k=None, dq="dq", q="q_data"):
        """``PointResolution(...)`` of data set ``k`` (None: current / box) as code, or None. ``dq``, ``q``: names of the
        variables with the 4th column and q of the data."""
        from ..core.pycode import Code, call

        r = self.resolution_for(k)
        if r is None:
            return None
        kw = {"q": Code(q)} if r.q is not None else {}
        if r.fwhm:
            kw["fwhm"] = True
        return call("PointResolution", Code(dq) if r.q is not None else r.dq, **kw)

    def _python_snippet(self):
        ms = self.models()
        lines = ["from pysasfit.studio import ModelFunction, ScatteringContribution"]
        extra = user_precision()
        if extra:
            lines += ["from pysasfit.studio.library import configure_precision", "", f"configure_precision(**{extra!r})"]
        for i, p in enumerate(ms):
            c = p.contrib
            ff, sd, sq = (p.funcs[r] for r in ROLES)
            dist = ff.parameter_names[c.distributed] if c.distributed < len(ff.parameter_names) else c.distributed
            lines += ["", f"c{i + 1} = ScatteringContribution(", f'    "{ff.name}", {p.param_dict("ff")!r},']
            if sd is not None:
                lines.append(f'    size_distribution="{sd.name}", sd_params={p.param_dict("sd")!r}, distributed={dist!r},')
            if sq is not None:
                lines.append(f'    structure_factor="{sq.name}", sq_params={p.param_dict("sq")!r},')
                if sd is not None:
                    lines.append(f'    approach="{c.approach}",')
            if sd is not None:
                lines.append("    " + ", ".join(f"{k}={v!r}" for k, v in self.integration.items()) + ",")
            lines.append(")")
        names = ", ".join(f"c{i + 1}" for i in range(len(ms)))
        scales = ", ".join(repr(p.scale_row.value) for p in ms)
        bg = ", ".join(f"{k}={v!r}" for k, v in _background_code_kwargs(self.bg_panel.state()).items())
        tr = self._transform_code(None)
        if tr is not None:
            lines[0:0] = ["from pysasfit.studio.hankel import make_transform"]
            bg += f", transform={tr}"
        ps = self._pol_settings(None)
        if ps:
            bg += f", polarisation={ps!r}"
        rc = self._resolution_code(None)
        if rc is not None:
            lines[0:0] = ["from pysasfit.core.resolution import PointResolution"]
            bg += f", resolution={rc}"
        lines += ["", f"model = ModelFunction([{names}], scales=[{scales}], {bg})", "I = model(q)"]
        return "\n".join(lines)

    def _copy_python(self):
        from ..core.pycode import copy_to_clipboard

        copy_to_clipboard(self.python_code, self, self._status)

    def python_code(self):
        """Script: the contributions, the curve of the plot (q grid, P*S / P / S) and, with data sets, their files,
        the model of every data set and the fit as set up in the Fit panel ("Copy Python code")."""
        from ..core.pycode import Code, Script, call, lit, path_lit

        if not self.has_model():
            raise ValueError("No model yet: choose a form factor first.")
        ms = self.models()
        names = [f"c{i + 1}" for i in range(len(ms))]
        sc = Script("pySASstudio", "SASfit model" + (" and fit" if self.datasets else ""))
        sc.imp("import numpy as np")
        body = self._python_snippet().split("\n")
        # the imports of the snippet go to the top, the model line is rebuilt below
        while body and (body[0].startswith(("from ", "import ")) or not body[0].strip()):
            sc.imp(body.pop(0)) if body[0].strip() else body.pop(0)
        body = [ln for ln in body if not ln.startswith(("model = ModelFunction(", "I = model(q)"))]
        from .functions import _PYTHON_FUNCTIONS

        svf = sorted({f.name for p in ms for f in p.funcs.values() if f is not None and f.name.startswith(("ff_sv_", "sq_sv_", "sd_sv_"))})
        if svf:
            sc.imp("from pysasfit.studio import sasmodels_bridge")
            sc.comment(f"{', '.join(svf)}: SasView models (pip install sasmodels), SASfit convention P = (Δρ V F)²; "
                       "q and lengths in the unit below")
            sc.add(f"sasmodels_bridge.set_length_unit({self._sv_unit!r})")
        from . import ports as _ports

        portf = sorted({f.name for p in ms for f in p.funcs.values() if f is not None
                        and (f.name in _ports.enabled() or f.name.startswith(("ff_py_", "sq_py_", "sd_py_")))})  # fmt: skip
        enabled = [n for n in portf if n in _ports.enabled()]
        if enabled:
            sc.imp("from pysasfit.studio import ports")
            sc.comment("Python ports instead of the C plugins")
            sc.add(f"ports.enable({enabled!r})")
        if len(enabled) < len(portf):
            sc.comment("ff_py_*: Python ports of SASfit plugins (pysasfit.studio.ports), found by name")
        pyf = sorted({f.name for p in ms for f in p.funcs.values() if f is not None and f.name in _PYTHON_FUNCTIONS
                      and f.name not in portf and not f.name.startswith(("ff_sv_", "sq_sv_", "sd_sv_"))})
        if pyf:
            sc.comment(f"{', '.join(pyf)}: Python function(s) of this session; register them first with "
                       "pysasfit.studio.register_python_function (or put the plugin file in a python plugin folder)")
        sc.comment("the contributions (form factor, size distribution, structure factor)")
        sc.add(*body)
        while sc.body and not sc.body[-1].strip():
            sc.body.pop()
        # the curve of the plot; smeared with the 4th column of a data set, it needs the data and comes after them
        cur = self.current_ds if self.datasets else None
        res_cur = self._resolution_code(cur)
        after_data = res_cur is not None and self._res_settings(cur)["kind"] == "column"
        lo, hi = float(self.qmin.text()), float(self.qmax.text())
        n = self.npoints.value()
        bg = self.background_of(None)
        mkw = dict(scales=[p.scale_row.value for p in ms], **_background_code_kwargs(bg))
        if not all(p.enabled() for p in ms):
            mkw["active"] = [p.enabled() for p in ms]  # contributions switched off
        lam_vars = {}  # data set -> (λ, δ) variable names of a SESANS file
        for k, d in enumerate(self.datasets):
            if d.get("sesans") and self._file_lambda(d) is not None:
                lam_vars[k] = (f"lam{k + 1}", f"q{k + 1}")
        tr = self._transform_code(None, *(lam_vars.get(cur, (None, None))))
        if tr is not None:
            sc.imp("from pysasfit.studio.hankel import make_transform")
            if cur in lam_vars:  # the curve uses the λ of a file: the data come first
                tr = self._transform_code(None)
            mkw["transform"] = Code(tr)
        ps = self._pol_settings(cur)
        if ps:  # polarised neutrons: what the data set measures (studio.polarisation)
            mkw["polarisation"] = Code(repr(ps))
        if res_cur is not None:
            sc.imp("from pysasfit.core.resolution import PointResolution")
            mkw["resolution"] = Code(f"model{cur + 1}.resolution" if after_data else res_cur)
        mode = self.mode_combo.currentData()
        ylabel = {"S": "S(q)", "P": "P(q)"}.get(mode, "I(q)")

        def add_curve():
            if self._shown_domain == "delta":
                sc.comment(f"the curve of the plot (spin-echo lengths in {LENGTH_OF_Q_UNIT.get(self.units.currentText(), '')})")
            else:
                sc.comment(f"the curve of the plot (q in {self.units.currentText()})")
            sc.add(f"q = np.{'geomspace' if self.logx.isChecked() else 'linspace'}({lit(lo)}, {lit(hi)}, {n})")
            sc.add(call("model = ModelFunction", Code("[" + ", ".join(names) + "]"), **mkw))
            if mode == "S":
                p = self.current_panel()
                i = ms.index(p) if p in ms else 0
                sc.add(f"I = np.asarray({names[i]}.sq.evaluate_p(q, {names[i]}.sq_p), float)   # structure factor S(q) of {names[i]}")
            elif mode == "P":
                sc.add("",
                       "def without_structure_factor(c, q):",
                       "    sq, c.sq = c.sq, None",
                       "    try:",
                       "        return c.intensity(q)",
                       "    finally:",
                       "        c.sq = sq",
                       "",
                       "# P(q): the contributions without their structure factors",
                       *(["x, W = model.smearing(q)   # q resolution",
                          "I = W @ sum(s * without_structure_factor(c, x) for s, c in zip(model.scales, model.contributions))"]
                         if res_cur is not None else
                         ["I = sum(s * without_structure_factor(c, q) for s, c in zip(model.scales, model.contributions))"]),
                       *(["I = I * model.particle_factor(q)   # correction factor C(q) on the whole model"]
                         if bg["bg_corr"] and bg["bg_corr_target"] == "all" else []),
                       "I = I + model.background_intensity(q)   # background (times its correction factor)")
            else:
                sc.add("I = model(q)")

        if not after_data:
            add_curve()
        plot = ["fig, ax = plt.subplots()", f"ax.plot(q, I, label={ylabel!r})"]
        if self.datasets:
            sc.imp("from pysasfit.core.io import load_data")
            sc.comment("the data sets and the model of each (its contributions and background)")
            dnames = []
            for k, d in enumerate(self.datasets):
                v = f"d{k + 1}"
                dnames.append(v)
                if d.get("sesans") and d.get("path") and os.path.isfile(d["path"]):
                    sc.imp("from pysasfit.core.sesans_io import load_sesans")
                    opts = dict((d["sesans"].get("options") or {}))
                    obs = opts.pop("observable", d.get("observable", "G"))
                    obs = "P" if self._tr_settings(k).get("kind") == "sesans_p" else "G"
                    j = k + 1
                    sc.add(call(f"ses{j} = load_sesans", d["path"], **{a: b for a, b in opts.items() if b not in (None, "")}),
                           f"q{j}, (I{j}, s{j}), lam{j} = ses{j}.delta, ses{j}.observable({obs!r}), ses{j}.wavelength",
                           f"ok = np.isfinite(q{j}) & np.isfinite(I{j}) & (q{j} > 0)",
                           f"q{j}, I{j}, s{j}, lam{j} = q{j}[ok], I{j}[ok], s{j}[ok], lam{j}[ok]")
                elif d.get("path") and os.path.isfile(d["path"]) and not d.get("sesans"):
                    qs = d.get("q_scale", 1.0)
                    with_dq = self._res_settings(k)["kind"] == "column" and d.get("dq_from_file")
                    sc.add(f"q{k + 1}, I{k + 1}, s{k + 1}, {f'dq{k + 1}' if with_dq else '*_'} = load_data({path_lit(d['path'])}"
                           + (f", q_scale={lit(qs)})" if qs != 1.0 else ")"))
                    sc.add(f"ok = np.isfinite(q{k + 1}) & np.isfinite(I{k + 1}) & (q{k + 1} > 0)",
                           f"q{k + 1}, I{k + 1}, s{k + 1} = q{k + 1}[ok], I{k + 1}[ok], s{k + 1}[ok]")
                    if with_dq:
                        sc.add(f"dq{k + 1} = dq{k + 1}[ok]   # 4th column: the q resolution")
                    elif self._res_settings(k)["kind"] == "column":
                        sc.add(f"dq{k + 1} = {lit(d['dq'])}   # the q resolution, from another file")
                else:
                    sc.add(f"# {d['name']}: no file (from a project); the values as stored",
                           f"q{k + 1} = {lit(d['q'])}", f"I{k + 1} = {lit(d['I'])}", f"s{k + 1} = {lit(d['sigma'])}")
                    if k in lam_vars:
                        sc.add(f"lam{k + 1} = {lit(np.asarray(d['sesans']['lam'], float))}")
                    if self._res_settings(k)["kind"] == "column":
                        sc.add(f"dq{k + 1} = {lit(d['dq'])}   # the q resolution")
                bgk = self.background_of(k)
                kw = dict(scales=[p.scale_row.value for p in ms], **_background_code_kwargs(bgk))
                active = [p.active_for(k, len(self.datasets)) for p in ms]
                if not all(active):
                    kw["active"] = active
                trk = self._transform_code(k, *(lam_vars.get(k, (None, None))))
                if trk is not None:
                    sc.imp("from pysasfit.studio.hankel import make_transform")
                    kw["transform"] = Code(trk)
                if d.get("polarisation"):
                    kw["polarisation"] = Code(repr(d["polarisation"]))
                rc = self._resolution_code(k, f"dq{k + 1}", f"q{k + 1}")
                if rc is not None:
                    sc.imp("from pysasfit.core.resolution import PointResolution")
                    kw["resolution"] = Code(rc)
                sc.add(call(f"model{k + 1} = ModelFunction", Code("[" + ", ".join(names) + "]"), **kw))
                plot.append(f"ax.errorbar(q{k + 1}, I{k + 1}, s{k + 1}, fmt='o', ms=3, label={d['name']!r})")
            if after_data:
                add_curve()
            self.fit_panel.python_fit_code(sc, len(self.datasets))
            for k in range(len(self.datasets)):
                plot.append(f"ax.plot(q{k + 1}, model{k + 1}(q{k + 1}), '-', label='model {k + 1}')")
        if self.logx.isChecked():
            plot.append("ax.set_xscale('log')")
        if self.logy.isChecked():
            plot.append("ax.set_yscale('log')")
        if self._shown_domain == "delta":
            xl = f"spin-echo length ({LENGTH_OF_Q_UNIT.get(self.units.currentText(), '')})"
            ylabel = {"sesans": "G(δ) - G(0)", "sesans_p": "P/P0"}.get(self._tr_settings(None).get("kind"), ylabel)
            plot = [ln.replace("label='I(q)'", f"label={ylabel!r}") for ln in plot]
        else:
            xl = f"q ({self.units.currentText()})"
        plot += [f"ax.set_xlabel({xl!r})", f"ax.set_ylabel({ylabel!r})", "ax.legend()"]
        sc.add_plot(*plot)
        return sc.text()

    def _export(self):
        if self._last is None or not self.has_model():
            return
        name = "_".join(p.funcs["ff"].name for p in self.models())
        fn, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Export curve", f"{name}.dat", "Data files (*.dat *.txt);;All files (*)"
        )
        if not fn:
            return
        q, I = self._last
        head = [self._python_snippet(), "", f"q ({self.units.currentText()})    I(q)"]
        if self.datasets and self._resolution_code(None) is not None and self._res_settings(None)["kind"] == "column":
            head[1:1] = [f"(q_data, dq: q and the 4th column of {self.datasets[self.current_ds]['name']})"]
        try:
            np.savetxt(fn, np.column_stack([q, I]), header="\n".join(head), fmt="%.8g", encoding="utf-8")
            self._status(f"saved {fn}")
        except OSError as exc:
            self._error(exc)


# --------------------------------------------------------------------------- entry points
def explore(ff="ff_sphere", sd=None, sq=None, qmin=0.01, qmax=1.0, extra=(), project=None, restore_layout=False):
    """Open the explorer; blocks until it is closed unless a Qt event loop is already running.

    ``extra``: more contributions of the mixture, each ``(form factor, size distribution, structure factor)``.
    ``project``: a ``.sasstudio`` file to open (File > Open project).
    ``restore_layout``: the last session (the stand-alone program does): the panel arrangement and, when no
    model or project is asked for, the model and data sets (not calculated: Calculate).
    """
    app = QtWidgets.QApplication.instance()
    own = app is None
    if own:
        app = QtWidgets.QApplication(sys.argv[:1])
    win = ModelExplorer(ff, sd=sd, sq=sq, qmin=qmin, qmax=qmax, extra=extra)
    if project:
        win.open_project(project)
    if restore_layout:      # with the model and data of the last session, unless a model / project was asked for
        win.restore_session(content=not project and (ff, sd, sq) == ("ff_sphere", None, None) and not extra)
    win.show()
    if own:
        app.exec()
    return win


def main(argv=None):
    ap = argparse.ArgumentParser(prog="pysasfit-explorer", description="Interactive plot of SASfit model functions.")
    ap.add_argument("model", nargs="?", default="ff_sphere", help="form factor, e.g. ff_sphere (see 'pysasfit-studio list')")
    ap.add_argument("--sq", help="structure factor, e.g. sq_hardsphere")
    ap.add_argument("--sd", help="size distribution, e.g. sd_LogNorm")
    ap.add_argument(
        "--add", action="append", default=[], metavar="FF[,SD[,SQ]]",
        help="another contribution of the mixture, e.g. --add ff_cylinder,sd_LogNorm (repeat for more)",
    )  # fmt: skip
    ap.add_argument("--project", metavar="FILE", help="open a project saved from the GUI (File > Save project)")
    ap.add_argument("--qmin", type=float, default=0.01)
    ap.add_argument("--qmax", type=float, default=1.0)
    ap.add_argument("--lib", help="folder of a local SASfit installation (this session only; see Settings in the GUI)")
    a = ap.parse_args(argv)
    if a.lib:
        paths.set_lib_dir(a.lib)
    extra = []
    for spec in a.add:
        parts = [s.strip() or None for s in spec.split(",")][:3]
        extra.append(tuple(parts + [None] * (3 - len(parts))))
    explore(a.model, sd=a.sd, sq=a.sq, qmin=a.qmin, qmax=a.qmax, extra=extra, project=a.project, restore_layout=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
