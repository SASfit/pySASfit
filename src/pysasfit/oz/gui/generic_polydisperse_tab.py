# -*- coding: utf-8 -*-
"""
Generic polydisperse notebook tab: ANY potential x ANY closure x ANY form
factor.

Qt port of pyOZgui's Tk generic_polydisperse_tab.py. Self-contained QWidget,
registered in pysasfit.oz.gui.main_window.EXTRA_TABS; it can also be run on
its own for testing:

    python -m pysasfit.oz.gui.generic_polydisperse_tab

This is the tab the other three polydisperse tabs are special cases of:

    Polydisperse Yukawa      analytic MSA/RMSA, one closure
    Robertus SHS             analytic PY adhesive spheres, one closure
    RY Polydisperse Yukawa   numerical, one closure

Here the potential, the closure and the form factor are all chosen
independently, and the exact I(Q) is shown alongside all six of SASfit's
approximate schemes for combining a structure factor with a size
distribution, so the error of each can be read straight off the plot.

The physics lives elsewhere and is merely driven from here:

    oZfixpointOperator.setPolydispersePotential()  builds the (p,p,N) pair
        potential from any one-component setter, using additive hard cores
        sigma_ij = (sigma_i+sigma_j)/2 and an identical reduced tail
        u_ij(r) = u(r/sigma_ij)
    generic_polydisperse_sas.GenericPolydisperseSAS  solves it with the
        chosen closure and exposes I_exact plus the six schemes
    gui.tab_controls.PolydisperseTabControls  supplies the standard
        button row, run history, save/load and export

WHAT IS AND IS NOT OFFERED
--------------------------
Potentials: every setXXXPotential() found by introspection EXCEPT the
charge-coupled ones (DLVO, DLVOHydra, IonicMicrogel, and the dedicated
polydisperse Yukawa). Their amplitude scales with particle size and kappa
depends on the whole distribution, so the reduced-tail mixing rule is simply
wrong for them; they have their own tabs.

Closures: ozLib.multicomponentCapableClosures(), i.e. everything except those
needing a one-component reference solve or a hard-sphere-specific
construction. Choosing one of those is not a matter of taste but of
structure, so they are not offered rather than being offered and failing.
"""
import importlib
import inspect
import json
import os
import queue
import sys
import threading
import traceback

import numpy as np
from PySide6 import QtCore, QtWidgets

from . import qtkit
from .qtkit import askdirectory, askokcancel, askopenfilename, showerror, showinfo
from .tab_controls import PolydisperseTabControls
from ...core import settings as prefs

IMPORT_ERROR = None
try:
    from .. import ozLib
    from .. import sign_convention as _signConvention
    from ..picardOZsolver import PicardOZsolver
    from ..generic_polydisperse_sas import GenericPolydisperseSAS
    from ..polydisperse_yukawa_sas import Sphere, CoreShellFixedShell
    from ..polydisperse_fit import PolydisperseFit, loadCurve, Resolution
except Exception as _exc:                                  # pragma: no cover
    IMPORT_ERROR = _exc


APPROX_SCHEMES = [
    ("0  monodisperse",                  "I_monodisperse"),
    ("1  decoupling (Kotlarchyk-Chen)",  "I_decoupling"),
    ("2  local monodisperse (Pedersen)", "I_lma"),
    ("3  partial structure factors",     "I_partial_sf"),
    ("4  scaling (Gazzillo)",            "I_scaling"),
    ("5  van der Waals one-fluid",       "I_vdw1"),
]

PLOT_TABS = [
    ("I(Q)",              "iq"),
    ("Approx. error",     "err"),
    ("S_ij(Q)",           "sij"),
    ("S(Q)",              "sq"),
    ("Size distribution", "dist"),
]

_AL = QtCore.Qt.AlignmentFlag.AlignLeft | QtCore.Qt.AlignmentFlag.AlignVCenter
_AR = QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter
_ATL = QtCore.Qt.AlignmentFlag.AlignTop | QtCore.Qt.AlignmentFlag.AlignLeft


def _isLive(widget):
    """True unless the widget itself was disabled (Tk: "disabled" not in state()).

    Tests the widget's OWN flag rather than isEnabled(), which would also
    report False while an ancestor is disabled -- the Tk original asked about
    the widget alone.
    """
    return not widget.testAttribute(QtCore.Qt.WidgetAttribute.WA_ForceDisabled)


def _clearChildren(host):
    """Destroy every widget in ``host``'s layout (Tk: winfo_children() + destroy())."""
    lay = host.layout()
    while lay.count():
        item = lay.takeAt(0)
        w = item.widget()
        if w is not None:
            w.hide()
            w.setParent(None)
            w.deleteLater()


class _Result:
    """One completed calculation, handed worker -> main thread by queue."""
    def __init__(self):
        self.Q = None
        self.I_exact = None
        self.approx = {}
        self.S = None
        self.S_number = None
        self.sigma = None
        self.w = None
        self.summary = ""
        self.label = ""


class GenericPolydisperseTab(PolydisperseTabControls, QtWidgets.QWidget):
    #Session file identity. The index appears in the file EXTENSION (.oz1)
    #so a file from another tab is recognisable before it is opened, and the
    #NAME is checked on load -- the extension is a convenience, the name is
    #the guard. Keep the index in step with the position in
    #main_window.EXTRA_TABS; if the order ever changes, old files keep
    #loading because the check is on the name, and only the extension
    #becomes stale.
    SESSION_TAB_INDEX = 1
    SESSION_TAB_NAME = "Polydisperse (any potential)"

    #Evaluation budget handed to least_squares (and to each start of the
    #multi-start fit). 200 is what the Tk original hard-coded; a class
    #attribute so a test or a script can lower it without editing the code.
    @property
    def FIT_MAX_NFEV(self):
        """Evaluation budget of a fit (preferences: oz.generic.fit_max_nfev,
        factory 200); assigning it overrides the preference for this tab."""
        return self.__dict__.get("_fitMaxNfev") or prefs.get("oz.generic.fit_max_nfev")

    @FIT_MAX_NFEV.setter
    def FIT_MAX_NFEV(self, v):
        self.__dict__["_fitMaxNfev"] = int(v)

    def __init__(self, parent=None):
        super().__init__(parent)
        if IMPORT_ERROR is not None:
            lay = QtWidgets.QVBoxLayout(self)
            lay.addWidget(qtkit.label(
                "The generic polydisperse modules could not be "
                "imported, so this tab is inactive.\n"
                "The other tabs are unaffected.\n\n"
                f"{type(IMPORT_ERROR).__name__}: {IMPORT_ERROR}", color="#a00"))
            lay.addStretch(1)
            return

        self.result = None
        self.runs = []
        self.data = None
        self.dQ = None
        self.fitResult = None
        self._abortFit = False
        self._alphaEntry = None
        self.resultQueue = queue.Queue()
        self.worker = None
        self._probe = PicardOZsolver(port=0)
        #The worker threads only ever PUT on resultQueue; this drains it on
        #the GUI thread (the Tk version polled it with after(120, ...)).
        self._poller = qtkit.QueuePoller(self, self.resultQueue, self._handleQueueItem, interval=120)

        #A DRAGGABLE DIVIDER between the parameters and the plots.
        #
        #The control panel was a fixed 300 px, which stopped fitting once
        #each parameter row grew to four columns -- label, entry, "vary"
        #box, bounds -- and the bounds were clipped. A fixed width can only
        #ever be wrong for somebody: the widest row depends on the potential,
        #the closure and the font.
        #
        #A QSplitter lets the user decide, and remembers nothing, which is
        #the right default: the divider position is a matter of the moment
        #rather than of the model. The stretch factor favours the plots when
        #the window is resized, so widening the window enlarges the figure
        #rather than the entry fields.
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        self.paned = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        lay.addWidget(self.paned)
        self._buildControls()
        self._buildPlots()
        self.paned.setStretchFactor(0, 0)
        self.paned.setStretchFactor(1, 1)
        self.paned.setCollapsible(0, False)
        self._onPotentialChanged()
        self._onClosureChanged()
        self._syncFormFactor()

    # ------------------------------------------------------------------
    def _availablePotentials(self):
        names = sorted(self._probe.getAvailablePotentialNames())
        skip = set(PicardOZsolver.CHARGE_COUPLED_POTENTIALS)
        #PolydisperseHardCoreYukawa is charge-coupled, so the generic builder
        #refuses it -- but it has its OWN setter which handles the per-species
        #amplitude (Z_i ~ sigma_i^n) and the global kappa, and
        #GenericPolydisperseSAS dispatches to that setter by name. So it is
        #put back into the list: only the OTHER charge-coupled potentials
        #(DLVO, DLVOHydra, IonicMicrogel), which have no polydisperse setter
        #of their own, stay out.
        skip.discard("PolydisperseHardCoreYukawa")
        out = [n for n in names if n not in skip]
        if "PolydisperseHardCoreYukawa" not in out:
            out.append("PolydisperseHardCoreYukawa")
        return sorted(out)

    def _buildControls(self):
        outer = QtWidgets.QWidget()
        outerLay = QtWidgets.QVBoxLayout(outer)
        outerLay.setContentsMargins(6, 6, 6, 6)
        #Added to the splitter rather than laid out on the tab, so the
        #divider can move it.
        self.paned.addWidget(outer)

        left, g = qtkit.grid()
        g.setHorizontalSpacing(4)
        self._leftGrid = g

        r = 0
        g.addWidget(qtkit.heading("Potential"), r, 0, 1, 2, _AL); r += 1
        self.potentialVar = qtkit.StringVar(value="HardSphere")
        box = qtkit.combo(self.potentialVar, self._availablePotentials(), width=22,
                          on_select=self._onPotentialChanged)
        g.addWidget(box, r, 0, 1, 2, _AL); r += 1
        self.potFrame, _ = qtkit.grid()
        g.addWidget(self.potFrame, r, 0, 1, 2, _AL); r += 1
        self.potParamVars = []

        g.addWidget(qtkit.separator(), r, 0, 1, 2); r += 1

        g.addWidget(qtkit.heading("Closure"), r, 0, 1, 2, _AL); r += 1
        self.closureVar = qtkit.StringVar(value="Percus-Yevick")
        cbox = qtkit.combo(self.closureVar, ozLib.multicomponentCapableClosures(), width=22,
                           on_select=self._onClosureChanged)
        g.addWidget(cbox, r, 0, 1, 2, _AL); r += 1
        self.closureFrame, _ = qtkit.grid()
        g.addWidget(self.closureFrame, r, 0, 1, 2, _AL); r += 1
        self.closureParamVar = None
        self.closureParam2Var = None
        #Solve for alpha instead of taking it from the field. Only offered for
        #closures that carry a free parameter AND are listed as capable of the
        #compressibility-vs-virial search; the entry is disabled while it is
        #ticked, so the two cannot silently disagree.
        self.findAlphaVar = qtkit.BooleanVar(value=False)
        self.findAlphaCheck = qtkit.check(self.findAlphaVar, "solve α", command=self._syncAlphaEntry)
        g.addWidget(self.findAlphaCheck, r, 0, 1, 2, _AL)
        self._bindHelp(self.findAlphaCheck, "findAlpha")
        r += 1

        g.addWidget(qtkit.separator(), r, 0, 1, 2); r += 1

        #Inline fit checkboxes. `fit=<name>` puts the "vary" box in column 2,
        #beside the value it governs, instead of in a separate panel where
        #the user has to match parameter names across two lists.
        #
        #Created ONCE and then greyed when not applicable, never destroyed.
        #That is what makes this safe: a rebuild that recreates checkboxes
        #can leave a stale one behind, and a surviving checkbox would fit a
        #parameter the model is not using. Disabling changes appearance and
        #nothing else.
        self.fitFlags = {}
        self._fitChecks = {}
        #The ENTRY that goes with each checkbox, greyed together with it: a
        #field that accepts a number the model then ignores is worse than no
        #field at all.
        self._fitEntries = {}
        #The bound entries, and their variables. FIT_BOUNDS is only the
        #default; what the fit uses is whatever is in these.
        self._fitBoundVars = {}
        self._fitBoundEntries = {}
        #Every entry that has a help key, fitted or not, so a control can be
        #greyed by name.
        self._keyedEntries = {}

        def entry(label, default, width=14, fit=None, help=None):
            nonlocal r
            lab = QtWidgets.QLabel(label)
            g.addWidget(lab, r, 0, _AR)
            v = qtkit.StringVar(value=default)
            e = qtkit.entry(v, width)
            g.addWidget(e, r, 1, _AL)
            #Hover help on BOTH the label and the field, since the cursor is
            #as likely to be over one as the other.
            key = help or fit
            if key:
                self._bindHelp(lab, key)
                self._bindHelp(e, key)
                #Record the widget under its key as well, so anything that
                #needs to enable or disable a NON-fitted field can find it.
                #_fitEntries only holds fitted parameters.
                self._keyedEntries[key] = e
            if fit is not None:
                #Default-ticked: the shape parameters normally fitted, plus
                #the LINEAR terms, which are solved exactly at no cost.
                on = fit in ("meanRadius", "srel", "phi", "scale",
                             "background", "porodA")
                bv = qtkit.BooleanVar(value=on)
                #(The Tk version needed explicit onvalue/offvalue here to keep
                #a restored checkbox out of its "alternate" state; a
                #QCheckBox bound to a BooleanVar has no such third state.)
                cb = qtkit.check(bv, "vary")
                g.addWidget(cb, r, 2, _AL)
                self.fitFlags[fit] = bv
                self._fitChecks[fit] = cb
                self._fitEntries[fit] = e
                #EDITABLE BOUNDS, shown beside the box that enables the fit.
                #
                #FIT_BOUNDS supplies the DEFAULT; these entries hold the
                #working values and are what the fit actually uses. The
                #defaults are deliberately loose -- they exist to keep the
                #optimiser out of nonsense, not to express knowledge -- and a
                #user who has measured a radius by TEM or a volume fraction
                #by weighing knows far more than a generic range does.
                #Narrowing them is the cheapest way to stop a fit wandering
                #into a region already excluded by other evidence.
                #
                #Showing them matters even unedited: a parameter pinned at a
                #limit is a RESULT -- the data want to go where the model
                #forbids -- and that is invisible if the limit is.
                lo, hi = self.FIT_BOUNDS.get(fit, (None, None))
                if lo is not None:
                    def _fmt(x):
                        if not np.isfinite(x):
                            return "inf" if x > 0 else "-inf"
                        return f"{x:g}"
                    loV = qtkit.StringVar(value=_fmt(lo))
                    hiV = qtkit.StringVar(value=_fmt(hi))
                    loE = qtkit.entry(loV, 7)
                    hiE = qtkit.entry(hiV, 7)
                    bf = qtkit.hbox("[", loE, ",", hiE, "]", spacing=2)
                    g.addWidget(bf, r, 3, _AL)
                    self._fitBoundVars[fit] = (loV, hiV)
                    self._fitBoundEntries[fit] = (loE, hiE)
            r += 1
            return v

        #THE TOP-RIGHT SPACE. Everything above here -- Potential, its
        #arguments, Closure, solve alpha -- occupies only columns 0 and 1,
        #so columns 2 and 3 are empty beside it. Lower down those columns
        #carry the "vary" box and the bounds, so the free area is a block at
        #the TOP RIGHT rather than a full-height column. `_topRows` records
        #how tall it is; the fit panel is placed there further below, once
        #the widgets it contains have been created.
        _topRows = r

        g.addWidget(qtkit.heading("Size distribution"), r, 0, 1, 2, _AL); r += 1
        #The engine has supported four distributions all along
        #(polydisperse_nodes.DISTRIBUTIONS); the tab passed "Schulz" as a
        #literal, so the other three were unreachable from the interface.
        #
        #The quadrature nodes are moment-matched for every one of them, so
        #the choice costs nothing numerically -- but it changes the TAIL,
        #and the tail is what the high-order moments see. <sigma^6> governs
        #I(Q -> 0), so two distributions fitted to the same mean and relative
        #width can still differ visibly at low Q. That is a reason to try
        #more than one on real data rather than to assume Schulz.
        g.addWidget(QtWidgets.QLabel("Distribution:"), r, 0, _AR)
        self.distVar = qtkit.StringVar(value="Schulz")
        g.addWidget(qtkit.combo(self.distVar, ["Schulz", "Gaussian", "LogNormal", "Weibull", "Gamma"],
                                width=12), r, 1, _AL)
        r += 1
        self.meanRadiusVar = entry("Mean radius:", "50.0", fit="meanRadius")
        self.srelVar = entry("Rel. s.d.:", "0.20", fit="srel")
        self.nbinsVar = entry("Classes (S):", "3", help="nbins")
        self.nFFVar = entry("Classes (form f.):", "40", help="nFF")
        self.phiVar = entry("Volume fraction:", "0.20", fit="phi")

        g.addWidget(qtkit.separator(), r, 0, 1, 2); r += 1

        g.addWidget(QtWidgets.QLabel("Form factor"), r, 0, _AR)
        self.ffVar = qtkit.StringVar(value="Sphere")
        fbox = qtkit.combo(self.ffVar, ["Sphere", "Core-shell"], width=12, on_select=self._syncFormFactor)
        g.addWidget(fbox, r, 1, _AL); r += 1
        #Shell THICKNESS, not a core/outer ratio. The label used to read
        #"Core/outer: 0.6", which was ambiguous -- it did not say whether the
        #number was a ratio or a length, nor which radius carried the size
        #distribution. The model is now unambiguous: the polydispersity is on
        #the CORE radius, every particle carries the same shell, and the
        #interaction diameter is 2(R_core + dR). Units are whatever the
        #radius uses, i.e. the reciprocal of Q's.
        self.shellVar = entry("Shell dR:", "2.7", fit="shell")
        #LINK the potential's range parameter to the shell thickness.
        #
        #For SquareWell and StickyHardSphere the second argument `delta` is
        #the well WIDTH as an absolute length: the well runs from sigma to
        #sigma+delta, in the same units as the radius. So it is directly
        #comparable with the shell thickness, and for a particle whose
        #attraction comes from its surface layer the two should not be free
        #of one another.
        #
        #When linked, delta = c * dR is recomputed at EVERY iteration from
        #the current dR, so it tracks the shell as the fit moves it rather
        #than being set once. delta then stops being an independent fit
        #parameter -- which is the point: fitting both a shell thickness and
        #an unrelated interaction range invites them to trade against each
        #other.
        #
        #c is the user's choice: 1 if the attraction range IS the layer, 2
        #if two layers overlap when particles touch (the usual brush or
        #depletion geometry).
        self.linkDeltaVar = qtkit.BooleanVar(value=False)
        _linkCb = qtkit.check(self.linkDeltaVar, "link delta = c x dR", command=self._syncLinkDelta)
        g.addWidget(_linkCb, r, 0, 1, 2, _AL)
        self._bindHelp(_linkCb, "linkDelta")
        r += 1
        self.linkCVar = entry("   c:", "2.0", fit="linkC")
        self.rhoCoreVar = entry("SLD core:", "2.0", help="rhoCore")
        self.rhoShellVar = entry("SLD shell:", "1.0", help="rhoShell")
        #THE FITTED CONTRAST PARAMETER IS THE RATIO, so it gets its own field
        #rather than a checkbox attached to the shell SLD.
        #
        #The absolute scattering length densities are perfectly correlated
        #with the scale -- the intensity goes as scale times contrast squared
        #-- so their magnitude carries no information. What the data do
        #determine is rhoShell/rhoCore, and above all its SIGN. Hanging the
        #"vary" box off the SLD shell row said "vary the shell SLD" while the
        #fit actually varied something else, which is the kind of mismatch
        #that makes a result hard to interpret.
        #
        #The three fields are kept in step: editing either SLD updates the
        #ratio, and the ratio is what the fit reports back.
        self.rhoRatioVar = entry("SLD shell/core:", "0.5", fit="rhoRatio")

        #GUARD AGAINST MUTUAL RECURSION. Each setter below triggers the
        #other's trace: shell -> ratio -> shell -> ... without this flag the
        #first keystroke recurses without end. Written out rather than
        #relying on the values settling, because they do not: formatting to
        #6 significant figures means a round trip rarely reproduces the exact
        #string it started from.
        self._syncingSLD = False

        def _syncRatioFromSLDs(*_):
            if self._syncingSLD:
                return
            self._syncingSLD = True
            try:
                core = float(self.rhoCoreVar.get())
                shell = float(self.rhoShellVar.get())
                if core != 0.0:
                    self.rhoRatioVar.set(f"{shell/core:.6g}")
            except Exception:
                pass                      # mid-edit text; leave it alone
            finally:
                self._syncingSLD = False

        def _syncShellFromRatio(*_):
            if self._syncingSLD:
                return
            self._syncingSLD = True
            try:
                core = float(self.rhoCoreVar.get())
                self.rhoShellVar.set(
                    f"{float(self.rhoRatioVar.get())*core:.6g}")
            except Exception:
                pass
            finally:
                self._syncingSLD = False

        self.rhoCoreVar.trace_add("write", _syncRatioFromSLDs)
        self.rhoShellVar.trace_add("write", _syncRatioFromSLDs)
        self.rhoRatioVar.trace_add("write", _syncShellFromRatio)
        _syncRatioFromSLDs()
        #The core-shell-only entries, captured BY NAME. (The Tk version took
        #the last three entries created on the panel at this point -- SLD
        #core, SLD shell and SLD shell/core -- and the comment there warned
        #that grabbing "whichever three entries happened to be last" was
        #fragile; naming them removes the hazard.) Scale and background below
        #are never part of this list, so they are never greyed with it.
        self._ffEntries = [self._keyedEntries["rhoCore"], self._keyedEntries["rhoShell"],
                           self._fitEntries["rhoRatio"]]

        #Scale and background apply to EVERY form factor, so they live here
        #with the general model parameters rather than in the core-shell
        #block, and are never greyed out with it.
        #
        #Their fit checkboxes are NOT here: they sit under "Fit to measured
        #data" with the other parameters, so that one list shows everything
        #that is free. Ticked means free, unticked means held at the value in
        #the entry -- the same meaning as for every other parameter.
        self.scaleVar = entry("scale:", "1.0", fit="scale")
        self.backgroundVar = entry("background:", "0.0", fit="background")
        #A sloping background: I_bg = background + A * Q^(-4+d).
        #
        #A flat constant describes only incoherent scattering. Real curves
        #frequently carry a power-law tail as well -- Porod's Q^-4 for a
        #smooth sharp interface, shallower for a rough or fractal one -- and
        #with only a constant available the fit absorbs that slope into the
        #shape parameters, where it does real damage.
        #
        #The AMPLITUDE is linear and solved exactly with the scale and the
        #constant; only the exponent is fitted. So this costs one extra
        #parameter, not two.
        self.porodVar = qtkit.BooleanVar(value=False)
        _porodCb = qtkit.check(self.porodVar, "background + A x Q^(-4+d)", command=self._syncPorod)
        g.addWidget(_porodCb, r, 0, 1, 2, _AL)
        self._bindHelp(_porodCb, "usePorod")
        r += 1
        self.porodAVar = entry("   A:", "0.0", fit="porodA")
        self.porodDVar = entry("   d:", "0.0", fit="porodD")
        #Below this Q the power law is held constant rather than
        #extrapolated. Q^(-4+d) diverges at the origin and the smearing
        #kernel reaches below the data, so something must bound it.
        #
        #The default 1e-6 is effectively NO clamp for a typical data set:
        #with Q_min ~ 0.02 1/nm, Q^-2.5 at 1e-6 is ~1e15, and the smeared
        #value at the first measured point is then dominated by a region
        #with no measurements in it. Set it to the lowest measured Q to
        #suppress that entirely; values in between trade the two off. It is
        #exposed because the right choice depends on whether the power law
        #is believed to continue below the measured range.
        self.porodQminVar = entry("   Q clamp:", "1e-6", help="porodQmin")
        #Which optimiser runs when Fit is pressed.
        #
        #"scipy least_squares" is the default and right for routine work: a
        #trust-region Levenberg-Marquardt converges in ~30 model evaluations.
        #The bumps methods evaluate the model FAR more often, and each
        #evaluation here is a full OZ solve -- 0.065 s for one component,
        #0.52 s at five size classes, 1.30 s at seven.
        #
        #Rough guide, at five classes and seven:
        #    least_squares  ~30 evaluations    ~15 s      ~40 s
        #    amoeba         ~200               ~2 min     ~4 min
        #    de             ~2000              ~17 min    ~43 min
        #    dream          ~10000+            ~1.5 h     ~3.6 h
        #
        #THESE ARE FOUR TIMES SMALLER than the figures this comment used to
        #carry (2.5 s per evaluation, de ~1.5 hours, dream ~7 hours). Those
        #were measured when GenericPolydisperseSAS still defaulted to Picard,
        #the slowest of the nine solvers and one that diverges above
        #phi = 0.42, while ozLib.solve() had long defaulted to SUNDIALS
        #KIN_FP -- a fit constructed directly silently got the weak one. The
        #benchmark fit now takes 6.7 s rather than 19.6 s for an unchanged
        #chi-squared.
        #
        #Worth correcting rather than leaving: these numbers exist so a user
        #can judge whether a global search is affordable, and a fourfold
        #overestimate could rule out something quite practical.
        #
        #So these are not alternatives for everyday fitting. What they ARE
        #for: `dream` samples a posterior and returns a correlation matrix,
        #the only honest way to see whether eleven free parameters are really
        #eleven -- shell against linkC, phi against radius, A against
        #background all trade. And a population method can cross between
        #minima that a local one cannot, which matters when a branch or a
        #sign is in question. Run those once on a converged fit rather than
        #while exploring, and reduce the size classes first.
        _fitterLab = QtWidgets.QLabel("Fitter:")
        g.addWidget(_fitterLab, r, 0, _AR)
        self.fitterVar = qtkit.StringVar(value="scipy least_squares")
        #Spans the value and "vary" columns: the names are long, nothing else
        #belongs on this row, and truncating "scipy least_squares (10 starts)"
        #to fit a value-sized box helps nobody.
        _fitterBox = qtkit.combo(self.fitterVar,
                                 ["scipy least_squares",
                                  "scipy least_squares (10 starts)",
                                  "nlopt LN_COBYLA (constrained)",
                                  "nlopt LN_BOBYQA (constrained)",
                                  "bumps amoeba",
                                  "bumps de", "bumps dream", "bumps newton",
                                  "bumps lm", "bumps pt"], width=30)
        g.addWidget(_fitterBox, r, 1, 1, 2)
        #(The Tk original defines a "fitter" help text but never bound it to
        #a widget; it is bound here so the text is reachable.)
        self._bindHelp(_fitterLab, "fitter")
        self._bindHelp(_fitterBox, "fitter")
        self.fitterVar.trace_add(
            "write", lambda *a: self._syncFitterBounds())
        #The warning sits in the bounds column, which is where the bounds it
        #refers to are. Empty for every fitter that honours them.
        self.fitterNoteVar = qtkit.StringVar(value="")
        g.addWidget(qtkit.label(var=self.fitterNoteVar, color="#a00"), r, 3, _AL)
        r += 1
        #Warm start: seed each OZ solve with the previous converged gamma
        #instead of starting from zero.
        #
        #Faster -- measured 1.29x on one component, and more at seven size
        #classes where a single solve costs 1.30 s rather than 0.065 s. It
        #also keeps the fit on ONE branch of the closure equations, which
        #makes the residual smooth in the parameters; a cold start can land
        #on a different branch between adjacent iterations.
        #
        #Off by default, because it can also carry a fit onto a wrong branch
        #and hold it there. The residual check and the min S(Q) >= 0 screen
        #run on every solve and bound that risk, but the default should not
        #change behaviour silently.
        self.warmStartVar = qtkit.BooleanVar(value=False)
        _warmCb = qtkit.check(self.warmStartVar, "warm start OZ solver")
        g.addWidget(_warmCb, r, 0, 1, 2, _AL)
        self._bindHelp(_warmCb, "warmStart")
        r += 1
        #DEFLATION, COMPUTE ONLY. Deliberately not applied during a fit --
        #see the note where it is passed in _worker, and the longer one in
        #GenericPolydisperseSAS: rescuing a root at some parameter values
        #but not at neighbouring ones makes chi-squared discontinuous, which
        #a least-squares optimiser cannot cope with.
        g.addWidget(QtWidgets.QLabel("Deflate if S(Q)<0:"), r, 0, _AR)
        self.deflateVar = qtkit.StringVar(value="0")
        _deflBox = qtkit.combo(self.deflateVar, ["0", "1", "2", "3"], width=4)
        g.addWidget(_deflBox, r, 1, _AL)
        self._bindHelp(_deflBox, "deflate")
        r += 1
        #THE SOLVER SELECTOR LIVES HERE, not in the footer.
        #
        #It belongs with the other numerical choices -- the fitter above it
        #and the warm start beside it -- rather than beneath the Save and
        #Export buttons, which is where the shared footer put it. The mixin
        #still owns `solverChoices` and `selectedSolverClass()`, so both are
        #set up here and `buildStandardControls` is then told not to make its
        #own: two comboboxes bound to the same variable would be a trap.
        self.solverChoices = self._solverChoices()
        if self.solverChoices:
            g.addWidget(QtWidgets.QLabel("Solver:"), r, 0, _AR)
            self.solverVar = qtkit.StringVar(
                value=next(iter(self.solverChoices)))
            _solverBox = qtkit.combo(self.solverVar, list(self.solverChoices), width=30)
            g.addWidget(_solverBox, r, 1, 1, 2)
            self._bindHelp(_solverBox, "solver")
            r += 1
            #MANN DAMPING, exposed.
            #
            #The Picard solver has carried a damping term since an earlier
            #session -- x_{n+1} = (1-a) x_n + a T(x_n) -- but nothing showed
            #it, so the dropdown said "Picard" whatever a was set to. At
            #a = 1 that is exactly Picard; below 1 it is Mann's iteration
            #(Mann 1953) and should be called so. The entry makes the
            #distinction visible and the value reproducible: a result
            #obtained at a = 0.5 cannot be repeated without knowing it.
            self.mannAlphaVar = entry("   damping a:", "1.0",
                                      help="mannAlpha")
            #Greyed unless the Picard/Mann solver is chosen: the accelerated
            #solvers manage their own step and ignore the attribute
            #entirely, so an editable field there would accept a value with
            #no effect -- the same trap as every other control that looked
            #connected and was not.
            self.solverVar.trace_add(
                "write", lambda *a: self._syncMannAlpha())
            self._syncMannAlpha()
        g.addWidget(qtkit.separator(), r, 0, 1, 2); r += 1
        self.QminVar = entry("Q min:", "1e-4", help="Qmin")
        self.QmaxVar = entry("Q max:", "0.3", help="Qmax")
        self.nQVar = entry("Points:", "200", help="nQ")

        #THE FIT BLOCK GOES IN A SECOND COLUMN, beside the model parameters
        #rather than below them. The parameter rows are four columns wide
        #(label, value, vary, bounds) and nothing else uses the space to
        #their right, so the panel was tall and half empty. Putting the fit
        #controls there shortens the scroll considerably.
        #
        #It is a single widget spanning many rows, with its own internal
        #layout, so the two halves cannot disturb each other's alignment --
        #a widget placed directly into a grid cell would stretch whichever
        #parameter row it shared.
        #Placed in the empty block beside Potential and Closure (see
        #_topRows above) rather than in a full-height column to the right:
        #that space is genuinely unused, whereas a fifth column would widen
        #the whole panel for the sake of one block.
        fitPanel = QtWidgets.QWidget()
        fp = QtWidgets.QVBoxLayout(fitPanel)
        fp.setContentsMargins(12, 0, 0, 0)
        fp.setSpacing(3)
        g.addWidget(fitPanel, 0, 2, max(_topRows, 1), 2, _ATL)

        fp.addWidget(qtkit.heading("Fit to measured data"))
        self.dataLabelVar = qtkit.StringVar(value="no data loaded")
        _dataLabel = qtkit.label(var=self.dataLabelVar, color="grey")
        _dataLabel.setWordWrap(True)
        _dataLabel.setMaximumWidth(300)
        fp.addWidget(_dataLabel)
        self._loadDataBtn = qtkit.button("Load data...", self._onLoadData)
        self.fitBtn = qtkit.button("Fit", self._onFit, enabled=False)
        fp.addWidget(qtkit.hbox(self._loadDataBtn, self.fitBtn))
        #Numerical settings in a dialog: grid, resolution, iteration budget
        #and transform type. Set once for a study, so they do not earn
        #permanent space beside the model parameters.
        fp.addWidget(qtkit.hbox(qtkit.button("Settings...", self._onSettings)))
        #Enabled only when the loaded file carries a 4th (dQ) column.
        self.smearVar = qtkit.BooleanVar(value=False)
        self.smearCheck = qtkit.check(self.smearVar, "apply Q resolution (dQ column)")
        self.smearCheck.setEnabled(False)
        fp.addWidget(self.smearCheck)
        self._bindHelp(self.smearCheck, "smear")
        #WHICH KERNEL. Rician is right and is the default; Gaussian is kept
        #selectable because every earlier result in this project was computed
        #with it, and a claim that the change matters should be checkable by
        #switching back rather than taken on trust.
        self.kernelVar = qtkit.StringVar(value="rician")
        _kc = qtkit.combo(self.kernelVar, ["rician", "gaussian"], width=10)
        fp.addWidget(qtkit.hbox(QtWidgets.QLabel("   kernel:"), _kc))
        self._bindHelp(_kc, "kernel")
        #The potential's own arguments: variable in number, so still their
        #own frame. The fixed parameters have their checkbox beside their
        #value in the left column.
        fp.addWidget(qtkit.label("vary:", color="grey"))
        self.fitVarFrame, _ = qtkit.grid()
        fp.addWidget(self.fitVarFrame)
        fp.addStretch(1)
        #NO `self.fitFlags = {}` HERE. It used to be, from before the fit
        #checkboxes moved inline beside their entries -- and it wiped every
        #one of them, because `entry()` registers them during construction
        #ABOVE this point. What survived was only what _rebuildFitFlags adds
        #afterwards: the potential's own arguments.
        #
        #The symptom was that ticking any box did nothing. A saved session
        #showed it plainly: fitFlags held {'pot0': True} while fitBounds held
        #seven entries, so seven parameters had visible, ticked checkboxes
        #and none of them reached the fit. An out-of-bounds value was not
        #even refused, because the validation only runs over parameters that
        #are being fitted.
        self._rebuildFitFlags()

        g.setRowStretch(r, 1)
        g.setColumnStretch(4, 1)

        #Everything above the footer scrolls. The parameter block grows with
        #the chosen potential -- the charged Yukawa adds three fields,
        #Extended Rogers-Young a fourth -- and on a laptop screen that
        #overflowed the window with no way to reach the lower entries.
        #
        #A SUNKEN FRAME around the scrolling area, so its extent is visible:
        #without a border the parameters appear to run into the plot panel
        #and there is no clue that more lies below.
        #
        #PERMANENT scrollbar: never hidden, so the control panel does not
        #change width when the parameter list grows or shrinks. A scrollbar
        #that appears and disappears shifts every field sideways as the
        #potential is changed, which is worse than one that is sometimes
        #idle.
        #
        #Wide enough for a full parameter row -- label, entry, "vary", and
        #BOTH bound fields. The divider is draggable, so this only has to be
        #right on opening.
        scroll = qtkit.scroll_area(left, min_width=max(left.sizeHint().width() + 30, 580))
        scroll.setFrameShape(QtWidgets.QFrame.Shape.StyledPanel)
        scroll.setFrameShadow(QtWidgets.QFrame.Shadow.Sunken)
        scroll.setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        outerLay.addWidget(scroll, 1)
        #(Kept under the Tk attribute name: the scrolling container.)
        self._controlCanvas = scroll

        #The action buttons and status line go in a footer BELOW the
        #scrolling block, so they always stay visible and are never
        #scrolled off.
        footer = QtWidgets.QWidget()
        footLay = QtWidgets.QVBoxLayout(footer)
        footLay.setContentsMargins(0, 8, 0, 0)
        outerLay.addWidget(footer)

        self.helpVar = qtkit.StringVar(value="")
        #ONE help box, at the bottom where the eye can rest, showing the line
        #for whatever the cursor is over. This replaces the grey hints that
        #used to sit permanently under half the fields: they were read once
        #and then cost vertical space on every scroll for the rest of the
        #session.
        #
        #FIXED HEIGHT, sized for the LONGEST entry in HELP. A label that
        #grows and shrinks with its content moves everything below it as the
        #cursor travels, which is worse than the space it saves -- buttons
        #shift out from under the pointer. The height is computed here rather
        #than guessed so that adding a longer help line cannot silently start
        #truncating: the box simply opens one line taller.
        _wrapPx = 430
        helpBox = QtWidgets.QFrame()
        helpBox.setFrameShape(QtWidgets.QFrame.Shape.StyledPanel)
        helpBox.setFrameShadow(QtWidgets.QFrame.Shadow.Sunken)
        hb = QtWidgets.QVBoxLayout(helpBox)
        hb.setContentsMargins(3, 3, 3, 3)
        self.helpLabel = qtkit.label(var=self.helpVar, color="#204a87")
        self.helpLabel.setWordWrap(True)
        self.helpLabel.setAlignment(_ATL)
        fm = self.helpLabel.fontMetrics()
        _h = max((fm.boundingRect(QtCore.QRect(0, 0, _wrapPx, 100000),
                                  int(QtCore.Qt.TextFlag.TextWordWrap.value), t).height()
                  for t in self.HELP.values()), default=2*fm.lineSpacing())
        self.helpLabel.setFixedHeight(_h + 4)
        hb.addWidget(self.helpLabel)
        footLay.addWidget(helpBox)

        self.buildStandardControls(footer, supportsInterrupt=True)

    @staticmethod
    def _solverChoices():
        out = {}
        for label, mod, cls in (
                ("SUNDIALS KIN_FP", "sundials4pyKinsolFPOZsolver", "Sundials4pyKinsolFPOZsolver"),
                ("scipy Anderson", "scipyAndersonOZsolver", "ScipyAndersonOZsolver"),
                ("MDIIS", "mdiisOZsolver", "MDIISOZsolver"),
                ("Picard / Mann", "picardOZsolver", "PicardOZsolver")):
            try:
                # library modules live one package up (pysasfit.oz)
                out[label] = getattr(importlib.import_module(".." + mod, package=__package__), cls)
            except Exception:
                pass
        return out

    #"Anderson" (andersonOZsolver) was dropped here to match ozLib's own
    #SOLVER_CLASSES, where it is no longer registered: it duplicates "scipy
    #Anderson" in substance, being the same algorithm hand-written rather
    #than taken from scipy. MDIIS replaces it -- measured faster than scipy
    #Anderson at every density tried (0.003 s against 0.005 at phi = 0.30,
    #0.011 against 0.013 at 0.52) and convergent at phi = 0.55 where Picard
    #has long since failed.
    #
    #THIS LIST IS STILL A SECOND COPY of ozLib.SOLVER_CLASSES, maintained by
    #hand, and this change had to be made in four places -- here and in the
    #other three tabs. That is the same duplication that let the report and
    #the manuscript drift apart in their bibliographies. Worth replacing
    #with a filtered view of SOLVER_CLASSES, which would also pick up the
    #other SUNDIALS variants for free.

    # ------------------------------------------------------------------
    def _onPotentialChanged(self):
        _clearChildren(self.potFrame)
        pg = self.potFrame.layout()
        self.potParamVars = []
        self._potEntries = []
        setter = getattr(self._probe, "set" + self.potentialVar.get() + "Potential")
        spec = inspect.getfullargspec(setter)
        names = spec[0][1:]
        #The charged Yukawa takes its width and class count from the size
        #distribution block, not from the potential fields, so only the
        #genuinely potential-specific arguments are shown. Order must match
        #what GenericPolydisperseSAS unpacks: (Z, L_B, chargeExponent).
        if self.potentialVar.get() == "PolydisperseHardCoreYukawa":
            names = ["referenceValence", "bjerrumLengthInSigmaUnits",
                     "chargeExponent"]
            spec = None
        nDef = len(spec.defaults) if (spec is not None and spec.defaults) else 0
        first = len(names) - nDef
        for i, name in enumerate(names):
            label = QtWidgets.QLabel(name + ":")
            hint = _signConvention.strength_hint(self.potentialVar.get(), i)
            if hint:
                #Sign convention A, stated where the number is typed.
                label.setText(name + " (+ = attr.):")
                label.setToolTip(hint)
            pg.addWidget(label, i, 0, _AR)
            initial = "1.0"
            if self.potentialVar.get() == "PolydisperseHardCoreYukawa":
                #Defaults reproducing the D'Aguanno-Klein test system:
                #Z = 200, L_B = 7.01 A with <sigma> = 250 A, and exponent 2
                #(constant surface charge density).
                initial = {"referenceValence": "200.0",
                           "bjerrumLengthInSigmaUnits": "0.02804",
                           "chargeExponent": "2.0"}[name]
            elif spec is not None and i >= first:
                v = spec.defaults[i - first]
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    initial = repr(float(v))
            var = qtkit.StringVar(value=initial)
            entryWidget = qtkit.entry(var, 10)
            if hint:
                entryWidget.setToolTip(hint)
            pg.addWidget(entryWidget, i, 1, _AL)
            self._potEntries.append(entryWidget)
            self.potParamVars.append(var)
        if not names:
            pg.addWidget(QtWidgets.QLabel("(no parameters)"), 0, 0, _AL)
        #Refresh the fit checkboxes: the potential's own parameters appear
        #there as pot0, pot1, ... and that list is built from potParamVars,
        #which has just been rebuilt. Without this the boxes are whatever the
        #PREVIOUS potential had -- or none at all, if the flags happened to
        #be built while potParamVars was still empty.
        #
        #This used to work only by accident of ordering, and adding another
        #caller of _rebuildFitFlags elsewhere broke it. Rebuild explicitly
        #wherever the underlying list changes.
        if hasattr(self, "fitVarFrame"):
            self._rebuildFitFlags()
        #Re-apply the delta link: the entries were just recreated, and
        #whether one of them is linkable depends on the potential that has
        #only now been selected.
        if hasattr(self, "linkDeltaVar"):
            self._syncLinkDelta()

    def _onClosureChanged(self):
        _clearChildren(self.closureFrame)
        cg = self.closureFrame.layout()
        self.closureParamVar = None
        self.closureParam2Var = None
        self._alphaEntry = None
        name = self.closureVar.get()
        _, needsParam = ozLib.CLOSURE_SETTERS[name]
        if needsParam:
            cg.addWidget(QtWidgets.QLabel("α / η:"), 0, 0, _AR)
            self.closureParamVar = qtkit.StringVar(value="1.0")
            self._alphaEntry = qtkit.entry(self.closureParamVar, 10)
            cg.addWidget(self._alphaEntry, 0, 1, _AL)
        extra = ozLib.secondClosureParam(name)
        if extra is not None:
            pname, default, descr = extra
            cg.addWidget(QtWidgets.QLabel(pname + ":"), 1, 0, _AR)
            self.closureParam2Var = qtkit.StringVar(value=repr(float(default)))
            cg.addWidget(qtkit.entry(self.closureParam2Var, 10), 1, 1, _AL)
            d = qtkit.label(descr, color="grey")
            d.setWordWrap(True)
            d.setMaximumWidth(260)
            cg.addWidget(d, 2, 0, 1, 2, _AL)
        if hasattr(self, "findAlphaCheck"):
            self._syncAlphaEntry()
        #The set of fittable parameters depends on the closure (its alpha) and
        #the potential (its own arguments), so the check-boxes are rebuilt
        #whenever either changes.
        if hasattr(self, "fitVarFrame"):
            self._rebuildFitFlags()

    def _syncAlphaEntry(self):
        name = self.closureVar.get()
        _, needsParam = ozLib.CLOSURE_SETTERS[name]
        capable = needsParam and name in ozLib.CONSISTENT_PARAMETER_CLOSURES
        self.findAlphaCheck.setEnabled(bool(capable))
        if not capable:
            self.findAlphaVar.set(False)
        if self._alphaEntry is not None:
            self._alphaEntry.setEnabled(not self.findAlphaVar.get())

    def _syncPorod(self):
        """Refresh the fit flags when the power-law term is toggled.

        `porodD` is offered only while the term is active: fitting an
        exponent that multiplies nothing would be a parameter with no effect
        on the model.
        """
        if hasattr(self, "fitVarFrame"):
            self._rebuildFitFlags()

    def _syncLinkDelta(self):
        """Grey out the linked potential argument and refresh the fit flags.

        The linked parameter is no longer independently adjustable, so it is
        disabled rather than left editable with its value silently ignored --
        an entry that accepts a number and then discards it is worse than no
        entry at all.
        """
        linked = self.linkDeltaVar.get() and self._deltaParamIndex() is not None
        idx = self._deltaParamIndex()
        for i, w in enumerate(getattr(self, "_potEntries", [])):
            try:
                w.setEnabled(not (linked and i == idx))
            except Exception:
                pass
        if hasattr(self, "fitVarFrame"):
            self._rebuildFitFlags()

    def _deltaParamIndex(self):
        """Index of the potential argument that is a range, or None.

        Only the potentials whose second argument is an absolute well WIDTH
        qualify. Linking anything else would be meaningless -- a Yukawa
        screening length is an inverse length, and a Lennard-Jones epsilon is
        an energy.
        """
        if self.potentialVar.get() in ("SquareWell", "StickyHardSphere"):
            return 1 if len(getattr(self, "potParamVars", [])) > 1 else None
        return None

    def _syncFormFactor(self):
        enabled = self.ffVar.get() == "Core-shell"
        for w in self._ffEntries:
            w.setEnabled(enabled)
        #Rebuild the fit checkboxes too: "shell", "rhoCore" and "rhoShell"
        #are offered only for a core-shell form factor, so switching the
        #combobox has to refresh that list or the checkboxes never appear.
        #
        #Guarded because this also runs during construction, before the fit
        #frame exists.
        if hasattr(self, "fitVarFrame"):
            self._rebuildFitFlags()

    # ------------------------------------------------------------------
    #Fitting
    #
    #Scale and background are NOT listed here: they enter the model linearly
    #and are solved for exactly at every iteration by weighted linear least
    #squares (see polydisperse_fit). Handing them to the nonlinear optimiser
    #would add the two most strongly correlated parameters -- scale against
    #volume fraction, background against everything at high Q -- for no gain.
    FIT_BOUNDS = {"meanRadius": (1e-3, 1e5), "srel": (1e-3, 0.6),
                  #phi is a volume fraction, so 0 < phi < 1 is the physical
                  #range and the bound says exactly that. It is NOT narrowed
                  #to the hard-sphere packing limit (~0.64): a fitted phi
                  #that runs above it is a RESULT -- it says the model is
                  #wrong for this data -- and a bound that hid it would turn
                  #a diagnosis into a silent clamp.
                  "phi": (1e-9, 1.0), "closureParam": (1e-3, 50.0),
                  #Shell thickness is STRICTLY positive. Zero is not merely
                  #an edge case: at dR = 0 the core-shell form factor
                  #degenerates to a sphere and the two SLDs stop being
                  #separately identifiable, so the optimiser can park there
                  #and report convergence on a model with fewer effective
                  #parameters than it thinks. The lower bound is small
                  #rather than zero for that reason.
                  "shell": (1e-9, 1e4),
                  #c in delta = c * dR. Bounded 0 to 2 (Joachim): 0 removes
                  #the attraction entirely, 1 means the interaction range IS
                  #the layer, 2 means two layers overlap when particles
                  #touch. Values above 2 would put the well beyond the
                  #combined coatings, which the linked parametrisation is not
                  #meant to describe.
                  "linkC": (0.0, 2.0),
                  #rhoRatio = rhoShell/rhoCore. Fit THIS rather than the
                  #shell SLD itself.
                  #
                  #The absolute scattering length densities are perfectly
                  #correlated with the scale -- I depends on scale times the
                  #squared contrast -- so their magnitude carries no
                  #information and need not be fitted at all. What the data
                  #DO determine is the ratio of the two contrasts, and above
                  #all its SIGN.
                  #
                  #Fitting the ratio also makes the parameter refine. In
                  #1/cm^2 an SLD is ~1e10, and least_squares terminates on
                  #its gradient test after a single evaluation at that
                  #magnitude: the parameter never moves, and the fit returns
                  #the starting value with a meaningless uncertainty. A ratio
                  #of order one has no such problem.
                  #
                  #Bounds span both signs and are wide: a negative ratio
                  #means the contrasts oppose, and that must be an OUTCOME of
                  #the fit, not an imposition.
                  "rhoRatio": (-1e3, 1e3),
                  #d in the exponent -4+d. Bounded 0 to 3: d = 0 is Porod's
                  #law, and d < 3 keeps the tail steeper than Q^-1 as
                  #Joachim specified. Outside that range the term stops
                  #describing a background and starts competing with the
                  #form factor.
                  "porodD": (0.0, 3.0),
                  #SLDs ARE UNBOUNDED, deliberately, on both counts.
                  #
                  #Sign: the opposite sign of the shell contrast must be an
                  #OUTCOME of the fit, not something the bounds impose. If
                  #the refined shell SLD comes out opposite to the core with
                  #the data free to choose otherwise, that is evidence;
                  #bounded to one side it would be an assumption wearing the
                  #costume of a result. (A starting value of opposite sign is
                  #a different matter and is fine -- it says where the search
                  #begins, not where it may go.)
                  #
                  #Magnitude: the units are the user's choice and span many
                  #orders. In 1/cm^2 a typical SLD is ~2e10, so ANY finite
                  #bound picked here would be wrong for some convention --
                  #a limit of 1e3 would clamp such a value at the bound on
                  #the first step, and the fit would report convergence while
                  #pinned there. There is no honest finite choice, so there
                  #is none.
                  #
                  #Unbounded also sidesteps the fallback heuristic below
                  #(x/50, x*50), which inverts or collapses for a negative
                  #start.
                  "rhoCore": (-np.inf, np.inf),
                  "rhoShell": (-np.inf, np.inf)}

    #Fitters that do NOT honour box bounds. `lm` is scipy's
    #Levenberg-Marquardt, which has no bounded variant; bumps passes the
    #bounds to it and they are ignored. Everything else here is bounded:
    #least_squares is a bounded trust region, the population methods sample
    #within the box by construction, and NLopt takes explicit lower and
    #upper vectors.
    #
    #This matters because most parameters here ARE bounded -- phi in (0,1),
    #dR strictly positive, d in [0,3], c in [0,2] -- so `lm` can wander
    #somewhere the model does not admit and report a converged fit. Greying
    #the bound entries says so at the point of use rather than leaving the
    #user to infer it from a result that will not move.
    UNBOUNDED_FITTERS = ("bumps lm",)

    #Solvers that honour the Mann damping term. Only the plain fixed-point
    #iteration does: the others choose their own step length.
    MANN_SOLVERS = ("Picard / Mann",)

    def _syncMannAlpha(self):
        """Enable the damping entry only for the Picard/Mann solver."""
        e = getattr(self, "_keyedEntries", {}).get("mannAlpha")
        if e is not None:
            try:
                e.setEnabled(self.solverVar.get() in self.MANN_SOLVERS)
            except Exception:
                pass

    def _syncFitterBounds(self):
        """Grey the bound entries when the chosen fitter ignores them."""
        ignores = self.fitterVar.get() in self.UNBOUNDED_FITTERS
        for name, pair in getattr(self, "_fitBoundEntries", {}).items():
            #Only touch boxes that are otherwise live: a parameter already
            #disabled because it does not apply to this model must stay
            #disabled.
            cb = getattr(self, "_fitChecks", {}).get(name)
            applicable = cb is None or _isLive(cb)
            for be in pair:
                be.setEnabled(not (ignores or not applicable))
        if hasattr(self, "fitterNoteVar"):
            self.fitterNoteVar.set(
                "this fitter ignores bounds" if ignores else "")

    #Hover help. One line per field, shown in a single box rather than
    #printed permanently beside every entry: the inline hints were useful
    #once and then cost vertical space on every scroll thereafter.
    HELP = {
        "meanRadius": "Mean radius, in the reciprocal units of Q. Sets the "
                      "length scale. The scattering radius is the HARD-CORE "
                      "radius, sigma/2.",
        "srel": "Relative standard deviation of the size distribution, "
                "sigma/<sigma>. Not a percentage.",
        "phi": "Volume fraction. Physically 0 to 1; a fitted value "
               "approaching any packing limit means the model is wrong.",
        "nbins": "Size classes for S(Q). Few are needed -- the nodes are "
                 "moment-matched. Cost of a pair-sum scheme grows as "
                 "p(p+1)/2.",
        "nFF": "Size classes for the form factor. It oscillates and needs "
               "many: a rule of thumb is more than Qmax*sigma*srel.",
        "shell": "Shell thickness dR. The polydispersity is on the CORE, so "
                 "R_outer = R_core + dR and the interaction diameter is "
                 "2(R_core + dR).",
        "rhoCore": "Core scattering length density, in your own units. Fixed "
                   "-- it sets the scale of the contrast.",
        "rhoShell": "Shell scattering length density. Derived from the ratio "
                    "below; editing either updates the other.",
        "rhoRatio": "The FITTED contrast parameter, rho_shell/rho_core. Only "
                    "the ratio is determined by the data -- the magnitude is "
                    "perfectly correlated with the scale. A negative value "
                    "means the contrasts oppose.",
        "scale": "Overall scale. Solved exactly by linear least squares when "
                 "ticked. Physically the number density times the conversion "
                 "implied by your units of Q and SLD.",
        "background": "Flat incoherent background. Solved exactly when "
                      "ticked. A NEGATIVE value is a diagnostic: the model "
                      "overshoots and the fit is buying agreement.",
        "porodA": "Amplitude of the power-law background. Linear in the "
                  "model, so solved exactly rather than fitted. Constrained "
                  "to be non-negative.",
        "porodD": "Exponent offset: the tail is Q^(-4+d). d = 0 is Porod's "
                  "law for a smooth sharp interface; larger d is shallower.",
        "porodQmin": "Below this Q the power law is held constant instead of "
                     "extrapolated. Set it to your lowest measured Q to stop "
                     "the smearing integral reaching into unmeasured "
                     "territory.",
        "linkC": "delta = c x dR. c = 1 if the attraction range IS the "
                 "layer; c = 2 if two layers overlap when particles touch.",
        "Qmin": "Lower Q of the CALCULATED curve. Not the data range.",
        "Qmax": "Upper Q of the calculated curve.",
        "nQ": "Number of Q points calculated.",
        "findAlpha": "Solve the closure's mixing parameter alpha by "
                     "thermodynamic consistency -- requiring the "
                     "compressibility and virial routes to the pressure to "
                     "agree -- instead of entering it. Costs three OZ solves "
                     "per trial value, so a Compute becomes dozens of solves.",
        "linkDelta": "Tie the potential's range to the shell: delta = c x dR, "
                     "recomputed every iteration so it follows dR as the fit "
                     "moves it. Offered only for SquareWell and "
                     "StickyHardSphere, whose second argument is a width in "
                     "absolute length.",
        "usePorod": "Add a sloping background, A x Q^(-4+d), to the flat "
                    "one. Its amplitude is linear and solved exactly, so "
                    "this costs one extra fitted parameter, not two.",
        "deflate": "How many times to reject an unphysical root and "
                   "re-solve with it deflated away. S(Q) is a variance and "
                   "cannot be negative, but nothing about the iteration "
                   "detects a negative one -- a solver can converge to a "
                   "residual of 1e-13, report success, and sit on a "
                   "negative-compressibility branch. Each retry excludes one "
                   "more root and re-solves with THE SAME solver, so your "
                   "choice of solver is respected.\n\n"
                   "APPLIES TO COMPUTE ONLY, NOT TO FIT, and that is "
                   "deliberate rather than an oversight. During a fit the "
                   "optimiser calls the solver hundreds of times and "
                   "routinely wanders into unphysical territory; rescuing "
                   "some of those points and not others would make "
                   "chi-squared jump between neighbouring parameter values, "
                   "and a least-squares optimiser assumes a smooth "
                   "residual. The refusal is also information -- it tells "
                   "the optimiser to back off.\n\n"
                   "The useful workflow is the other way round: fit, get a "
                   "suspicious answer, then recompute at those parameters "
                   "with this on, to ask whether a second branch exists "
                   "there.",
        "warmStart": "Seed each OZ solve with the previous converged gamma "
                     "instead of starting from zero. Faster, and keeps the "
                     "fit on one branch -- but can also hold it on a wrong "
                     "one, which is why it is off by default.",
        "kernel": "Which resolution kernel. RICIAN is correct: the "
                  "instrument broadens Q in two dimensions and the data are "
                  "radially averaged, so the distribution of |Q| is Rician. "
                  "A Gaussian is its large-Q/dQ limit and is fine wherever "
                  "dQ/Q is small -- at dQ/Q = 0.08 the two agree closely, at "
                  "0.55 the Gaussian puts 44% of the lowest point's weight "
                  "below Qmin and some at NEGATIVE Q against 34% for the "
                  "Rician. Gaussian is kept so an earlier result can be "
                  "reproduced.",
        "smear": "Apply the resolution from the data's fourth column. "
                 "Without it a fitted polydispersity is biased HIGH by "
                 "around 15 %, and chi-squared gives no sign of it.",
        "mannAlpha": "Damping for the Picard/Mann iteration: "
                     "x_(n+1) = (1-a) x_n + a T(x_n). a = 1 is plain Picard; "
                     "below 1 it is Mann's iteration, slower but able to "
                     "converge where undamped Picard diverges -- it rescued "
                     "a Lennard-Jones case at a = 0.5. Applies only to the "
                     "Picard/Mann solver.",
        "solver": "Which fixed-point solver computes each OZ solution. "
                  "Prefer a FIXED-POINT method: at a fold the Newton-Krylov "
                  "family converges to negative-compressibility branches -- "
                  "genuine roots, but unphysical ones. KINSOL KIN_FP is both "
                  "fixed-point and the fastest available.",
        "fitter": "Which optimiser runs on Fit. least_squares is right for "
                  "routine work; the population methods are hours rather "
                  "than minutes here, since every evaluation is a full OZ "
                  "solve.",
    }

    def _bindHelp(self, widget, key):
        """Show this field's help line while the cursor is over it."""
        text = self.HELP.get(key)
        if not text:
            return
        qtkit.on_hover(widget,
                       enter=lambda t=text: self.helpVar.set(t),
                       leave=lambda: self.helpVar.set(""))

    def _rebuildFitFlags(self):
        """Enable or disable the inline 'vary' boxes; rebuild only pot0..N.

        The checkboxes for the fixed set of parameters are created ONCE,
        beside their own entries (see the `entry` helper), and this method
        only changes their state. Nothing is destroyed, so the layout never
        reflows and a checkbox cannot survive a rebuild it should not have --
        which would silently fit a parameter the model is not using.

        The potential's own arguments are the exception: their NUMBER changes
        with the potential, so they are still created and destroyed in
        `fitVarFrame`.
        """
        #Which of the fixed set currently applies.
        coreShell = self.ffVar.get() == "Core-shell"
        linked = (getattr(self, "linkDeltaVar", None) is not None
                  and self.linkDeltaVar.get()
                  and self._deltaParamIndex() is not None)
        porod = getattr(self, "porodVar", None) is not None \
            and self.porodVar.get()
        applicable = {
            "meanRadius": True, "srel": True, "phi": True,
            "scale": True, "background": True,
            "shell": coreShell, "rhoRatio": coreShell,
            "linkC": linked,
            "porodA": porod, "porodD": porod,
        }
        for name, cb in getattr(self, "_fitChecks", {}).items():
            enabled = bool(applicable.get(name, True))
            cb.setEnabled(enabled)
            e = getattr(self, "_fitEntries", {}).get(name)
            if e is not None:
                e.setEnabled(enabled)
            #The bound entries grey with their parameter too: editing limits
            #for something the model is not using is as misleading as
            #editing its value.
            for be in getattr(self, "_fitBoundEntries", {}).get(name, ()):
                be.setEnabled(enabled)

        #Potential arguments and the closure parameter: variable in number,
        #so still built into their own frame.
        _clearChildren(self.fitVarFrame)
        fg = self.fitVarFrame.layout()
        for n in list(self.fitFlags):
            if n.startswith("pot") or n == "closureParam":
                self.fitFlags.pop(n, None)
        names = []
        if self.closureParamVar is not None:
            names.append("closureParam")
        for i in range(len(self.potParamVars)):
            #A linked potential argument is not independently fittable: it is
            #computed from the shell thickness, so offering a checkbox for it
            #would let the user fit a quantity that is then overwritten.
            if self.linkDeltaVar.get() and i == self._deltaParamIndex():
                continue
            names.append("pot%d" % i)
        for i, n in enumerate(names):
            v = qtkit.BooleanVar(value=False)
            fg.addWidget(qtkit.check(v, n), i//2, i % 2, _AL)
            self.fitFlags[n] = v
        #Re-apply the fitter's own bound policy: the loop above may have
        #re-enabled bound entries that the chosen fitter ignores.
        if hasattr(self, "fitterVar"):
            self._syncFitterBounds()

    def _writeBackParameters(self, parameters, payload=None):
        """Put fitted values into the entries they came from.

        Used both when a fit finishes and, throttled, while it runs, so a
        following Compute reproduces the fit and an interrupted fit leaves
        the entries holding the best point rather than the starting one.

        Every write is guarded individually: a field that has been destroyed
        by a form-factor change, or a name with no entry, must not stop the
        rest from updating.
        """
        for k, v in (parameters or {}).items():
            try:
                if k == "meanRadius":
                    self.meanRadiusVar.set(f"{v:.6g}")
                elif k == "srel":
                    self.srelVar.set(f"{v:.6g}")
                elif k == "phi":
                    self.phiVar.set(f"{v:.6g}")
                elif k == "shell":
                    self.shellVar.set(f"{v:.6g}")
                elif k == "rhoRatio":
                    #Its own field; the trace updates SLD shell.
                    self.rhoRatioVar.set(f"{v:.6g}")
                elif k == "linkC":
                    self.linkCVar.set(f"{v:.6g}")
                elif k == "porodD":
                    self.porodDVar.set(f"{v:.6g}")
                elif k == "closureParam":
                    self.closureParamVar.set(f"{v:.6g}")
                elif k.startswith("pot"):
                    self.potParamVars[int(k[3:])].set(f"{v:.6g}")
            except Exception:
                pass
        if payload is None:
            return
        #The LINEAR terms are solved rather than fitted, so they never appear
        #in `parameters`. They are written back only where the user left them
        #free: a ticked box means "solve it and show me", an unticked one
        #means the value is theirs and must not be overwritten.
        try:
            if "scale" not in self.fitFlags or self.fitFlags["scale"].get():
                self.scaleVar.set(f"{payload['scale']:.6g}")
            if ("background" not in self.fitFlags
                    or self.fitFlags["background"].get()):
                self.backgroundVar.set(f"{payload['background']:.6g}")
            if (payload.get("porodAmplitude") is not None
                    and ("porodA" not in self.fitFlags
                         or self.fitFlags["porodA"].get())):
                self.porodAVar.set(f"{payload['porodAmplitude']:.6g}")
        except Exception:
            pass

    #NUMERICAL SETTINGS, edited in a dialog rather than on the main panel.
    #
    #These govern how each OZ solve is discretised and how hard it tries.
    #They are set once for a study and then left alone, so putting them
    #beside the model parameters would cost permanent space for something
    #touched rarely -- the reason the OZ solver tab's own block is crowded.
    #
    #Defaults match what GenericPolydisperseSAS used when the tab passed
    #nothing: 4095 radial points at 100 per diameter. `transformType` was
    #not reachable from this tab at all, so type 4 -- second order, and
    #cheaper on a power-of-two grid -- could not be selected despite being
    #implemented.
    FACTORY_SETTINGS = {
        "gridN": 4095,
        "pointsPerSigma": 100,
        "maxIterations": 8000,
        "transformType": 1,
    }

    @property
    def SETTINGS_DEFAULTS(self):
        """Start values of the numerical settings: the user's preferences
        (Settings -> Preferences, 'Polydisperse (any potential) tab'), whose
        factory values are those listed in FACTORY_SETTINGS. A session file
        overrides them."""
        g = prefs.values("oz.generic")
        t = int(g["transform_type"])
        k = int(g["grid_exponent"])
        return {"gridN": 2**k if t == 4 else 2**k - 1,
                "pointsPerSigma": int(g["points_per_sigma"]),
                "maxIterations": int(g["max_iterations"]),
                "transformType": t}

    def _onSettings(self):
        """Open the numerical-settings dialog.

        A modal QDialog shown with show() rather than exec(): like the Tk
        Toplevel + grab_set() it replaces, it blocks input to the rest of the
        window but returns at once, and OK applies the values. The dialog is
        returned (and kept as self._settingsDialog) so it can be driven from
        a script or a test: its `kVar`, `settingVars`, `apply` and `defaults`
        attributes are the variables and actions behind the controls.
        """
        cur = dict(self.SETTINGS_DEFAULTS)
        cur.update(getattr(self, "_settings", {}))
        dlg = QtWidgets.QDialog(self)
        dlg.setWindowTitle("Numerical settings")
        dlg.setModal(True)
        dlg.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
        frm = QtWidgets.QGridLayout(dlg)
        frm.setContentsMargins(10, 10, 10, 10)

        rows = (
            ("pointsPerSigma", "Points per diameter:",
             "Radial resolution. The grid must resolve the narrowest "
             "feature of the potential: a square well of width 0.02 sigma "
             "needs far more than one of width 0.5."),
            ("maxIterations", "Max solver iterations:",
             "Given up after this many. A FAILED solve costs the full "
             "budget, so a large value makes a fit slow exactly where it is "
             "struggling."),
            ("transformType", "Transform type (1 or 4):",
             "Type 1 puts grid points ON the hard core and is first order. "
             "Type 4 puts them at (n+1/2)dr -- the midpoint rule, second "
             "order, measured 139x to 1092x more accurate AND faster on a "
             "power-of-two grid. But it needs every pair core between grid "
             "points, which cannot be arranged for a mixture, so it is "
             "correct only for ONE size class."),
        )
        vars_ = {}
        note = qtkit.StringVar(value="")

        #N IS ENTERED AS THE EXPONENT k, not as N itself.
        #
        #The efficient sizes are not arbitrary: a DST-I goes through an FFT
        #of length 2(N+1) and so wants N = 2^k - 1, while a DST-IV is a
        #length-N transform and wants N = 2^k. An awkward length costs 9.5x
        #for type 1, and 16383 = 3x43x127 costs type 4 a factor of three.
        #Asking for k makes a bad size unreachable rather than merely
        #discouraged, and the resulting N is shown so nothing is hidden.
        kRow = 0
        curK = max(int(round(np.log2(cur["gridN"] + 1))), 4)
        kLab = QtWidgets.QLabel("Grid exponent k:")
        frm.addWidget(kLab, kRow, 0, _AR)
        kVar = qtkit.StringVar(value=str(curK))
        kEntry = qtkit.entry(kVar, 12)
        frm.addWidget(kEntry, kRow, 1, _AL)
        nLabelVar = qtkit.StringVar(value="")
        frm.addWidget(qtkit.label(var=nLabelVar, color="grey"), kRow, 2, _AL)

        def _showN(*_):
            try:
                k = int(float(kVar.get()))
                t = int(float(vars_["transformType"].get())) \
                    if "transformType" in vars_ else 1
            except (ValueError, KeyError):
                nLabelVar.set("?")
                return
            n = (1 << k) if t == 4 else (1 << k) - 1
            nLabelVar.set(f"N = {n}   (2^{k}{'' if t == 4 else ' - 1'})")
        kVar.trace_add("write", _showN)

        kHelp = ("The grid is 2^k - 1 points for transform type 1 and 2^k "
                 "for type 4, because that is what makes the underlying FFT "
                 "a power of two -- 9.5x faster than an awkward length for "
                 "type 1, and 3x for type 4. k is entered rather than N so "
                 "an inefficient size cannot be chosen by accident; the "
                 "resulting N is shown beside it. k = 12 gives 4095.")
        for wdg in (kEntry,):
            qtkit.on_hover(wdg, enter=lambda t=kHelp: note.set(t))

        for i, (key, label, helpText) in enumerate(rows, start=1):
            lab = QtWidgets.QLabel(label)
            frm.addWidget(lab, i, 0, _AR)
            v = qtkit.StringVar(value=str(cur[key]))
            e = qtkit.entry(v, 12)
            frm.addWidget(e, i, 1, _AL)
            vars_[key] = v
            for wdg in (lab, e):
                qtkit.on_hover(wdg, enter=lambda t=helpText: note.set(t))
                #NO leave callback. The help STAYS on the last thing the
                #cursor was over, rather than blanking the moment it moves
                #between widgets: a box that empties as you reach for the
                #entry you were reading about is worse than useless.
        if "transformType" in vars_:
            vars_["transformType"].trace_add("write", _showN)
        _showN()
        #FIXED-SIZE, SCROLLABLE help area. A text pane rather than a label so
        #its height is in lines and does not follow its content -- the dialog
        #must not resize as the cursor moves -- and so a longer entry than
        #the box can show is reachable by scrolling rather than simply cut.
        helpText_ = qtkit.text_view(mono=False, wrap=True)
        helpText_.setStyleSheet("QPlainTextEdit { background: #f4f4f4; color: #204a87; }")
        fm = helpText_.fontMetrics()
        helpText_.setFixedHeight(5*fm.lineSpacing() + 2*int(helpText_.document().documentMargin()) + 6)
        helpText_.setMinimumWidth(54*fm.horizontalAdvance("0"))
        helpText_.setVerticalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        frm.addWidget(helpText_, len(rows)+1, 0, 1, 3)

        def _setNote(*_):
            helpText_.setPlainText(note.get())
        note.trace_add("write", _setNote)
        note.set(kHelp)                      # something to read on opening

        def apply():
            try:
                new = {}
                for key, v in vars_.items():
                    new[key] = int(float(v.get()))
                if new["transformType"] not in (1, 4):
                    raise ValueError("transform type must be 1 or 4")
                #N follows from k and the transform type, so it can only
                #ever be an efficient size.
                k = int(float(kVar.get()))
                if not (4 <= k <= 20):
                    raise ValueError(
                        f"grid exponent k = {k} is out of range; "
                        f"use 4 to 20 (k = 12 gives N = 4095)")
                new["gridN"] = ((1 << k) if new["transformType"] == 4
                                else (1 << k) - 1)
                if new["pointsPerSigma"] < 4:
                    raise ValueError("grid too coarse to resolve anything")
            except ValueError as exc:
                showerror("bad setting", str(exc), parent=dlg)
                return False
            self._settings = new
            dlg.accept()
            return True

        def defaults():
            for k_, v in vars_.items():
                v.set(str(self.SETTINGS_DEFAULTS[k_]))
            kVar.set(str(prefs.get("oz.generic.grid_exponent")))

        frm.addWidget(qtkit.hbox(None, qtkit.button("Defaults", defaults),
                                 qtkit.button("Cancel", dlg.reject),
                                 qtkit.button("OK", apply), stretch=False),
                      len(rows)+2, 0, 1, 3)
        dlg.kVar, dlg.settingVars, dlg.nLabelVar, dlg.noteVar = kVar, vars_, nLabelVar, note
        dlg.apply, dlg.defaults = apply, defaults
        dlg.adjustSize()
        dlg.setFixedSize(dlg.sizeHint())            # Tk: resizable(False, False)
        self._settingsDialog = dlg
        dlg.show()
        return dlg

    def _autosaveDirectory(self):
        """Where restore.oz1 goes: data file, then session file, then asked.

        WRITABILITY IS TESTED, not assumed. A data file may well sit on a
        read-only share or a mounted instrument directory -- common enough
        that a silent failure to autosave would be the likely case rather
        than the rare one, and the whole point of the autosave is that it is
        there when something went wrong.

        Returns None when nowhere is available, which is the caller's cue to
        ask.
        """
        for cand in (os.path.dirname(getattr(self, "dataPath", "") or ""),
                     os.path.dirname(getattr(self, "_sessionPath", "") or ""),
                     getattr(self, "_autosaveDir", None)):
            if cand and os.path.isdir(cand) and os.access(cand, os.W_OK):
                return cand
        return None

    def _autosaveSession(self, name="restore.oz1"):
        """Write the session to `name`, beside the loaded data file.

        Called from the fit-progress handler, so it inherits that handler's
        one-per-second throttle. Failures are swallowed deliberately: a fit
        must not die because a directory is read-only or a file is locked.
        """
        try:
            base = self._autosaveDirectory()
            if not base:
                #Nowhere writable and nothing chosen. Skip silently: _onFit
                #asks before starting, so reaching here means the user
                #declined, and nagging once a second would be worse than no
                #autosave.
                return
            payload = {"format": "sasfit_polydisperse_tab_save_v2",
                       "tab": self._sessionTabName(),
                       "tabIndex": self.SESSION_TAB_INDEX,
                       "runs": [],
                       "session": self.sessionState()}
            #Written to a temporary name and moved into place, so an
            #interrupted write cannot leave a half-file where the good one
            #was -- the whole point of the autosave is that it is there when
            #something went wrong.
            path = os.path.join(base, name)
            tmp = path + ".tmp"
            with open(tmp, "w", encoding="utf-8") as fh:
                json.dump(payload, fh, indent=2, sort_keys=True)
                fh.write("\n")
            os.replace(tmp, path)
            self._autosavePath = path
        except Exception:
            pass

    def _onInterrupt(self):
        """Stop a running FIT as well as a running single solve.

        The mixin's version only sets solverInstance.isInterrupted, which the
        fixpoint loops poll -- that stops one Ornstein-Zernike solve. During a
        fit the solves are created inside PolydisperseFit and are not reachable
        that way, and stopping one of them would merely make the optimiser take
        the next step. So a separate flag is raised, which the fit checks
        between evaluations and turns into a FitAborted.
        """
        self._abortFit = True
        super()._onInterrupt()
        self.statusVar.set("interrupt requested; stopping after the current "
                           "solve...")

    # ------------------------------------------------------------------
    #Session save/restore. The controls call these if they exist; see
    #tab_controls.PolydisperseTabControls._onSaveAll.
    #
    #Everything that makes a session RESUMABLE lives here: the input fields,
    #which parameters were free, the measured data, and the last fit result.
    #Saving the computed runs alone gives curves to look at but leaves you
    #re-entering every field and re-loading the data file by hand -- which is
    #precisely the friction that stops people re-running a fit with one
    #parameter changed.

    #Every entry worth restoring, as attribute name -> saved key. Listed
    #explicitly rather than swept up by introspection, so adding a field is a
    #deliberate act and a renamed one fails loudly instead of silently
    #dropping out of the save.
    _SESSION_VARS = (
        "meanRadiusVar", "srelVar", "phiVar", "nbinsVar", "nFFVar",
        "shellVar", "rhoCoreVar", "rhoShellVar", "rhoRatioVar",
        "scaleVar", "backgroundVar",
        "QminVar", "QmaxVar", "nQVar", "ffVar", "potentialVar",
        "closureVar", "closureParamVar", "closureParam2Var", "distVar",
        "linkDeltaVar", "linkCVar", "porodVar", "porodDVar", "porodAVar",
        "porodQminVar", "fitterVar", "warmStartVar", "mannAlphaVar",
        "kernelVar",
        #smearVar decides whether the dQ column is USED. Omitting it would
        #restore the data and the resolution array but silently lose the
        #choice to apply them -- and an unsmeared fit biases the
        #polydispersity high by ~15 % without any sign in chi-squared.
        "smearVar",
        #The numerical route: which OZ solver, and how many deflations of an
        #unphysical root. Not saved by pyOZgui's Tk version, so a reloaded
        #session silently fell back to the default solver and to no deflation
        #-- a different calculation from the one the file records. Older files
        #without these keys keep the current choice.
        "solverVar", "deflateVar",
    )

    def sessionState(self):
        state = {"entries": {}, "fitFlags": {}, "data": None, "fit": None,
                 #Sign of well depths / Yukawa amplitudes: positive =
                 #attractive (see pysasfit.oz.sign_convention). Files
                 #without the key are pyOZgui's and are converted on load.
                 "signConvention": _signConvention.CONVENTION}
        for name in self._SESSION_VARS:
            var = getattr(self, name, None)
            if var is not None:
                try:
                    state["entries"][name] = var.get()
                except Exception:
                    pass
        for name, var in getattr(self, "fitFlags", {}).items():
            try:
                state["fitFlags"][name] = bool(var.get())
            except Exception:
                pass
        #EDITED BOUNDS travel with the session. A limit narrowed from an
        #independent measurement is knowledge about the sample, not a
        #preference -- losing it on reload would quietly return the fit to
        #the generic defaults.
        state["fitBounds"] = {}
        for name, (loV, hiV) in getattr(self, "_fitBoundVars", {}).items():
            try:
                state["fitBounds"][name] = [loV.get(), hiV.get()]
            except Exception:
                pass
        for name in ("potParamVars",):
            vs = getattr(self, name, None)
            if vs:
                state[name] = [v.get() for v in vs]
        #The measured data travel WITH the file. Storing only a path would
        #break the moment the file moved, and these arrays are small beside
        #the runs already being written.
        data = getattr(self, "data", None)
        if data is not None:
            Q, I, dI = data
            state["data"] = {
                "Q": np.asarray(Q, float).tolist(),
                "I": np.asarray(I, float).tolist(),
                "dI": (None if dI is None
                       else np.asarray(dI, float).tolist()),
                "dQ": (None if getattr(self, "dQ", None) is None
                       else np.asarray(self.dQ, float).tolist()),
                "path": getattr(self, "dataPath", None)}
        fit = getattr(self, "fitResult", None)
        if isinstance(fit, dict):
            #The fit result carries NUMPY ARRAYS (Q and the fitted curve)
            #that the plotting code reads back as fr["Q"] and fr["fit"].
            #An earlier version filtered the dict to JSON-safe scalars, which
            #dropped exactly those two -- so a restored session had a
            #fitResult without "Q", and redrawing raised KeyError('Q')
            #outside the restore's own error handling, killing the whole
            #load and taking the data with it.
            saved = {}
            for k, v in fit.items():
                if isinstance(v, np.ndarray):
                    saved[k] = {"__ndarray__": v.tolist()}
                elif isinstance(v, (int, float, str, bool, type(None),
                                    dict, list)):
                    saved[k] = v
            state["fit"] = saved
        #SETTINGS: the grid, the transform type and the iteration limit.
        #
        #These were NOT saved, and that made a session file a poor record of
        #what it claims to record: reloading one silently recomputed on the
        #defaults rather than on the grid the result was obtained with. The
        #symptom is worse than a changed number -- a square-well fit saved at
        #a fine grid reloaded at 100 points per diameter and DIVERGED, since
        #a narrow well needs points across it (see the under-resolved-well
        #discussion in the report). A file that cannot reproduce its own
        #result is not a session file.
        #
        #Saved as the merged dict rather than the overrides alone, so the
        #record is absolute: a later change to SETTINGS_DEFAULTS cannot
        #retroactively alter what an old session meant.
        s = dict(self.SETTINGS_DEFAULTS)
        s.update(getattr(self, "_settings", {}))
        state["settings"] = s
        return state

    def restoreSessionState(self, state):
        #SIGN CONVENTION FIRST, on a copy: a file written before the
        #project-wide convention A holds the square-well / piecewise-constant
        #depths and the single-Yukawa strength with pyOZgui's opposite sign.
        import copy
        state = copy.deepcopy(state)
        signNote = _signConvention.convert_generic_session(state)
        #SETTINGS FIRST, before anything recomputes. The grid, transform type
        #and iteration limit govern how every subsequent calculation is done,
        #so restoring them after the entries would leave the first compute
        #running on the defaults. Older session files have no settings block;
        #those keep whatever is currently set, which is the best available
        #guess and is why this is a plain update rather than a replacement.
        saved = state.get("settings")
        if isinstance(saved, dict) and saved:
            cur = dict(getattr(self, "_settings", {}))
            cur.update({k: v for k, v in saved.items()
                        if k in self.SETTINGS_DEFAULTS})
            self._settings = cur
        for name, value in (state.get("entries") or {}).items():
            var = getattr(self, name, None)
            if var is not None:
                try:
                    var.set(value)
                except Exception:
                    pass
        #A SOLVER THIS INSTALLATION DOES NOT OFFER (e.g. a SUNDIALS solver in a
        #file saved where sundials4py is installed, reopened where it is not)
        #must not stay in the box: selectedSolverClass() would return None and
        #the compute would silently use the default. Fall back to the first
        #available solver and say so; the same for a deflation count outside
        #the offered range.
        self._restoreNote = signNote
        saved = (state.get("entries") or {})
        choices = getattr(self, "solverChoices", None) or {}
        solverVar = getattr(self, "solverVar", None)
        if choices and solverVar is not None and "solverVar" in saved \
                and solverVar.get() not in choices:
            fallback = next(iter(choices))
            self._restoreNote = "; ".join(filter(None, [
                signNote, f"solver '{saved['solverVar']}' is not available here; "
                          f"using '{fallback}'"]))
            solverVar.set(fallback)
        deflateVar = getattr(self, "deflateVar", None)
        if deflateVar is not None and str(deflateVar.get()) not in ("0", "1", "2", "3"):
            deflateVar.set("0")
        #REBUILD THE DEPENDENT WIDGETS FIRST, and in this order.
        #
        #_onPotentialChanged destroys and recreates potParamVars from the
        #potential just restored, so it MUST run before those values are
        #written back -- an earlier version restored them first, zipping
        #against the previous potential's (often empty) list, so the values
        #vanished and the potential appeared unset.
        #
        #_rebuildFitFlags runs last because the checkbox list is built from
        #everything above it: the form factor decides whether shell and the
        #SLDs appear, the potential decides how many pot0..potN there are.
        for hook in ("_onPotentialChanged", "_onClosureChanged",
                     "_syncFormFactor", "_rebuildFitFlags"):
            fn = getattr(self, hook, None)
            if callable(fn):
                try:
                    fn()
                except Exception:
                    pass
        #Closure parameters are recreated by _onClosureChanged, so restore
        #them after it rather than with the other entries.
        for name in ("closureParamVar", "closureParam2Var"):
            value = (state.get("entries") or {}).get(name)
            var = getattr(self, name, None)
            if value is not None and var is not None:
                try:
                    var.set(value)
                except Exception:
                    pass
        vals = state.get("potParamVars")
        if vals:
            for v, value in zip(getattr(self, "potParamVars", []), vals):
                try:
                    v.set(value)
                except Exception:
                    pass
        for name, value in (state.get("fitFlags") or {}).items():
            var = getattr(self, "fitFlags", {}).get(name)
            if var is not None:
                try:
                    #True/False literals, not bool(value): JSON can return
                    #0, 1, "true" or None here; normalising keeps the
                    #variable and its checkbox in agreement when the fit
                    #asks.
                    var.set(True if value else False)
                except Exception:
                    pass
        for name, pair in (state.get("fitBounds") or {}).items():
            bv = getattr(self, "_fitBoundVars", {}).get(name)
            if bv is not None and len(pair) == 2:
                try:
                    bv[0].set(pair[0])
                    bv[1].set(pair[1])
                except Exception:
                    pass
        d = state.get("data")
        if d:
            Q = np.asarray(d["Q"], float)
            I = np.asarray(d["I"], float)
            dI = None if d.get("dI") is None else np.asarray(d["dI"], float)
            self.data = (Q, I, dI)
            self.dQ = (None if d.get("dQ") is None
                       else np.asarray(d["dQ"], float))
            self.dataPath = d.get("path")
            #Enable the Fit button. It starts disabled and is otherwise only
            #enabled by _onLoadData, so a session that restored the data
            #still left it greyed out -- the data were there, the fit was
            #not reachable. Anything _onLoadData enables on receiving data
            #has to be enabled here too.
            if hasattr(self, "fitBtn"):
                self.fitBtn.setEnabled(True)
            #The smear checkbox is disabled until a dQ column exists, so it
            #must be re-enabled here or the restored smearVar cannot take
            #effect.
            if self.dQ is not None and hasattr(self, "smearCheck"):
                self.smearCheck.setEnabled(True)
            #Rebuild the data description line.
            if hasattr(self, "dataLabelVar"):
                try:
                    bits = [f"{Q.size} points",
                            f"Q {Q.min():.4g}..{Q.max():.4g}",
                            "with dI" if dI is not None else "no dI"]
                    if self.dQ is not None:
                        frac = self.dQ/np.where(Q > 0, Q, np.nan)
                        bits.append(f"dQ/Q {np.nanmin(frac):.3f}.."
                                    f"{np.nanmax(frac):.3f}")
                    bits.append("restored from session")
                    self.dataLabelVar.set(", ".join(bits))
                except Exception:
                    pass
        if state.get("fit") is not None:
            #Decode the arrays written by sessionState. Anything that still
            #lacks "Q" came from an older save, and plotting it would raise
            #KeyError -- so drop it rather than restore a fitResult that
            #cannot be drawn.
            fit = {}
            for k, v in state["fit"].items():
                if isinstance(v, dict) and "__ndarray__" in v:
                    fit[k] = np.asarray(v["__ndarray__"], float)
                else:
                    fit[k] = v
            self.fitResult = fit if ("Q" in fit and "fit" in fit) else None

    # ------------------------------------------------------------------
    @staticmethod
    def _largestRadius(p):
        """Upper end of the size distribution: the Q grid of the resolution
        has to resolve the oscillations of the largest particles."""
        shell = p["shell"] if p["ff"] == "Core-shell" else 0.0
        return p["meanRadius"]*(1.0 + 3.0*p["srel"]) + shell

    def _onLoadData(self):
        path = askopenfilename(
            title="Load measured I(Q)",
            filetypes=[("data", "*.dat *.txt *.csv *.ASC"), ("All files", "*.*")])
        if not path:
            return
        try:
            Q, I, dI, dQ = loadCurve(path, withResolution=True)
        except Exception as e:
            showerror("load failed", str(e))
            return
        self.data = (Q, I, dI)
        #Remembered for the session save, so a restored file can say where
        #the data came from.
        self.dataPath = path
        #A FOURTH column is taken as the Q resolution. It is read as the
        #Gaussian SIGMA, not the FWHM -- the two differ by 2.355 and the wrong
        #one silently rescales the fitted polydispersity, which is exactly the
        #bias smearing exists to remove. The checkbox lets it be switched off
        #so the effect can be seen; it is not there to be left off.
        self.dQ = dQ
        bits = [f"{len(Q)} points", f"Q {Q.min():.4g}..{Q.max():.4g}"]
        bits.append("with dI" if dI is not None else "no dI")
        if dQ is not None:
            frac = dQ/np.where(Q > 0, Q, np.nan)
            bits.append(f"dQ/Q {np.nanmin(frac):.3f}..{np.nanmax(frac):.3f}")
            self.smearCheck.setEnabled(True)
            self.smearVar.set(True)
        else:
            bits.append("no dQ column")
            self.smearCheck.setEnabled(False)
            self.smearVar.set(False)
        self.dataLabelVar.set(", ".join(bits))
        self.fitBtn.setEnabled(True)
        self._replot()

    def _currentValue(self, name):
        if name == "meanRadius":
            return float(self.meanRadiusVar.get())
        if name == "srel":
            return float(self.srelVar.get())
        if name == "phi":
            return float(self.phiVar.get())
        if name == "closureParam":
            return float(self.closureParamVar.get())
        #Both of these are reachable from the fit-flag list, so omitting them
        #here raises KeyError the moment the box is ticked.
        if name == "shell":
            return float(self.shellVar.get())
        if name == "rhoCore":
            return float(self.rhoCoreVar.get())
        if name == "rhoShell":
            return float(self.rhoShellVar.get())
        if name == "rhoRatio":
            #Read the ratio's OWN entry now that it has one. Deriving it from
            #the two SLDs would disagree with what the user sees the moment
            #rounding differs.
            return float(self.rhoRatioVar.get())
        if name == "linkC":
            return float(self.linkCVar.get())
        if name == "porodD":
            return float(self.porodDVar.get())
        if name == "porodA":
            return float(self.porodAVar.get())
        if name == "scale":
            return float(self.scaleVar.get())
        if name == "background":
            return float(self.backgroundVar.get())
        if name.startswith("pot"):
            return float(self.potParamVars[int(name[3:])].get())
        raise KeyError(name)

    def _onFit(self):
        if getattr(self, "data", None) is None:
            showinfo("no data", "load a data file first")
            return
        try:
            p = self._readInputs()
        except ValueError as e:
            showerror("input error", str(e))
            return
        #A DISABLED checkbox keeps its variable's value, so a box ticked
        #while core-shell was selected stays ticked after switching to a
        #sphere -- greyed, but still reading True. Filter on the widget's
        #state, or the fit would vary a parameter the model no longer has.
        def _enabled(n):
            cb = getattr(self, "_fitChecks", {}).get(n)
            if cb is None:
                return True            # potential args: created only when valid
            return _isLive(cb)
        free = [n for n, v in self.fitFlags.items() if v.get() and _enabled(n)]
        #WHERE restore.oz1 GOES, settled before the fit rather than during
        #it. Normally the data file's directory, else the session file's --
        #both tested for actual writability, since a data file may sit on a
        #read-only share. Only if neither works is the user asked, which on
        #an ordinary setup means never.
        if self._autosaveDirectory() is None:
            chosen = askdirectory(
                title="Neither the data nor the session directory is "
                      "writable -- where should restore.oz1 go?")
            #Declining is a legitimate answer: fit without the autosave
            #rather than refuse to fit.
            self._autosaveDir = chosen or ""
        if not free:
            showinfo("nothing to fit", "tick at least one parameter")
            return
        #Warn before a fit that would hold a linear term at exactly zero.
        #Both the background and the power-law amplitude default to 0 in
        #their entries, so an unticked box pins them at nothing -- the fit
        #then reports a converged result that a manual value beats easily,
        #which looks like a broken solver and is not.
        try:
            pre = self._readInputs()
        except Exception:
            pre = None
        if pre and pre.get("heldAtZero"):
            names = ", ".join(pre["heldAtZero"])
            if not askokcancel(
                    "parameter held at zero",
                    f"These are unticked under 'Fit to measured data' and "
                    f"their entries are 0, so the fit will hold them at "
                    f"zero:\n\n    {names}\n\n"
                    f"They enter the model linearly and are solved EXACTLY "
                    f"at no cost when ticked. Leaving them at zero is "
                    f"usually unintended.\n\nFit anyway?"):
                return
        #scale and background are ticked like the rest, but they must NOT go
        #to the nonlinear optimiser: they enter the model linearly and are
        #solved exactly by weighted least squares inside the fitter. Their
        #flags are read separately in _readInputs and passed as fixedScale /
        #fixedBackground. Leaving them in `params` would hand the optimiser
        #the two most strongly correlated parameters for nothing.
        LINEAR = ("scale", "background", "porodA")
        nonlinearFree = [n for n in free if n not in LINEAR]
        #The amplitude degeneracy is now structural rather than something to
        #be refused: the fitted contrast parameter is the RATIO
        #rhoShell/rhoCore, and the overall magnitude lives entirely in the
        #scale. So scale and rhoRatio are independent and may be fitted
        #together. The earlier guard against fitting scale with BOTH SLDs is
        #no longer reachable, because neither absolute SLD is offered.
        if not nonlinearFree:
            showinfo(
                "nothing to fit",
                "scale and background are solved exactly rather than fitted.\n"
                "Tick at least one other parameter.")
            return
        params = {}
        for n in nonlinearFree:
            x = self._currentValue(n)
            #BOUNDS FROM THE ENTRIES, not from FIT_BOUNDS. Those are only
            #the defaults the entries were seeded with; the user may have
            #narrowed them from an independent measurement, and ignoring
            #that would silently discard better information than the fit has.
            #Falls back to the table, and then to a heuristic, for anything
            #without a bounds widget.
            bv = getattr(self, "_fitBoundVars", {}).get(n)
            lo = hi = None
            if bv is not None:
                def _num(text, default):
                    t = str(text).strip().lower()
                    if t in ("inf", "+inf"):
                        return np.inf
                    if t == "-inf":
                        return -np.inf
                    try:
                        return float(t)
                    except ValueError:
                        showerror(
                            "bad bound",
                            f"bound '{text}' for '{n}' is not a number")
                        return None
                d = self.FIT_BOUNDS.get(n, (-np.inf, np.inf))
                lo = _num(bv[0].get(), d[0])
                hi = _num(bv[1].get(), d[1])
                #BUG FIX (Qt port): the Tk original went on to compare
                #`lo < hi` after _num had already reported a non-numeric
                #bound and returned None, which raised TypeError in the
                #button callback. The error has been shown; stop here.
                if lo is None or hi is None:
                    return
                if not (lo < hi):
                    showerror(
                        "bad bounds",
                        f"bounds for '{n}' are not increasing: "
                        f"[{lo:g}, {hi:g}]")
                    return
                #FIT_BOUNDS IS THE MAXIMUM DOMAIN, not a default to be
                #overridden. Its limits are physical -- a volume fraction
                #cannot exceed 1, a shell thickness cannot be negative, a
                #Porod exponent outside [0, 3] stops describing a background
                #-- so an edited bound may NARROW the range and must not
                #widen it. Refusing is better than clipping: a limit the user
                #typed and the program quietly ignored is worse than no
                #limit, because it looks respected.
                if lo < d[0] or hi > d[1]:
                    showerror(
                        "bounds outside the physical domain",
                        f"bounds for '{n}' lie outside the physical domain "
                        f"[{d[0]:g}, {d[1]:g}].\n\n"
                        f"You asked for [{lo:g}, {hi:g}]. Bounds may be "
                        f"narrowed from independent knowledge, but not "
                        f"widened past what the model admits.")
                    return
            if lo is None:
                lo, hi = self.FIT_BOUNDS.get(
                    n, (x/50.0 if x > 0 else -abs(x)*50, abs(x)*50 + 1.0))
                #No explicit bounds for this one, so the starting value wins
                #and the range is widened to admit it.
                lo, hi = min(lo, x*0.999), max(hi, x*1.001)
            elif not (lo <= x <= hi):
                #Refuse rather than clip. The value in the entry is what the
                #user believes the parameter to be; moving it silently to a
                #boundary would start the fit somewhere they did not choose
                #and did not see.
                showerror(
                    "value outside its bounds",
                    f"'{n}' is {x:g}, outside its bounds [{lo:g}, {hi:g}]."
                    f"\n\nEither change the value or widen the bounds.")
                return
            params[n] = (x, lo, hi)
        self.computeBtn.setEnabled(False)
        self.fitBtn.setEnabled(False)
        self.interruptBtn.setEnabled(True)
        self._abortFit = False
        self.statusVar.set("fitting (each step is an OZ solve)...")
        self.worker = threading.Thread(target=self._fitWorker,
                                       args=(p, params), daemon=True)
        self.worker.start()

    def _fitWorker(self, p, params):
        try:
            Q, I, dI = self.data
            #KEYWORDS, not positional. This read
            #    CoreShell(p["shell"], p["rhoCore"], p["rhoShell"])
            #but the signature is
            #    CoreShell(rho_core, rho_shell, rho_solvent, thickness, ratio)
            #so the shell THICKNESS was passed as rho_core, rho_core as
            #rho_shell, rho_shell as rho_solvent, and `thickness` was left
            #None -- which the constructor's own guard rejects, since it
            #requires exactly one of thickness and ratio. The core-shell path
            #could therefore never have produced a fit.
            #A FACTORY, not an instance: the shell thickness may itself be a
            #fitted parameter, so the form factor has to be rebuilt from the
            #current vector at every iteration. Passing an instance here is
            #what froze the thickness before.
            #
            #CoreShellFixedShell puts the polydispersity on the CORE, with
            #R_outer = R_core + shell. The older CoreShell is polydisperse in
            #the OUTER radius instead; the two are different physical models
            #and give different polydispersity and effective volume fraction.
            if p["ff"] == "Core-shell":
                def makeFF(shell=p["shell"], rhoCore=p["rhoCore"],
                           rhoShell=p["rhoShell"], rhoRatio=None,
                           **_ignored):
                    #The SHELL SLD comes from the fitted RATIO when one is
                    #supplied. Only the ratio is determined by the data --
                    #the overall magnitude is perfectly correlated with the
                    #scale -- so the fit varies rhoRatio and the core SLD
                    #stays at its entered value, setting the units.
                    rs = (rhoShell if rhoRatio is None
                          else float(rhoRatio)*float(rhoCore))
                    return CoreShellFixedShell(rho_core=rhoCore,
                                               rho_shell=rs,
                                               thickness=shell)
            else:
                makeFF = None
            fixed = {"phi": p["phi"], "srel": p["srel"],
                     "meanRadius": p["meanRadius"],
                     "shell": p["shell"],
                     "rhoCore": p["rhoCore"],
                     "rhoShell": p["rhoShell"],
                     "rhoRatio": p["rhoRatio"],
                     "linkC": p["linkC"],
                     "porodD": p["porodD"],
                     "closureParam": p["closureParam"],
                     "closureParam2": p["closureParam2"]}
            fitter = PolydisperseFit(
                Q, I, dI, potential=p["potential"],
                potentialArgs=p["potentialArgs"], closure=p["closure"],
                parameters=params, fixed=fixed,
                nbins=p["nbins"], nFF=p["nFF"],
                distribution=p["distribution"],
                resolution=p["resolution"],
                formfactorFactory=makeFF,
                solverClass=p["solverClass"],
                mannAlpha=p.get("mannAlpha"),
                warmStart=p["warmStart"],
                usePorod=p["usePorod"],
                porodQmin=p["porodQmin"],
                fixedPorodAmplitude=(p["porodA"] if p["fixPorodA"] else None),
                linkedArg=((p["deltaIndex"], p["linkC"], "shell")
                           if p["linkDelta"] and p["deltaIndex"] is not None
                           else None),
                fixedScale=(p["scale"] if p["fixScale"] else None),
                fixedBackground=(p["background"] if p["fixBackground"]
                                 else None),
                #Live updates. The worker must NOT touch widgets, so it only
                #puts the payload on the queue; the poller draws it on the GUI
                #thread. Throttled to one per second inside the fitter.
                onProgress=lambda d: self.resultQueue.put(("fitProgress", d)),
                progressInterval=1.0,
                shouldStop=lambda: getattr(self, "_abortFit", False),
                #The SAME numerical settings as Compute: before, the fit
                #always ran at 4095 points / 100 per diameter / type 1 and
                #solver-default iterations, whatever the dialog said, so a
                #fitted curve did not reproduce on recalculation.
                sasOptions=p["settings"],
                diffStep=prefs.get("oz.generic.diff_step"))
            self.resultQueue.put(("status", f"fitting {len(params)} parameters..."))
            #Dispatch to the chosen optimiser. Both return the same result
            #dict, so everything downstream -- the plot, the write-back, the
            #session -- is unaffected by the choice.
            #
            #The bumps methods do NOT receive maxNfev: they carry their own
            #stopping rules, and a population method capped at 200
            #evaluations would stop long before its population had converged,
            #giving a worse answer than least_squares for far more time.
            name = p.get("fitter", "scipy least_squares")
            if name.startswith("nlopt "):
                #Constrained fit. NLopt is here ONLY for constraints that
                #relate several parameters -- above all that the shell must
                #fit inside the smallest core class, dR < R(1-n*srel), which
                #no box bound can express. An unconstrained fit on synthetic
                #data drove the shell to 0.84 against a limit of 0.63, i.e.
                #thicker than the core it sits on, and the constrained fit
                #found the right answer with a LOWER chi-squared.
                from ..polydisperse_fit import fitWithNLopt
                nl = prefs.values("numerics.nlopt")
                out = fitWithNLopt(
                    fitter, method=name.split()[1], maxNfev=nl["max_nfev"], ftol=nl["ftol"],
                    constraints=("shellInsideSmallestCore",)
                    if p["ff"] == "Core-shell" else ())
            elif name.startswith("bumps "):
                from ..polydisperse_fit import fitWithBumps
                bp = prefs.values("numerics.bumps")
                out = fitWithBumps(fitter, method=name.split(None, 1)[1],
                                   steps=bp["steps"] or None, pop=bp["pop"],
                                   burn=bp["burn"], samples=bp["samples"])
            elif "starts" in name:
                #Multi-start: the cheap way to ask whether the minimum is
                #unique. Ten local fits cost ~300 evaluations against the
                #thousands a population method needs, and they answer the
                #question that matters here -- a local optimiser cannot
                #cross from a repulsive square shoulder (epsilon < 0) to an
                #attractive well (epsilon > 0), nor between contrast signs, so it reports
                #whichever branch it started on.
                out = fitter.runMultiStart(
                    nStarts=prefs.get("oz.generic.n_starts"), maxNfev=self.FIT_MAX_NFEV,
                    onProgress=lambda d: self.resultQueue.put((
                        "status",
                        f"start {d['start']}/{d['of']}: "
                        f"chi2 = {d['chi2_reduced']:.5g}, "
                        f"best {d['best']:.5g}")))
            else:
                out = fitter.run(maxNfev=self.FIT_MAX_NFEV)
            self.resultQueue.put(("fit", out))
        except Exception as e:
            self.resultQueue.put(("error", (e, traceback.format_exc())))

    # ------------------------------------------------------------------
    def _buildPlots(self):
        #The plots take the extra space when the window grows (splitter
        #stretch factor 1, set in __init__).
        self.notebook = qtkit.PlotTabs(figsize=(6, 5), dpi=100)
        for label, key in PLOT_TABS:
            self._decorate(self.notebook.add_plot(label, key), key)
        self.axes = self.notebook.axes
        self.canvases = self.notebook.canvases
        self.summaryText = self.notebook.add_text("Summary")
        self.paned.addWidget(self.notebook)

    @staticmethod
    def _decorate(ax, key):
        if key == "iq":
            ax.set_xlabel(r"$Q$  [1/length]"); ax.set_ylabel("I(Q)")
            ax.set_xscale("log"); ax.set_yscale("log")
        elif key == "err":
            ax.set_xlabel(r"$Q$  [1/length]"); ax.set_ylabel(r"$|I_{approx}/I_{exact}-1|$")
            ax.set_xscale("log"); ax.set_yscale("log")
        elif key == "sij":
            ax.set_xlabel(r"$Q$  [1/length]"); ax.set_ylabel(r"$S_{ij}^{AL}(Q)$"); ax.set_xscale("log")
        elif key == "sq":
            ax.set_xlabel(r"$Q$  [1/length]"); ax.set_ylabel("S(Q) (number-number)"); ax.set_xscale("log")
        elif key == "dist":
            ax.set_xlabel(r"diameter $\sigma$  [length]"); ax.set_ylabel("weight")

    # ------------------------------------------------------------------
    def _readInputs(self):
        def f(var, name, lo=None, hi=None):
            try:
                v = float(var.get())
            except ValueError:
                raise ValueError(f"{name}: {var.get()!r} is not a number")
            if lo is not None and v < lo:
                raise ValueError(f"{name} must be >= {lo}")
            if hi is not None and v > hi:
                raise ValueError(f"{name} must be <= {hi}")
            return v
        p = {}
        p["potential"] = self.potentialVar.get()
        p["potentialArgs"] = tuple(f(v, "potential parameter") for v in self.potParamVars)
        #delta = c * dR, applied here so the CALCULATE path is consistent
        #with the fit. The fitter recomputes it per iteration from the
        #current dR; this sets it for a single evaluation.
        p["linkDelta"] = bool(self.linkDeltaVar.get())
        p["usePorod"] = bool(self.porodVar.get())
        p["porodD"] = f(self.porodDVar, "d", lo=0.0)
        p["porodA"] = f(self.porodAVar, "A")
        p["porodQmin"] = f(self.porodQminVar, "Q clamp", lo=0.0)
        p["fitter"] = self.fitterVar.get()
        p["warmStart"] = bool(self.warmStartVar.get())
        p["deflate"] = int(self.deflateVar.get() or 0)
        #Ticked means FREE (solved exactly), so "fixed" is the negation --
        #the same convention as scale and background.
        p["fixPorodA"] = not bool(
            self.fitFlags["porodA"].get() if "porodA" in self.fitFlags
            else True)
        p["linkC"] = f(self.linkCVar, "c", lo=0.0)
        p["deltaIndex"] = self._deltaParamIndex()
        if p["linkDelta"] and p["deltaIndex"] is not None:
            args = list(p["potentialArgs"])
            args[p["deltaIndex"]] = p["linkC"]*f(self.shellVar, "Shell dR",
                                                 lo=0.0)
            p["potentialArgs"] = tuple(args)
        p["closure"] = self.closureVar.get()
        p["findAlpha"] = bool(self.findAlphaVar.get())
        p["closureParam"] = (None if p["findAlpha"] else
                             (f(self.closureParamVar, "closure parameter")
                              if self.closureParamVar is not None else None))
        p["closureParam2"] = (f(self.closureParam2Var, "second closure parameter")
                              if self.closureParam2Var is not None else None)
        p["meanRadius"] = f(self.meanRadiusVar, "Mean radius", lo=1e-12)
        p["srel"] = f(self.srelVar, "Rel. s.d.", lo=0.0, hi=0.99)
        p["nbins"] = int(f(self.nbinsVar, "Classes (S)", lo=1, hi=20))
        p["nFF"] = int(f(self.nFFVar, "Classes (form f.)", lo=1, hi=1000))
        p["phi"] = f(self.phiVar, "Volume fraction", lo=1e-9, hi=0.74)
        p["ff"] = self.ffVar.get()
        p["distribution"] = self.distVar.get()
        #Shell THICKNESS in the same length units as the radius, NOT a
        #core/outer ratio. The bound used to be hi=1.0, which silently
        #rejected any real thickness -- 2.7 nm on a 32 nm core would have
        #been refused as out of range.
        p["shell"] = f(self.shellVar, "Shell dR", lo=0.0)
        p["rhoCore"] = f(self.rhoCoreVar, "SLD core")
        p["rhoShell"] = f(self.rhoShellVar, "SLD shell")
        p["rhoRatio"] = f(self.rhoRatioVar, "SLD shell/core")
        #Scale and background: the VALUE is used only when the matching box
        #is ticked, otherwise it is solved exactly and the entry just
        #displays the last solved value.
        p["scale"] = f(self.scaleVar, "scale")
        p["background"] = f(self.backgroundVar, "background")
        #Ticked means FREE, so "fixed" is the negation. Read through
        #fitFlags with a default of True so a missing flag means free, which
        #is the previous behaviour.
        p["fixScale"] = not bool(
            self.fitFlags["scale"].get() if "scale" in self.fitFlags else True)
        p["fixBackground"] = not bool(
            self.fitFlags["background"].get()
            if "background" in self.fitFlags else True)
        #HELD AT ZERO is almost always a mistake, and must be computed HERE,
        #after all three fix flags exist. The entries default to 0, so
        #unticking one of these silently pins a linear term at nothing -- and
        #because the solve is exact for whatever remains free, the fit
        #converges happily and reports a chi-squared that cannot be improved
        #BY THE OPTIMISER, while a better value is obvious by hand.
        #
        #The linear solve itself is optimal: a brute-force grid over
        #(background, A) cannot beat it. So a background that comes back as
        #exactly 0 means it was never solved for.
        p["heldAtZero"] = [
            n for n, fixed, val in
            (("scale", p["fixScale"], p["scale"]),
             ("background", p["fixBackground"], p["background"]),
             ("A", p["fixPorodA"] and p["usePorod"], p["porodA"]))
            if fixed and val == 0.0]
        p["Qmin"] = f(self.QminVar, "Q min", lo=1e-12)
        p["Qmax"] = f(self.QmaxVar, "Q max", lo=1e-12)
        p["nQ"] = int(f(self.nQVar, "Points", lo=2, hi=5000))
        if p["Qmax"] <= p["Qmin"]:
            raise ValueError("Q max must exceed Q min")
        #Everything that reads a widget variable -- the solver class, the
        #smearing switch, the kernel -- is read here on the GUI thread and
        #carried into the worker: widgets may only be touched from the
        #thread that owns them (in the Tk version, calling
        #selectedSolverClass() inside _worker() raised "main thread is not
        #in main loop" and lost the whole run).
        p["resolution"] = None
        #The measured data travel with the parameter set so the worker can
        #score the computed curve against them.
        p["fitData"] = getattr(self, "data", None)
        #How many parameters the FIT would treat as free, so the computed
        #chi^2 uses the same degrees of freedom and the two are comparable.
        #
        #ONLY THE NONLINEAR ONES. The fit divides by N - len(names) - 2
        #where `names` excludes scale, background and the power-law
        #amplitude: those enter linearly and are solved exactly rather than
        #searched, so they never reach the optimiser and are not in its
        #count. Counting every ticked box here instead made the two
        #chi-squareds differ by exactly the ratio of the two ndof -- 36/34,
        #or 5.88 %, on the test case -- which looked like a model mismatch
        #and was pure bookkeeping.
        LINEAR = ("scale", "background", "porodA")
        p["nFreeParameters"] = sum(
            1 for n, v in getattr(self, "fitFlags", {}).items()
            if v.get() and n not in LINEAR)
        if self.smearVar.get() and getattr(self, "dQ", None) is not None:
            Q = self.data[0]
            p["resolution"] = Resolution(Q, self.dQ,
                                         kernel=self.kernelVar.get(),
                                         nSigma=prefs.get("oz.generic.res_n_sigma"),
                                         oversample=prefs.get("oz.generic.res_oversample"),
                                         size=self._largestRadius(p))
        p["solverClass"] = self.selectedSolverClass()
        #Damping for the Picard/Mann iteration. Read here so it is carried
        #with the rest of the parameter set and recorded in the session:
        #a result obtained at a < 1 is not reproducible without it.
        p["mannAlpha"] = (f(self.mannAlphaVar, "damping a", lo=1e-6, hi=1.0)
                          if hasattr(self, "mannAlphaVar") else 1.0)
        #Numerical settings from the dialog, defaults otherwise. These used
        #to be passed not at all, so the tab silently took 4095 points at
        #100 per diameter with transform type 1 -- and type 4 was
        #unreachable from here despite being implemented.
        s = dict(self.SETTINGS_DEFAULTS)
        s.update(getattr(self, "_settings", {}))
        p["settings"] = s
        return p

    def python_code(self):
        """Script: the Compute calculation (form factor, polydisperse OZ solve, scale, background, power law,
        resolution) and, with loaded data and ticked parameters, the Fit ("Copy Python code")."""
        from ...core.pycode import Code, Script, call, lit, path_lit, prefs_lines

        p = self._readInputs()
        sc = Script("pyOZsolver", f"polydisperse {p['potential']}, {p['closure']}, {p['distribution']}")
        sc.imp("import numpy as np", "from pysasfit.oz.generic_polydisperse_sas import GenericPolydisperseSAS",
               "from pysasfit.oz.preferences import apply_solver_settings")
        sc.comment("solver defaults from Settings -> Preferences")
        sc.add(*prefs_lines("oz.solvers", "oz.consistency", "numerics.deflation", "numerics.msa", "numerics.rmsa",
                            apply="apply_solver_settings()"))
        cls = p["solverClass"]
        if cls is not None:
            sc.imp(f"from {cls.__module__} import {cls.__name__}")
        solver = Code(cls.__name__ if cls is not None else "None")
        st = p["settings"]
        grid = dict(gridN=st["gridN"], pointsPerSigma=st["pointsPerSigma"], maxIterations=st["maxIterations"],
                    transformType=st["transformType"])
        sc.comment("form factor (polydisperse in the core)")
        if p["ff"] == "Core-shell":
            sc.imp("from pysasfit.oz.polydisperse_yukawa_sas import CoreShellFixedShell")
            sc.add(call("ff = CoreShellFixedShell", rho_core=p["rhoCore"], rho_shell=p["rhoShell"],
                        thickness=p["shell"]))
        else:
            sc.imp("from pysasfit.oz.polydisperse_yukawa_sas import Sphere")
            sc.add("ff = Sphere()")
        closureParam = p["closureParam"]
        if p["findAlpha"]:
            g = prefs.values("oz.generic")
            sc.imp("from pysasfit.oz.generic_polydisperse_sas import solveAlpha")
            sc.comment("closure parameter alpha from thermodynamic consistency (compressibility = virial route)")
            sc.add(call("alpha, resid, chi_inv = solveAlpha", bracket=(g["alpha_lo"], g["alpha_hi"]),
                        tol=g["alpha_tol"], potential=p["potential"], potentialArgs=p["potentialArgs"],
                        srel=p["srel"], nbins=p["nbins"], closure=p["closure"], phi=p["phi"],
                        closureParam2=p["closureParam2"], meanRadius=p["meanRadius"],
                        distribution=p["distribution"], mannAlpha=p.get("mannAlpha"), formfactor=Code("ff"),
                        solverClass=solver, **grid),
                   f"print(f'alpha = {{alpha:.4f}}, residual {{resid:+.2e}} '"
                   f"f'({{\"consistent\" if abs(resid) < {lit(g['alpha_accept'])} * chi_inv else \"NOT consistent\"}})')")
            closureParam = Code("alpha")
        sc.comment("the polydisperse system and its OZ solve")
        sc.add(call("sas = GenericPolydisperseSAS", p["potential"], p["potentialArgs"], p["phi"], p["srel"],
                    nbins=p["nbins"], nFF=p["nFF"], closure=p["closure"], meanRadius=p["meanRadius"],
                    closureParam=closureParam, closureParam2=p["closureParam2"], distribution=p["distribution"],
                    formfactor=Code("ff"), solverClass=solver, deflateOnUnphysical=p.get("deflate", 0),
                    mannAlpha=p.get("mannAlpha"), **grid))
        data_path = getattr(self, "dataPath", None) if getattr(self, "data", None) is not None else None
        if data_path:
            sc.imp("from pysasfit.oz.polydisperse_fit import loadCurve")
            sc.comment("measured data (4th column: Q resolution sigma)")
            sc.add(f"Qd, Id, dId, dQd = loadCurve({path_lit(data_path)}, withResolution=True)")
        if p["resolution"] is not None and data_path:
            sc.imp("from pysasfit.oz.polydisperse_fit import Resolution")
            sc.comment("Q resolution: the model on the extended grid, smeared onto the data Q")
            sc.add(call("resolution = Resolution", Code("Qd"), Code("dQd"), kernel=self.kernelVar.get(),
                        nSigma=prefs.get("oz.generic.res_n_sigma"), oversample=prefs.get("oz.generic.res_oversample"),
                        size=self._largestRadius(p)),
                   "Q, Qmodel, smear = resolution.Q, resolution.Qext, resolution")
        else:
            sc.comment("Q grid of the plot")
            sc.add(f"Q = np.logspace(np.log10({lit(p['Qmin'])}), np.log10({lit(p['Qmax'])}), {p['nQ']})",
                   "Qmodel, smear = Q, None")
        sc.comment("what a measurement sees: scale * I + power law, smeared, + background")
        sc.add(f"scale, background = {lit(p['scale'])}, {lit(p['background'])}")
        if p["usePorod"]:
            qfloor = f"max({lit(p['porodQmin'])}, 1e-30)" if p["porodQmin"] else "max(np.min(Q), 1e-30)"
            sc.add(f"porod = {lit(p['porodA'])} * np.maximum(Qmodel, {qfloor}) ** ({lit(-4.0 + p['porodD'])})")
        else:
            sc.add("porod = 0.0")
        sc.add("",
               "def observable(curve):",
               "    total = scale * curve + porod",
               "    return (smear(total) if smear is not None else total) + background",
               "",
               "I = observable(sas.I_exact(Qmodel))",
               "S_number = sas.S_number(Q)        # number-number structure factor",
               "S_partials = sas.S_partials(Q)    # partial S_ij(Q) of the classes")
        plot = ["fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))"]
        if data_path:
            plot.append("ax1.errorbar(Qd, Id, dId, fmt='o', ms=3, color='k', label='data')")
        plot += ["ax1.plot(Q, I, label='calculated')"]
        fit_free = self._python_fit(sc, p, data_path) if data_path else None
        if fit_free:
            plot.append("ax1.plot(fit['Q'], fit['fit'], 'r-', label=f\"fit, chi2 = {fit['chi2_reduced']:.4g}\")")
        plot += ["ax1.set_xscale('log')", "ax1.set_yscale('log')", "ax1.set_xlabel('Q')", "ax1.set_ylabel('I(Q)')",
                 "ax1.legend()", "ax2.plot(Q, S_number)", "ax2.set_xlabel('Q')", "ax2.set_ylabel('S_NN(Q)')",
                 "fig.tight_layout()"]
        sc.add_plot(*plot)
        return sc.text()

    def _python_fit(self, sc, p, data_path):
        """Fit part of :meth:`python_code`: the same PolydisperseFit as the Fit button; returns the free names."""
        from ...core.pycode import Code, call, lit

        def live(n):
            cb = getattr(self, "_fitChecks", {}).get(n)
            return True if cb is None else _isLive(cb)
        free = [n for n, v in self.fitFlags.items() if v.get() and live(n)]
        LINEAR = ("scale", "background", "porodA")
        nonlinear = [n for n in free if n not in LINEAR]
        if not nonlinear:
            sc.comment("no fit: tick at least one parameter besides scale, background and A")
            return None
        params = {}
        for n in nonlinear:
            x = self._currentValue(n)
            bv = getattr(self, "_fitBoundVars", {}).get(n)
            d = self.FIT_BOUNDS.get(n, (-np.inf, np.inf))
            if bv is not None:
                def num(t):
                    t = str(t).strip().lower()
                    return np.inf if t in ("inf", "+inf") else -np.inf if t == "-inf" else float(t)
                try:
                    lo, hi = num(bv[0].get()), num(bv[1].get())
                except ValueError:
                    sc.comment(f"no fit: a bound of '{n}' is not a number")
                    return None
                if not (lo < hi) or lo < d[0] or hi > d[1] or not (lo <= x <= hi):
                    sc.comment(f"no fit: the bounds of '{n}' are not valid (see the Fit button's message)")
                    return None
            else:
                lo, hi = self.FIT_BOUNDS.get(n, (x / 50.0 if x > 0 else -abs(x) * 50, abs(x) * 50 + 1.0))
                lo, hi = min(lo, x * 0.999), max(hi, x * 1.001)
            params[n] = (x, lo, hi)
        sc.imp("from pysasfit.oz.polydisperse_fit import PolydisperseFit")
        sc.comment("fit to the measured data: nonlinear parameters (start, lower, upper); scale, background and A "
                   "are solved exactly unless fixed")
        if p["ff"] == "Core-shell":
            sc.add("",
                   "def make_ff(shell, rhoCore, rhoShell, rhoRatio=None, **_ignored):",
                   "    rs = rhoShell if rhoRatio is None else float(rhoRatio) * float(rhoCore)",
                   "    return CoreShellFixedShell(rho_core=rhoCore, rho_shell=rs, thickness=shell)",
                   "")
        fixed = {k: p[k] for k in ("phi", "srel", "meanRadius", "shell", "rhoCore", "rhoShell", "rhoRatio", "linkC",
                                   "porodD", "closureParam", "closureParam2")}
        cls = p["solverClass"]
        res = Code("resolution") if p["resolution"] is not None else None
        sc.add(call("fitter = PolydisperseFit", Code("Qd"), Code("Id"), Code("dId"), potential=p["potential"],
                    potentialArgs=p["potentialArgs"], closure=p["closure"], parameters=params, fixed=fixed,
                    nbins=p["nbins"], nFF=p["nFF"], distribution=p["distribution"], resolution=res,
                    formfactorFactory=Code("make_ff" if p["ff"] == "Core-shell" else "None"),
                    solverClass=Code(cls.__name__ if cls is not None else "None"), mannAlpha=p.get("mannAlpha"),
                    warmStart=p["warmStart"], usePorod=p["usePorod"], porodQmin=p["porodQmin"],
                    fixedPorodAmplitude=p["porodA"] if p["fixPorodA"] else None,
                    linkedArg=((p["deltaIndex"], p["linkC"], "shell")
                               if p["linkDelta"] and p["deltaIndex"] is not None else None),
                    fixedScale=p["scale"] if p["fixScale"] else None,
                    fixedBackground=p["background"] if p["fixBackground"] else None,
                    sasOptions=p["settings"], diffStep=prefs.get("oz.generic.diff_step")))
        name = p.get("fitter", "scipy least_squares")
        if name.startswith("nlopt "):
            nl = prefs.values("numerics.nlopt")
            sc.imp("from pysasfit.oz.polydisperse_fit import fitWithNLopt")
            sc.add(call("fit = fitWithNLopt", Code("fitter"), method=name.split()[1], maxNfev=nl["max_nfev"],
                        ftol=nl["ftol"], constraints=("shellInsideSmallestCore",) if p["ff"] == "Core-shell" else ()))
        elif name.startswith("bumps "):
            bp = prefs.values("numerics.bumps")
            sc.imp("from pysasfit.oz.polydisperse_fit import fitWithBumps")
            sc.add(call("fit = fitWithBumps", Code("fitter"), method=name.split(None, 1)[1], steps=bp["steps"] or None,
                        pop=bp["pop"], burn=bp["burn"], samples=bp["samples"]))
        elif "starts" in name:
            sc.add(call("fit = fitter.runMultiStart", nStarts=prefs.get("oz.generic.n_starts"),
                        maxNfev=self.FIT_MAX_NFEV))
        else:
            sc.add(call("fit = fitter.run", maxNfev=self.FIT_MAX_NFEV))
        sc.add("print('fitted:', fit['parameters'])",
               "print('scale', fit['scale'], ' background', fit['background'], ' A', fit['porodAmplitude'],",
               "      ' chi2_red', fit['chi2_reduced'], ' success', fit['success'])")
        return list(params)

    def _onCompute(self):
        if self.worker is not None and self.worker.is_alive():
            showinfo("busy", "a calculation is already running")
            return
        try:
            p = self._readInputs()
        except ValueError as e:
            showerror("input error", str(e))
            return
        self.computeBtn.setEnabled(False)
        self.interruptBtn.setEnabled(True)
        self.statusVar.set("computing...")
        self.worker = threading.Thread(target=self._worker, args=(p,), daemon=True)
        self.worker.start()

    def _worker(self, p):
        try:
            #Must match the FIT path exactly (see _fitWorker): the same
            #CoreShellFixedShell, polydisperse in the CORE. If calculate and
            #fit used different form factors the fitted curve would not
            #reproduce on recalculation, which is the kind of discrepancy
            #that gets blamed on the solver for weeks.
            ff = (CoreShellFixedShell(rho_core=p["rhoCore"],
                                      rho_shell=p["rhoShell"],
                                      thickness=p["shell"])
                  if p["ff"] == "Core-shell" else Sphere())
            alphaNote = ""
            if p["findAlpha"]:
                #alpha is not a free parameter when this is ticked: it is
                #fixed by requiring the compressibility and virial routes to
                #the pressure to agree. Each trial value costs three OZ
                #solves, hence the progress messages.
                from .. import generic_polydisperse_sas as _gsas
                #The consistency search solves the same model, so it must use
                #the same distribution -- omitting it here would tune alpha
                #for a Schulz system and then apply it to a Weibull one.
                searchKw = dict(potential=p["potential"],
                                potentialArgs=p["potentialArgs"],
                                srel=p["srel"], nbins=p["nbins"],
                                closure=p["closure"], phi=p["phi"],
                                closureParam2=p["closureParam2"],
                                meanRadius=p["meanRadius"],
                                distribution=p["distribution"],
                                mannAlpha=p.get("mannAlpha"),
                                formfactor=ff, solverClass=p["solverClass"],
                                #the Compute grid, not the defaults
                                gridN=p["settings"]["gridN"],
                                pointsPerSigma=p["settings"]["pointsPerSigma"],
                                maxIterations=p["settings"]["maxIterations"],
                                transformType=p["settings"]["transformType"])
                g = prefs.values("oz.generic")
                alpha, resid, scale = _gsas.solveAlpha(
                    bracket=(g["alpha_lo"], g["alpha_hi"]), tol=g["alpha_tol"],
                    progress=lambda m: self.resultQueue.put(("status", m)),
                    **searchKw)
                p["closureParam"] = alpha
                #Relative test: chi^-1 sets the scale (order 10 for a dense
                #fluid), so an absolute residual of 1e-3 is a relative 1e-4.
                if abs(resid) < g["alpha_accept"]*scale:
                    alphaNote = (f"alpha = {alpha:.4f} [consistent: residual "
                                 f"{resid:+.2e}, relative {abs(resid)/scale:.1e}]")
                else:
                    #Report rather than present a fallback as a fit: the
                    #residual is often monotone and already nonzero in the
                    #alpha -> 0 limit, i.e. the base closure is inconsistent
                    #for that state and no mixing repairs it.
                    alphaNote = (f"alpha = {alpha:.4f}  [NO consistent value "
                                 f"found; best residual {resid:+.3g}]")
                self.resultQueue.put(("status", alphaNote))
            sas = GenericPolydisperseSAS(
                p["potential"], p["potentialArgs"], p["phi"], p["srel"],
                nbins=p["nbins"], nFF=p["nFF"], closure=p["closure"],
                meanRadius=p["meanRadius"],
                closureParam=p["closureParam"], closureParam2=p["closureParam2"],
                distribution=p["distribution"],
                formfactor=ff, solverClass=p["solverClass"],
                #COMPUTE ONLY. The fit path above deliberately does not pass
                #this: a selectively-rescued root makes chi-squared
                #discontinuous between neighbouring parameter values, which
                #a least-squares optimiser cannot handle. See the
                #deflateOnUnphysical note in GenericPolydisperseSAS.
                deflateOnUnphysical=p.get("deflate", 0),
                mannAlpha=p.get("mannAlpha"),
                gridN=p["settings"]["gridN"],
                pointsPerSigma=p["settings"]["pointsPerSigma"],
                maxIterations=p["settings"]["maxIterations"],
                transformType=p["settings"]["transformType"])
            self.solver = sas.solver          # so Interrupt can reach it
            #RESOLUTION SMEARING, applied to EVERY curve or none.
            #
            #When a resolution is active the curves are evaluated on the
            #kernel's extended grid and smeared back onto the DATA Q points,
            #so the output is directly comparable with the measurement.
            #Otherwise the usual logarithmic grid is used.
            #
            #Applying it to the exact curve alone would be worse than not
            #applying it at all: the whole purpose of plotting the six
            #approximations beside the exact result is to show how much each
            #approximation costs, and if only one of them were smeared, part
            #of the difference would be instrumental rather than a property
            #of the approximation. Near a form-factor minimum -- where
            #smearing fills the minimum in, and where the approximations
            #differ most -- the two effects would be entirely confounded.
            resolution = p.get("resolution")
            if resolution is not None:
                Qout, Qmodel = resolution.Q, resolution.Qext
                smear = resolution
            else:
                Qout = np.logspace(np.log10(p["Qmin"]), np.log10(p["Qmax"]),
                                   p["nQ"])
                Qmodel, smear = Qout, None
            res = _Result()
            res.Q = Qout
            res.smeared = smear is not None
            #APPLY SCALE AND BACKGROUND. The model returns I in its own
            #internal units; what a measurement sees is
            #
            #    I_obs(Q) = scale * I_model(Q) + background
            #
            #The calculate path used to store I_model raw, so changing the
            #scale entry had no visible effect and the curve could not be
            #placed on the same axes as measured data. The fit path applied
            #both all along -- solved by linear least squares -- so the two
            #paths disagreed by exactly this factor.
            #
            #What the scale MEANS: I(Q) = n <|F|^2 S(Q)>, so the prefactor is
            #the particle NUMBER DENSITY together with whatever conversion
            #the chosen units of Q and of the SLD imply. It is not a free
            #fudge: given the SLD convention and the fitted phi it is
            #predictable, and a fitted scale far from that prediction says
            #something is wrong with the contrast, the concentration or the
            #absolute calibration. Worth comparing rather than accepting.
            scale = float(p.get("scale", 1.0))
            background = float(p.get("background", 0.0))
            res.scale, res.background = scale, background
            #The power-law background, on the same footing as the constant:
            #I_bg = background + A * Q^(-4+d). Built on the MODEL grid and
            #smeared with everything else, since it is part of the
            #observable rather than a correction applied afterwards.
            #
            #This was missing here while the fitter applied it, so Compute
            #and Fit disagreed by exactly this term -- a fitted curve would
            #not have reproduced on recalculation.
            porod = None
            if p.get("usePorod"):
                d = float(p.get("porodD", 0.0))
                A = float(p.get("porodA", 0.0))
                #CLAMPED below the lowest OUTPUT Q, exactly as the fitter
                #does (PolydisperseFit._porodColumn). Q^(-4+d) diverges at
                #the origin and the smearing grid reaches far below the data
                #-- unclamped, the smeared power law came out 6.6e5 times
                #the unsmeared value at the lowest measured point, and the
                #answer depended on an arbitrary guard rather than on the
                #physics. The power law describes the measured range; it says
                #nothing about Q -> 0, where any real curve turns over.
                qFloor = max(float(p.get("porodQmin") or np.min(Qout)), 1e-30)
                with np.errstate(divide="ignore", invalid="ignore"):
                    col = np.power(np.maximum(np.asarray(Qmodel, float),
                                              qFloor), -4.0 + d)
                col = np.where(np.isfinite(col), col, 0.0)
                porod = A*col
            res.porodA = (float(p.get("porodA", 0.0))
                          if p.get("usePorod") else None)
            res.porodD = (float(p.get("porodD", 0.0))
                          if p.get("usePorod") else None)

            def observable(curve):
                """model -> what a measurement would see, smeared if active."""
                total = scale*curve
                if porod is not None:
                    total = total + porod
                return (smear(total) if smear is not None else total) \
                    + background

            res.I_exact = observable(sas.I_exact(Qmodel))
            #S(Q) and the partials are diagnostics, not observables, so they
            #stay on the output grid unsmeared and unscaled -- smearing them
            #would misrepresent the structure factor itself.
            res.S = sas.S_partials(Qout)
            res.S_number = sas.S_number(Qout)
            #chi^2 of the COMPUTED curve against the loaded data, so the
            #quality of a hand-set parameter set is visible WITHOUT running a
            #fit. That makes Compute usable for exploring -- change a
            #parameter, see whether chi^2 improves -- which is how one finds
            #a starting point good enough for the optimiser to work from.
            #
            #Must come after res.I_exact exists; it is computed here rather
            #than in the plotting code because this is where the data, the
            #model and the resolution are all in scope.
            res.chi2 = None
            data = p.get("fitData")
            if data is not None:
                Qd, Id, dId = [np.asarray(a, float) if a is not None else None
                               for a in data]
                Ie = np.asarray(res.I_exact, float)
                model = None
                #THE GRID `Ie` LIVES ON.
                #
                #res.I_exact is built from Qmodel and then, when smearing is
                #active, mapped back onto Qout by the kernel -- so its length
                #is Qout's if smeared and Qmodel's if not. An earlier version
                #masked it with `Qout` unconditionally, which is a DIFFERENT
                #LENGTH in the unsmeared case (the display grid against the
                #kernel grid); the boolean `&` then raised on every Compute.
                #That exception escaped the worker and produced an endless
                #run of solves with no convergence warning.
                Qsrc = np.asarray(Qout if smear is not None else Qmodel,
                                  float)
                if Ie.size != Qsrc.size:
                    #Belt and braces: if the two ever disagree again, skip
                    #the chi-squared rather than raise. It is a convenience,
                    #not a result, and must never be able to break Compute.
                    Qsrc = None
                if Qsrc is not None:
                    if smear is not None and Ie.size == Qd.size:
                        model = Ie
                    else:
                        good = (Qsrc > 0) & np.isfinite(Ie) & (Ie > 0)
                        model = (np.exp(np.interp(
                            np.log(Qd), np.log(Qsrc[good]),
                            np.log(Ie[good]))) if good.sum() > 2 else None)
                if model is not None:
                    #SAME degrees of freedom as the fitter, which divides by
                    #N - nFree - 2. Using N - 2 here made the computed chi^2
                    #systematically smaller than the fit's for identical
                    #parameters, so the two could not be compared -- and an
                    #apparent improvement from changing A or the background
                    #by hand was partly this offset rather than a better fit.
                    nFree = int(p.get("nFreeParameters", 0))
                    n = max(Qd.size - nFree - 2, 1)
                    if dId is not None and np.all(dId > 0):
                        res.chi2 = float(np.sum(((model - Id)/dId)**2)/n)
                    else:
                        #No uncertainties: the same log-residual measure the
                        #fitter falls back on, so the two agree.
                        ok = (model > 0) & (Id > 0)
                        res.chi2 = float(np.sum(
                            (np.log(model[ok]) - np.log(Id[ok]))**2)/n)
                    #The model grid comes from the Q min / Q max entries, NOT
                    #from the data. If it does not span the data the
                    #interpolation above EXTRAPOLATES, and the chi^2 is
                    #meaningless where it does. Say so rather than report a
                    #number that cannot be compared with anything.
                    if smear is None and (Qd.min() < np.min(Qout)*(1 - 1e-9)
                                          or Qd.max() > np.max(Qout)*(1 + 1e-9)):
                        res.chi2Note = (
                            f"model grid {np.min(Qout):.4g}..{np.max(Qout):.4g} "
                            f"does not span the data "
                            f"{Qd.min():.4g}..{Qd.max():.4g}; chi^2 relies on "
                            f"extrapolation and is NOT comparable with the "
                            f"fit's")
            res.sigma = sas.sigma.copy()
            res.w = sas.w.copy()
            res.label = (f"{p['potential']}, {p['closure']}, "
                         f"{p['distribution']}, "
                         f"phi={p['phi']:g}, s={p['srel']:g}")
            notes = ""
            for label, method in APPROX_SCHEMES:
                try:
                    #Same grid, same smearing, same scale and background as
                    #the exact curve -- see the note above.
                    res.approx[label] = observable(getattr(sas, method)(Qmodel))
                except Exception as e:
                    #One unavailable scheme must not lose the run: the
                    #monodisperse reference can have no solution at a state
                    #where the polydisperse system does.
                    res.approx[label] = None
                    notes += f"{label}: unavailable ({e})\n"
            lines = ([alphaNote] if alphaNote else []) + [
                     f"potential      : {p['potential']}{p['potentialArgs']}",
                     f"closure        : {p['closure']}"
                     + (f"  alpha={p['closureParam']:g}" if p['closureParam'] is not None else "")
                     + (f"  a={p['closureParam2']:g}" if p['closureParam2'] is not None else ""),
                     f"volume fraction: {p['phi']:g}",
                     f"rel. s.d.      : {p['srel']:g}   classes: {len(res.sigma)}",
                     f"sigma_eff      : {sas.sigma_eff():g}",
                     f"form factor    : {p['ff']}",
                     "", "class      sigma        weight"]
            for i, (s_, w_) in enumerate(zip(res.sigma, res.w)):
                lines.append(f"{i:5d} {s_:12.6g} {w_:12.6g}")
            lines += ["", "max |I_approx/I_exact - 1| over the plotted range:"]
            for label, _ in APPROX_SCHEMES:
                Ia = res.approx.get(label)
                if Ia is None:
                    lines.append(f"  {label:34s}  (unavailable)")
                else:
                    with np.errstate(divide="ignore", invalid="ignore"):
                        e = np.abs(Ia/res.I_exact - 1.0)
                    lines.append(f"  {label:34s}  {np.nanmax(e):.3e}")
            res.summary = "\n".join(lines) + (("\n\n" + notes) if notes else "")
            self.resultQueue.put(("done", res))
        except Exception as e:
            self.resultQueue.put(("error", (e, traceback.format_exc())))

    def _poll(self):
        """Drain the result queue now (normally done every 120 ms by the poller)."""
        self._poller.poll()

    def _handleQueueItem(self, item):
        """Handle one (kind, payload) item from a worker, on the GUI thread."""
        kind, payload = item
        if kind == "fit":
            self.fitResult = payload
            lines = [(("FIT (INTERRUPTED -- best point so far)  "
                       if payload.get("aborted") else "FIT  ")
                      + f"chi2_red = {payload['chi2_reduced']:.4f}   "
                      + f"{payload['nEvaluations']} evaluations "
                      + f"({payload['failedEvaluations']} failed)"),
                     #Multi-start and constrained runs each report
                     #something the others cannot, and both answer a
                     #question a chi-squared alone does not: whether
                     #the minimum is unique, and whether the physical
                     #constraints were actually met.
                     *([f"{payload['nStarts']} starts, "
                        f"{payload['distinctMinima']} distinct "
                        f"minimum/minima"]
                       if payload.get("nStarts") else []),
                     *([("constraints: " + ", ".join(
                         f"{k} = {v:+.4g}"
                         + (" MET" if v <= 1e-8 else " VIOLATED")
                         for k, v in
                         payload["constraintValues"].items()))]
                       if payload.get("constraintValues") else []),
                     f"scale = {payload['scale']:.6g}   "
                     f"background = {payload['background']:.6g}"
                     + ("" if payload.get("porodAmplitude") is None
                        else f"   A = {payload['porodAmplitude']:.6g}"),
                     ""]
            for k, v in payload["parameters"].items():
                lines.append(f"   {k:14s} {v:.6g}")
                #Write the fitted value back into the field it came
                #from, so a following Compute reproduces the fit.
                try:
                    if k == "meanRadius":
                        self.meanRadiusVar.set(f"{v:.6g}")
                    elif k == "srel":
                        self.srelVar.set(f"{v:.6g}")
                    elif k == "phi":
                        self.phiVar.set(f"{v:.6g}")
                    elif k == "closureParam":
                        self.closureParamVar.set(f"{v:.6g}")
                    elif k == "shell":
                        self.shellVar.set(f"{v:.6g}")
                    elif k == "rhoCore":
                        self.rhoCoreVar.set(f"{v:.6g}")
                    elif k == "rhoShell":
                        self.rhoShellVar.set(f"{v:.6g}")
                    elif k == "rhoRatio":
                        #Its own field; the trace updates SLD shell.
                        self.rhoRatioVar.set(f"{v:.6g}")
                    elif k == "linkC":
                        self.linkCVar.set(f"{v:.6g}")
                    elif k == "porodD":
                        self.porodDVar.set(f"{v:.6g}")
                    elif k.startswith("pot"):
                        self.potParamVars[int(k[3:])].set(f"{v:.6g}")
                except Exception:
                    pass
            #Write the SOLVED scale and background back too. They are
            #not fitted by the optimiser, so they never appear in
            #payload["parameters"] and would otherwise stay invisible
            #-- yet a scale far from unity, or a negative background,
            #is a diagnostic worth seeing. Skipped where the user has
            #fixed the value, so a ticked box is never overwritten by
            #the number it forced.
            try:
                if "scale" not in self.fitFlags or \
                        self.fitFlags["scale"].get():
                    self.scaleVar.set(f"{payload['scale']:.6g}")
                if "background" not in self.fitFlags or \
                        self.fitFlags["background"].get():
                    self.backgroundVar.set(
                        f"{payload['background']:.6g}")
                if (payload.get("porodAmplitude") is not None
                        and ("porodA" not in self.fitFlags
                             or self.fitFlags["porodA"].get())):
                    self.porodAVar.set(
                        f"{payload['porodAmplitude']:.6g}")
            except Exception:
                pass
            lines.append("")
            lines.append(payload["message"])
            self._replot()
            #BUG FIX (Qt port): the Tk original wrote the fit summary BEFORE
            #calling _replot(), which -- whenever a Compute result exists --
            #replaces the Summary tab with that run's summary, so the fit
            #report (chi^2, parameters, message) was never visible after a
            #Compute. Written after the redraw instead.
            self.summaryText.setPlainText("\n".join(lines))
            self.statusVar.set(
                (("fit interrupted; best chi2_red = ")
                 if payload.get("aborted") else "fit done: chi2_red = ")
                + f"{payload['chi2_reduced']:.4f}")
            self.computeBtn.setEnabled(True)
            self.fitBtn.setEnabled(True)
            self.interruptBtn.setEnabled(False)
            return
        if kind == "fitProgress":
            #Best point so far, at most once a second. Draw it as a
            #provisional fit so the convergence is visible, and mark
            #the legend so it cannot be mistaken for the final
            #result.
            self.fitResult = {**payload, "provisional": True,
                              "chi2_reduced": payload.get("cost")}
            #Write the parameters back too, so the values are watched
            #converging rather than only the curve. Throttled to once
            #a second by the fitter, which is slow enough to read.
            #
            #An earlier version deliberately did NOT do this, on the
            #grounds that changing fields would flicker. In practice
            #the numbers are the informative part: a parameter
            #walking steadily to a bound, or refusing to move at all,
            #is visible here long before the fit ends.
            #
            #If the fit is interrupted the entries therefore hold the
            #best point so far, which is also what the fitter
            #returns -- so the two agree rather than the display
            #being left behind.
            self._writeBackParameters(payload.get("parameters") or {},
                                      payload)
            #AUTOSAVE the current state beside the data file. A fit can
            #run for many minutes, and losing it to a crash, a wrong
            #Interrupt or a closed window is worse than the cost of a
            #23 kB write once a second. The file is a normal session,
            #so it reloads like any other.
            #
            #One fixed name, overwritten: a file per step would be
            #hundreds of files, and what anyone wants after a mishap is
            #the LAST state, not a history.
            self._autosaveSession()
            self._replot()
            self.statusVar.set(
                f"fitting... {payload.get('nEvaluations', '?')} "
                f"evaluations, cost {payload.get('cost', float('nan')):.5g}")
            return
        if kind == "status":
            self.statusVar.set(payload)
            return
        if kind == "done":
            self.registerRun(payload, payload.label)
            self._replot()
            self.statusVar.set("done: " + payload.label)
        else:
            exc, tb = payload
            print(tb, file=sys.stderr)
            self.statusVar.set("failed (see Summary tab)")
            self.summaryText.setPlainText(str(exc))
            #BUG FIX (Qt port): the Tk original re-enabled only Compute
            #here, so a FIT that raised left the Fit button greyed out for
            #the rest of the session. Re-enable it whenever data are loaded.
            if getattr(self, "data", None) is not None:
                self.fitBtn.setEnabled(True)
        self.computeBtn.setEnabled(True)
        self.interruptBtn.setEnabled(False)

    # ------------------------------------------------------------------
    def _exportColumns(self):
        r = self.selectedRun()
        cols = ["Q", "I_exact", "S_number"]
        data = [r.Q, r.I_exact, r.S_number]
        for label, _ in APPROX_SCHEMES:
            Ia = r.approx.get(label)
            if Ia is not None:
                cols.append("scheme" + label.split()[0])
                data.append(Ia)
        return cols, data

    def _replot(self):
        for _, key in PLOT_TABS:
            self.axes[key].clear()
            self._decorate(self.axes[key], key)
        #Measured data and the fitted curve are drawn whether or not a Compute
        #result exists, so a freshly loaded file is visible at once.
        d = getattr(self, "data", None)
        if d is not None:
            Qd, Id, dId = d
            axd = self.axes["iq"]
            if dId is not None:
                axd.errorbar(Qd, Id, yerr=dId, fmt="o", ms=2.5, lw=0.6,
                             color="0.35", label="data", zorder=1)
            else:
                axd.plot(Qd, Id, "o", ms=2.5, color="0.35", label="data", zorder=1)
            fr = getattr(self, "fitResult", None)
            if fr is not None:
                #chi^2 and the LINEAR terms go in the legend. A fit is judged
                #by its chi-squared, and putting it where the curve is saves
                #reading it off the Summary tab -- but the background matters
                #just as much and is easy to miss: it is the only term that
                #can move the curve vertically, so it absorbs whatever the
                #SHAPE cannot match. A NEGATIVE background is therefore a
                #diagnostic, not a rounding artefact: it means the model
                #overshoots and the fit is buying agreement by subtracting a
                #constant that cannot physically be negative. It is shown
                #rather than clamped, because clamping would hide exactly the
                #signal worth seeing.
                bits = [("fitting: cost = " if fr.get("provisional") else
                         "fit: $\\chi^2_{red}$ = ")
                        + f"{fr.get('chi2_reduced', float('nan')):.4g}"]
                bg = fr.get("background")
                if bg is not None:
                    bits.append(f"bg = {bg:.4g}" + (" (NEGATIVE)" if bg < 0
                                                    else ""))
                sc = fr.get("scale")
                if sc is not None:
                    bits.append(f"scale = {sc:.4g}")
                A = fr.get("porodAmplitude")
                if A is not None:
                    bits.append(f"A = {A:.4g}")
                axd.plot(fr["Q"], fr["fit"], "-", color="C3", lw=1.6,
                         label="\n".join(bits), zorder=3)
            #Only draw a legend if something is labelled. Calling it on an
            #empty axis emits "No artists with labels found to put in
            #legend" on every replot -- harmless, but it trains the eye to
            #ignore warnings, which is exactly the habit that lets a real
            #one pass unnoticed.
            if axd.get_legend_handles_labels()[0]:
                axd.legend(fontsize=7)
        r = self.result
        if r is not None:
            ax = self.axes["iq"]
            lab = "exact"
            c2 = getattr(r, "chi2", None)
            if c2 is not None:
                lab = f"exact ($\\chi^2_{{red}}$ = {c2:.4g})"
                if getattr(r, "chi2Note", None):
                    #The chi^2 is not comparable with the fit's. Say so on
                    #the plot: a number that looks like a chi-squared and is
                    #not one invites exactly the wrong conclusion.
                    lab += "\n(EXTRAPOLATED - not comparable)"
            ax.plot(r.Q, r.I_exact, "k-", lw=2, label=lab)
            for label, _ in APPROX_SCHEMES:
                Ia = r.approx.get(label)
                if Ia is not None:
                    ax.plot(r.Q, Ia, lw=1, label=label)
            ax.legend(fontsize=7)
            ax = self.axes["err"]
            for label, _ in APPROX_SCHEMES:
                Ia = r.approx.get(label)
                if Ia is None:
                    continue
                with np.errstate(divide="ignore", invalid="ignore"):
                    ax.plot(r.Q, np.abs(Ia/r.I_exact - 1.0), lw=1, label=label)
            ax.legend(fontsize=7)
            ax = self.axes["sij"]
            n = r.S.shape[1]
            for i in range(n):
                for j in range(i, n):
                    if i == j:
                        ax.plot(r.Q, r.S[:, i, j], lw=1.2,
                                label=f"S_{i}{j}" if n <= 6 else None)
                    else:
                        ax.plot(r.Q, r.S[:, i, j], lw=0.5, alpha=0.35)
            if n <= 6:
                ax.legend(fontsize=7)
            self.axes["sq"].plot(r.Q, r.S_number, "b-", lw=1.5)
            self.axes["dist"].bar(r.sigma, r.w,
                                  width=0.03*max(np.mean(r.sigma), 1e-12),
                                  color="#4477aa")
            self.summaryText.setPlainText(r.summary)
        for key in self.canvases:
            self.canvases[key].draw_idle()


def main():                                                # pragma: no cover
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication(sys.argv)
    tab = GenericPolydisperseTab()
    tab.setWindowTitle("Generic polydisperse model")
    tab.resize(1250, 800)
    tab.show()
    return app.exec()


if __name__ == "__main__":                                 # pragma: no cover
    sys.exit(main())
