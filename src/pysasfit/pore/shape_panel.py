"""Panel "Sample shape" of pyPOREsas: the body in the beam, its effect on SESANS for every orientation, and the shape that is
used to correct the measured SESANS curves (:mod:`pysasfit.core.sample_shape`)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from PySide6 import QtCore, QtWidgets
from scipy.special import k1

from ..core.sample_shape import BODIES, SampleShape

WINE, GOLD, STEEL, INK = "#7B2041", "#D9A021", "#3E6C8F", "#333333"
N = 201                                                        # rays across the beam: enough for a plot
SCANS = {"encoding": "direction of the spin-echo length", "tilt_x": "tilt about x", "tilt_y": "tilt about y",
         "turn": "turn about the beam"}


def _num(text, default=None):
    try:
        return float(str(text).replace(",", "."))
    except ValueError:
        return default


class ShapePanel(QtWidgets.QWidget):
    """``plot``: function returning (canvas, panel) of the main window; ``mean_sld``: function giving the SLD of the sample to
    draw with when the field is empty; ``from_results``: function giving (scattering events per mm at 1 nm, or None)."""

    changed = QtCore.Signal()

    def __init__(self, plot, show, mean_sld, from_results):
        super().__init__()
        self._show, self._mean_sld, self._from_results, self._quiet = show, mean_sld, from_results, False
        self._waiting = True
        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        outer.addWidget(split)
        fields = QtWidgets.QWidget()
        lay = QtWidgets.QFormLayout(fields)
        lay.setContentsMargins(4, 4, 4, 4)

        def edit(text, tip, width=52):
            e = QtWidgets.QLineEdit(text)
            e.setMaximumWidth(width)
            e.setToolTip(tip)
            e.editingFinished.connect(self._edited)
            return e

        def row(name, *ws):
            f = QtWidgets.QHBoxLayout()
            f.setSpacing(4)
            for w in ws:
                f.addWidget(QtWidgets.QLabel(w) if isinstance(w, str) else w)
            f.addStretch(1)
            if name is None:
                lay.addRow(f)
            else:
                lay.addRow(name, f)

        self.use = QtWidgets.QCheckBox("correct the SESANS curves for it")
        self.use.setToolTip("Calculate then corrects every SESANS curve for the different path lengths and for the refraction at "
                            "the surface, in its own direction. Off: flat plate with the thickness given in the file")
        self.use.toggled.connect(self._edited)
        self.body = QtWidgets.QComboBox()
        for k in BODIES:
            self.body.addItem(k, k)
        self.body.currentIndexChanged.connect(self._body_changed)
        self.size_labels = [QtWidgets.QLabel() for _ in range(3)]
        tip = "mm. Without tilt x and y lie across the beam and the thickness along it; the axis of a cylinder lies along y"
        self.sizes = [edit(t, tip) for t in ("10", "10", "1")]
        row(None, self.use)
        row("body", self.body)
        row("size (mm)", *(w for p in zip(self.size_labels, self.sizes) for w in p))
        self.tilt_x = edit("0", "degrees about x (q_x, horizontal), first")
        self.tilt_y = edit("0", "degrees about y (q_y, vertical), after the tilt about x")
        self.turn = edit("0", "degrees about the beam, last: orientation of the sample in the frame of the 2D patterns")
        self.encoding = edit("0", "Direction of the spin-echo length from q_x towards q_y, for the plots and for curves without a "
                             "direction of their own. The sample is rotated, the beam stays along this direction")
        row("tilt (°)", "x", self.tilt_x, "y", self.tilt_y, "turn", self.turn)
        self.beam = QtWidgets.QComboBox()
        self.beam.addItem("rectangle", "rectangle")
        self.beam.addItem("circle", "circle")
        self.beam.currentIndexChanged.connect(self._body_changed)
        self.width_ = edit("5", "mm along the spin-echo length; diameter of a round beam")
        self.height_ = edit("5", "mm across the spin-echo length")
        self.off_x, self.off_y = edit("0", "mm, beam centre from the centre of the body"), edit("0", "mm")
        row("beam (mm)", self.beam, self.width_, "×", self.height_)
        row("beam centre (mm)", "x", self.off_x, "y", self.off_y)
        self.sld = edit("", "Mean SLD of the sample, solid and pores together, in 1e10 cm⁻². Empty: calculated from the porosity, "
                        "the solid and the filling of every curve")
        self.sld.setPlaceholderText("auto")
        self.around = edit("0", "SLD of what is around the sample: 0 for air; a liquid with the same SLD removes the refraction")
        self.mu = edit("0", "Attenuation by absorption and incoherent scattering in 1/cm")
        row("SLD (10¹⁰ cm⁻²)", "sample", self.sld, "around it", self.around)
        row("attenuation (1/cm)", self.mu)
        row("spin-echo length", "at", self.encoding, "°")
        line = QtWidgets.QFrame()
        line.setFrameShape(QtWidgets.QFrame.Shape.HLine)
        lay.addRow(line)
        self.lam = edit("0.5", "for the plots. Time of flight: the longest wavelength, where refraction is largest")
        self.strength = edit("1", "scattering events per neutron and mm at this wavelength")
        self.corr = edit("400", "correlation length of the pores, for the plots", 60)
        self.delta = edit("5000", "largest spin-echo length of the plots", 60)
        self.fill = QtWidgets.QPushButton("from Results")
        self.fill.setToolTip("Scattering events per mm of the first curve of the last calculation")
        self.fill.clicked.connect(self._fill)
        self.scan = QtWidgets.QComboBox()
        for k, t in SCANS.items():
            self.scan.addItem(t, k)
        self.scan.currentIndexChanged.connect(lambda *_: self.draw())
        row("plan for", self.lam, "nm")
        row("scatterings/mm", self.strength, self.fill)
        row("pore length", self.corr, "nm, up to", self.delta, "nm")
        self.scan.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.scan.setMinimumContentsLength(18)
        row("against", self.scan)
        self.text = QtWidgets.QLabel("")
        self.text.setWordWrap(True)
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setWidget(fields)
        scroll.setMinimumWidth(fields.minimumSizeHint().width() + 24)
        split.addWidget(scroll)
        right = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(right)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.text)
        self.canvas, panel = plot()
        panel.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Ignored)
        lay.addWidget(panel, 1)
        split.addWidget(right)
        split.setSizes([300, 700])
        split.setStretchFactor(1, 1)
        split.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Ignored)
        split.setMinimumHeight(140)
        self._last = None
        self._body_changed()

    # ------------------------------------------------------------------ values
    def shape(self):
        """The :class:`SampleShape` of the fields; ValueError if one is not usable."""
        def v(e, name):
            x = _num(e.text())
            if x is None:
                raise ValueError(f"{name}: a number is needed")
            return x

        body = self.body.currentData()
        size = tuple(v(e, n) for e, n in zip(self.sizes, BODIES[body]))
        return SampleShape(body, size, v(self.tilt_x, "tilt about x"), v(self.tilt_y, "tilt about y"), v(self.turn, "turn"),
                           self.beam.currentData(), v(self.width_, "beam width"),
                           v(self.height_, "beam height") if self.beam.currentData() == "rectangle"
                           else _num(self.height_.text(), 1.0), (v(self.off_x, "offset"), v(self.off_y, "offset")),
                           _num(self.sld.text()), v(self.around, "SLD of the surroundings"), v(self.mu, "attenuation"),
                           v(self.encoding, "direction"))

    def option(self):
        """Value of :attr:`pysasfit.pore.core.Options.shape`."""
        return self.shape().to_dict() if self.use.isChecked() else None

    def set_option(self, d):
        self._quiet = True
        try:
            self.use.setChecked(bool(d))
            if d:
                self.set_shape(SampleShape.from_dict(d))
        finally:
            self._quiet = False
        self._last = self.option()
        self.draw()

    def set_shape(self, s):
        quiet, self._quiet = self._quiet, True
        self.body.setCurrentIndex(self.body.findData(s.body))
        self.beam.setCurrentIndex(self.beam.findData(s.beam))
        for e, x in zip(self.sizes, s.size):
            e.setText(f"{x:.10g}")
        for e, x in ((self.tilt_x, s.tilt_x), (self.tilt_y, s.tilt_y), (self.turn, s.turn), (self.width_, s.width),
                     (self.height_, s.height), (self.off_x, s.offset[0]), (self.off_y, s.offset[1]), (self.sld, s.sld),
                     (self.around, s.surroundings), (self.mu, s.attenuation), (self.encoding, s.encoding)):
            e.setText("" if x is None else f"{x:.10g}")
        self._quiet = quiet
        self._body_changed()

    def state(self):
        """Fields for the session, also when the shape is not used."""
        try:
            s = self.shape().to_dict()
        except ValueError:
            s = None
        return {"shape": s, "plan": [e.text() for e in (self.lam, self.strength, self.corr, self.delta)],
                "scan": self.scan.currentData()}

    def set_state(self, d):
        if not d:
            return
        if d.get("shape"):
            use = self.use.isChecked()
            quiet, self._quiet = self._quiet, True
            self.set_shape(SampleShape.from_dict(d["shape"]))
            self.use.setChecked(use)
            self._quiet = quiet
        for e, t in zip((self.lam, self.strength, self.corr, self.delta), d.get("plan", [])):
            e.setText(t)
        self.scan.setCurrentIndex(max(0, self.scan.findData(d.get("scan"))))
        self.draw()

    # ------------------------------------------------------------------ events
    def _body_changed(self, *_):
        names = BODIES[self.body.currentData()]
        for i, (lab, e) in enumerate(zip(self.size_labels, self.sizes)):
            lab.setVisible(i < len(names))
            e.setVisible(i < len(names))
            lab.setText(names[i] if i < len(names) else "")
        self.height_.setEnabled(self.beam.currentData() == "rectangle")
        self._edited()

    def _edited(self, *_):
        if self._quiet:
            return
        self.draw()
        try:
            now = self.option()
        except ValueError:
            now = "?"
        if now != self._last:                                  # not for the fields of the plan
            self._last = now
            self.changed.emit()

    def _fill(self):
        v = self._from_results()
        if v is None:
            self.text.setText("no result yet: press Calculate first")
            return
        self.strength.setText(f"{v * _num(self.lam.text(), 0.5) ** 2:.4g}")
        self.draw()

    # ------------------------------------------------------------------ plots
    def plan(self):
        """Numbers of the plots: dictionary with the shape, P(delta) and the scan over the orientation."""
        s = self.shape()
        if s.sld is None:
            s = replace(s, sld=float(self._mean_sld()))
        lam, n, a, dmax = (_num(e.text()) for e in (self.lam, self.strength, self.corr, self.delta))
        if not all(x and x > 0 for x in (lam, n, a, dmax)):
            raise ValueError("wavelength, scatterings per mm, pore length and spin-echo length must be positive numbers")
        g0 = 10 * n / lam**2                                   # G(0) [nm^-2 cm^-1]
        d = np.linspace(0, dmax, 61)[1:]
        x = d / a
        G = -g0 * (1 - x * k1(x))
        m = s.summary(n=N)
        out = {"shape": s, "delta": d, "summary": m, "wavelength": lam, "per_mm": n,
               "P": s.polarisation(d, G, lam, n=N), "refraction": s.polarisation(d, 0.0, lam, n=N),
               "plate": np.exp(lam**2 * m["mean"] / 10 * G)}
        k = self.scan.currentData()
        ang = np.arange(0, 181, 7.5) if k in ("encoding", "turn") else np.arange(-75, 76, 7.5)
        rows = []
        for v in ang:
            t = s.turned(**{k: float(v)})
            q = t.summary(n=101)
            rows.append((q["mean"], q["share"], t.polarisation([dmax], 0.0, lam, n=101)[0] if q["share"] else np.nan))
        out["scan"], out["angles"] = k, ang
        out["mean"], out["share"], out["loss"] = np.array(rows).T
        return out

    def showEvent(self, event):
        super().showEvent(event)
        if self._waiting:
            self.draw(force=True)

    def draw(self, *_, force=False):
        """Text and plots; later, when the panel is seen, if it is hidden now (unless ``force``)."""
        if self._quiet:
            return
        self._waiting = not (force or self.isVisible())
        if self._waiting:
            return
        fig = self.canvas.figure
        fig.clear()
        try:
            p = self.plan()
        except ValueError as exc:
            self.text.setText(f"<span style='color:#c8283c'>{exc}</span>")
            self._show(self.canvas)
            return
        s, m = p["shape"], p["summary"]
        t = [f"path {m['mean']:.3g} mm on average" + (f" ({m['min']:.3g} … {m['max']:.3g})" if m["max"] > 1.001 * m["min"] else "")
             + f": {m['mean'] * p['per_mm']:.3g} scatterings per neutron",
             f"refraction alone leaves P = {p['refraction'][-1]:.3f} at {p['delta'][-1]:g} nm (SLD of the sample {s.sld:.3g})"]
        if m["share"] < 0.999:
            t.append(f"<span style='color:#c8283c'>{100 * (1 - m['share']):.0f} % of the beam misses the sample</span>")
        elif p["share"].min() < 0.995:
            t.append(f"<span style='color:#c8283c'>in other orientations of the scan up to {100 * (1 - p['share'].min()):.0f} % of "
                     "the beam misses the sample (open circles)</span>")
        self.text.setText("; ".join(t))
        ax = fig.subplots(2, 2)
        self._draw_map(ax[0, 0], s)
        b = ax[0, 1]
        b.plot(p["delta"], p["P"], color=WINE, lw=2, label="this sample")
        b.plot(p["delta"], p["plate"], color=GOLD, lw=1.5, ls="--", label="flat plate")
        b.plot(p["delta"], p["refraction"], color=STEEL, lw=1.5, ls=":", label="refraction only")
        b.set_ylim(min(0, p["P"].min(), p["refraction"].min()) - 0.02, 1.04)
        b.set_xlabel("δ (nm)")
        b.set_ylabel("P/P₀")
        b.legend(fontsize="xx-small", handlelength=1.6, borderpad=0.2, labelspacing=0.2)
        name = {"encoding": "spin-echo direction (°)"}.get(p["scan"], SCANS[p["scan"]] + " (°)")
        part = p["share"] < 0.995
        for a, y, lab, col in ((ax[1, 0], p["mean"] * p["per_mm"], "scatterings", WINE),
                               (ax[1, 1], p["loss"], "P, refraction", STEEL)):
            a.plot(p["angles"], y, "o-", ms=3, color=col, lw=1.5)
            a.plot(p["angles"][part], y[part], "o", ms=3.5, color=col, mfc="white")
            a.axvline(getattr(s, p["scan"]), color=INK, lw=0.8, ls=":")
            a.set_xlabel(name)
            a.set_ylabel(lab)
        top = np.nanmax(p["mean"]) * p["per_mm"]
        ax[1, 0].set_ylim(0, 1.1 * top if top > 0 else 1)
        ax[1, 1].set_ylim(min(0, np.nanmin(p["loss"]) if np.isfinite(p["loss"]).any() else 0) - 0.02, 1.04)
        for a in ax.ravel()[1:]:
            a.grid(True, alpha=0.25)
        for a in fig.axes:
            a.tick_params(labelsize="x-small")
            for q in (a.xaxis.label, a.yaxis.label):
                q.set_fontsize("small")
        self._show(self.canvas)

    @staticmethod
    def _draw_map(ax, s):
        half = 0.62 * max(s.width, s.height if s.beam == "rectangle" else 0) + max(abs(v) for v in s.offset)
        half = max(half, min(0.6 * np.linalg.norm(s.size), 2.5 * half))
        g = np.linspace(-half, half, 161)
        t = s.path(g[None, :], g[:, None])[0]
        im = ax.imshow(np.where(t > 0, t, np.nan), extent=[-half, half, -half, half], origin="lower", cmap="viridis",
                       vmin=0, vmax=max(t.max(), 1e-9))
        a = np.radians(s.encoding)
        c, w = np.array([np.cos(a), np.sin(a)]), s.width / 2
        n, o = np.array([-c[1], c[0]]), np.array(s.offset)
        if s.beam == "circle":
            u = np.linspace(0, 2 * np.pi, 80)
            e = o + w * (np.cos(u)[:, None] * c + np.sin(u)[:, None] * n)
        else:
            h = s.height / 2
            e = o + np.array([x * w * c + y * h * n for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1), (-1, -1))])
        ax.plot(*e.T, color="white", lw=3)
        ax.plot(*e.T, color=WINE, lw=1.6)
        ax.annotate("", o + 0.8 * w * c, o - 0.8 * w * c, arrowprops={"arrowstyle": "<->", "color": WINE, "lw": 1.6})
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y (mm)")
        ax.figure.colorbar(im, ax=ax, label="mm", shrink=0.85)
