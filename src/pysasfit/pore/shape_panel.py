"""Panel "Sample shape" of pyPOREsas: the body in the beam, its effect on SESANS for every orientation, and the shape that is
used to correct the measured SESANS curves (:mod:`pysasfit.core.sample_shape`). The plots plan a measurement at one wavelength or in
time of flight, where the spin-echo length grows as the square of the wavelength, on a detector of limited size."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from PySide6 import QtCore, QtWidgets
from scipy.special import k1

from ..core import ms2d
from ..core.sample_shape import BODIES, SampleShape
from .sesans import _angles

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
    draw with when the field is empty; ``from_results``: function giving (scattering events per mm at 1 nm, correlation length of
    the pores or None) of the last calculation, or None; ``measured``: function giving SESANS data or None."""

    changed = QtCore.Signal()

    def __init__(self, plot, show, mean_sld, from_results, measured=lambda: None):
        super().__init__()
        self._show, self._mean_sld, self._from_results, self._measured = show, mean_sld, from_results, measured
        self._quiet = False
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
        self.lam_min = edit("", "Time of flight: shortest wavelength of the band; the spin-echo length grows as the square of the "
                            "wavelength up to the largest one below. Empty: one wavelength, and the field of the instrument changes")
        self.lam_min.setPlaceholderText("one")
        self.lam = edit("0.5", "wavelength of the plots; time of flight: the longest one, where refraction is largest")
        self.theta_x = edit("", "largest scattering angle on the detector along the spin-echo length in mrad; empty: every scattered "
                            "neutron is detected")
        self.theta_x.setPlaceholderText("all")
        self.theta_y = edit("", "the same across the spin-echo length; empty: round detector with the angle along it")
        self.theta_y.setPlaceholderText("round")
        self.strength = edit("1", "scattering events per neutron and mm at the (longest) wavelength")
        self.corr = edit("400", "correlation length of the pores, for the plots", 60)
        self.delta = edit("5000", "largest spin-echo length of the plots", 60)
        self.take = QtWidgets.QPushButton("as measured")
        self.take.setToolTip("Wavelengths, detector and largest spin-echo length of the SESANS data of the first curve")
        self.take.clicked.connect(self._as_measured)
        self.fill = QtWidgets.QPushButton("from Results")
        self.fill.setToolTip("Scattering events per mm at the (longest) wavelength and, with SESANS data, the correlation length of the "
                             "first curve of the last calculation")
        self.fill.clicked.connect(self._fill)
        self.scan = QtWidgets.QComboBox()
        for k, t in SCANS.items():
            self.scan.addItem(t, k)
        self.scan.currentIndexChanged.connect(lambda *_: self.draw())
        row("plan for λ", self.lam_min, "…", self.lam, "nm", self.take)
        row("detector", "±", self.theta_x, "× ±", self.theta_y, "mrad")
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

    def _plan_fields(self):
        return self.lam, self.strength, self.corr, self.delta, self.lam_min, self.theta_x, self.theta_y

    def state(self):
        """Fields for the session, also when the shape is not used."""
        try:
            s = self.shape().to_dict()
        except ValueError:
            s = None
        return {"shape": s, "plan": [e.text() for e in self._plan_fields()],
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
        for e, t in zip(self._plan_fields(), d.get("plan", [])):   # older sessions have the first four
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
        self.strength.setText(f"{v[0] * _num(self.lam.text(), 0.5) ** 2:.4g}")
        if v[1]:
            self.corr.setText(f"{v[1]:.3g}")
        self.draw()

    def _as_measured(self):
        s = self._measured()
        if s is None:
            self.text.setText("no SESANS data (Curves → SESANS…)")
            return
        s = list(s.directions().values()) if hasattr(s, "directions") else [s]
        lam = np.concatenate([np.ravel(np.nan if c.wavelength is None else c.wavelength) for c in s]).astype(float)
        if np.isfinite(lam).any():
            a, b = np.nanmin(lam), np.nanmax(lam)
            old, n = _num(self.lam.text()), _num(self.strength.text())
            self.lam.setText(f"{b:.4g}")
            self.lam_min.setText(f"{a:.4g}" if a < 0.995 * b else "")
            if old and n:                                      # the same material at another wavelength
                self.strength.setText(f"{n * (b / old) ** 2:.4g}")
        self.delta.setText(f"{max(c.delta[-1] for c in s):.4g}")
        acc = [np.atleast_2d(c.acceptance) for c in s if c.acceptance is not None]
        for i, e in enumerate((self.theta_x, self.theta_y)):
            v = np.concatenate([a[:, i] for a in acc]) if acc else np.array([np.nan])
            e.setText(f"{1e3 * np.nanmin(v):.4g}" if np.isfinite(v).any() else "")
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
        short = _num(self.lam_min.text())
        if short is not None and not 0 < short < lam:
            raise ValueError("time of flight: the first wavelength must be the shorter one")
        g0 = 10 * n / lam**2                                   # G(0) [nm^-2 cm^-1]
        L = np.full(60, lam) if short is None else np.linspace(short, lam, 60)
        d = np.linspace(0, dmax, 61)[1:] if short is None else dmax * (L / lam) ** 2
        x = d / a
        G = -g0 * (1 - x * k1(x))
        m = s.summary(n=N)
        out = {"shape": s, "delta": d, "summary": m, "wavelength": lam, "wavelengths": L, "per_mm": n,
               "P": s.polarisation(d, G, L, n=N), "refraction": s.polarisation(d, 0.0, L, n=N),
               "plate": np.exp(L**2 * m["mean"] / 10 * G), "missed": None, "measured": None}
        acc = _angles([1e-3 * (_num(e.text()) or np.nan) for e in (self.theta_x, self.theta_y)])
        if not np.isinf(acc[0]) and m["mean"] > 0:
            q = ms2d.log_grid(1e-3 / a, max(100 / a, 20 * np.pi / L[0] * np.nanmax(acc)))
            I = g0 / (2 * a) * 8 * np.pi * a**3 / (1 + (q * a) ** 2) ** 2
            m0, far = ms2d.sesans_missed(q, I[:, None], d, 0.0, L, m["mean"] / 10, acc)
            out["missed"], out["measured"] = m0, (out["P"] - far) / (1 - m0)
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
        if p["missed"] is not None:
            t.append(f"up to {100 * p['missed'].max():.2g} % of the neutrons miss the detector")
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
        if np.max(np.abs(p["plate"] - p["P"])) > 0.003:        # lines that would lie on others are left out
            b.plot(p["delta"], p["plate"], color=GOLD, lw=1.5, ls="--", label="flat plate")
        if np.max(np.abs(p["refraction"] - 1)) > 0.003:
            b.plot(p["delta"], p["refraction"], color=STEEL, lw=1.5, ls=":", label="refraction only")
        if p["measured"] is not None:
            b.plot(p["delta"], p["measured"], color=INK, lw=1, label="on this detector")
        b.set_ylim(min(0, p["P"].min(), p["refraction"].min()) - 0.02, 1.04)
        lam = p["wavelengths"]
        b.set_xlabel("δ (nm)" + (f", λ = {lam[0]:g} … {lam[-1]:g} nm" if lam[0] < lam[-1] else ""))
        b.set_ylabel("P/P₀")
        if len(b.lines) > 1:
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
        for d in (1, -1):                                      # direction of the spin-echo length
            ax.plot(*np.array([o, o + 0.75 * w * d * c]).T, color=WINE, lw=1.3)
            ax.plot(*(o + 0.75 * w * d * c), marker=(3, 0, s.encoding - 90 * d), ms=5, color=WINE)
        ax.set_xlabel("x (mm)")
        ax.set_ylabel("y (mm)")
        ax.figure.colorbar(im, ax=ax, label="mm", shrink=0.85)
