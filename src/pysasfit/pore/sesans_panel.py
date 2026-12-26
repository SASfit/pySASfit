"""Panel "SESANS" of pyPOREsas: the files of a curve with the size of the detector, the data with the fitted function, and what
different wavelengths give at the same spin-echo length (:mod:`pysasfit.pore.sesans`)."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
from PySide6 import QtCore, QtWidgets

from ..morph.gui import SESANSLoadDialog
from .sesans import Sesans, SesansSet

WINE, INK, GREY = "#7B2041", "#333333", "0.6"
COLS = ["file", "points", "δ (nm)", "λ (nm)", "t (mm)", "θ along (mrad)", "θ across (mrad)", "direction (°)"]
T, ALONG, ACROSS, DIRECTION = 4, 5, 6, 7


def _num(text):
    try:
        return float(str(text).replace(",", "."))
    except ValueError:
        return None


def _range(v, f=1.0):
    if v is None or not np.isfinite(np.asarray(v, float)).any():
        return "–"
    a, b = f * np.nanmin(v), f * np.nanmax(v)
    return f"{a:.4g}" if b < 1.0005 * a else f"{a:.4g} … {b:.4g}"


def _angle_texts(s):
    """Largest angles of a file along and across the spin-echo length in mrad."""
    if s.acceptance is None:
        return ["no limit", "no limit"]
    out = []
    for v in np.atleast_2d(s.acceptance).T:
        w = v[np.isfinite(v)]
        out.append(_range(w, 1e3) if w.size else "round" if np.isnan(v).any() else "no limit")
    return out


def files(ses):
    """The files of SESANS data as single :class:`Sesans` curves."""
    if ses is None:
        return []
    return [p for s in (ses.sets if isinstance(ses, SesansSet) else [ses]) for p in (s.parts or [s])]


def assemble(parts, pattern):
    """SESANS data of a curve (``pattern``: of a two-dimensional pattern) from its files."""
    if not parts:
        return None
    return SesansSet(parts) if pattern else Sesans.join(parts)


def changed(s, thickness=None, theta=None, angle=None):
    """The file ``s`` with another thickness [cm], direction [deg] or other largest angles [rad], a pair (along, across): (a, 0) a
    round detector, (0, 0) no limit."""
    if angle is not None:
        s = replace(s, angle=float(angle))
    if thickness is None and theta is None:
        return s
    if s.path:
        o = dict(s.load_options)
        if thickness is not None:
            o["thickness_cm"] = float(thickness)
        if theta is not None:
            o["theta_max"], o["theta_max_y"] = map(float, theta)
        return Sesans.load(s.path, s.angle, **o)
    if thickness is not None:                                  # ln P is what was measured
        f = s.thickness / thickness
        s = replace(s, G=s.G * f, dG=s.dG * f, thickness=float(thickness))
    if theta is not None:
        s = replace(s, acceptance=[a or np.nan for a in theta] if any(theta) else None)
    return s


class SesansDialog(SESANSLoadDialog):
    """Units, thickness and largest angles of ``.ses`` files: what the first one says, with overrides for all of them."""

    def __init__(self, parent, path, length_unit="nm", more=0):
        super().__init__(parent, path, length_unit)
        try:
            s = Sesans.load(path)
            text, lam = s.detector_text(), _range(s.wavelength)
        except Exception:  # noqa: BLE001 -- the text above says why
            text, lam = "–", "–"
        f, row = self.layout(), 1
        f.insertRow(row, QtWidgets.QLabel(f"wavelength {lam} nm; largest angles on the detector: {text}"
                                          + (f"\nThe settings below are used for all {more + 1} files." if more else "")))
        self.along, self.across = QtWidgets.QLineEdit(), QtWidgets.QLineEdit()
        for e, tip in ((self.along, "Largest scattering angle on the detector along the spin-echo length (Theta_zmax). "
                                    "0: all scattered neutrons are detected"),
                       (self.across, "The same across the spin-echo length (Theta_ymax). 0: round detector with the angle along")):
            e.setPlaceholderText("as in the file")
            e.setMaximumWidth(110)
            e.setToolTip(tip)
        h = QtWidgets.QHBoxLayout()
        for w in (self.along, QtWidgets.QLabel("×"), self.across, QtWidgets.QLabel("mrad")):
            h.addWidget(w)
        h.addStretch(1)
        f.insertRow(f.rowCount() - 1, "largest angle along × across δ", h)

    def options(self):
        o = super().options()
        a, b = (_num(e.text()) for e in (self.along, self.across))
        b = 0.0 if a == 0 else b
        o["theta_max"], o["theta_max_y"] = (None if v is None else 1e-3 * v for v in (a, b))
        return o


class SesansPanel(QtWidgets.QWidget):
    """``plot``: function returning (canvas, panel) of the main window; ``curves``: function giving the curves of the table;
    ``result``: function giving the last result or None; ``add``: function(curve) that asks for files."""

    changed = QtCore.Signal()

    def __init__(self, plot, show, curves, result, add):
        super().__init__()
        self._show, self._curves, self._result, self._quiet, self._waiting = show, curves, result, False, True
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        from ..core.flowlayout import FlowLayout
        row = FlowLayout()
        self.which = QtWidgets.QComboBox()
        self.which.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToContents)
        self.which.currentIndexChanged.connect(lambda *_: self.refresh())
        row.addWidget(self.which)
        self.use = QtWidgets.QCheckBox("add neutrons that missed the detector")
        self.use.setToolTip("The detector ends at q_max = 4π/λ sin(θ/2), so the measured G is a truncated Hankel transform. Calculate "
                            "adds the missing part, which follows from the scattering curve at larger q, for any number of scattering "
                            "events. Needs the largest angles θ (from the file, or typed into the table)")
        self.use.setChecked(True)
        self.use.toggled.connect(lambda *_: self._quiet or self.changed.emit())
        row.addWidget(self.use)
        b = QtWidgets.QPushButton("Add files…")
        b.setToolTip("SESANS files (.ses) of this curve. Several files, e.g. the field settings of a time-of-flight instrument, "
                     "make one curve")
        b.clicked.connect(lambda: add(self.curve()))
        row.addWidget(b)
        b = QtWidgets.QPushButton("Remove file")
        b.clicked.connect(self.remove)
        row.addWidget(b)
        lay.addLayout(row)
        split = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        lay.addWidget(split, 1)
        self.table = QtWidgets.QTableWidget(0, len(COLS))
        self.table.setHorizontalHeaderLabels(COLS)
        for i, tip in ((T, "sample thickness with which G was calculated; type another value if the file is wrong"),
                       (ALONG, "largest angle on the detector along the spin-echo length (Theta_zmax); 0: all neutrons are detected"),
                       (ACROSS, "largest angle on the detector across the spin-echo length (Theta_ymax); 0: round detector"),
                       (DIRECTION, "oriented pores: direction of the spin-echo length from q_x towards q_y")):
            self.table.horizontalHeaderItem(i).setToolTip(tip)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(int(1.6 * self.fontMetrics().height()))
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.table.itemChanged.connect(self._edited)
        split.addWidget(self.table)
        low = QtWidgets.QWidget()
        l2 = QtWidgets.QVBoxLayout(low)
        l2.setContentsMargins(0, 0, 0, 0)
        self.text = QtWidgets.QLabel("")
        self.text.setWordWrap(True)
        l2.addWidget(self.text)
        self.canvas, panel = plot()
        panel.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Ignored)
        l2.addWidget(panel, 1)
        split.addWidget(low)
        split.setSizes([120, 400])
        split.setStretchFactor(1, 1)

    # ------------------------------------------------------------------ data
    def curve(self):
        """The curve that is shown, or None."""
        i, c = self.which.currentIndex(), self._curves()
        return c[i] if 0 <= i < len(c) else None

    def refresh(self):
        """Curves, files and plots after any change."""
        c = self._curves()
        names = [x.name + ("" if x.sesans is not None else " (no SESANS data)") for x in c]
        self._quiet = True
        try:
            if names != [self.which.itemText(i) for i in range(self.which.count())]:
                old = self.which.currentIndex()
                self.which.clear()
                self.which.addItems(names)
                have = [i for i, x in enumerate(c) if x.sesans is not None]
                self.which.setCurrentIndex(old if 0 <= old < len(c) and (c[old].sesans is not None or not have)
                                           else (have[0] if have else 0) if c else -1)
            cur = self.curve()
            parts = files(cur.sesans) if cur else []
            t = self.table
            t.blockSignals(True)
            t.setRowCount(len(parts))
            t.setColumnHidden(DIRECTION, not (cur is not None and cur.pattern is not None))
            edit = QtCore.Qt.ItemFlag.ItemIsEditable
            for r, s in enumerate(parts):
                texts = [s.name, str(s.delta.size), _range(s.delta), _range(s.wavelength), _range(s.thickness, 10),
                         *_angle_texts(s), "" if s.angle is None else f"{s.angle:g}"]
                for i, x in enumerate(texts):
                    it = QtWidgets.QTableWidgetItem(x)
                    if i < T:
                        it.setFlags(it.flags() & ~edit)
                    if i == 0 and s.path:
                        it.setToolTip(s.path)
                    t.setItem(r, i, it)
            t.blockSignals(False)
            rows = (max(len(parts), 1) + 1) * t.verticalHeader().defaultSectionSize()
            t.setMaximumHeight(t.horizontalHeader().sizeHint().height() + rows)
        finally:
            self._quiet = False
        self.draw()

    def _set(self, parts):
        c = self.curve()
        c.sesans = assemble(parts, c.pattern is not None)
        self.refresh()
        self.changed.emit()

    def _edited(self, item):
        if self._quiet:
            return
        parts, r, col, v = files(self.curve().sesans), item.row(), item.column(), _num(item.text())
        s = parts[r]
        if col == ACROSS and item.text().strip().lower() in ("", "round"):
            v = 0.0
        try:
            if v is None or v < 0 and col != DIRECTION or v == 0 and col == T:
                raise ValueError("a number is needed" + ("" if col == DIRECTION else " that is not negative"))
            if col == T:
                parts[r] = changed(s, thickness=v / 10)
            elif col == DIRECTION:
                parts[r] = changed(s, angle=v)
            else:
                now = [0.0, 0.0] if s.acceptance is None else np.nan_to_num(np.atleast_2d(s.acceptance)[0], posinf=np.pi / 2).tolist()
                now[col - ALONG] = 1e-3 * v
                parts[r] = changed(s, theta=now if now[0] else [0.0, 0.0])
        except ValueError as exc:
            self.refresh()
            self.text.setText(f"<span style='color:#c8283c'>{exc}</span>")
            return
        self._set(parts)

    def remove(self):
        """Remove the selected files (without a selection the only one)."""
        c = self.curve()
        if c is None or c.sesans is None:
            return
        parts, rows = files(c.sesans), {i.row() for i in self.table.selectedIndexes()}
        if not rows and len(parts) == 1:
            rows = {0}
        if rows:
            self._set([p for i, p in enumerate(parts) if i not in rows])

    # ------------------------------------------------------------------ plots
    def showEvent(self, event):
        super().showEvent(event)
        if self._waiting:
            self.draw(force=True)

    def content(self):
        """What is drawn: list of (name, measured curve, corrected curve or None, its fit) for the directions of the shown curve."""
        c, r = self.curve(), self._result()
        if c is None or c.sesans is None:
            return []
        used = [x for x in self._curves() if x.use]
        done = None
        if r is not None and len(used) == len(r.curves):
            done = next((d.sesans for d, x in zip(r.curves, used) if x is c), None)

        def split(s):
            return s.directions() if isinstance(s, SesansSet) else {s.angle: s}

        raw, new = split(c.sesans), split(done) if done is not None else {}
        fits = {}
        if isinstance(done, SesansSet):
            f = {id(s): y for s, y in zip(done.sets, done.fits)}
            for a in new:
                own = [s for s in done.sets if round(float(s.angle), 3) == a]
                d = np.concatenate([s.delta for s in own])
                fits[a] = np.concatenate([f[id(s)] for s in own])[np.argsort(d, kind="stable")]
        elif done is not None:
            fits = {done.angle: done.fit}
        return [("" if a is None else f"{a:g}°", s, new.get(a), fits.get(a)) for a, s in raw.items()]

    def draw(self, *_, force=False):
        self._waiting = not (force or self.isVisible())
        if self._waiting:
            return
        from matplotlib import colormaps
        from matplotlib.colors import Normalize

        fig = self.canvas.figure
        fig.clear()
        data, r = self.content(), self._result()
        if not data:
            ax = fig.add_subplot(111)
            ax.set_axis_off()
            ax.text(0.5, 0.5, "no SESANS data (Curves → SESANS…)", ha="center", va="center", color="0.5", transform=ax.transAxes)
            self.text.setText("")
            self._show(self.canvas)
            return
        lam = [np.broadcast_to(np.nan if s.wavelength is None else s.wavelength, s.delta.shape) for _n, s, _c, _f in data]
        known = np.concatenate(lam)[np.isfinite(np.concatenate(lam))]
        lo, hi = (known.min(), known.max()) if known.size else (0.0, 0.0)
        band, cmap = hi > 1.001 * lo, colormaps["viridis"]     # colours: wavelengths, or directions if there is only one
        norm = Normalize(lo, hi) if band else Normalize(0, 1.15 * max(len(data) - 1, 1))
        a, b = fig.subplots(1, 2, sharex=True)
        marks = ["o", "s", "^", "D", "v", "P", "X"]
        for n, ((name, raw, new, fit), m) in enumerate(zip(data, marks * 3)):
            s, first = new if new is not None else raw, n == 0
            col = cmap(norm(np.broadcast_to(s.wavelength, s.delta.shape) if band else np.full(s.delta.shape, float(n))))
            moved = new is not None and (new.G.size != raw.G.size or np.max(np.abs(new.G / raw.G - 1)) > 1e-3)
            if moved:
                a.plot(raw.delta, raw.G, m, ms=4, mfc="none", mec=GREY, mew=0.7, zorder=1, label="as in the file" if first else None)
            a.errorbar(s.delta, s.G, s.dG, fmt="none", ecolor=GREY, elinewidth=0.6, zorder=1)
            a.scatter(s.delta, s.G, c=col, s=12, marker=m, zorder=2,
                      label=name or ("corrected" if moved else "as in the file") if name or first else None)
            if fit is not None:
                a.plot(s.delta, fit, "-", color=WINE, lw=1.2, zorder=3, label="fit" if first else None)
                g0 = np.max(np.abs(fit))
                b.errorbar(s.delta, 100 * (s.G - fit) / g0, 100 * s.dG / g0, fmt="none", ecolor=GREY, elinewidth=0.6, zorder=1)
                b.scatter(s.delta, 100 * (s.G - fit) / g0, c=col, s=12, marker=m, zorder=2)
        a.set_xscale("log")
        a.set_ylabel("G(δ) − G(0)\n(nm⁻² cm⁻¹)")
        b.set_ylabel("data − fit\n(% of plateau)")
        b.axhline(0, color=INK, lw=0.8)
        if data[0][3] is None:
            b.text(0.5, 0.5, "press Calculate", ha="center", va="center", color="0.5", transform=b.transAxes)
        handles, labels = zip(*sorted(zip(*a.get_legend_handles_labels()), key=lambda x: x[1] == "fit"))
        fig.legend(handles, labels, loc="outside upper center", ncols=min(len(labels), 6), fontsize="x-small", frameon=False)
        for ax in (a, b):
            ax.set_xlabel("δ (nm)")
            ax.grid(True, alpha=0.25)
        if band:
            from matplotlib.cm import ScalarMappable
            fig.colorbar(ScalarMappable(norm, cmap), ax=[a, b], label="wavelength (nm)", shrink=0.9)
        self.text.setText("; ".join(self._words(data, r)))
        self._show(self.canvas)

    def _words(self, data, r):
        c = self.curve()
        limits = c.sesans.detector_text()
        t = [f"{len(files(c.sesans))} file{'s' * (len(files(c.sesans)) > 1)}, "
             + ("all scattered neutrons are taken as detected" if limits == "no limit" else f"detector {limits}")]
        if data[0][2] is None:
            return t
        i = next(i for i, x in enumerate([x for x in self._curves() if x.use]) if x is c)
        s, d = r.curves[i].sesans, r.sesans[i]
        if s.missed:
            t.append(f"up to {100 * s.missed:.3g} % of the neutrons missed it and were added")
        if d["check"]:
            bad = any(abs(change) > max(3 * err, 0.02) for _a, change, err in d["check"])
            x = "G at equal δ, longest against shortest wavelength: " + ", ".join(
                f"{100 * change:+.1f} ± {100 * err:.1f} %" + ("" if a is None else f" ({a:g}°)") for a, change, err in d["check"])
            t.append(f"<span style='color:#c8283c'>{x}: check the angles of the detector and the sample shape</span>" if bad else x)
        return t
