"""Figures and characteristic numbers of the plugin sheets, computed with the Python ports.

Style: one ink colour for the default curve, the first three categorical slots of the pySASfit/Claude reference
palette for parameter variations (validated colour-blind safe as a set of three), recessive grid, white
background so the figures read in the light and the dark documentation theme.
"""

from __future__ import annotations

import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

INK = "#191919"
MUTED = "#666666"
GRID = "#e3e3e3"
SERIES = ["#257de0", "#f47230", "#00b894"]  # categorical slots 1-3 (light mode)
# 2D maps: the colour map of the pySASfit tools (CET-L20 since 2026-12-22; was a white-to-blue ramp)
from pysasfit.core import colormaps as _colormaps  # noqa: E402

SEQ = _colormaps.default()

W1, H1 = 5.6, 3.5  # inches, 1D plots


def style():
    plt.rcParams.update({
        "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "axes.linewidth": 0.8,
        "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "legend.frameon": False, "figure.facecolor": "white",
        "savefig.facecolor": "white", "svg.fonttype": "none", "mathtext.fontset": "dejavusans",
    })  # fmt: skip


def _ports_get(name):
    from pysasfit.studio import ports

    return ports.get(name)


def evaluate(spec, q, p):
    return np.asarray(spec.intensity(np.asarray(q, float), np.asarray(p, float)), float)


def _fmt(v):
    if v == 0 or not math.isfinite(v):
        return f"{v:g}"
    a = abs(v)
    return f"{v:.4g}" if 1e-3 <= a < 1e5 else f"{v:.3e}"


def _label(spec, i, v):
    return f"{spec.parameters[i]} = {_fmt(v)}"


def _vary(spec, plot, p):
    if not plot.vary:
        return [(None, p)]
    i, values = plot.vary
    values = list(values)
    if not any(math.isclose(v, p[i], rel_tol=1e-12, abs_tol=1e-300) for v in values):
        values.append(p[i])
    out = []
    for v in sorted(values):
        pv = p.copy()
        pv[i] = v
        out.append((v, pv))
    return out


def _abscissa(plot):
    lo, hi = plot.q
    if plot.kind == "ff" or plot.loglog:
        return np.logspace(math.log10(lo), math.log10(hi), plot.npts or 600)
    return np.linspace(lo, hi, plot.npts or 800)


_XLAB = {"ff": r"$q$ [nm$^{-1}$]", "sq": r"$q$ [nm$^{-1}$]", "peak": r"$x$", "sd": r"$x$ (e.g. radius [nm])",
         "gr": r"$r$ [nm]", "ur": r"$r$ [nm]"}
_YLAB = {"ff": r"$I(q)$", "sq": r"$S(q)$", "peak": r"$f(x)$", "sd": r"$f(x)$", "gr": r"$g(r)$", "ur": r"$U(r)/k_BT$"}


def plot_1d(spec, sheet, p, path):
    """Default curve (ink) plus the variations of ``plot.vary`` (palette slots 1-3)."""
    plot = sheet.plot
    x = _abscissa(plot)
    curves = _vary(spec, plot, p)
    fig, ax = plt.subplots(figsize=(W1, H1))
    k = 0
    i_v = plot.vary[0] if plot.vary else None
    for v, pv in curves:
        y = evaluate(spec, x, pv)
        if plot.kind == "ur":
            y = np.where(y > 1e30, np.nan, y)  # hard core (1e42) not drawn
        is_default = v is None or math.isclose(v, p[i_v], rel_tol=1e-12, abs_tol=1e-300)
        if is_default:
            ax.plot(x, y, color=INK, lw=1.6, zorder=3, label=(_label(spec, i_v, v) + " (default)") if v is not None
                    else "default parameters")  # fmt: skip
        else:
            ax.plot(x, y, color=SERIES[k % 3], lw=1.2, label=_label(spec, i_v, v))
            k += 1
    if plot.kind == "ff" or plot.loglog:
        ax.set_xscale("log")
        ax.set_yscale("log")
    elif plot.semilogy or (plot.logy and plot.kind not in ("sq", "sd", "peak", "gr", "ur", "xy")):
        ax.set_yscale("log")
    if plot.kind in ("sq", "gr"):
        ax.axhline(1.0, color=MUTED, lw=0.7, ls=(0, (3, 2)))
    if plot.kind == "ur":
        ax.axhline(0.0, color=MUTED, lw=0.7)
        ax.set_ylim(-8.0, 4.0)
    ax.set_xlabel(plot.xlabel or _XLAB.get(plot.kind, "q").replace("nm", plot.unit))
    ax.set_ylabel(plot.ylabel or _YLAB.get(plot.kind, "I"))
    ax.set_xlim(x[0], x[-1])
    if len(curves) > 1:
        ax.legend(fontsize=8, loc="best")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def _psi_mode(spec, p):
    """How the port takes a vector of detector angles: ``("rad"|"deg")`` via the ``psi`` argument, or None (then
    the map is evaluated on a polar grid with ψ written into the parameter vector)."""
    k = spec.psi_index
    q = np.array([0.13, 0.37, 0.71]) * 1.0
    ps = np.array([17.0, 63.0, 128.0])
    ref = []
    for qi, pi in zip(q, ps):
        pv = p.copy()
        pv[k] = pi
        ref.append(evaluate(spec, [qi], pv)[0])
    ref = np.array(ref)
    for mode, arg in (("rad", np.radians(ps)), ("deg", ps)):
        try:
            got = np.asarray(spec.intensity(q, p, psi=arg), float)
        except Exception:  # noqa: BLE001, S112 -- the port has no vector psi argument
            continue
        if np.allclose(got, ref, rtol=1e-9, atol=0):
            return mode
    return None


def _cartesian_map(spec, p, qmax, n=301):
    qx = np.linspace(-qmax, qmax, n)
    QX, QY = np.meshgrid(qx, qx)
    Q = np.maximum(np.hypot(QX, QY), qmax * 1e-6)
    PSI = np.arctan2(QY, QX)
    mode = _psi_mode(spec, p)
    if mode is not None:
        arg = PSI if mode == "rad" else np.degrees(PSI)
        qf, af = Q.ravel(), arg.ravel()
        step = 4096                       # in blocks: ports that sum over many reflections build (points x hkl) arrays
        img = np.concatenate([np.asarray(spec.intensity(qf[i:i + step], p, psi=af[i:i + step]), float)
                              for i in range(0, qf.size, step)]).reshape(Q.shape)  # fmt: skip
        return qx, img
    return _polar_map(spec, p, qmax, n=n, n_psi=720)


def _polar_map(spec, p, qmax, n=181, n_psi=90):
    from scipy.interpolate import RegularGridInterpolator

    k = spec.psi_index
    qr = np.linspace(0.0, math.sqrt(2.0) * qmax, n)
    qr[0] = qr[1] * 1e-3
    psi = np.arange(n_psi) * (180.0 / n_psi)
    polar = np.empty((n_psi, n))
    for j, ps in enumerate(psi):
        pv = p.copy()
        pv[k] = ps
        polar[j] = evaluate(spec, qr, pv)
    psi_e = np.append(psi, 180.0)
    polar_e = np.vstack([polar, polar[:1]])
    qx = np.linspace(-qmax, qmax, n)
    QX, QY = np.meshgrid(qx, qx)
    PSI = np.mod(np.degrees(np.arctan2(QY, QX)), 180.0)
    Q = np.maximum(np.hypot(QX, QY), qr[0])
    f = RegularGridInterpolator((psi_e, qr), polar_e, bounds_error=False, fill_value=None)
    return qx, f(np.stack([PSI, Q], axis=-1))


def plot_2d(spec, sheet, p, path):
    """One detector map per ``plot.maps`` entry (as seen looking towards the sample, q_x right, q_y up), common
    logarithmic colour scale."""
    plot = sheet.plot
    maps = plot.maps or [("default parameters", {})]
    images = []
    for title, change in maps:
        pv = p.copy()
        for i, v in change.items():
            pv[i] = v
        qx, img = _cartesian_map(spec, pv, plot.qmax, n=getattr(plot, "npix", 301))
        images.append((title, img))
    # colour range from the data: maximum of all maps, minimum = 0.5 % percentile of the positive finite values
    # (deep oscillation minima would otherwise stretch the scale), at least 1e-8 vmax
    vals = np.concatenate([im[np.isfinite(im) & (im > 0)].ravel() for _, im in images])
    vmax = float(vals.max()) if vals.size else 1.0
    vmin = float(np.percentile(vals, 0.5)) if vals.size else vmax * 1e-6
    vmin = min(max(vmin, vmax * 1e-8), vmax * 0.5)
    n = len(images)
    fig, axs = plt.subplots(1, n, figsize=(2.9 * n + 0.8, 3.2), squeeze=False)
    ext = [qx[0], qx[-1], qx[0], qx[-1]]
    for ax, (title, img) in zip(axs[0], images):
        m = ax.imshow(np.clip(img, vmin, None), origin="lower", extent=ext, cmap=SEQ,
                      norm=LogNorm(vmin=vmin, vmax=vmax), interpolation="bilinear")  # fmt: skip
        ax.set_title(title, fontsize=9, color=INK)
        ax.set_xlabel(r"$q_x$ [nm$^{-1}$]")
        ax.grid(False)
        ax.set_aspect("equal")
    axs[0][0].set_ylabel(r"$q_y$ [nm$^{-1}$]")
    cb = fig.colorbar(m, ax=axs[0].tolist(), shrink=0.85, pad=0.02)
    cb.set_label(r"$S(q_x, q_y)$" if spec.name.startswith("sq_") else r"$I(q_x, q_y)$")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def plot_cuts(spec, sheet, p, path):
    """I(q) along ψ = 0° (q_x) and ψ = 90° (q_y) for each map of the sheet."""
    plot = sheet.plot
    maps = plot.maps or [("default parameters", {})]
    q = np.logspace(math.log10(plot.qmax * 1e-2), math.log10(plot.qmax * 1.5), 500)
    fig, ax = plt.subplots(figsize=(W1 + 2.4, H1))
    for j, (title, change) in enumerate(maps):
        pv = p.copy()
        for i, v in change.items():
            pv[i] = v
        for ps, ls in ((0.0, "-"), (90.0, (0, (4, 2)))):
            pv[spec.psi_index] = ps
            ax.plot(q, evaluate(spec, q, pv), color=SERIES[j % 3] if j else INK, lw=1.4 if not j else 1.1, ls=ls,
                    label=f"{title}, ψ = {ps:g}°")  # fmt: skip
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax.set_ylabel(r"$S(q, \psi)$" if spec.name.startswith("sq_") else r"$I(q, \psi)$")
    ax.legend(fontsize=7.5, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def plot_profile(sheet, p, path):
    r, eta, xl, yl = sheet.profile(p)
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    ax.plot(r, eta, color="#1757ac", lw=1.6, drawstyle="default")
    ax.fill_between(r, 0, eta, color="#9dc8f7", alpha=0.6, lw=0)
    ax.axhline(0, color=MUTED, lw=0.7)
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)
    ax.set_xlim(r[0], r[-1])
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def pair_correlation(spec, p, r, n, sigma):
    """g(r) from S(q) of the port: 1 + (2π² n r)⁻¹ ∫ q [S(q) - 1] sin(qr) w(q) dq, with the Lanczos window
    w = sinc(q/q_max) against the ringing of the truncated transform (q_max = 400/sigma)."""
    q = np.linspace(1e-6 / sigma, 400.0 / sigma, 40001)
    s1 = evaluate(spec, q, p) - 1.0
    w = q * s1 * np.sinc(q / q[-1])
    g = np.empty_like(r)
    for i0 in range(0, r.size, 100):
        rr = r[i0 : i0 + 100]
        g[i0 : i0 + 100] = 1.0 + np.trapezoid(w[None, :] * np.sin(np.outer(rr, q)), q, axis=1) / (2 * math.pi**2 * n * rr)
    return g


def second_virial(pair, p):
    """B2 = -2π ∫ f(r) r² dr (f = exp(-U/kT) - 1) by quadrature on the plotted r range."""
    r = np.linspace(0.0, pair.rmax(p), 20001)[1:]
    with np.errstate(over="ignore"):
        f = np.expm1(-np.asarray(pair.potential(r, p), float))
    b2 = float(-2 * math.pi * np.trapezoid(f * r * r, r))
    if pair.adhesion:
        rc, w = pair.adhesion(p)
        b2 -= 2 * math.pi * w * rc * rc
    return b2


def plot_pair(spec, sheet, p, path):
    """Panels U(r)/k_BT, Mayer function f(r) = exp(-U/k_BT) - 1 and (with a density) g(r) from S(q)."""
    pair = sheet.pair
    rmax = pair.rmax(p)
    r = np.linspace(rmax * 1e-3, rmax, 1500)
    with np.errstate(over="ignore", invalid="ignore"):
        U = np.asarray(pair.potential(r, p), float)
        f = np.expm1(-U)
    core = pair.core(p) if pair.core else None
    npan = 3 if pair.density else 2
    fig, axs = plt.subplots(1, npan, figsize=(2.6 * npan + 0.4, 2.7))
    ax = axs[0]
    finite = np.isfinite(U)
    lim = 3.0 if not finite.any() else max(3.0, 1.2 * float(np.nanmax(np.abs(U[finite]))))
    lim = min(lim, 10.0)
    ax.plot(r[finite], np.clip(U[finite], -lim, lim), color=INK, lw=1.6)
    if core:
        ax.axvspan(0, core, color="#e3e3e3", lw=0)
        ax.plot([core, core], [0, lim], color=INK, lw=1.6)
        ax.text(core / 2, 0.6 * lim, "U = ∞", ha="center", va="center", fontsize=8.5, color=INK)
    ax.axhline(0, color=MUTED, lw=0.7)
    if pair.adhesion:
        rc, _ = pair.adhesion(p)
        ax.annotate("", xy=(rc, -0.95 * lim), xytext=(rc, 0), arrowprops={"arrowstyle": "-|>", "color": SERIES[0],
                    "lw": 1.6})  # fmt: skip
        ax.text(rc + 0.03 * rmax, -0.6 * lim, "adhesive well\n(depth → ∞,\nwidth → 0)", fontsize=7.5,
                color=SERIES[0], va="center")  # fmt: skip
    ax.set_ylim(-lim, lim)
    ax.set_ylabel(r"$U(r)/k_BT$")
    ax = axs[1]
    ax.plot(r, f, color=SERIES[0], lw=1.6)
    if core:
        ax.axvspan(0, core, color="#e3e3e3", lw=0)
    if pair.adhesion:
        rc, w = pair.adhesion(p)
        top = max(1.5, float(np.nanmax(f[np.isfinite(f)])) + 1.0) if np.isfinite(f).any() else 1.5
        ax.annotate("", xy=(rc, top), xytext=(rc, 0), arrowprops={"arrowstyle": "-|>", "color": SERIES[0],
                    "lw": 1.6})  # fmt: skip
        ax.text(rc + 0.03 * rmax, 0.7 * top, pair.adhesion_label, fontsize=8.5, color=INK, va="center")
        ax.set_ylim(-1.2, top * 1.1)
    ax.axhline(0, color=MUTED, lw=0.7)
    ax.set_ylabel(r"$f(r) = e^{-U/k_BT} - 1$")
    if pair.density:
        ax = axs[2]
        sigma = core or rmax / 4
        g = pair_correlation(_ports_get(pair.sq) if pair.sq else spec, p, r, pair.density(p), sigma)
        ax.plot(r, g, color=SERIES[1], lw=1.6, label="from S(q)")
        ax.axhline(1, color=MUTED, lw=0.7, ls=(0, (3, 2)))
        if pair.contact:
            rc, gc = pair.contact(p)
            ax.plot([rc], [gc], "o", ms=5, mfc="white", mec=INK, mew=1.2, label=pair.contact_label, zorder=5)
        ax.set_ylabel(r"$g(r)$")
        ax.legend(fontsize=7, loc="upper right")
    for ax in axs:
        ax.set_xlim(0, rmax)
        ax.set_xlabel(r"$r$ [%s]" % sheet.plot.unit)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def draw_extra_plot(fn, spec, p, path, size):
    style()
    fig = plt.figure(figsize=size)
    fn(fig, spec, p)
    # tight_layout only acts on grid axes; plots placed with fig.add_axes (I(q) above a ratio panel) keep their
    # positions, so skip it for them (it changed nothing there and only warned)
    if any(ax.get_subplotspec() is not None for ax in fig.axes):
        fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def draw_extra(fn, p, path, size):
    fig = plt.figure(figsize=size)
    fn(fig, p)
    fig.savefig(path, bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def draw_sketch(sheet, p, path):
    fig = plt.figure(figsize=(3.6, 2.8))
    sheet.sketch(fig, p)
    fig.savefig(path)
    plt.close(fig)


# ================================================================================= characteristic numbers
def key_numbers(spec, sheet, p):
    """``[(quantity, value, comment)]`` evaluated with the default parameters (numerically, from the port)."""
    kind = sheet.plot.kind
    out = []
    if kind in ("ff", "2d"):
        pv = p.copy()
        for i, v in sheet.plot.params.items():
            pv[i] = v
        if kind == "2d":
            pv[spec.psi_index] = 0.0
        q0 = sheet.plot.q[0] * 1e-3 if kind == "ff" else sheet.plot.qmax * 1e-4
        i0 = float(evaluate(spec, [q0], pv)[0])
        what = "S" if spec.name.startswith("sq_") else "I"
        out.append((f"{what}(q → 0)", i0, f"evaluated at q = {_fmt(q0)}" + (", ψ = 0" if kind == "2d" else "")))
        if spec.volume is not None:
            try:
                v = float(np.asarray(spec.volume(np.array([pv[0]]), pv, 0)).ravel()[0])
                out.append(("V (volume function `_v`)", v, ""))
            except Exception:  # noqa: BLE001, S110 -- informative only
                pass
        if kind == "ff":
            rg2 = _guinier_rg2(spec, pv, q0)
            if rg2 is not None and rg2 > 0:
                out.append(("R_g (Guinier, from I(q) at small q)", math.sqrt(rg2), "R_g² = −3 d ln I / d(q²) at q → 0"))
            elif rg2 is not None:
                out.append(("R_g² (Guinier)", rg2, "negative: I(q) rises at small q (contrast changes sign)"))
            sl = _slope(spec, pv, sheet.plot.q)
            if sl is not None:
                out.append(("high-q slope d ln I / d ln q", sl, "fit over the last decade of the plot"))
    elif kind == "sq":
        lo, hi = sheet.plot.q
        x = np.logspace(math.log10(lo), math.log10(hi), 4000) if sheet.plot.loglog else np.linspace(lo, hi, 4000)
        y = evaluate(spec, x, p)
        if sheet.plot.loglog:
            out.append(("S(q → 0)", float(evaluate(spec, [0.0], p)[0]), "evaluated at q = 0"))
        else:
            out.append(("S(q → 0)", float(evaluate(spec, [x[0] * 1e-4 + 1e-12], p)[0]),
                        "isothermal compressibility" if sheet.pair is not None else ""))
        j = int(np.nanargmax(y))
        if 0 < j < x.size - 1:  # only a maximum inside the plotted range is a peak
            out.append(("main peak position q*", float(x[j]), ""))
            out.append(("main peak height S(q*)", float(y[j]), ""))
        if sheet.plot.loglog:
            k = slice(int(0.55 * x.size), int(0.75 * x.size))
            ym = y[k] - 1.0
            if np.all(ym > 0):
                sl = float(np.polyfit(np.log(x[k]), np.log(ym), 1)[0])
                out.append(("slope d ln(S − 1) / d ln q", sl, f"for q = {_fmt(float(x[k][0]))} … {_fmt(float(x[k][-1]))}"))
        if sheet.pair is not None:
            out.append(("second virial coefficient B₂", second_virial(sheet.pair, p), "−2π ∫ f(r) r² dr"))
            if sheet.pair.contact:
                rc, gc = sheet.pair.contact(p)
                out.append((f"contact value g({_fmt(rc)}+)", gc, "analytic"))
    elif kind in ("gr", "ur"):
        x = np.linspace(sheet.plot.q[0], sheet.plot.q[1], 8000)
        y = evaluate(spec, x, p)
        ok = y < 1e30
        if kind == "gr":
            j = int(np.nanargmax(np.where(ok, y, -np.inf)))
            out.append(("main peak position r*", float(x[j]), ""))
            out.append(("main peak height g(r*)", float(y[j]), ""))
        else:
            j = int(np.argmax(ok))
            out.append((f"contact value U({_fmt(float(x[j]))}+)/k_BT", float(y[j]), "first r outside the core"))
            j = int(np.nanargmin(np.where(ok, y, np.inf)))
            out.append(("minimum U/k_BT", float(y[j]), f"at r = {_fmt(float(x[j]))}"))
        if sheet.pair is not None:
            out.append(("second virial coefficient B₂", second_virial(sheet.pair, p), "−2π ∫ f(r) r² dr"))
    elif kind == "peak":
        # statistics of the normalised shape from the statistics function _v (SASfit selectors 5 ... 10)
        if spec.volume is not None:
            for sel, lab, com in ((5, "mode", "position of the maximum"), (6, "mean", "nan: does not exist"),
                                  (7, "variance", "nan / inf: does not exist"), (8, "median", ""),
                                  (9, "Bowley skewness", "(Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁)"),
                                  (10, "Moors kurtosis", "octile measure, 1.2331 for a Gaussian")):
                try:
                    v = float(np.asarray(spec.volume(np.array([0.5]), p, sel)).ravel()[0])
                except Exception:  # noqa: BLE001, S112 -- informative only
                    continue
                out.append((lab, v, com))
        lo, hi = sheet.plot.q
        x = np.linspace(lo, hi, 20001)
        y = evaluate(spec, x, p)
        out.append(("maximum of f(x) in the plotted range", float(np.nanmax(y)), f"at x = {_fmt(_xm if abs(_xm := float(x[int(np.nanargmax(y))])) > 1e-9 * (hi - lo) else 0.0)}"))
    elif kind == "sd" and spec.volume is not None and (sheet.keywords or [""])[0] == "size distribution":
        # sheets of content/sdists.py: statistics from the statistics function _v (selectors 5 ... 10)
        # integral of f in quantile space: int f dx = int_0^1 f(Q(y)) / p(Q(y)) dy (robust against integrable
        # singularities of p at the ends of the support); N p = PROBABILITY (selector 3), N = N F(Q(1 - 1e-13))
        try:
            m = 4000
            y = (np.arange(m) + 0.5) / m
            xq = np.asarray(spec.volume(y, p, 1), float)
            npx = np.asarray(spec.volume(xq, p, 3), float)
            ntot = float(np.asarray(spec.volume(np.asarray(spec.volume(np.array([1 - 1e-13]), p, 1), float), p, 4)).ravel()[0])
            with np.errstate(all="ignore"):
                r = np.where(npx > 0, evaluate(spec, xq, p) / npx, 0.0)
            ok = np.isfinite(r) & np.isfinite(npx)
            dup = np.diff(xq) == 0  # Q(y) rounded onto an end of the support: no information there
            ok &= ~(np.r_[False, dup] | np.r_[dup, False])
            r = np.interp(y, y[ok], r[ok]) if ok.any() else r  # p overflowing at a singular end: take the neighbour
            out.append(("∫ f(x) dx", float(ntot * np.mean(r)),
                        "numerically (includes the clipping and extra weights)"))
        except Exception:  # noqa: BLE001, S110 -- informative only
            pass
        for sel, lab, com in ((5, "mode", "position of the maximum (unclipped shape)"), (6, "mean", "nan: does not exist"),
                              (7, "variance", "nan / inf: does not exist"), (8, "median", ""),
                              (9, "Bowley skewness", "(Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁)"),
                              (10, "Moors kurtosis", "octile measure, 1.2331 for a Gaussian")):
            try:
                v = float(np.asarray(spec.volume(np.array([0.5]), p, sel)).ravel()[0])
            except Exception:  # noqa: BLE001, S112 -- informative only
                continue
            out.append((lab, v, com))
    elif kind == "sd":
        x = np.linspace(sheet.plot.q[0], sheet.plot.q[1] * 4, 40000)
        f = evaluate(spec, x, p)
        n = np.trapezoid(f, x)
        out.append(("∫ f(x) dx (= N)", float(n), "over the plotted range × 4"))
        if n > 0:
            m1 = np.trapezoid(x * f, x) / n
            m2 = np.trapezoid((x - m1) ** 2 * f, x) / n
            cdf = np.cumsum(f) * (x[1] - x[0]) / n
            out.append(("mean ⟨x⟩", float(m1), ""))
            out.append(("standard deviation", float(math.sqrt(m2)), ""))
            out.append(("median", float(np.interp(0.5, cdf, x)), ""))
            out.append(("mode", float(x[int(np.argmax(f))]), ""))
    return out


def _guinier_rg2(spec, p, q0):
    """R_g² = 3 ln(I(q/2)/I(q)) / (3q²/4), with q reduced until q |R_g| < 0.02 (may be negative)."""
    try:
        q, rg2 = q0 * 10.0, None
        for _ in range(10):
            i1, i2 = evaluate(spec, [q * 0.5, q], p)
            if not (i1 > 0 and i2 > 0):
                return None
            rg2 = 3.0 * math.log(i1 / i2) / (0.75 * q * q)
            if q * math.sqrt(abs(rg2)) < 0.02:
                return rg2
            q = 0.01 / math.sqrt(abs(rg2))
        return rg2
    except Exception:  # noqa: BLE001
        return None


def _slope(spec, p, qrange):
    hi = qrange[1]
    q = np.logspace(math.log10(hi / 10), math.log10(hi), 200)
    y = evaluate(spec, q, p)
    if np.any(y <= 0) or not np.all(np.isfinite(y)):
        return None
    return float(np.polyfit(np.log(q), np.log(y), 1)[0])
