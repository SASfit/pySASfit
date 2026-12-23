"""Schematic drawings of the scattering objects for the plugin sheets (matplotlib, vector output).

Each public function has the signature ``f(fig, p)``: it draws into the empty figure ``fig`` the object described
by the parameter vector ``p`` of the function (dimensions to scale where it helps, labelled with the parameter
names). Sheets combine them with ``functools.partial`` when a family shares one geometry.

Colours: object ``CORE`` (blue), second phase ``SHELL`` (orange), solvent white; ink for dimensions and text.
"""

from __future__ import annotations

import math

import numpy as np
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, Polygon, Rectangle

INK = "#191919"
MUTED = "#666666"
CORE = "#9dc8f7"  # blue 200
CORE_EDGE = "#1757ac"  # blue 600
SHELL = "#f9b48f"  # orange tint
SHELL_EDGE = "#c4561d"
GRID = "#d0d0d0"

_FONT = 10

# 3D views in the pySASfit lab frame (docs/conventions.md): z along the beam, y up, x = y × z. The camera looks
# towards the sample from behind the detector (x to the right, y up, beam towards the viewer), tilted a little
# so that the beam axis is visible.
VIEW_ELEV, VIEW_AZIM = 22, 30


def _ax(fig, xlim, ylim):
    ax = fig.add_axes([0.02, 0.02, 0.96, 0.96])
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")
    return ax


def dim(ax, p0, p1, label, *, offset=(0.0, 0.0), both=True, color=INK, fontsize=_FONT, ha="center", va="center"):
    """Dimension arrow from p0 to p1 with a label at the midpoint (+ offset in data units)."""
    style = "<|-|>" if both else "-|>"
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle=style, mutation_scale=9, lw=1.0, color=color,
                                 shrinkA=0, shrinkB=0))  # fmt: skip
    mx, my = (p0[0] + p1[0]) / 2 + offset[0], (p0[1] + p1[1]) / 2 + offset[1]
    ax.text(mx, my, label, fontsize=fontsize, color=color, ha=ha, va=va,
            bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.85})  # fmt: skip


def ball(ax, c, r, face=CORE, edge=CORE_EDGE, equator=True, lw=1.2, z=1):
    """Shaded circle that reads as a sphere (highlight towards the upper left, dashed equator)."""
    ax.add_patch(Circle(c, r, fc=face, ec=edge, lw=lw, zorder=z))
    for k, a in ((0.55, 0.18), (0.32, 0.22), (0.14, 0.28)):
        ax.add_patch(Circle((c[0] - 0.33 * r, c[1] + 0.33 * r), k * r, fc="white", ec="none", alpha=a,
                            zorder=z + 0.1))  # fmt: skip
    if equator:
        ax.add_patch(Ellipse(c, 2 * r, 0.5 * r, fc="none", ec=edge, lw=0.7, ls=(0, (3, 2)), alpha=0.7,
                             zorder=z + 0.2))  # fmt: skip


def caption(ax, x, y, text, **kw):
    kw.setdefault("fontsize", _FONT - 1)
    kw.setdefault("color", MUTED)
    kw.setdefault("ha", "center")
    ax.text(x, y, text, **kw)


# ============================================================================================ spheres
def sphere(fig, p, *, r_index=0, r_label="R", eta_label=r"$\eta$"):
    """Homogeneous sphere of radius p[r_index]."""
    ax = _ax(fig, (-1.6, 1.6), (-1.25, 1.25))
    ball(ax, (0, 0), 1.0)
    dim(ax, (0, 0), (math.cos(0.5), math.sin(-0.5)), r_label, both=False, offset=(0.05, 0.12))
    ax.plot([0], [0], "o", ms=2.5, color=INK, zorder=5)
    ax.text(-0.35, 0.35, eta_label, fontsize=_FONT + 2, color=CORE_EDGE, ha="center", va="center", zorder=5)
    caption(ax, 0, -1.2, "solvent: contrast reference")
    return ax


def core_shell(fig, p, *, r_out, r_in, out_label, in_label, core_text, shell_text):
    """Concentric core (radius r_in) and shell (outer radius r_out), cut open to show the core."""
    s = 1.0 / max(r_out, r_in, 1e-30)
    ro, ri = r_out * s, r_in * s
    ax = _ax(fig, (-1.75, 1.75), (-1.3, 1.25))
    ax.add_patch(Circle((0, 0), ro, fc=SHELL, ec=SHELL_EDGE, lw=1.2))
    ax.add_patch(Circle((0, 0), ri, fc=CORE, ec=CORE_EDGE, lw=1.2))
    for k, a in ((0.5, 0.15), (0.25, 0.2)):
        ax.add_patch(Circle((-0.35 * ro, 0.35 * ro), k * ro, fc="white", ec="none", alpha=a))
    ax.plot([0], [0], "o", ms=2.5, color=INK, zorder=5)
    dim(ax, (0, 0), (ro * math.cos(-0.35), ro * math.sin(-0.35)), out_label, both=False, offset=(0.15, 0.18))
    dim(ax, (0, 0), (ri * math.cos(2.4), ri * math.sin(2.4)), in_label, both=False, offset=(0.02, 0.14))
    ax.text(0.0, -0.25 * ri, core_text, fontsize=_FONT, color=CORE_EDGE, ha="center", va="center")
    ax.text(0.0, (ri + ro) / 2, shell_text, fontsize=_FONT, color=SHELL_EDGE, ha="center", va="center")
    return ax


def ensemble(fig, radii, *, label="radius x", note=""):
    """Particles of different sizes (radii drawn from a size distribution), smallest to largest."""
    radii = np.asarray(radii, float)
    s = 0.42 / radii.max()
    r = radii * s
    x = np.cumsum(np.r_[0, r[:-1] + r[1:] + 0.08])
    x -= (x[0] + x[-1]) / 2
    ax = _ax(fig, (x[0] - r[0] - 0.2, x[-1] + r[-1] + 0.2), (-0.9, 0.8))
    for xi, ri in zip(x, r):
        ball(ax, (xi, 0.0), ri, equator=False, lw=0.9)
    i = int(np.argmax(r))
    dim(ax, (x[i], 0), (x[i], r[i]), label, both=False, offset=(-0.12, 0.0))
    if note:
        caption(ax, 0.0, -0.75, note)
    return ax


def hs_liquid(fig, p, *, r_index=0, phi_index=1, seed=3):
    """Hard spheres at volume fraction phi (2D cut of a random packing, to scale), one with its contact
    distance 2R."""
    phi = float(p[phi_index])
    box = 10.0  # in units of R
    rng = np.random.default_rng(seed)
    target = round(min(max(phi, 0.02), 0.5) * box * box / math.pi * 1.25)
    pts = [np.array([box / 2, box / 2])]
    tries = 0
    while len(pts) < target and tries < 20000:
        c = rng.uniform(1.0, box - 1.0, 2)
        if all(np.hypot(*(c - q)) >= 2.0 for q in pts):
            pts.append(c)
        tries += 1
    ax = _ax(fig, (-0.3, box + 0.3), (-0.9, box + 0.3))
    ax.add_patch(Rectangle((0, 0), box, box, fc="none", ec=GRID, lw=0.8))
    for c in pts:
        ball(ax, c, 1.0, equator=False, lw=0.8)
    c0 = pts[0]
    ax.add_patch(Circle(c0, 2.0, fc="none", ec=SHELL_EDGE, lw=1.0, ls=(0, (4, 2)), zorder=4))
    dim(ax, tuple(c0), (c0[0] + 1.0, c0[1]), "R", both=False, offset=(0.0, 0.35))
    dim(ax, tuple(c0), (c0[0] - 2.0 * math.cos(0.8), c0[1] - 2.0 * math.sin(0.8)), "2R", both=False,
        offset=(-0.45, 0.1), color=SHELL_EDGE)  # fmt: skip
    caption(ax, box / 2, -0.75, f"η = {phi:g}; centres stay ≥ 2R apart")
    return ax


def halo_liquid(fig, p, *, core, phi, halos, labels=None, note="", seed=3):
    """Liquid of hard cores with interaction shells (2D cut, to scale).

    core:
        callable(p) -> hard-core radius R (the sketch unit).
    phi:
        callable(p) -> volume fraction of the cores (number of drawn particles).
    halos:
        callable(p) -> [(radius, kind)] around every particle, kind ``"hard"`` (hard shell: centres stay 2·radius
        apart), ``"well"`` (attractive range, blue dashed), ``"shoulder"`` (repulsive range, orange dashed) or
        ``"sticky"`` (thin adhesive skin).
    labels:
        callable(p) -> [(radius, text)] dimension arrows drawn on the central particle.
    """
    R = float(core(p))
    hl = [(float(r) / R, k) for r, k in halos(p)]
    hard = max([r for r, k in hl if k == "hard"] + [1.0])
    reach = max([r for r, _ in hl] + [1.0])
    box = max(10.0, 2.0 * reach * 3.2)
    rng = np.random.default_rng(seed)
    target = round(min(max(float(phi(p)), 0.05), 0.5) * box * box / math.pi * 1.15)
    pts = [np.array([box / 2, box / 2])]
    tries = 0
    while len(pts) < target and tries < 30000:
        c = rng.uniform(hard, box - hard, 2)
        if all(np.hypot(*(c - q)) >= 2.0 * hard for q in pts):
            pts.append(c)
        tries += 1
    ax = _ax(fig, (-0.03 * box, 1.03 * box), (-0.1 * box, 1.03 * box))
    frame = Rectangle((0, 0), box, box, fc="none", ec=GRID, lw=0.8)
    ax.add_patch(frame)
    style = {"hard": ({"fc": SHELL, "ec": SHELL_EDGE, "lw": 0.6, "alpha": 0.55}),
             "well": ({"fc": "#dbeafd", "ec": CORE_EDGE, "lw": 0.6, "ls": (0, (3, 2)), "alpha": 0.6}),
             "shoulder": ({"fc": "#fde6d8", "ec": SHELL_EDGE, "lw": 0.6, "ls": (0, (3, 2)), "alpha": 0.6}),
             "sticky": ({"fc": "none", "ec": "#2b8a3e", "lw": 1.6})}  # fmt: skip
    n0 = len(ax.patches)
    for c in pts:
        for r, k in sorted(hl, key=lambda t: -t[0]):
            ax.add_patch(Circle(c, r, zorder=0.5, **style[k]))
    for c in pts:
        ball(ax, c, 1.0, equator=False, lw=0.8)
    for c in pts:
        for r, k in hl:
            if k == "sticky":
                ax.add_patch(Circle(c, r, fc="none", ec="#2b8a3e", lw=1.6, zorder=2))
    for patch in ax.patches[n0:]:
        patch.set_clip_path(frame)
    c0 = pts[0]
    # dimension arrows on the central particle: the first towards the lower right, the next towards the upper
    # left, labels just beyond the arrow tips
    for i, (r, text) in enumerate(labels(p) if labels else []):
        a = (-0.6, 2.35, 1.0, 3.9)[i % 4]
        rr = float(r) / R
        tip = (c0[0] + rr * math.cos(a), c0[1] + rr * math.sin(a))
        ax.add_patch(FancyArrowPatch(tuple(c0), tip, arrowstyle="-|>", mutation_scale=9, lw=1.0, color=INK,
                                     shrinkA=0, shrinkB=0, zorder=5))  # fmt: skip
        ax.text(tip[0] + 0.45 * math.cos(a), tip[1] + 0.45 * math.sin(a), text, fontsize=_FONT - 1, color=INK,
                ha="left" if math.cos(a) > 0.2 else "right" if math.cos(a) < -0.2 else "center", va="center",
                zorder=6, bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.85})  # fmt: skip
    caption(ax, box / 2, -0.07 * box, note or f"η = {float(phi(p)):g}")
    return ax


# ========================================================================================== aggregates
def _grow_aggregate(n, df, seed):
    """2D projection of an off-lattice cluster of n unit-radius particles grown by sequential attachment; the
    parent is drawn with a weight that favours outer particles more for small df (a picture, not a simulation)."""
    rng = np.random.default_rng(seed)
    pts = [np.zeros(2)]
    tries = 0
    while len(pts) < n and tries < 40000:
        tries += 1
        P = np.array(pts)
        rc = np.hypot(*(P - P.mean(axis=0)).T)
        w = np.exp((rc / (rc.max() + 1e-9)) * (3.0 - df) * 3.0)
        j = rng.choice(len(pts), p=w / w.sum())
        a = rng.uniform(0, 2 * math.pi)
        c = P[j] + 2.0 * np.array([math.cos(a), math.sin(a)])
        if np.all(np.hypot(*(P - c).T) >= 1.999):
            pts.append(c)
    P = np.array(pts)
    return P - P.mean(axis=0)


def aggregate(fig, p, *, r0, xi, df, n=None, contact_ring=False, labels=("r0", "ξ"), note="", seed=5):
    """Fractal aggregate of particles of radius r0 (2D picture) with the cut-off length xi drawn as a dashed circle.

    r0, xi, df, n:
        callables(p) -> monomer radius, cut-off length, fractal dimension and (optional) number of particles; without
        n, n = (xi/r0)^df capped to 160.
    contact_ring:
        mark the nearest-neighbour shell 2 r0 around the central particle.
    """
    R, X, D = float(r0(p)), float(xi(p)), float(df(p))
    N = int(n(p)) if n else int((X / R) ** D)
    N = max(2, min(N, 160))
    P = _grow_aggregate(N, D, seed)
    ext = max(np.abs(P).max() + 1.0, X / R)
    ax = _ax(fig, (-1.1 * ext, 1.1 * ext), (-1.25 * ext, 1.1 * ext))
    for c in P:
        ball(ax, tuple(c), 1.0, equator=False, lw=0.6)
    if X / R < 4 * ext:
        ax.add_patch(Circle((0, 0), X / R, fc="none", ec=SHELL_EDGE, lw=1.0, ls=(0, (4, 3))))
    i = int(np.argmin(np.hypot(*P.T)))
    c0 = P[i]
    if contact_ring:
        ax.add_patch(Circle(tuple(c0), 2.0, fc="none", ec="#2b8a3e", lw=1.4, ls=(0, (2, 2)), zorder=4))
    dim(ax, tuple(c0), (c0[0] + 1.0, c0[1]), labels[0], both=False, offset=(0.0, 0.9), fontsize=_FONT - 1)
    if X / R < 4 * ext:
        a = 0.75
        dim(ax, (0, 0), (X / R * math.cos(a), X / R * math.sin(a)), labels[1], both=False, offset=(0.4, 0.4),
            color=SHELL_EDGE)  # fmt: skip
    caption(ax, 0, -1.18 * ext, note or f"{N} particles drawn, D = {D:g}")
    return ax


def random_chain(fig, p, *, step, n, spread=None, note="", seed=4):
    """Random flight of n points with step length step(p) (2D projection of a 3D walk); spread(p): step-length
    spread drawn as a band around one bond."""
    rng = np.random.default_rng(seed)
    N = max(2, min(int(round(float(n(p)))), 60))
    v = rng.normal(size=(N - 1, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    P = np.vstack([np.zeros(3), np.cumsum(v, axis=0)])[:, :2]
    P -= P.mean(axis=0)
    ext = np.abs(P).max() + 0.6
    ax = _ax(fig, (-1.1 * ext, 1.1 * ext), (-1.3 * ext, 1.1 * ext))
    ax.plot(P[:, 0], P[:, 1], color=MUTED, lw=0.8, zorder=1)
    for c in P:
        ax.add_patch(Circle(tuple(c), 0.16, fc=CORE, ec=CORE_EDGE, lw=0.8, zorder=2))
    d = P[1] - P[0]
    dim(ax, tuple(P[0]), tuple(P[1]), "D", offset=(-0.25 * d[1], 0.25 * d[0]), fontsize=_FONT - 1)
    if spread is not None:
        s = float(spread(p)) / float(step(p))
        ax.add_patch(Circle(tuple(P[0]), 1.0 + s, fc="none", ec=SHELL_EDGE, lw=0.8, ls=(0, (3, 2))))
        ax.add_patch(Circle(tuple(P[0]), max(1.0 - s, 0.05), fc="none", ec=SHELL_EDGE, lw=0.8, ls=(0, (3, 2))))
    caption(ax, 0, -1.22 * ext, note or f"n = {N} points (2D projection)")
    return ax


def _walk(n, rng, swollen):
    """3D walk of n unit steps; swollen: steps that come closer than 0.9 to an earlier (non-neighbour) point are
    redrawn (a crude self-avoiding walk, more extended than the random walk)."""
    P = [np.zeros(3)]
    for _ in range(n):
        for _try in range(200):
            v = rng.normal(size=3)
            v /= np.linalg.norm(v)
            x = P[-1] + v
            if not swollen or len(P) < 3 or np.min(np.linalg.norm(np.array(P[:-2]) - x, axis=1)) > 0.9:
                break
        P.append(x)
    return np.array(P)


def polymer_coil(fig, p, *, swollen=False, lengths=None, note="", seed=11):
    """Projection of a flexible chain (random walk, or with excluded volume) with its radius of gyration drawn as a
    dashed circle about the centre of mass. lengths: several chains of these numbers of steps (polydispersity)."""
    rng = np.random.default_rng(seed)
    lengths = lengths or [160]
    chains = [_walk(n, rng, swollen) for n in lengths]
    offs, x0 = [], 0.0
    for c in chains:
        c -= c.mean(axis=0)
        w = np.abs(c[:, 0]).max()
        offs.append(x0 + w)
        x0 += 2 * w + 1.5
    span = x0 - 1.5
    ext = max(np.abs(c[:, 1]).max() for c in chains) + 1.0
    half = max(span / 2, ext) + 0.5
    ax = _ax(fig, (-half, half), (-1.25 * half, half))
    for c, ox, col in zip(chains, offs, (CORE_EDGE, SHELL_EDGE, MUTED)):
        xs, ys = c[:, 0] + ox - span / 2, c[:, 1]
        ax.plot(xs, ys, color=col, lw=1.0, solid_joinstyle="round", zorder=2)
        ax.add_patch(Circle((xs[0], ys[0]), 0.35, fc=col, ec="none", zorder=3))
        rg = math.sqrt(np.mean(np.sum(c**2, axis=1)))
        cx = ox - span / 2
        ax.add_patch(Circle((cx, 0.0), rg, fc="none", ec=INK, lw=0.8, ls=(0, (3, 2)), zorder=1))
        if len(chains) == 1:
            dim(ax, (cx, 0.0), (cx + rg * 0.94, -rg * 0.34), "$R_g$", both=False, offset=(0.0, 0.9))
    caption(ax, 0, -1.18 * half, note)
    return ax


def polymer_star(fig, p, *, f, kind="coil", note="", blobs=None, seed=5):
    """Star of f arms joined at the centre: kind "coil" (random walks), "swollen" (self-avoiding), "rod" or "worm"
    (persistent walk). blobs: draw circles of this size (relative to the arm extension) along one arm (Daoud-Cotton
    / Dozier blob picture). Dashed circle: radius of gyration of the drawn star."""
    rng = np.random.default_rng(seed)
    f = max(1, min(int(round(float(f))), 12))
    arms = []
    for k in range(f):
        phi = 2 * math.pi * (k + 0.3 * rng.random()) / f
        d0 = np.array([math.cos(phi), math.sin(phi), 0.3 * rng.normal()])
        d0 /= np.linalg.norm(d0)
        if kind == "rod":
            a = np.outer(np.linspace(0, 20, 41), d0)
        elif kind == "worm":
            t, pts = d0.copy(), [np.zeros(3)]
            for _ in range(60):
                t = t + 0.28 * rng.normal(size=3)
                t /= np.linalg.norm(t)
                pts.append(pts[-1] + 0.5 * t)
            a = np.array(pts)
        else:
            a = _walk(70, rng, kind == "swollen")
            a = a + np.outer(np.arange(len(a)), d0) * 0.12  # arms point away from the centre
        arms.append(a)
    allp = np.vstack(arms)
    com = allp.mean(axis=0)
    rg = math.sqrt(np.mean(np.sum((allp - com) ** 2, axis=1)))
    ext = np.abs(allp[:, :2]).max() + 1.0
    ax = _ax(fig, (-ext, ext), (-1.2 * ext, ext))
    for k, a in enumerate(arms):
        ax.plot(a[:, 0], a[:, 1], color=CORE_EDGE if k else SHELL_EDGE, lw=1.0 if kind != "rod" else 1.8,
                solid_joinstyle="round", zorder=2)
    ax.add_patch(Circle((0, 0), 0.06 * ext, fc=INK, ec="none", zorder=4))
    ax.add_patch(Circle((com[0], com[1]), rg, fc="none", ec=INK, lw=0.8, ls=(0, (3, 2)), zorder=1))
    if blobs:
        a = arms[0]
        r = np.linalg.norm(a[:, :2], axis=1)
        for frac in (0.25, 0.5, 0.75):
            j = int(np.argmin(np.abs(r - frac * r.max())))
            ax.add_patch(Circle(tuple(a[j, :2]), blobs * frac * r.max() * 0.6, fc=SHELL, ec=SHELL_EDGE, lw=0.6,
                                alpha=0.35, zorder=1))
    caption(ax, 0, -1.13 * ext, note or f"f = {f} arms; dashed: R_g")
    return ax


def _loop(n, rng, swollen=False):
    """Closed walk of n unit steps (random-walk bridge; swollen: from a self-avoiding walk), centred."""
    w = _walk(n, rng, swollen)
    w = w - np.outer(np.linspace(0.0, 1.0, len(w)), w[-1] - w[0])  # close it
    return w - w.mean(axis=0)


def _petal(rng, a, b, n=160, wiggle=0.12):
    """Closed wiggly loop from (0, 0) to (2a, 0) and back (ellipse with random Fourier noise)."""
    t = np.linspace(0, 2 * math.pi, n)
    r = 1 + sum(wiggle / k * rng.normal() * np.sin(k * t + rng.random() * 6.3) for k in range(2, 9))
    return np.c_[a * (1 - np.cos(t)) * r, b * np.sin(t) * r]


def polymer_rings(fig, p, *, m=1, kind="single", swollen=False, note="", seed=8):
    """Ring polymer(s): kind "single" (random-walk ring, dashed: R_g), "daisy" (m loops joined at one point) or
    "twisted" (m loops in a row, joined at opposite points). Loops of daisy and twisted rings are drawn schematically."""
    rng = np.random.default_rng(seed)
    m = max(1, min(int(round(float(m))), 8))
    if kind == "single":
        r = _loop(120, rng, swollen)[:, :2]
        ext = np.abs(r).max() + 1.0
        ax = _ax(fig, (-ext, ext), (-1.2 * ext, ext))
        ax.plot(np.append(r[:, 0], r[0, 0]), np.append(r[:, 1], r[0, 1]), color=CORE_EDGE, lw=1.0, zorder=2)
        rg = math.sqrt(np.mean(np.sum(r**2, axis=1)) * 1.5)  # 3D R_g of the projected walk
        ax.add_patch(Circle((0, 0), rg, fc="none", ec=INK, lw=0.8, ls=(0, (3, 2)), zorder=1))
        caption(ax, 0, -1.13 * ext, note)
        return ax
    loops = []
    if kind == "daisy":
        for k in range(m):
            phi = 2 * math.pi * k / m + 0.2
            pt = _petal(rng, 1.0, 0.45)
            c, s = math.cos(phi), math.sin(phi)
            loops.append(pt @ np.array([[c, s], [-s, c]]))
        ext = 2.4
        joints = [(0.0, 0.0)]
    else:
        x0 = -m * 1.0
        joints = []
        for k in range(m):
            pt = _petal(rng, 1.0, 0.5 + 0.15 * rng.random())
            if k % 2:
                pt[:, 1] *= -1
            loops.append(pt + np.array([x0, 0.0]))
            joints.append((x0, 0.0))
            x0 += 2.0
        joints.append((x0, 0.0))
        ext = m * 1.0 + 0.5
    ax = _ax(fig, (-ext, ext), (-1.2 * ext, ext))
    cols = (CORE_EDGE, SHELL_EDGE, MUTED)
    for k, lp in enumerate(loops):
        ax.plot(lp[:, 0], lp[:, 1], color=cols[k % 3], lw=1.2, zorder=2)
    for jx, jy in (joints if kind == "daisy" else joints[1:-1]):
        ax.add_patch(Circle((jx, jy), 0.04 * ext, fc=INK, ec="none", zorder=4))
    caption(ax, 0, -1.13 * ext, note)
    return ax


def worm_chain(fig, p, *, kind="worm", lb_index=0, l_index=1, note="", seed=3):
    """Semiflexible chain of contour length L = p[l_index] with Kuhn length lb = p[lb_index] (persistent walk,
    kind "worm") or a freely jointed chain of rods of length lb (kind "rods"); the bar shows lb."""
    rng = np.random.default_rng(seed)
    lb, L = float(p[lb_index]), float(p[l_index])
    nk = max(1.0, min(L / lb, 25.0))  # number of Kuhn lengths drawn
    if kind == "rods":
        n = int(round(nk))
        v = rng.normal(size=(n, 3))
        v /= np.linalg.norm(v, axis=1)[:, None]
        P = np.vstack([np.zeros(3), np.cumsum(v, axis=0)])
    else:
        steps = int(40 * nk)
        ds = nk / steps
        t, pts = np.array([1.0, 0.0, 0.0]), [np.zeros(3)]
        for _ in range(steps):
            t = t + math.sqrt(2 * ds) * rng.normal(size=3)  # <cos> = exp(-ds/lp), lp = lb/2 = 1/2 in these units
            t /= np.linalg.norm(t)
            pts.append(pts[-1] + ds * t)
        P = np.array(pts)
    P = P[:, :2] - P[:, :2].mean(axis=0)
    ext = np.abs(P).max() + 0.6
    ax = _ax(fig, (-ext, ext), (-1.25 * ext, ext))
    ax.plot(P[:, 0], P[:, 1], color=CORE_EDGE, lw=1.6 if kind == "rods" else 1.2, solid_joinstyle="round", zorder=2)
    if kind == "rods":
        ax.plot(P[:, 0], P[:, 1], "o", ms=3.5, color=SHELL_EDGE, zorder=3)
    x0, y0 = -ext + 0.2, -1.02 * ext
    dim(ax, (x0, y0), (x0 + 1.0, y0), "$l_b$", offset=(0.0, 0.18 * ext / 3), both=True)
    caption(ax, 0.25 * ext, -1.17 * ext, note or f"L/l_b = {L / lb:.3g} (2D projection)")
    return ax


# ===================================================================================== lamellar stacks
def lamellar_stack(fig, p, *, kind, n_index=0, d_index=1, x_index=2, distributed=False, seed=7):
    """Side view of a stack of N layers (spacing d) with the disorder of the lamellar structure factors:
    kind = "perfect" (equidistant), "thermal" (layers displaced about the lattice sites, Debye-Waller),
    "para" (independent neighbour distances, Hosemann paracrystal) or "caille" (undulating membranes).
    Lattice sites are drawn as thin grey lines; distributed=True adds stacks of other sizes."""
    rng = np.random.default_rng(seed)
    N = max(2, min(int(math.floor(abs(float(p[n_index])))), 12))
    d = 1.0
    x = float(p[x_index]) / max(float(p[d_index]), 1e-9) if kind != "perfect" else 0.0
    if kind in ("thermal", "para"):
        x = min(max(4.0 * abs(x), 0.12), 0.3)  # disorder exaggerated to be visible
    width, thick = 6.0, 0.28
    if kind == "thermal":
        u = rng.normal(0.0, x / math.sqrt(2.0), N)
        ys = np.arange(N) * d + u
    elif kind == "para":
        gaps = d + rng.normal(0.0, x, N - 1)
        ys = np.concatenate([[0.0], np.cumsum(gaps)])
    else:
        ys = np.arange(N) * d
    top = ys.max() + 0.8
    ax = _ax(fig, (-1.6, width + (3.2 if distributed else 1.4)), (-1.1, max(top, N * d) + 0.3))
    for k in range(N):
        ax.plot([-0.2, width + 0.2], [k * d, k * d], color=GRID, lw=0.7, zorder=0)
    xs = np.linspace(0.0, width, 200)
    for k, y in enumerate(ys):
        if kind == "caille":
            amp = 0.25 + 0.6 * min(x / 0.3, 1.0) * math.sqrt((k + 1) / N)
            ph = rng.uniform(0, 2 * math.pi)
            yy = y + amp * np.sin(2 * math.pi * xs / width * 1.5 + ph) * 0.5
        else:
            yy = np.full_like(xs, y)
        ax.fill_between(xs, yy - thick / 2, yy + thick / 2, color=CORE, ec=CORE_EDGE, lw=0.9, zorder=2)
    dim(ax, (-0.7, 0.0), (-0.7, d), "d", fontsize=_FONT - 1)
    if distributed:
        for j, m in enumerate((max(2, N - 3), N + 2)):
            x0 = width + 1.2 + j * 1.0
            for k in range(min(m, 14)):
                ax.plot([x0, x0 + 0.7], [k * d * 0.6, k * d * 0.6], color=CORE_EDGE, lw=2.0)
    labels = {"perfect": "equidistant layers", "thermal": "displaced about lattice sites (exaggerated)",
              "para": "random neighbour distances (exaggerated)", "caille": "undulating membranes"}
    caption(ax, (width + (1.6 if distributed else 0.0)) / 2, -0.95,
            f"N = {N}; " + ("stack sizes distributed" if distributed else labels[kind]))
    return ax


# ===================================================================================== lattices (unit cells)
def _proj(v):
    """Oblique parallel projection of a 3D point (x right, z up, y into the page at 30 deg)."""
    x, y, z = v
    return np.array([x + 0.45 * y * math.cos(math.radians(30)), z + 0.45 * y * math.sin(math.radians(30))])


def lattice_cell(fig, p, *, kind, a_index=0, b_index=1, c_index=2, note=""):
    """Conventional unit cell of the lattices of ordered_particle_systems with its particles (3D: oblique
    projection; 2D: a patch of the rod lattice seen along the rods; 1D: the lamellar stack)."""
    a = float(p[a_index])
    if kind in ("sc", "bcc", "fcc", "bct", "hcp"):
        c = float(p[c_index]) if kind == "bct" else (math.sqrt(8.0 / 3.0) * a if kind == "hcp" else a)
        if kind == "hcp":
            A, B, C = np.array([a, 0, 0]), np.array([-0.5 * a, math.sqrt(3) / 2 * a, 0]), np.array([0, 0, c])
            basis = [(0, 0, 0), (1 / 3, 2 / 3, 0.5)]
        else:
            A, B, C = np.array([a, 0, 0]), np.array([0, a, 0]), np.array([0, 0, c])
            basis = {"sc": [(0, 0, 0)], "bcc": [(0, 0, 0), (0.5, 0.5, 0.5)], "bct": [(0, 0, 0), (0.5, 0.5, 0.5)],
                     "fcc": [(0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]}[kind]  # fmt: skip
        idx = [(i, j, k) for i in (0, 1) for j in (0, 1) for k in (0, 1)]
        corners = [i * A + j * B + k * C for i, j, k in idx]
        P = np.array([_proj(v) for v in corners])
        lo, hi = P.min(0), P.max(0)
        pad = 0.18 * max(hi - lo)
        ax = _ax(fig, (lo[0] - pad, hi[0] + pad), (lo[1] - 1.6 * pad, hi[1] + pad))
        for m, u in enumerate(idx):
            for n_, v in enumerate(idx):
                if n_ > m and sum(abs(x - y) for x, y in zip(u, v)) == 1:
                    ax.plot([P[m][0], P[n_][0]], [P[m][1], P[n_][1]], color=MUTED, lw=0.9, zorder=1)
        pts = []
        for f in basis:
            for s in np.array(np.meshgrid([0, 1], [0, 1], [0, 1])).reshape(3, -1).T:
                fr = np.array(f) + s
                if np.all(fr <= 1 + 1e-9):
                    pts.append(fr[0] * A + fr[1] * B + fr[2] * C)
        pts = sorted({tuple(np.round(v, 9)) for v in pts}, key=lambda v: -v[1])     # back to front
        r = 0.11 * a
        for v in pts:
            ball(ax, tuple(_proj(np.array(v))), r, equator=False, lw=0.8, z=3)
        dim(ax, tuple(_proj(np.zeros(3)) - [0, 1.0 * pad]), tuple(_proj(A) - [0, 1.0 * pad]), "a", fontsize=_FONT - 1)
        if kind in ("bct", "hcp"):
            dim(ax, tuple(_proj(A) + [0.6 * pad, 0]), tuple(_proj(A + C) + [0.6 * pad, 0]), "c", fontsize=_FONT - 1)
        caption(ax, 0.5 * (lo[0] + hi[0]), lo[1] - 1.5 * pad, note or f"{kind.upper()} unit cell")
        return ax
    if kind in ("hex", "sq", "crec"):
        b = float(p[b_index]) if kind == "crec" else a
        if kind == "hex":
            A, B = np.array([a, 0.0]), np.array([0.5 * a, math.sqrt(3) / 2 * a])
            basis = [(0, 0)]
        else:
            A, B = np.array([a, 0.0]), np.array([0.0, b])
            basis = [(0, 0)] if kind == "sq" else [(0, 0), (0.5, 0.5)]
        pts = [i * A + j * B + f[0] * A + f[1] * B for i in range(-1, 3) for j in range(-1, 3) for f in basis]
        ext = 2.4 * max(a, b)
        ax = _ax(fig, (-0.3 * ext, 1.0 * ext), (-0.55 * ext, 0.95 * ext))
        r = 0.16 * min(a, b)
        for c0 in pts:
            if -0.25 * ext < c0[0] < 0.95 * ext and -0.2 * ext < c0[1] < 0.9 * ext:
                ball(ax, tuple(c0), r, equator=False, lw=0.8)
        cell = np.array([[0, 0], A, A + B, B, [0, 0]])
        ax.plot(cell[:, 0], cell[:, 1], color=SHELL_EDGE, lw=1.2, zorder=4)
        dim(ax, (0, -0.33 * ext), tuple(A + [0, -0.33 * ext]), "a", fontsize=_FONT - 1)
        if kind == "crec":
            dim(ax, (-0.18 * ext, 0), (-0.18 * ext, b), "b", fontsize=_FONT - 1)
        caption(ax, 0.35 * ext, -0.5 * ext, note or "rods seen along their axes; cell outlined")
        return ax
    # lamellae
    ax = _ax(fig, (-1.6, 7.2), (-1.0, 4.6))
    for k in range(4):
        y = 1.1 * k
        ax.add_patch(Rectangle((0, y), 6.0, 0.35, fc=CORE, ec=CORE_EDGE, lw=0.9))
    dim(ax, (-0.6, 0.175), (-0.6, 1.275), "a", fontsize=_FONT - 1)
    caption(ax, 3.0, -0.8, note or "lamellar stack, period a")
    return ax


# ========================================================================================== cylinders
def cylinder(fig, p, *, r_index=0, l_index=2, r_label="R", l_label="L"):
    """Cylinder side view with perspective end caps; to scale for the given R and L."""
    R, L = float(p[r_index]), float(p[l_index])
    s = 2.6 / max(L, 2 * R * 1.2)
    r, h = R * s, L * s
    e = 0.35 * r  # half minor axis of the end ellipses
    ax = _ax(fig, (-h / 2 - r * 0.6 - 0.4, h / 2 + 0.7), (-r - 0.75, r + 0.45))
    ax.add_patch(Rectangle((-h / 2, -r), h, 2 * r, fc=CORE, ec="none"))
    ax.plot([-h / 2, h / 2], [r, r], color=CORE_EDGE, lw=1.2)
    ax.plot([-h / 2, h / 2], [-r, -r], color=CORE_EDGE, lw=1.2)
    ax.add_patch(Ellipse((h / 2, 0), 2 * e, 2 * r, fc="#b6d5f8", ec=CORE_EDGE, lw=1.2))
    t = np.linspace(math.pi / 2, 3 * math.pi / 2, 60)
    ax.plot(-h / 2 + e * np.cos(t), r * np.sin(t), color=CORE_EDGE, lw=1.2)
    t = np.linspace(-math.pi / 2, math.pi / 2, 60)
    ax.plot(-h / 2 + e * np.cos(t), r * np.sin(t), color=CORE_EDGE, lw=0.7, ls=(0, (3, 2)))
    ax.plot([-h / 2 - e - 0.25, h / 2 + e + 0.25], [0, 0], color=MUTED, lw=0.7, ls=(0, (6, 2, 1, 2)))
    dim(ax, (-h / 2, -r - 0.35), (h / 2, -r - 0.35), l_label, offset=(0, 0))
    dim(ax, (h / 2, 0), (h / 2, r), r_label, both=False, offset=(0.28, 0.0))
    ax.text(0, 0.45 * r, r"$\eta$", fontsize=_FONT + 2, color=CORE_EDGE, ha="center", va="center")
    return ax


# ================================================================================ oriented objects (3D)
def opo_cylinder(fig, p, *, title=""):
    """Oriented cylinder of the oriented_primitive_objects plugin in the lab frame (beam along z, detector in the
    x-y plane). Radii a, b = mu a along e_a, e_b, half length c = nu a along e_c, rotated by
    T = R_z(alpha) R_y(beta) R_x(gamma)."""
    from pysasfit.studio.ports.opo import rotation

    p = np.asarray(p, float)
    a = p[0]
    s = np.array([a, a * p[4], a * p[8]])
    e = np.array([p[1:4], p[5:8], p[9:12]], float)
    e /= np.linalg.norm(e, axis=1)[:, None]
    T = rotation(*np.radians(p[14:17]))
    axes = (e @ T.T) * s[:, None]  # rows: lab vectors of the three semi-axes
    k = 1.0 / max(np.abs(axes).sum(axis=0).max(), 1e-30)
    axes = axes * k

    ax = fig.add_axes([-0.08, -0.08, 1.16, 1.16], projection="3d")
    ax.set_proj_type("ortho")
    ax.computed_zorder = False
    ax.view_init(elev=VIEW_ELEV, azim=VIEW_AZIM, vertical_axis="y")
    _ellcyl(ax, axes)
    L = 1.3
    for vec, lab in (((L, 0, 0), "x"), ((0, L, 0), "y"), ((0, 0, L), "z, beam")):
        ax.quiver(0, 0, 0, *vec, color=INK, lw=0.8, arrow_length_ratio=0.07, zorder=0.5)
        ax.text(*(np.array(vec) * 1.1), lab, color=INK, fontsize=_FONT - 1, ha="center", va="center")
    d = 1.0
    det = np.array([[-d, -d], [d, -d], [d, d], [-d, d], [-d, -d]])
    ax.plot(det[:, 0], det[:, 1], np.full(5, L), color=MUTED, lw=0.7, ls=(0, (3, 2)))
    ax.text(d, -d * 1.15, L, "detector plane", color=MUTED, fontsize=_FONT - 2, ha="center")
    for setter in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
        setter(-1.25, 1.25)
    ax.set_box_aspect((1, 1, 1))
    ax.set_axis_off()
    if title:
        fig.text(0.5, 0.95, title, ha="center", fontsize=_FONT, color=INK)
    return ax


def camera_direction(elev=None, azim=None):
    """Unit vector from the origin towards the camera of the 3D views (matplotlib, vertical axis y)."""
    el = math.radians(VIEW_ELEV if elev is None else elev)
    az = math.radians(VIEW_AZIM if azim is None else azim)
    return np.array([math.sin(az) * math.cos(el), math.sin(el), math.cos(az) * math.cos(el)])


_LIGHT = np.array([-0.45, 0.75, 0.5]) / np.linalg.norm([-0.45, 0.75, 0.5])  # upper left, towards the viewer


def _shade(rgb, normals):
    """Lambert shading of the base colour ``rgb`` for the unit ``normals`` (rows)."""
    lam = np.clip(normals @ _LIGHT, 0.0, 1.0)
    k = (0.42 + 0.58 * lam)[:, None]
    return np.clip(np.asarray(rgb)[None, :] * k + (1 - k) * 0.12, 0, 1)


def _ellcyl(ax, axes, *, labels=True, n=72):
    """Opaque, shaded cylinder with semi-axis vectors ``axes`` (rows a, b, c in lab coordinates).

    Depth cues: the faces are opaque and lit from the upper left (surfaces turned away from the light are darker),
    hidden surfaces are not visible, the outline (silhouette lines and the visible end cap) is drawn solid and the
    hidden end-cap edge dashed."""
    from matplotlib.colors import to_rgb
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    axes = np.asarray(axes, float)
    inv_t = np.linalg.inv(axes).T  # normals: n_world ∝ n_unit @ inv(axes).T
    cam = camera_direction()
    th = np.linspace(0, 2 * math.pi, n + 1)
    ring = np.stack([np.cos(th), np.sin(th)], axis=-1)
    polys, normals = [], []
    for i in range(n):
        q = np.array([[*ring[i], -1], [*ring[i + 1], -1], [*ring[i + 1], 1], [*ring[i], 1]]) @ axes
        tm = 0.5 * (th[i] + th[i + 1])
        nn = np.array([math.cos(tm), math.sin(tm), 0.0]) @ inv_t
        polys.append(q)
        normals.append(nn / np.linalg.norm(nn))
    caps = []
    for zc in (-1.0, 1.0):
        q = np.column_stack([ring[:-1], np.full(n, zc)]) @ axes
        nn = np.array([0.0, 0.0, zc]) @ inv_t
        nn /= np.linalg.norm(nn)
        polys.append(q)
        normals.append(nn)
        caps.append((q, nn @ cam > 0))
    normals = np.array(normals)
    col = _shade(to_rgb(CORE), normals)
    pc = Poly3DCollection(polys, facecolors=col, edgecolors=col, linewidths=0.3, zorder=1)
    ax.add_collection3d(pc)
    # outline: silhouette generators (sign change of n·cam along the mantle) and the cap edges
    vis = normals[:n] @ cam
    for i in range(n):
        if (vis[i] > 0) != (vis[(i + 1) % n] > 0):
            p0 = np.array([*ring[i + 1], -1.0]) @ axes
            p1 = np.array([*ring[i + 1], 1.0]) @ axes
            ax.plot(*np.array([p0, p1]).T, color=CORE_EDGE, lw=1.1, zorder=4)
    for q, front in caps:
        loop = np.vstack([q, q[:1]])
        if front:
            ax.plot(*loop.T, color=CORE_EDGE, lw=1.1, zorder=4)
            continue
        # the far cap: its edge is visible where the adjacent mantle faces the camera (solid), hidden elsewhere
        for i in range(n):
            seg = loop[i : i + 2]
            if vis[i] > 0:
                ax.plot(*seg.T, color=CORE_EDGE, lw=1.1, zorder=4, solid_capstyle="round")
            else:
                ax.plot(*seg.T, color=CORE_EDGE, lw=0.7, ls=(0, (2, 2)), alpha=0.7, zorder=4)
    if labels:
        for vec, lab in zip(axes, ("a", "b", "c")):
            ax.quiver(0, 0, 0, *vec, color=SHELL_EDGE, lw=1.3, arrow_length_ratio=0.18, zorder=5)
            ax.text(*(vec * 1.22), lab, color=SHELL_EDGE, fontsize=_FONT - 1, ha="center", va="center", zorder=6)


def _ghost(ax, axes, n=72):
    """Outline only (end-cap edges and the four generators at 0°, 90°, 180°, 270°), light grey dashed: the state
    before a rotation step, without any surface that could be mistaken for the object."""
    axes = np.asarray(axes, float)
    th = np.linspace(0, 2 * math.pi, n + 1)
    for zc in (-1.0, 1.0):
        loop = np.column_stack([np.cos(th), np.sin(th), np.full_like(th, zc)]) @ axes
        ax.plot(*loop.T, color="#9a9a9a", lw=0.8, ls=(0, (3, 2)), zorder=0)
    for t in (0, 0.5 * math.pi, math.pi, 1.5 * math.pi):
        seg = np.array([[math.cos(t), math.sin(t), -1.0], [math.cos(t), math.sin(t), 1.0]]) @ axes
        ax.plot(*seg.T, color="#9a9a9a", lw=0.6, ls=(0, (3, 2)), zorder=0)


def _lab_axes(ax, L=1.25, beam_label="z (beam)"):
    for vec, lab in (((L, 0, 0), "x"), ((0, L, 0), "y"), ((0, 0, L), beam_label)):
        ax.quiver(0, 0, 0, *vec, color=INK, lw=0.7, arrow_length_ratio=0.07, zorder=0.5)  # behind the object
        ax.text(*(np.array(vec) * 1.12), lab, color=INK, fontsize=_FONT - 2, ha="center", va="center")


def _turn_arrow(ax, axis, label, *, at=1.0, r=0.17, color=SHELL_EDGE):
    """Curved arrow for a positive (right-handed) rotation about the lab axis ``axis`` (0, 1, 2)."""
    u = np.eye(3)[axis]
    v1, v2 = np.eye(3)[(axis + 1) % 3], np.eye(3)[(axis + 2) % 3]  # (v1, v2, u) right-handed
    t = np.linspace(0.15 * math.pi, 1.75 * math.pi, 60)
    pts = at * u + r * (np.cos(t)[:, None] * v1 + np.sin(t)[:, None] * v2)
    ax.plot(pts[:, 0], pts[:, 1], pts[:, 2], color=color, lw=1.5, zorder=7)
    tan = -np.sin(t[-1]) * v1 + np.cos(t[-1]) * v2
    ax.quiver(*pts[-1], *(0.09 * tan), color=color, lw=1.5, arrow_length_ratio=1.0, zorder=7)
    ax.text(*(at * u + 2.0 * r * (v1 * math.cos(0.6) + v2 * math.sin(0.6))), label, color=color,
            fontsize=_FONT, ha="center", va="center", zorder=8)  # fmt: skip


def euler_sequence(fig, p=None, *, angles=(45.0, 60.0, 40.0), mu=0.5, nu=2.0):
    """How the yaw-pitch-roll angles of the oriented primitive objects act: T = R_z(alpha) R_y(beta) R_x(gamma),
    i.e. first roll gamma about the lab x axis, then pitch beta about the lab y axis, then yaw alpha about the lab z
    axis (beam), all positive in the right-handed sense. Shown for an elliptical cylinder (b = mu a, c = nu a)
    starting with e_a, e_b, e_c along x, y, z; the grey outline is the state before each step."""
    from pysasfit.studio.ports.opo import rotation

    alpha, beta, gamma = angles
    s = np.array([1.0, mu, nu])
    base = np.diag(s) / (1.25 * nu)  # rows: semi-axes a, b, c along x, y, z
    steps = [("start: e_a, e_b, e_c = x, y, z", np.eye(3), None),
             (f"1. roll γ = {gamma:g}° about x", rotation(0, 0, math.radians(gamma)), (0, "γ")),
             (f"2. pitch β = {beta:g}° about y", rotation(0, math.radians(beta), math.radians(gamma)), (1, "β")),
             (f"3. yaw α = {alpha:g}° about z", rotation(*np.radians([alpha, beta, gamma])), (2, "α"))]  # fmt: skip
    prev = None
    n = len(steps)
    cols = 2 if n == 4 else n
    rows = math.ceil(n / cols)
    for k, (title, T, turn) in enumerate(steps):
        r, c = divmod(k, cols)
        x0, y0, w, h = c / cols, 1.0 - (r + 1) / rows, 1.0 / cols, 1.0 / rows
        ax = fig.add_axes([x0 - 0.03 * w, y0 - 0.06 * h, 1.06 * w, 0.98 * h], projection="3d")
        ax.set_proj_type("ortho")
        ax.computed_zorder = False
        ax.view_init(elev=VIEW_ELEV, azim=VIEW_AZIM, vertical_axis="y")
        axes = base @ T.T  # rows T (s_i e_i)
        if prev is not None:
            _ghost(ax, prev)
        _ellcyl(ax, axes)
        _lab_axes(ax, beam_label="z")
        if turn is not None:
            _turn_arrow(ax, *turn)
        for setter in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
            setter(-1.0, 1.0)
        ax.set_box_aspect((1, 1, 1))
        ax.set_axis_off()
        fig.text(x0 + 0.5 * w, y0 + 0.93 * h, title, ha="center", fontsize=_FONT, color=INK)
        prev = axes
    return fig


def triangle(ax, pts, **kw):  # small helper kept for later sheets (polyhedra)
    ax.add_patch(Polygon(pts, closed=True, **kw))


def _bridge(p0, p1, rng, n=24, wiggle=0.18):
    """Wiggly 2D line from p0 to p1 (straight line plus a Brownian bridge across it): a flexible chain section."""
    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    d = p1 - p0
    ln = float(np.hypot(*d)) or 1.0
    t = np.linspace(0.0, 1.0, n)
    w = np.cumsum(rng.normal(size=(n, 2)), axis=0)
    w -= np.outer(t, w[-1])  # bridge: zero at both ends
    w *= wiggle * math.sqrt(ln / n)
    return p0 + np.outer(t, d) + w


def _rg_circle(ax, pts):
    com = pts.mean(axis=0)
    rg = math.sqrt(np.mean(np.sum((pts - com) ** 2, axis=1)) * 1.5)  # 3D R_g of a 2D projection
    ax.add_patch(Circle(tuple(com), rg, fc="none", ec=INK, lw=0.8, ls=(0, (3, 2)), zorder=1))


def polymer_comb(fig, p, *, f, lam, placement="regular", note="", seed=6):
    """Comb: a backbone (blue) with f side chains (orange); lam = fraction of the segments in the backbone.
    placement "regular" (equal backbone sections, Casassa-Berry), "random" (random grafting points) or "hetero"
    (three combs with binomially distributed numbers of side chains)."""
    rng = np.random.default_rng(seed)
    f = max(1, min(int(round(float(f))), 14))
    lam = min(max(float(lam), 0.05), 0.95)
    combs = [f] if placement != "hetero" else [max(1, f - 2), f, f + 3]
    L = 10.0  # backbone length on the drawing
    side = (1 - lam) / lam * L / f  # contour of one side chain relative to the backbone
    rows = []
    for k in combs:
        if placement == "regular":
            xs = [-L / 2 + L * (i + 1) / (k + 1) for i in range(k)]
        else:
            xs = sorted(-L / 2 + L * rng.random(k))
        rows.append(xs)
    h = 1.6 * math.sqrt(side) + 1.0
    H = h * 2.2 * len(rows)
    ax = _ax(fig, (-0.62 * L - 0.5, 0.62 * L + 0.5), (-H / 2 - 1.6, H / 2 + 0.4))
    allp = []
    for r, xs in enumerate(rows):
        y0 = H / 2 - h * 1.1 - r * 2.2 * h
        bb = _bridge((-L / 2, y0), (L / 2, y0), rng, n=80, wiggle=0.25)
        ax.plot(bb[:, 0], bb[:, 1], color=CORE_EDGE, lw=1.3, solid_joinstyle="round", zorder=2)
        allp.append(bb)
        for i, x in enumerate(xs):
            j = int(np.argmin(np.abs(bb[:, 0] - x)))
            up = 1 if i % 2 == 0 else -1
            end = bb[j] + np.array([0.25 * rng.normal(), up * 1.25 * math.sqrt(side) + up * 0.2])
            sc = _bridge(bb[j], end, rng, n=26, wiggle=0.3)
            ax.plot(sc[:, 0], sc[:, 1], color=SHELL_EDGE, lw=1.0, solid_joinstyle="round", zorder=2)
            ax.add_patch(Circle(tuple(bb[j]), 0.12, fc=INK, ec="none", zorder=3))
            allp.append(sc)
    if len(rows) == 1:
        _rg_circle(ax, np.vstack(allp))
    caption(ax, 0, -H / 2 - 1.1, note or f"backbone (blue) with f = {f} side chains, λ = {lam:g}")
    return ax


def polymer_dendrimer(fig, p, *, shells, note="", seed=9):
    """Tri-functional dendrimer: three branches from the core, every segment ends in a branch point with two
    further segments; shells drawn radially (colours alternate by shell). Dashed: R_g of the drawing."""
    rng = np.random.default_rng(seed)
    g = max(0, min(int(math.floor(float(shells))), 6))
    if g == 0:
        return polymer_coil(fig, p, note=note or "g = 0: linear chain")
    ax = _ax(fig, (-g - 0.6, g + 0.6), (-g - 1.5, g + 0.6))
    nodes = [(0.0, 0.0, 0.0, 2 * math.pi)]  # x, y, angular sector
    allp = []
    for k in range(1, g + 1):
        new = []
        for x, y, a0, a1 in nodes:
            m = 3 if k == 1 else 2
            for i in range(m):
                b0 = a0 + (a1 - a0) * i / m
                b1 = a0 + (a1 - a0) * (i + 1) / m
                phi = 0.5 * (b0 + b1)
                end = (k * math.cos(phi), k * math.sin(phi))
                seg = _bridge((x, y), end, rng, n=20, wiggle=0.22)
                ax.plot(seg[:, 0], seg[:, 1], color=CORE_EDGE if k % 2 else SHELL_EDGE, lw=1.0 if g < 5 else 0.7,
                        solid_joinstyle="round", zorder=2)
                allp.append(seg)
                new.append((end[0], end[1], b0, b1))
        nodes = new
    ax.add_patch(Circle((0, 0), 0.1, fc=INK, ec="none", zorder=4))
    _rg_circle(ax, np.vstack(allp))
    n = 3 * (2**g - 1)
    caption(ax, 0, -g - 1.0, note or f"g = {g} shells, n = {n} segments; dashed: R_g")
    return ax


def polymer_hyperbranched(fig, p, *, kind="hyperbranched", f=3, alpha=0.3, note="", seed=21):
    """Randomly branched molecule: kind "hyperbranched" (AB2 monomers: every unit has two B groups, branching
    with probability alpha) or "polycondensate" (f-functional monomers, every group has reacted with probability
    alpha; unreacted groups drawn as short ticks). Grown as a cascade tree in 2D; dashed: R_g of the drawing."""
    f = max(2, min(int(round(float(f))), 6))
    alpha = min(max(float(alpha), 0.05), 0.9)
    for trial in range(200):  # a molecule of a size that shows the branching
        pos, edges, stubs = _grow_cascade(np.random.default_rng(seed + trial), kind, f, alpha)
        if 18 <= len(pos) <= 70:
            break
    rng = np.random.default_rng(seed)
    P = np.array(pos)
    P -= P.mean(axis=0)
    ext = np.abs(P).max() + 1.0
    ax = _ax(fig, (-ext, ext), (-1.2 * ext, ext))
    for a, b in edges:
        seg = _bridge(P[a], P[b], rng, n=10, wiggle=0.15)
        ax.plot(seg[:, 0], seg[:, 1], color=CORE_EDGE, lw=1.0, zorder=2)
    for idx, ang in stubs:
        d = 0.28 * np.array([math.cos(ang), math.sin(ang)])
        ax.plot([P[idx, 0], P[idx, 0] + d[0]], [P[idx, 1], P[idx, 1] + d[1]], color=SHELL_EDGE, lw=1.0, zorder=2)
    for c in P:
        ax.add_patch(Circle(tuple(c), 0.13, fc=CORE, ec=CORE_EDGE, lw=0.6, zorder=3))
    _rg_circle(ax, P)
    caption(ax, 0, -1.12 * ext, note)
    return ax


def _grow_cascade(rng, kind, f, alpha):
    pos = [np.zeros(2)]
    edges, stubs = [], []
    front = [(0, None)]
    while front and len(pos) < 70:
        new = []
        for idx, came in front:
            ngroups = (f if came is None else f - 1) if kind == "polycondensate" else (2 if came is not None else 3)
            base = rng.random() * 2 * math.pi if came is None else came
            for gi in range(ngroups):
                if came is None:
                    ang = base + 2 * math.pi * (gi + 0.5) / ngroups
                else:
                    ang = base + (gi - (ngroups - 1) / 2) * 1.1 + 0.3 * rng.normal()
                prob = alpha if kind == "polycondensate" else (0.92 if gi == 0 else alpha)
                if rng.random() < prob and len(pos) < 70:
                    pos.append(pos[idx] + np.array([math.cos(ang), math.sin(ang)]))
                    edges.append((idx, len(pos) - 1))
                    new.append((len(pos) - 1, ang))
                elif kind == "polycondensate":
                    stubs.append((idx, ang))
        front = new
    return pos, edges, stubs


def polymer_confined(fig, p, *, kind="slit", width=3.0, note="", seed=13):
    """Gaussian chain between walls: kind "free" (no walls), "slit" (two walls, the chain is free along x and z) or
    "tube" (narrow channel along x, drawn in side view). "harmonic": a channel with a soft (harmonic) wall, drawn as
    a shaded band whose darkness grows with the potential. width: confined size in units of the step length; the
    transverse coordinate of the random walk is squeezed into it (projection of a strongly confined chain)."""
    rng = np.random.default_rng(seed)
    w = _walk(260, rng, False)
    w -= w.mean(axis=0)
    xs = w[:, 0] * 1.25
    if kind == "free":
        ys = w[:, 1]
    else:
        y = w[:, 1] - w[:, 1].mean()
        ys = y / (np.abs(y).max() + 1e-9) * 0.45 * width if kind != "harmonic" else np.tanh(y / 3.0) * 0.45 * width
    half = max(np.abs(xs).max(), 4.0) + 0.8
    ax = _ax(fig, (-half, half), (-0.75 * half, 0.6 * half))
    if kind in ("slit", "tube"):
        for s in (-1, 1):
            yw = s * 0.5 * width
            ax.add_patch(Rectangle((-half, yw if s > 0 else yw - 0.35), 2 * half, 0.35, fc=GRID, ec=MUTED, lw=0.8,
                                   hatch="////", zorder=1))
        dim(ax, (half - 0.6, -0.5 * width), (half - 0.6, 0.5 * width), r"$\ll R_0$",
            offset=(-0.5, 0.0))
    elif kind == "harmonic":
        for k in range(1, 7):
            yb = 0.5 * width * (0.55 + 0.12 * k)
            for s in (-1, 1):
                ax.add_patch(Rectangle((-half, s * yb if s > 0 else -yb - 0.12 * 0.5 * width), 2 * half,
                                       0.12 * 0.5 * width, fc=SHELL, ec="none", alpha=0.12 * k, zorder=1))
        ax.plot([-half, half], [0, 0], color=MUTED, lw=0.6, ls=(0, (4, 3)), zorder=1)
        caption(ax, -half + 0.3, 0.5 * width + 0.6, "harmonic potential ∝ r²", ha="left")
    ax.plot(xs, ys, color=CORE_EDGE, lw=1.0, solid_joinstyle="round", zorder=2)
    ax.add_patch(Circle((xs[0], ys[0]), 0.25, fc=CORE_EDGE, ec="none", zorder=3))
    caption(ax, 0, -0.68 * half, note)
    return ax


def deformed_chain(fig, p, *, lam=2.0, theta=0.0, kind="chain", tube=False, note="", seed=17):
    """Chain (or ring) before and after a uniaxial stretch by lam along the direction theta (degrees) in the
    detector plane: the undeformed coil (grey, left) and the deformed one (blue, right, x' = lam x along the
    stretching direction, y' = y/sqrt(lam) perpendicular). tube: the deformed chain is drawn with a smoothed tube
    around its mean path (tube model of a network). Arrows: stretching direction."""
    rng = np.random.default_rng(seed)
    if kind == "ring":
        w = _loop(140, rng, False)[:, :2]
        w = np.vstack([w, w[:1]])
    else:
        w = _walk(140, rng, False)[:, :2]
    w = w - w.mean(axis=0)
    th = math.radians(theta)
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    lam = max(float(lam), 1e-3)
    S = np.diag([lam, 1.0 / math.sqrt(lam)])
    wd = w @ R @ S @ R.T  # rotate into the stretching frame, stretch, rotate back
    ext = max(np.abs(w).max(), np.abs(wd).max()) + 1.0
    ax = _ax(fig, (-2.4 * ext, 2.4 * ext + 0.6 * ext), (-1.35 * ext, 1.15 * ext))
    off = np.array([1.15 * ext, 0.0])
    ax.plot(w[:, 0] - off[0], w[:, 1], color=MUTED, lw=0.9, zorder=2)
    if tube:
        k = 9
        ker = np.ones(k) / k
        sm = np.column_stack([np.convolve(wd[:, i], ker, mode="valid") for i in range(2)])
        ax.plot(sm[:, 0] + off[0], sm[:, 1], color=SHELL, lw=9, alpha=0.55, solid_capstyle="round", zorder=1)
    ax.plot(wd[:, 0] + off[0], wd[:, 1], color=CORE_EDGE, lw=0.9, zorder=2)
    d = np.array([math.cos(th), math.sin(th)])
    reach = np.abs(wd @ d).max()
    for sg in (-1, 1):
        a0 = off + sg * d * (reach + 0.15 * ext)
        a1 = off + sg * d * (reach + 0.5 * ext)
        ax.add_patch(FancyArrowPatch(tuple(a0), tuple(a1), arrowstyle="-|>", mutation_scale=10, color=INK, lw=1.0,
                                     zorder=4))
    caption(ax, -off[0], -1.25 * ext, "undeformed")
    caption(ax, off[0], -1.25 * ext, f"stretched, λ = {lam:g}")
    if note:
        caption(ax, 0, 1.02 * ext, note)
    return ax


def sheared_chain(fig, p, *, sx=1.6, sz=0.85, tilt=0.0, kind="chain", theta=0.0, axes=("flow", "vorticity"),
                  note="", seed=17):
    """Chain (or ring) at rest (grey, left) and in steady shear flow (blue, right) as seen on the detector: the
    deformed coil is stretched by sx along the flow direction (at the angle theta, degrees) and by sz along the
    perpendicular axis (vorticity in the flow-vorticity plane), optionally tilted by tilt (degrees, the tilt
    towards the flow seen in the flow-gradient plane). Arrows of increasing length: the shear flow."""
    rng = np.random.default_rng(seed)
    if kind == "ring":
        w = _loop(140, rng, False)[:, :2]
        w = np.vstack([w, w[:1]])
    else:
        w = _walk(140, rng, False)[:, :2]
    w = w - w.mean(axis=0)
    th = math.radians(theta + tilt)
    R = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    S = np.diag([max(sx, 1e-3), max(sz, 1e-3)])
    wd = w @ S @ R.T
    ext = max(np.abs(w).max(), np.abs(wd).max()) + 1.0
    ax = _ax(fig, (-2.4 * ext, 3.6 * ext), (-1.45 * ext, 1.25 * ext))
    off = np.array([1.1 * ext, 0.0])
    ax.plot(w[:, 0] - off[0], w[:, 1], color=MUTED, lw=0.9, zorder=2)
    ax.plot(wd[:, 0] + off[0], wd[:, 1], color=CORE_EDGE, lw=0.9, zorder=2)
    # shear profile on the right: velocity grows with the distance from the bottom
    t0 = math.radians(theta)
    d = np.array([math.cos(t0), math.sin(t0)])
    n = np.array([-d[1], d[0]])
    x0 = off + np.array([1.7 * ext, 0.0])
    for k, h in enumerate(np.linspace(-0.8, 0.8, 5)):
        a0 = x0 + n * h * ext - d * 0.35 * ext
        a1 = a0 + d * (0.25 + 0.45 * k / 4) * ext
        ax.add_patch(FancyArrowPatch(tuple(a0), tuple(a1), arrowstyle="-|>", mutation_scale=8, color=INK, lw=0.9,
                                     zorder=4))
    caption(ax, x0[0], -1.1 * ext, axes[0] + " →")
    caption(ax, -off[0], -1.3 * ext, "at rest")
    caption(ax, off[0], -1.3 * ext, "in shear flow")
    if note:
        caption(ax, 0.2 * ext, 1.08 * ext, note)
    return ax


def micelle_brush(fig, p, *, r, rg, d=1.0, eps=1.0, n=14, note="", seed=23):
    """Block copolymer micelle: core (sphere, or spheroid with polar semi-axis eps·r drawn vertically) of radius r
    with n Gaussian chains (radius of gyration rg) grafted to its surface; the dashed circle marks R + d·R_g, where
    the chain centres are placed in Pedersen's model."""
    rng = np.random.default_rng(seed)
    r = max(float(r), 1e-6)
    rg = max(float(rg), 0.0)
    a, c = r, eps * r
    ext = max(a, c) + 3.0 * rg + 0.15 * r
    ax = _ax(fig, (-1.25 * ext, 1.25 * ext), (-1.2 * ext, 1.25 * ext))
    ax.add_patch(Ellipse((0, 0), 2 * a, 2 * c, facecolor=CORE, edgecolor=CORE_EDGE, lw=1.2, zorder=0.8))
    nseg = 30
    step = rg * math.sqrt(6.0 / nseg)
    for k in range(n):
        t = 2 * math.pi * (k + 0.5 * rng.random()) / n
        x0, y0 = a * math.cos(t), c * math.sin(t)
        nx, ny = math.cos(t) / a, math.sin(t) / c
        nn = math.hypot(nx, ny)
        nx, ny = nx / nn, ny / nn
        w = np.cumsum(rng.normal(0.0, step / math.sqrt(2), (nseg, 2)), axis=0)
        w = w + np.outer(np.arange(1, nseg + 1) * 0.12 * step, [nx, ny])  # chains leave the core
        w = np.clip(w, -ext, ext)
        ax.plot(np.r_[x0, x0 + w[:, 0]], np.r_[y0, y0 + w[:, 1]], color=SHELL_EDGE, lw=0.8, zorder=0.5)
    if eps == 1.0 and d > 0:
        ax.add_patch(Circle((0, 0), r + d * rg, fill=False, ls=(0, (3, 3)), color=MUTED, lw=0.8, zorder=3))
        dim(ax, (0, 0), (-(r + d * rg) * 0.707, -(r + d * rg) * 0.707), "R + dR_g", both=False, offset=(-0.32 * ext, -0.26 * ext))
    dim(ax, (0, 0), (a, 0), "R", both=False, offset=(0, -0.07 * ext))
    if eps != 1.0:
        dim(ax, (0, 0), (0, c), "εR", both=False, offset=(-0.1 * ext, 0))
    if note:
        caption(ax, 0, 1.12 * ext, note)
    return ax


def cyl_micelle(fig, p, *, r, h, rg=0.0, kind="cyl", corona=0.0, n=22, note="", seed=29):
    """Cylindrical block copolymer micelle seen from the side: core of radius r and length h (blue; for
    kind="worm" a bent tube of the same radius), with Gaussian chains of radius of gyration rg grafted to the
    mantle (and caps for kind="cyl"), or (corona > 0) a corona of that thickness drawn as a shaded layer."""
    rng = np.random.default_rng(seed)
    r = max(float(r), 1e-6)
    hv = min(max(float(h), 2 * r), 14 * r)  # drawn length (long rods are cut)
    pad = 3.0 * rg + corona + 0.3 * r
    ax = _ax(fig, (-hv / 2 - pad, hv / 2 + pad), (-(r + pad) * 1.6, (r + pad) * 1.5))
    if kind == "worm":
        s = np.linspace(-hv / 2, hv / 2, 200)
        y = 0.9 * r * np.sin(2 * np.pi * s / hv)
        ax.plot(s, y, color=CORE, lw=2 * r * 72 / (hv + 2 * pad) * fig.get_size_inches()[0] * 0.9,
                solid_capstyle="round", zorder=0.8)
        ax.plot(s, y, color=CORE_EDGE, lw=0.8, ls=(0, (4, 3)), zorder=0.9)
        centre = lambda xx: 0.9 * r * np.sin(2 * np.pi * xx / hv)  # noqa: E731
    else:
        if corona > 0:
            ax.add_patch(Rectangle((-hv / 2 - (corona if kind == "cyl" else 0), -r - corona),
                                   hv + (2 * corona if kind == "cyl" else 0), 2 * (r + corona), facecolor=SHELL,
                                   edgecolor="none", alpha=0.5, zorder=0.4))
        ax.add_patch(Rectangle((-hv / 2, -r), hv, 2 * r, facecolor=CORE, edgecolor=CORE_EDGE, lw=1.2, zorder=0.8))
        centre = lambda xx: 0.0 * xx  # noqa: E731
        if kind != "cyl":
            for sgn in (-1, 1):
                caption(ax, sgn * (hv / 2 + 0.15 * pad), -0.1 * r, "…", fontsize=14, color=INK)
    if rg > 0:
        nseg = 30
        step = rg * math.sqrt(6.0 / nseg)
        for k in range(n):
            x0 = -hv / 2 + hv * (k + 0.5) / n
            side = 1 if k % 2 == 0 else -1
            y0 = centre(x0) + side * r
            w = np.cumsum(rng.normal(0.0, step / math.sqrt(2), (nseg, 2)), axis=0)
            w[:, 1] = side * np.abs(w[:, 1]) * 0.8 + side * np.arange(1, nseg + 1) * 0.1 * step
            ax.plot(np.r_[x0, x0 + w[:, 0]], np.r_[y0, y0 + w[:, 1]], color=SHELL_EDGE, lw=0.7, zorder=0.5)
    dim(ax, (-hv / 2 + 0.5 * r, 0), (-hv / 2 + 0.5 * r, r), "R", both=False, offset=(0.6 * r, 0))
    lab = {"cyl": "H", "worm": "L (contour), l (Kuhn)", "rod": "H"}[kind if kind in ("cyl", "worm") else "rod"]
    dim(ax, (-hv / 2, -(r + pad) * 1.25), (hv / 2, -(r + pad) * 1.25), lab, offset=(0, -0.18 * (r + pad)))
    if note:
        caption(ax, 0, (r + pad) * 1.3, note)
    return ax


def planar_micelle(fig, p, *, shape="sph", a=100.0, b=1.0, lc=6.0, rg=3.0, note="", seed=31):
    """Local planar bilayer (core of thickness lc, blue, with Gaussian chains on both faces) folded into a thin disc
    (diameter a, seen edge-on), a spherical vesicle (radius a), a spheroid (a, a, b·a) or a closed cylinder (radius a,
    length b), drawn in cross-section. Thickness and chains are exaggerated if the object is large."""
    rng = np.random.default_rng(seed)
    a = max(float(a), 1e-6)
    if shape == "disc":
        L = a / 2
        path = np.column_stack([np.linspace(-L, L, 300), np.zeros(300)])
        closed = False
    elif shape == "cyl":
        L, R = float(b) / 2, a
        t = np.linspace(0, 1, 400)
        per = 4 * L + 4 * R
        s = t * per
        pts = []
        for si in s:
            if si < 2 * L:
                pts.append((-L + si, R))
            elif si < 2 * L + 2 * R:
                pts.append((L, R - (si - 2 * L)))
            elif si < 4 * L + 2 * R:
                pts.append((L - (si - 2 * L - 2 * R), -R))
            else:
                pts.append((-L, -R + (si - 4 * L - 2 * R)))
        path = np.array(pts)
        closed = True
    else:
        eps = float(b) if shape == "ell" else 1.0
        t = np.linspace(0, 2 * np.pi, 400)
        path = np.column_stack([a * np.cos(t), eps * a * np.sin(t)])
        closed = True
    ext = np.abs(path).max()
    vis = max(lc, 0.05 * ext)  # drawn bilayer thickness
    sc = vis / max(lc, 1e-9)
    rgv = rg * sc
    pad = 2.5 * rgv + vis
    ax = _ax(fig, (-ext - pad, ext + pad), (-(ext if shape != "disc" else 0.25 * ext) - pad - 0.12 * ext,
                                            (ext if shape != "disc" else 0.25 * ext) + pad + 0.08 * ext))
    ax.plot(path[:, 0], path[:, 1], color=CORE, lw=vis * 72 / (2 * (ext + pad)) * fig.get_size_inches()[0] * 0.95,
            solid_capstyle="butt", zorder=0.8)
    d = np.gradient(path, axis=0)
    nrm = np.column_stack([-d[:, 1], d[:, 0]])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1)[:, None], 1e-12)
    nseg = 24
    step = rgv * math.sqrt(6.0 / nseg)
    for k in range(0, len(path), 12):
        for side in (1, -1):
            x0 = path[k] + side * nrm[k] * vis / 2
            w = np.cumsum(rng.normal(0.0, step / math.sqrt(2), (nseg, 2)), axis=0)
            w = w + np.outer(np.arange(1, nseg + 1) * 0.15 * step, side * nrm[k])
            ax.plot(x0[0] + np.r_[0, w[:, 0]], x0[1] + np.r_[0, w[:, 1]], color=SHELL_EDGE, lw=0.5, zorder=0.5)
    if note:
        caption(ax, 0, ax.get_ylim()[1] - 0.06 * ext, note)
    return ax


# ============================================================================ 2026-12-23: further objects
def _excess_rgb(v, vmax):
    """RGB of the relative excess v / vmax in [-1, 1]: white at 0 (solvent), blue for positive, orange for negative
    contrast."""
    from matplotlib.colors import to_rgb

    x = np.clip(np.asarray(v, float) / (vmax if vmax > 0 else 1.0), -1.0, 1.0)[..., None]
    pos, neg = np.array(to_rgb(CORE_EDGE)), np.array(to_rgb(SHELL_EDGE))
    white = np.ones(3)
    return np.where(x >= 0, white + x * (pos - white) * 0.85, white - x * (neg - white) * 0.85)


def profile_cross_section(fig, p, profile, *, kind="sphere", note=""):
    """Cut through the object coloured by its scattering length density profile η(r) (``profile(p)`` -> r, η,
    ...; the last value is taken as the solvent level): blue where η exceeds the solvent, orange below, white =
    solvent. kind "sphere" or "cylinder" (circular cut, r radial) or "planar" (layer, r = distance from the
    mid-plane, symmetric)."""
    r, eta = (np.asarray(a, float) for a in profile(p)[:2])
    ok = np.isfinite(eta) & np.isfinite(r)
    r, eta = r[ok], eta[ok]
    rmax = float(r.max())
    eta_s = float(eta[-1])
    ex = eta - eta_s
    vmax = float(np.max(np.abs(ex))) or 1.0
    n = 361
    x = np.linspace(-1.15 * rmax, 1.15 * rmax, n)
    X, Y = np.meshgrid(x, x)
    dist = np.hypot(X, Y) if kind != "planar" else np.abs(Y)
    val = np.interp(dist, r, ex, right=0.0)
    img = _excess_rgb(val, vmax)
    ax = _ax(fig, (-1.25 * rmax, 1.25 * rmax), (-1.45 * rmax, 1.2 * rmax))
    ext = [x[0], x[-1], x[0], x[-1]]
    ax.imshow(img, extent=ext, origin="lower", interpolation="bilinear", zorder=0)
    if kind != "planar":
        ax.add_patch(Circle((0, 0), rmax, fc="none", ec=GRID, lw=0.7, ls=(0, (3, 2))))
        dim(ax, (0, 0), (rmax * math.cos(-0.5), rmax * math.sin(-0.5)), "r", both=False, offset=(0.0, 0.1 * rmax))
    else:
        dim(ax, (0.6 * rmax, 0), (0.6 * rmax, rmax), "z", both=False, offset=(0.12 * rmax, 0.0))
        ax.axhline(0, color=GRID, lw=0.7, ls=(0, (3, 2)))
    what = {"sphere": "cut through the sphere", "cylinder": "cross section of the cylinder",
            "planar": "cut through the layer"}[kind]  # fmt: skip
    caption(ax, 0, -1.3 * rmax, note or f"{what}\ncolour: η − η_solv (blue > 0, orange < 0)", linespacing=1.3)
    return ax


def random_structure(fig, p, *, intensity, length, length_label, clip=True, phi=0.5, dim3=True, layered=False,
                     n=256, box=10.0, seed=7, note=""):
    """Random two-phase structure (clip=True: level cut of a Gaussian random field at the volume fraction phi) or
    a continuous density fluctuation (clip=False) whose power spectrum is the model intensity ``intensity(q)``
    (2D cut of the 3D field for dim3=True, else a 2D field; layered=True: a 1D field, i.e. layers). The bar shows
    ``length`` (box = box · length). A picture of a realisation, not a fit to it."""
    L = box * float(length)
    rng = np.random.default_rng(seed)
    k = 2 * np.pi * np.fft.fftfreq(n, d=L / n)
    if layered:
        K = np.abs(k)
    else:
        KX, KY = np.meshgrid(k, k)
        K = np.hypot(KX, KY)
    kmin = 0.5 * (2 * np.pi / L)

    def spec(q):
        q = np.maximum(np.asarray(q, float), kmin)
        with np.errstate(all="ignore"):
            v = np.asarray(intensity(q.ravel()), float).reshape(q.shape)
        return np.clip(np.nan_to_num(v, nan=0.0, posinf=0.0), 0.0, None)

    if dim3 and not layered:  # spectrum of a plane cut: S2(k) = ∫ S3(sqrt(k² + kz²)) dkz
        kk = np.linspace(0.0, K.max(), 300)
        kz = np.linspace(0.0, 2.0 * K.max(), 400)
        trap = getattr(np, "trapezoid", None) or np.trapz  # numpy < 2: trapz
        s2 = trap(spec(np.hypot(kk[:, None], kz[None, :])), kz, axis=1)
        S = np.interp(K, kk, s2)
    else:
        S = spec(K)
    S.flat[0] = 0.0
    if layered:
        f = np.real(np.fft.ifft(np.fft.fft(rng.normal(size=n)) * np.sqrt(S)))
        field = np.tile(f[:, None], (1, n))
    else:
        field = np.real(np.fft.ifft2(np.fft.fft2(rng.normal(size=(n, n))) * np.sqrt(S)))
    from matplotlib.colors import to_rgb

    if clip:
        cut = np.quantile(field, 1.0 - float(phi))
        img = np.where((field > cut)[..., None], np.array(to_rgb(CORE)), np.ones(3))
    else:
        z = (field - field.mean()) / (field.std() or 1.0)
        img = _excess_rgb(z, 2.5)
    ax = _ax(fig, (0, L), (-0.13 * L, 1.1 * L))
    ax.imshow(img, extent=[0, L, 0, L], origin="lower", interpolation="nearest" if clip else "bilinear")
    ax.add_patch(Rectangle((0, 0), L, L, fc="none", ec=GRID, lw=0.8))
    dim(ax, (0.0, -0.05 * L), (float(length), -0.05 * L), length_label, offset=(0, -0.045 * L))
    caption(ax, 0.5 * L, 1.03 * L, note or ("two phases, cut through the sample" if clip else
                                            "density fluctuations, cut through the sample"))  # fmt: skip
    return ax


def two_spheres(fig, p, *, r1, r2, labels=("R₁", "R₂"), texts=(r"$\eta_1$", r"$\eta_2$")):
    """Two touching spheres of radii r1, r2 (to scale)."""
    a, b = float(r1), float(r2)
    s = 1.0 / max(a, b)
    a, b = a * s, b * s
    ax = _ax(fig, (-a - 0.4, 2 * a + 2 * b - a + 0.4), (-1.3, 1.2))
    ball(ax, (0, 0), a)
    ball(ax, (a + b, 0), b, face="#f9c9ad", edge=SHELL_EDGE)
    dim(ax, (0, 0), (0, a), labels[0], both=False, offset=(-0.18, 0))
    dim(ax, (a + b, 0), (a + b, b), labels[1], both=False, offset=(0.2, 0))
    ax.text(-0.35 * a, -0.4 * a, texts[0], fontsize=_FONT + 1, color=CORE_EDGE, ha="center", va="center")
    ax.text(a + b + 0.3 * b, -0.4 * b, texts[1], fontsize=_FONT + 1, color=SHELL_EDGE, ha="center", va="center")
    return ax


_SHELL_FILLS = [(CORE, CORE_EDGE), (SHELL, SHELL_EDGE), ("#c8e6c9", "#2e7d32"), ("#e1d5f0", "#6a3d9a"),
                ("#fff0b3", "#b08900")]


def multi_shell(fig, p, *, radii, labels, texts):
    """Concentric core and shells with outer radii ``radii`` (increasing; to scale), cut open; a legend lists the
    layers with their thickness label ``labels`` and contrast ``texts``."""
    radii = np.asarray(radii, float)
    s = 1.0 / radii[-1]
    r = radii * s
    ax = _ax(fig, (-1.1, 2.9), (-1.15, 1.15))
    for k in range(len(r) - 1, -1, -1):
        fc, ec = _SHELL_FILLS[k % len(_SHELL_FILLS)]
        ax.add_patch(Circle((0, 0), r[k], fc=fc, ec=ec, lw=1.1))
    ax.plot([0], [0], "o", ms=2.5, color=INK, zorder=5)
    for k in range(len(r)):
        fc, ec = _SHELL_FILLS[k % len(_SHELL_FILLS)]
        y = 0.75 - 0.45 * k
        ax.add_patch(Rectangle((1.25, y - 0.12), 0.24, 0.24, fc=fc, ec=ec, lw=1.0))
        name = "core" if k == 0 else f"shell {k}"
        ax.text(1.6, y, f"{name}: {labels[k]}, {texts[k]}", fontsize=_FONT - 1, color=INK, va="center")
    a = -0.6
    dim(ax, (0, 0), (r[0] * math.cos(a), r[0] * math.sin(a)), labels[0], both=False, offset=(0.05, 0.12),
        fontsize=_FONT - 1)  # fmt: skip
    return ax


def disc_stack(fig, p, *, R, t, h, n, D):
    """Side view of a stack of n coated discs: core thickness t, layers h on both faces, radius R, spacing D."""
    R, t, h, D = (float(v) for v in (R, t, h, D))
    n = max(1, min(round(n), 7))
    H = (n - 1) * D + t + 2 * h
    s = 2.4 / max(2 * R, H)
    w, tc, hl, dd = 2 * R * s, t * s, h * s, D * s
    y0 = -((n - 1) * dd) / 2
    ax = _ax(fig, (-w / 2 - 1.1, w / 2 + 0.7), (y0 - tc / 2 - hl - 0.55, -y0 + tc / 2 + hl + 0.85))
    for k in range(n):
        yc = y0 + k * dd
        ax.add_patch(Rectangle((-w / 2, yc - tc / 2 - hl), w, hl, fc=SHELL, ec=SHELL_EDGE, lw=0.8))
        ax.add_patch(Rectangle((-w / 2, yc + tc / 2), w, hl, fc=SHELL, ec=SHELL_EDGE, lw=0.8))
        ax.add_patch(Rectangle((-w / 2, yc - tc / 2), w, tc, fc=CORE, ec=CORE_EDGE, lw=0.8))
    ytop = y0 + (n - 1) * dd
    dim(ax, (w / 2 + 0.25, y0), (w / 2 + 0.25, y0 + dd), "D", offset=(0.22, 0))
    for yy, lab, dx in ((ytop, "t (core)", -0.15), (ytop + tc / 2 + hl / 2, "h (layer)", -0.15)):
        ax.annotate(lab, xy=(-w / 2, yy), xytext=(-w / 2 + dx - 0.05, yy + 0.32 + (0.3 if "h" in lab else 0)),
                    fontsize=_FONT - 1, color=INK, ha="right", va="center",
                    arrowprops={"arrowstyle": "-|>", "lw": 0.8, "color": INK, "mutation_scale": 8})  # fmt: skip
    dim(ax, (-w / 2, y0 - tc / 2 - hl - 0.25), (w / 2, y0 - tc / 2 - hl - 0.25), "2R", offset=(0, 0))
    return ax


def pearls(fig, p, *, R, sep, n, string=False, labels=("R", "l"), centre_label="", note=""):
    """n spheres of radius R in a row with the surface-to-surface separation sep, joined by a thin string
    (string=True, pearl necklace) or free (linear pearls)."""
    R, sep = float(R), float(sep)
    n = max(1, min(round(n), 8))
    s = 1.0 / R
    r, g = 1.0, sep * s
    step = 2 * r + g
    xs = (np.arange(n) - (n - 1) / 2) * step
    half = xs[-1] + r + 0.4
    ax = _ax(fig, (-half, half), (-max(2.4, 0.2 * half), max(2.0, 0.15 * half)))
    if string:
        ax.plot([xs[0], xs[-1]], [0, 0], color=SHELL_EDGE, lw=1.6, zorder=0.5)
    for x in xs:
        ball(ax, (x, 0), r, equator=False, lw=0.9)
    if labels[0]:
        dim(ax, (xs[0], 0), (xs[0], r), labels[0], both=False, offset=(-0.35, 0))
    if n > 1 and labels[1] and g > 0.15:
        dim(ax, (xs[0] + r, -1.35), (xs[1] - r, -1.35), labels[1], offset=(0, -0.3))
    if n > 1 and centre_label:
        dim(ax, (xs[0], 1.3), (xs[1], 1.3), centre_label, offset=(0, 0.8))
    if note:
        caption(ax, 0, ax.get_ylim()[0] + 0.15, note)
    return ax


def pickering(fig, p, *, Ro, Rp, n, note=""):
    """Particles of radius Rp adsorbed on a droplet of radius Ro (2D cut; n particles on the drawn rim)."""
    Ro, Rp = float(Ro), float(Rp)
    s = 1.0 / (Ro + Rp)
    ro, rp = Ro * s, Rp * s
    ax = _ax(fig, (-1.35, 1.35), (-1.3, 1.2))
    ax.add_patch(Circle((0, 0), ro, fc="#fdeee5", ec=SHELL_EDGE, lw=1.0))
    m = int(max(3, min(n, math.floor(2 * math.pi * ro / (2.2 * rp)))))
    for k in range(m):
        a = 2 * math.pi * k / m + 0.3
        ball(ax, (ro * math.cos(a), ro * math.sin(a)), rp, equator=False, lw=0.7)
    dim(ax, (0, 0), (ro * math.cos(-0.4), ro * math.sin(-0.4)), "R_o", both=False, offset=(-0.1, 0.12))
    a = 0.3
    c = (ro * math.cos(a), ro * math.sin(a))
    dim(ax, c, (c[0] + rp * math.cos(a), c[1] + rp * math.sin(a)), "R_p", both=False, offset=(0.25, 0.1),
        fontsize=_FONT - 1)  # fmt: skip
    caption(ax, 0, -1.25, note or "droplet (cut) with adsorbed particles")
    return ax


def magnetic_core_shell(fig, p, *, R, dR, aligned=True, seed=2):
    """Magnetic core (radius R) with a shell dR; arrows: magnetic moments, aligned with the field B (aligned) or
    thermally fluctuating (superparamagnetic)."""
    ax = core_shell(fig, p, r_out=float(R) + float(dR), r_in=float(R), out_label="R + ΔR", in_label="R",
                    core_text="", shell_text="")  # fmt: skip
    s = 1.0 / (float(R) + float(dR))
    ri = float(R) * s
    rng = np.random.default_rng(seed)
    for k in range(5):
        c = (0.35 * ri * math.cos(1.3 * k + 0.4), 0.35 * ri * math.sin(1.3 * k + 0.4)) if k else (0.0, 0.0)
        a = math.pi / 2 if aligned else rng.uniform(0.2, 2.9)
        d = 0.22 * ri
        ax.add_patch(FancyArrowPatch((c[0] - d * math.cos(a), c[1] - d * math.sin(a)),
                                     (c[0] + d * math.cos(a), c[1] + d * math.sin(a)), arrowstyle="-|>",
                                     mutation_scale=8, lw=1.2, color="#b3261e", zorder=6))  # fmt: skip
    ax.add_patch(FancyArrowPatch((1.45, -0.6), (1.45, 0.6), arrowstyle="-|>", mutation_scale=12, lw=1.6,
                                 color=INK))  # fmt: skip
    ax.text(1.45, 0.75, "B", fontsize=_FONT + 1, ha="center", color=INK)
    return ax


def beads_1d(fig, p, *, R=None, D=None, sigma=0.0, n=8, eta=None, note="", seed=5):
    """Particles on a line: hard rods of radius R at line fraction eta (eta given), or a 1D paracrystal with
    mean distance D and spacing standard deviation sigma."""
    rng = np.random.default_rng(seed)
    if eta is not None:
        R, eta = float(R), min(max(float(eta), 0.05), 0.9)
        n = 9
        gaps = rng.exponential(1.0, n)
        gaps *= (2 * R * n * (1 / eta - 1)) / gaps.sum()
        x = np.cumsum(2 * R + gaps) - R
        r = R
        lab, unit = "2R", 2 * R
    else:
        D, sigma = float(D), abs(float(sigma))
        n = max(3, min(int(n), 9))
        x = np.cumsum(np.r_[0.0, D + sigma * rng.normal(size=n - 1)])
        r = 0.18 * D
        lab, unit = "D", D
    x = x - x.mean()
    s = 2.8 / (x[-1] - x[0] + 2 * r)
    x, r, unit = x * s, r * s, unit * s
    ax = _ax(fig, (x[0] - r - 0.2, x[-1] + r + 0.2), (-0.9, 0.6))
    ax.plot([x[0] - r - 0.1, x[-1] + r + 0.1], [0, 0], color=GRID, lw=0.8, zorder=0)
    for xi in x:
        ball(ax, (xi, 0), r, equator=False, lw=0.8)
    if eta is not None:
        dim(ax, (x[0] - r, -r - 0.18), (x[0] + r, -r - 0.18), lab, offset=(0, -0.14), fontsize=_FONT - 1)
    else:
        dim(ax, (x[0], -r - 0.18), (x[1], -r - 0.18), lab + " ± σ", offset=(0, -0.14), fontsize=_FONT - 1)
    caption(ax, 0, -0.85, note or (f"line fraction η = {eta:g}" if eta is not None else
                                   f"{n} particles, spacing D ± σ (random orientation in the sample)"))  # fmt: skip
    return ax


def polyhedron3d(fig, p, *, V, F, title=""):
    """Convex polyhedron with vertices V (rows) and triangular faces F, shaded, in the lab frame of the 3D views."""
    from matplotlib.colors import to_rgb
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    V = np.asarray(V, float)
    V = V / np.abs(V).max()
    ax = fig.add_axes([-0.08, -0.08, 1.16, 1.16], projection="3d")
    ax.set_proj_type("ortho")
    ax.computed_zorder = False
    ax.view_init(elev=VIEW_ELEV, azim=VIEW_AZIM, vertical_axis="y")
    polys, normals = [], []
    c0 = V.mean(axis=0)
    for f in F:
        q = V[list(f)]
        nn = np.cross(q[1] - q[0], q[2] - q[0])
        nn /= np.linalg.norm(nn)
        if nn @ (q.mean(axis=0) - c0) < 0:
            nn = -nn
        polys.append(q)
        normals.append(nn)
    normals = np.array(normals)
    col = _shade(to_rgb(CORE), normals)
    ax.add_collection3d(Poly3DCollection(polys, facecolors=col, edgecolors=CORE_EDGE, linewidths=0.6, zorder=1))
    _lab_axes(ax, L=1.35)
    for setter in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
        setter(-1.25, 1.25)
    ax.set_box_aspect((1, 1, 1))
    ax.set_axis_off()
    if title:
        fig.text(0.5, 0.95, title, ha="center", fontsize=_FONT, color=INK)
    return ax
