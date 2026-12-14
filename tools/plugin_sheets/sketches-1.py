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
    ax.view_init(elev=18, azim=-62, vertical_axis="y")
    th = np.linspace(0, 2 * math.pi, 64)
    TH, ZZ = np.meshgrid(th, np.array([-1.0, 1.0]))
    X = np.stack([np.cos(TH), np.sin(TH), ZZ], axis=-1) @ axes
    ax.plot_surface(X[..., 0], X[..., 1], X[..., 2], color=CORE, edgecolor="none", alpha=0.6, shade=False, zorder=1)
    for zc in (-1, 1):
        cap = np.stack([np.cos(th), np.sin(th), np.full_like(th, zc)], axis=-1) @ axes
        ax.plot(cap[:, 0], cap[:, 1], cap[:, 2], color=CORE_EDGE, lw=1.0)
    for vec, lab in zip(axes, ("a", "b", "c")):
        ax.quiver(0, 0, 0, *vec, color=SHELL_EDGE, lw=1.4, arrow_length_ratio=0.15, zorder=5)
        ax.text(*(vec * 1.18), lab, color=SHELL_EDGE, fontsize=_FONT, ha="center", va="center", zorder=6)
    L = 1.3
    for vec, lab in (((L, 0, 0), "x"), ((0, L, 0), "y"), ((0, 0, L), "z, beam")):
        ax.quiver(0, 0, 0, *vec, color=INK, lw=0.8, arrow_length_ratio=0.07)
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


def _ellcyl(ax, axes, *, face=CORE, edge=CORE_EDGE, alpha=0.6, lw=1.0, labels=True):
    """Cylinder with semi-axis vectors ``axes`` (rows a, b, c in lab coordinates) on a 3D axes."""
    th = np.linspace(0, 2 * math.pi, 64)
    TH, ZZ = np.meshgrid(th, np.array([-1.0, 1.0]))
    X = np.stack([np.cos(TH), np.sin(TH), ZZ], axis=-1) @ axes
    ax.plot_surface(X[..., 0], X[..., 1], X[..., 2], color=face, edgecolor="none", alpha=alpha, shade=False,
                    zorder=1)  # fmt: skip
    for zc in (-1, 1):
        cap = np.stack([np.cos(th), np.sin(th), np.full_like(th, zc)], axis=-1) @ axes
        ax.plot(cap[:, 0], cap[:, 1], cap[:, 2], color=edge, lw=lw, zorder=2)
    if labels:
        for vec, lab in zip(axes, ("a", "b", "c")):
            ax.quiver(0, 0, 0, *vec, color=SHELL_EDGE, lw=1.3, arrow_length_ratio=0.18, zorder=5)
            ax.text(*(vec * 1.22), lab, color=SHELL_EDGE, fontsize=_FONT - 1, ha="center", va="center", zorder=6)


def _lab_axes(ax, L=1.25, beam_label="z (beam)"):
    for vec, lab in (((L, 0, 0), "x"), ((0, L, 0), "y"), ((0, 0, L), beam_label)):
        ax.quiver(0, 0, 0, *vec, color=INK, lw=0.7, arrow_length_ratio=0.07, zorder=3)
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
        ax.view_init(elev=18, azim=-62, vertical_axis="y")
        axes = base @ T.T  # rows T (s_i e_i)
        if prev is not None:
            _ellcyl(ax, prev, face="#e3e3e3", edge="#b0b0b0", alpha=0.35, lw=0.7, labels=False)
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
