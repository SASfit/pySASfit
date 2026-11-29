# SPDX-License-Identifier: GPL-3.0-or-later
"""View of a polyhedron in the laboratory frame of the experiment.

Lab frame as used by the oriented form factors (``ff_ba_<solid>_oriented``): the neutron/X-ray beam runs along +z,
the detector plane is the x-y plane, the scattering vector is q = q (cos psi, sin psi, 0), and the particle is turned
from its body frame into the lab frame by R = Rz(alpha) Ry(beta) Rz(gamma) (Euler angles ZYZ, degrees).

    from pysasfit.studio.polyhedra.view import show, draw
    show("ff_ba_mc_dodecadodecahedron_oriented", a=5, alpha_deg=20, beta_deg=35, psi=30)   # window
    draw(shape, euler_deg=(20, 35, 0), psi_deg=30, ax=ax)                                # into an axes

Needs matplotlib (not otherwise required by the polyhedra package). Self-intersecting solids and star faces are drawn
as given (translucent faces, so the interior shows through).
"""

from __future__ import annotations

import math

import numpy as np

from ._core import Box, Polyhedron, Prism
from ._orient import rotation_zyz

__all__ = ["mesh", "draw", "show", "preview", "save", "STYLE"]


def mesh(shape):
    """(vertices (n, 3), faces [tuple of vertex indices]) of a shape object of this package, centred as in the form
    factor (the origin of the amplitude phase)."""
    if isinstance(shape, Polyhedron):
        return np.array(shape.vertices), [tuple(idx) for idx, _ in shape.topology.faces]
    if isinstance(shape, Box):
        a, b, c = shape.length / 2, shape.width / 2, shape.height / 2
        V = np.array([[x, y, z] for z in (-c, c) for y in (-b, b) for x in (-a, a)])
        faces = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
        return V, faces
    if isinstance(shape, Prism):
        B = np.asarray(shape.base_vertices, float)
        n = len(B)
        h = shape.height / 2
        V = np.vstack([np.column_stack([B[:, :2], np.full(n, -h)]), np.column_stack([B[:, :2], np.full(n, h)])])
        faces = [tuple(range(n - 1, -1, -1)), tuple(range(n, 2 * n))]
        faces += [(k, (k + 1) % n, n + (k + 1) % n, n + k) for k in range(n)]
        return V, faces
    raise TypeError(f"no mesh for {type(shape).__name__}")


def _to_plot(p):
    """Lab (x, y, z) -> plot coordinates (x, -z, y): right-handed, y up, the beam (+z) points to the viewer."""
    p = np.asarray(p, float)
    return np.stack([p[..., 0], -p[..., 2], p[..., 1]], axis=-1)


STYLE = dict(  # defaults of the picture; draw(..., **overrides) and show(..., style={...})
    color="#4C8BC0",  # face colour (any matplotlib colour)
    alpha=0.55,  # face opacity 0 (invisible) ... 1 (opaque)
    faces=True,  # draw the faces
    edges=True,  # draw the edges
    edge_color="#10202e",
    linewidth=0.6,
    shading=True,  # darker/lighter faces by their direction (False: one colour)
    vertices=False,  # dots at the vertices
    axes=True,  # beam, x and y axes
    plane=True,  # detector plane z = 0
    show_q=True,  # arrow of q (if psi is given)
)
_PALETTE = {"blue": "#4C8BC0", "orange": "#E8913A", "green": "#4FA66A", "red": "#C8553D", "purple": "#8E6BBF",
            "grey": "#9AA0A6", "white": "#F4F4F4"}


def draw(shape, euler_deg=(0.0, 0.0, 0.0), psi_deg=None, ax=None, color=None, alpha=None, scale_axes=1.3,
         show_q=None, title=None, view=None, zoom=1.0, **style):  # fmt: skip
    """Draw ``shape`` oriented by the Euler angles (ZYZ, degrees) with the lab axes, the beam and the detector plane
    into a matplotlib 3D axes (created if None); psi_deg: direction of q in the detector plane (arrow). Returns ax.

    Options (keywords, defaults in :data:`STYLE`): color, alpha (opacity), faces, edges, edge_color, linewidth,
    shading, vertices, axes, plane, show_q; ``view=(elev, azim)`` the viewing direction, ``zoom`` (1 = whole picture). Wireframe: faces=False."""
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    st = dict(STYLE)
    st.update({k: v for k, v in (("color", color), ("alpha", alpha), ("show_q", show_q)) if v is not None})
    unknown = set(style) - set(STYLE)
    if unknown:
        raise TypeError(f"unknown style option(s) {sorted(unknown)}; options are {sorted(STYLE)}")
    st.update(style)
    V, faces = mesh(shape)
    R = rotation_zyz(*(math.radians(x) for x in euler_deg))
    P = V @ R.T  # body -> lab
    r = float(np.linalg.norm(P, axis=1).max())
    L = scale_axes * r
    if ax is None:
        ax = plt.figure(figsize=(6.5, 6.5)).add_subplot(projection="3d")
    Q = _to_plot(P)
    polys = [Q[list(f)] for f in faces]
    # light from the viewer side: shade by the normal of every (planar) face
    light = np.array([0.3, -0.8, 0.5])
    light /= np.linalg.norm(light)
    cols = []
    base = np.array(plt.matplotlib.colors.to_rgb(st["color"]))
    for f in faces:
        pts = Q[list(f)]
        n = np.cross(pts[1] - pts[0], pts[-1] - pts[0]) if len(f) >= 3 else np.zeros(3)
        n = n / (np.linalg.norm(n) + 1e-300)
        k = 0.55 + 0.45 * abs(float(n @ light)) if st["shading"] else 1.0
        cols.append((*(np.clip(base * k, 0, 1)), st["alpha"] if st["faces"] else 0.0))
    ec = st["edge_color"] if (st["edges"] and st["linewidth"] > 0) else "none"
    ax.add_collection3d(Poly3DCollection(polys, facecolors=cols, edgecolors=ec, linewidths=st["linewidth"]))
    if st["vertices"]:
        ax.scatter(Q[:, 0], Q[:, 1], Q[:, 2], s=10, color=st["edge_color"], depthshade=False)
    d = L
    if st["plane"]:  # detector plane (z = 0 in the lab)
        plane = _to_plot(np.array([[-d, -d, 0], [d, -d, 0], [d, d, 0], [-d, d, 0]]))
        ax.add_collection3d(Poly3DCollection([plane], facecolors=(0.6, 0.6, 0.6, 0.12), edgecolors=(0.4, 0.4, 0.4, 0.6), linewidths=0.8))

    def arrow(v0, v1, col, label):
        a, b = _to_plot(np.array(v0, float)), _to_plot(np.array(v1, float))
        ax.quiver(*a, *(b - a), color=col, arrow_length_ratio=0.08, linewidth=1.6)
        ax.text(*(b + 0.05 * (b - a)), label, color=col)

    if st["axes"]:
        arrow((0, 0, -1.4 * L), (0, 0, 1.4 * L), "#1f77b4", "beam  +z")
        arrow((0, 0, 0), (L, 0, 0), "#d62728", "x")
        arrow((0, 0, 0), (0, L, 0), "#2ca02c", "y")
    if st["show_q"] and psi_deg is not None:
        c, s = math.cos(math.radians(psi_deg)), math.sin(math.radians(psi_deg))
        arrow((0, 0, 0), (1.25 * L * c, 1.25 * L * s, 0), "#ff7f0e", f"q (psi = {psi_deg:g}°)")
    ax.set_xlim(-1.5 * L, 1.5 * L)
    ax.set_ylim(-1.5 * L, 1.5 * L)
    ax.set_zlim(-1.5 * L, 1.5 * L)
    ax.set_box_aspect((1, 1, 1), zoom=float(zoom))
    ax.set_axis_off()
    ax.view_init(elev=18, azim=-62) if view is None else ax.view_init(elev=view[0], azim=view[1])
    if title is None:
        title = "alpha, beta, gamma = " + ", ".join(f"{x:g}" for x in euler_deg) + " deg"
    ax.set_title(title)
    return ax


def _shape_and_angles(name, params):
    from .specs import make_shape

    p = dict(params)
    euler = (p.pop("alpha_deg", 0.0), p.pop("beta_deg", 0.0), p.pop("gamma_deg", 0.0))
    psi = p.pop("psi", None)
    eta = p.pop("eta", None)  # noqa: F841 -- no effect on the picture
    return make_shape(name, **p), euler, psi


def show(name, block=True, controls=True, style=None, **params):
    """Open a window with the particle of the function ``name`` (e.g. "ff_ba_mc_dodecadodecahedron_oriented"); the
    keywords are its parameters: sizes by name, and for the oriented functions alpha_deg, beta_deg, gamma_deg, psi.

    ``style``: dict of picture options (see :func:`draw`), e.g. ``style=dict(faces=False, color="orange")``.
    ``controls``: sliders (opacity, line width, orientation of oriented functions), check boxes (faces, edges,
    vertices, shading, axes, detector plane, q) and colour buttons below the picture; the mouse wheel (or the zoom slider) zooms,
    the left mouse button rotates."""
    import matplotlib.pyplot as plt

    shape, euler, psi = _shape_and_angles(name, params)
    st = dict(STYLE)
    st.update(style or {})
    title = f"{name}: " + ", ".join(f"{k}={v:g}" for k, v in params.items() if k not in ("eta",))
    if not controls:
        ax = draw(shape, euler, psi, title=title, **st)
        plt.show(block=block)
        return ax
    fig = plt.figure(figsize=(8.2, 8.6))
    ax = fig.add_subplot(projection="3d")
    ax.set_position([0.0, 0.30, 1.0, 0.68])
    state = {"euler": list(euler), "psi": psi, "style": st, "zoom": 1.0}

    def redraw(*_):
        elev, azim = ax.elev, ax.azim
        ax.clear()
        draw(shape, tuple(state["euler"]), state["psi"], ax=ax, title=title, view=(elev, azim), zoom=state["zoom"], **state["style"])
        fig.canvas.draw_idle()

    fig._pf_controls = _add_controls(fig, state, redraw, oriented=name.endswith("_oriented"))  # keep widgets alive
    def on_scroll(ev):  # mouse wheel over the picture: zoom
        if ev.inaxes is ax:
            z = min(max(state["zoom"] * 1.15 ** float(ev.step), 0.4), 4.0)
            fig._pf_controls[2].set_val(z)  # the zoom slider: sets state["zoom"] and redraws

    fig.canvas.mpl_connect("scroll_event", on_scroll)
    redraw()
    plt.show(block=block)
    return ax


_CHECKS = [("faces", "faces"), ("edges", "edges"), ("vertices", "vertices"), ("shading", "shading"),
           ("beam/axes", "axes"), ("detector plane", "plane"), ("q arrow", "show_q")]


def _add_controls(fig, state, redraw, oriented):
    from matplotlib.widgets import CheckButtons, RadioButtons, Slider

    out = []
    st = state["style"]
    rows = [("opacity", "alpha", 0.0, 1.0, st["alpha"], "style"), ("line width", "linewidth", 0.0, 3.0, st["linewidth"], "style"),
            ("zoom", "zoom", 0.4, 4.0, state["zoom"], "zoom")]
    if oriented:
        rows += [("alpha [deg]", 0, -180.0, 180.0, state["euler"][0], "euler"), ("beta [deg]", 1, 0.0, 180.0, state["euler"][1], "euler"),
                 ("gamma [deg]", 2, -180.0, 180.0, state["euler"][2], "euler"), ("psi [deg]", "psi", 0.0, 360.0, state["psi"] or 0.0, "psi")]  # fmt: skip
    top, h = 0.255, 0.032
    for i, (label, key, lo, hi, val, kind) in enumerate(rows):
        sax = fig.add_axes([0.13, top - i * (h + 0.006), 0.36, h])
        sl = Slider(sax, label, lo, hi, valinit=min(max(val, lo), hi))

        def on(v, key=key, kind=kind):
            if kind == "style":
                state["style"][key] = float(v)
            elif kind == "zoom":
                state["zoom"] = float(v)
            elif kind == "euler":
                state["euler"][key] = float(v)
            else:
                state["psi"] = float(v)
            redraw()

        sl.on_changed(on)
        out.append(sl)
    cax = fig.add_axes([0.55, 0.02, 0.2, 0.26])
    cb = CheckButtons(cax, [lab for lab, _ in _CHECKS], [bool(st[k]) for _, k in _CHECKS])

    def on_check(label):
        key = dict(_CHECKS)[label]
        state["style"][key] = not state["style"][key]
        redraw()

    cb.on_clicked(on_check)
    out.append(cb)
    rax = fig.add_axes([0.78, 0.02, 0.18, 0.26])
    names = list(_PALETTE)
    current = next((n for n in names if _PALETTE[n].lower() == str(st["color"]).lower()), None)
    rb = RadioButtons(rax, names, active=names.index(current) if current else 0)

    def on_color(label):
        state["style"]["color"] = _PALETTE[label]
        redraw()

    rb.on_clicked(on_color)
    out.append(rb)
    return out


def preview(name, block=False):
    """Like :func:`show` with the default parameters of the function ``name`` (menu name, also ``ff_py_...``): what the
    F3 key shows over an entry of the function menu. Raises KeyError for other functions."""
    from ..ports import get, original

    spec = get(name)
    if "libformfactor" not in (spec.source or ""):
        raise KeyError(f"{name} is not a polyhedron function")
    vec = spec.defaults()
    params = {n: float(v) for n, v in zip(spec.parameters, vec)}
    return show(original(name), block=block, **params)


def save(name, path, dpi=150, **params):
    """Like :func:`show`, but write the picture to ``path`` (png, svg, pdf, ...)."""
    import matplotlib.pyplot as plt

    style = params.pop("style", None) or {}
    shape, euler, psi = _shape_and_angles(name, params)
    ax = draw(shape, euler, psi, **style)
    ax.figure.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(ax.figure)
    return path
