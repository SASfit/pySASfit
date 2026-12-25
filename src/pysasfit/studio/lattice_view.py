# SPDX-License-Identifier: GPL-3.0-or-later
"""3D view of the lattice of the structure-factor plugin ``sq_lattice`` in the laboratory frame of the instrument
(F3 over the entry in the function menu, or on the picker button): the oriented crystal (unit cells, lattice points or
rods / layers) with the beam, the detector plane, the cell vectors a, b, c, and next to it the reciprocal lattice
projected on the detector (the spots or rings the plugin produces).

The geometry is taken from pySCAtter (:func:`pysasfit.scatter.latview.build_scene`), i.e. the same crystal that
:func:`pysasfit.studio.lattice_sq.lattice_sq` evaluates. Frame as in pySCAtter: x along the beam, y horizontal and z
vertical in the detector plane (the plugin's q = q (0, cos psi, sin psi)).

    from pysasfit.studio.lattice_view import show, draw
    show(lattice=5, a=20.0, orientation=1, u=1, v=1, w=0, psi_zone=20)          # window with sliders
    fig = draw(lattice=6, a=20.0, orientation=1)                               # a matplotlib figure, e.g. to save

If the form factor has a picture (polyhedra with their Euler angles, spheres), F3 on the structure-factor picker draws it
at every lattice point in its true size; otherwise the lattice points are drawn as spheres of a fixed fraction of the
nearest-neighbour distance. Rods, layers and bicontinuous lattices always use their own drawing. Needs matplotlib.
"""

from __future__ import annotations

import numpy as np

from .lattice_sq import LATTICE_NAMES, ORIENTATIONS, PEAK_NAMES, make_params

__all__ = ["scene", "draw", "show", "preview_vector", "particle_from_ff"]

_COL = {"a": "#d62728", "b": "#2ca02c", "c": "#1f77b4"}
_STYLE = dict(color="#4C8BC0", alpha=0.85, cell=True, particles=True, plane=True, axes=True)


def _rotation_between(u, v):
    """Rotation matrix taking the unit vector u to v (minimal rotation)."""
    u, v = np.asarray(u, float), np.asarray(v, float)
    c = float(u @ v)
    if c > 1 - 1e-12:
        return np.eye(3)
    if c < -1 + 1e-12:
        t = np.array([0.0, 1, 0]) if abs(u[1]) < 0.9 else np.array([0.0, 0, 1])
        k = np.cross(u, t)
        k /= np.linalg.norm(k)
        return 2 * np.outer(k, k) - np.eye(3)
    k = np.cross(u, v)
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + K + K @ K / (1 + c)


def scene(lattice=5, a=30.0, b=30.0, c=30.0, alpha=90.0, beta=90.0, gamma=90.0, D=400.0, peak_shape=1,
          peak_par=0.0, broadening=0, sigma_DW=0.05, hkl_max=3, orientation=0, u=0.0, v=0.0, w=1.0, psi_zone=0.0,
          D_psi=180.0, psi_H=0.0, psi=0.0, npsi=90, ncell=2, particle=None, **_ignored):
    """(pySCAtter Scene in the lab frame, mode, psi_H, params). The scene is that of one crystallite: for the
    isotropic (powder) option one crystallite is drawn; for the fibre options the lattice is turned so that [uvw]
    (fibre about the field) or the cell c axis (fibre about the beam) lies along the fibre axis."""
    from pysasfit.scatter import latview

    mode = int(orientation)
    uvw = (0.0, 0.0, 1.0) if mode == 3 else (u, v, w)
    p = make_params(lattice, a, b, c, alpha, beta, gamma, D, peak_shape, peak_par, broadening, sigma_DW, hkl_max,
                    1 if mode in (1, 2, 3) else 0, uvw[0], uvw[1], uvw[2], psi_zone, D_psi)
    cell = float(a)
    kind = latview.engine.make_lattice(p)
    dim = kind.dim if kind is not None else 3
    p["ComboBoxParticle"], p["ComboBoxInterior"] = {1: (1, 0), 2: (1, 0)}.get(dim, (0, 0))
    if dim == 1:
        p["ComboBoxParticle"] = 2                                     # layers: EditRadius = half thickness
    p.update(EditRadius=0.2 * cell if dim == 1 else 0.3 * cell, Length=2.0 * cell if dim == 1 else 1e3, EditRadiusi=0.0)
    sc = latview.build_scene(p, ncell=int(ncell), axes_mode="lattice")
    if mode in (0, 1, 3):
        sc.oriented = mode != 0
    if mode == 2:                                                     # [uvw] along the field axis (in the detector plane)
        ax = np.array([0.0, np.cos(np.radians(psi_H)), np.sin(np.radians(psi_H))])
        R = _rotation_between([1.0, 0, 0], ax)
        for name in ("cell", "recip"):
            setattr(sc, name, R @ getattr(sc, name))
        sc.edges = sc.edges @ R.T
        sc.centres = sc.centres @ R.T
        sc.axes = sc.axes @ R.T
        sc.G = R @ sc.G
        if sc.slab:
            sc.slab = dict(sc.slab, normal=R @ sc.slab["normal"], positions=sc.slab["positions"] @ R.T)
    sc.ffmesh = particle if (particle is not None and dim == 3 and sc.surface is None and sc.slab is None
                             and len(sc.centres)) else None
    if sc.ffmesh is not None:
        pass                                                          # the form factor's own size is used
    elif len(sc.centres) > 1 and sc.surface is None and sc.slab is None:   # sphere / rod radius from the spacing
        P = sc.centres[:200]
        d = np.linalg.norm(P[:, None] - P[None], axis=2)
        nn = float(d[d > 1e-9].min())
        spec = dict(sc.particle)
        spec["radius"] = 0.3 * nn
        sc.particle = spec
    return sc, mode, float(psi_H), p


def particle_from_ff(ff_name, ff_vector):
    """Mesh of the form factor, if it has a picture: ``{"V": vertices (n, 3), "F": triangles (m, 3), "name": str}`` in the
    lab frame of the lattice view (nm, the orientation of the form-factor parameters), else None. Polyhedra (libformfactor
    functions, with their Euler angles) and spheres (radius R) have one; the picture is the one of F3 over the form factor."""
    if not ff_name:
        return None
    try:
        from .ports import get, original
    except Exception:  # noqa: BLE001
        return None
    try:
        spec = get(ff_name)
    except Exception:  # noqa: BLE001 -- no port (compiled-only function): no picture
        return None
    vec = list(ff_vector) if ff_vector is not None else list(spec.defaults())
    params = {n: float(v) for n, v in zip(spec.parameters, vec)}
    if "libformfactor" in (spec.source or ""):
        from .polyhedra import view as pv
        from .polyhedra._orient import rotation_zyz

        shape, euler, _psi = pv._shape_and_angles(original(ff_name), params)
        V, faces = pv.mesh(shape)
        V = V @ rotation_zyz(*(np.radians(x) for x in euler)).T          # body -> polyhedra lab (beam z)
        tri = np.array([(f[0], f[k], f[k + 1]) for f in faces for k in range(1, len(f) - 1)], dtype=int)
        V = np.stack([V[:, 2], V[:, 0], V[:, 1]], axis=1)               # polyhedra lab (x, y, beam z) -> lattice lab (beam x, y, z)
        return {"V": V, "F": tri, "name": ff_name}
    if original(ff_name) in ("ff_sphere",) and "R" in params and params["R"] > 0:
        from pysasfit.scatter import latview as LV

        V, F = LV._sphere_unit(10, 18)
        return {"V": np.asarray(V) * params["R"], "F": np.asarray(F), "name": ff_name}
    return None


def _to_plot(x):
    """Lab (x beam, y, z up) -> plot coordinates (y, -x, z): right-handed, the beam points to the viewer."""
    x = np.asarray(x, float)
    return np.stack([x[..., 1], -x[..., 0], x[..., 2]], axis=-1)


def _shade(V, F, base, alpha, light=(0.3, -0.8, 0.5)):
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    n /= np.linalg.norm(n, axis=1)[:, None] + 1e-300
    l = np.asarray(light, float) / np.linalg.norm(light)
    k = 0.55 + 0.45 * np.abs(n @ l)
    from matplotlib.colors import to_rgb
    col = np.clip(np.array(to_rgb(base))[None, :] * k[:, None], 0, 1)
    return np.hstack([col, np.full((len(F), 1), alpha)])


def _meshes(sc, st):
    """Triangle meshes (lab) of the particles / layers / rods as [(V, F, colour, alpha)]."""
    from pysasfit.scatter import latview as LV

    out = []
    if sc.surface is not None:
        try:
            from skimage.measure import marching_cubes
            Fv, to_lab = LV.bicontinuous_field(sc, 10)
            V, F, _n, _v = marching_cubes(Fv, 0.0)
            out.append((to_lab(V), F, "#8E6BBF", 0.6))
        except Exception:  # noqa: BLE001 -- without scikit-image only the cell is drawn
            pass
        return out
    if sc.slab is not None:
        V, F = LV.slab_mesh(sc.slab)
        return [(V, F, "#4FA66A", 0.35)]
    spec = sc.particle
    if len(sc.centres) == 0:
        return out
    if getattr(sc, "ffmesh", None) is not None:                         # the form factor at every lattice point
        Vp, Fp = sc.ffmesh["V"], sc.ffmesh["F"]
        n = len(Vp)
        V = (sc.centres[:, None, :] + Vp[None]).reshape(-1, 3)
        F = (Fp[None] + n * np.arange(len(sc.centres))[:, None, None]).reshape(-1, 3)
        return [(V, F, st["color"], st["alpha"])]
    if spec.get("type") == "sphere":
        core = LV._sphere_unit(7, 12)
        core = (core[0] * spec["radius"], core[1])
    else:
        core = LV.particle_mesh(spec, "core")
    if core is not None:
        V, F = LV.place(core, sc.centres, sc.axes, spec.get("clip"))
        out.append((V, F, st["color"], st["alpha"]))
    return out


def _extent(sc):
    pts = [np.zeros((1, 3))]
    for arr in (sc.edges.reshape(-1, 3), sc.centres):
        if len(arr):
            pts.append(arr)
    if sc.slab:
        pts.append(sc.slab["positions"] + sc.slab["extent"] / 2)
    r = float(np.abs(np.vstack(pts)).max())
    rad = (sc.particle.get("radius", 0) or 0) if len(sc.centres) else 0.0
    if getattr(sc, "ffmesh", None) is not None:
        rad = float(np.linalg.norm(sc.ffmesh["V"], axis=1).max())
    return max(r + rad, 1.0)


def _draw_real(ax, sc, mode, psi_H, st):
    from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection

    R = _extent(sc)
    if st["particles"]:
        for V, F, col, al in _meshes(sc, st):
            Q = _to_plot(V)
            ax.add_collection3d(Poly3DCollection(Q[F], facecolors=_shade(Q, F, col, al), edgecolors="none"))
    if st["cell"] and len(sc.edges):
        ax.add_collection3d(Line3DCollection(_to_plot(sc.edges), colors="#333333", linewidths=0.8))

    def arrow(v0, v1, col, label, lw=1.6):
        a0, a1 = _to_plot(np.array(v0, float)), _to_plot(np.array(v1, float))
        ax.quiver(*a0, *(a1 - a0), color=col, arrow_length_ratio=0.08, linewidth=lw)
        ax.text(*(a1 + 0.04 * (a1 - a0)), label, color=col)

    if sc.kind and len(sc.edges):
        corner = sc.edges[0, 0]
        for name, vec in zip("abc", sc.cell.T):
            if sc.dim == 2 and name == "c":
                vec = vec / np.linalg.norm(vec) * min(np.linalg.norm(sc.cell[:, 0]), 0.5 * np.linalg.norm(vec))
            if sc.dim == 1 and name != "a":
                continue
            arrow(corner, corner + vec, _COL[name], name, 2.4)
    xd = 1.7 * R
    if st["plane"]:
        quad = _to_plot(np.array([[xd, -R, -R], [xd, R, -R], [xd, R, R], [xd, -R, R]]))
        ax.add_collection3d(Poly3DCollection([quad], facecolors=(0.35, 0.45, 0.65, 0.15),
                                             edgecolors=(0.35, 0.45, 0.65, 0.9), linewidths=0.9))
        ax.text(*_to_plot([xd, -R, -1.12 * R]), "detector", color="#33447a")
    if st["axes"]:
        arrow([-1.5 * R, 0, 0], [xd + 0.3 * R, 0, 0], "#1f77b4", "beam  +x", 1.8)
        arrow([xd, 0, 0], [xd, 0.9 * R, 0], "#33447a", "y")
        arrow([xd, 0, 0], [xd, 0, 0.9 * R], "#33447a", "z")
        if mode == 2:
            ad = np.array([0.0, np.cos(np.radians(psi_H)), np.sin(np.radians(psi_H))])
            arrow(-1.0 * R * ad, 1.0 * R * ad, "#ff7f0e", "fibre axis (field)", 2.0)
        elif mode == 3:
            ax.text(*_to_plot([-1.5 * R, 0, 0.1 * R]), "fibre axis = beam", color="#ff7f0e")
    L = 1.5 * R
    ax.set_xlim(-L, L)
    ax.set_ylim(-L, L)
    ax.set_zlim(-L, L)
    ax.set_box_aspect((1, 1, 1))
    ax.set_axis_off()


def _detector_spots(sc, mode, psi_H):
    """(positions (n, 2) on the detector in (y, z), relative weight (n), ring radii or None) for the mode."""
    if sc.G.shape[1] == 0:
        return np.zeros((0, 2)), np.zeros(0), None
    G = sc.G
    w = np.asarray(sc.weight, float)
    w = w / max(float(w.max()), 1e-300)
    g = np.linalg.norm(G, axis=0)
    if mode == 0:                                                  # powder: rings |q| = |G|
        return np.zeros((0, 2)), w, g
    if mode == 3:                                                  # about the beam: rings of radius G_perp, only those with
        sel = np.abs(G[0]) <= max(3.0 * sc.tolerance, 1e-6)        # G along the beam ~ 0 reach the detector plane (q_beam = 0)
        return np.zeros((0, 2)), w[sel], np.sqrt(np.maximum(g * g - G[0] ** 2, 0.0))[sel]
    if mode == 2:                                                  # about the field axis: G_par along it, +-G_perp across
        ax = np.array([0.0, np.cos(np.radians(psi_H)), np.sin(np.radians(psi_H))])
        gpar = ax @ G
        gper = np.sqrt(np.maximum(g * g - gpar**2, 0.0))
        a2 = ax[1:]
        e2 = np.array([-a2[1], a2[0]])
        P = np.vstack([gpar[:, None] * a2 + gper[:, None] * e2, gpar[:, None] * a2 - gper[:, None] * e2])
        return P, np.concatenate([w, w]), None
    on = sc.on_detector                                            # one crystallite: the reflections the plugin evaluates
    return sc.det[:, on].T, w[on], None                            # (spots on the detector plane, as in pySCAtter)


def _draw_detector(ax, sc, mode, psi_H):
    P, w, rings = _detector_spots(sc, mode, psi_H)
    g = np.linalg.norm(sc.G, axis=0) if sc.G.shape[1] else np.zeros(0)
    qlim = 1.15 * float(np.sort(g)[min(len(g) - 1, 24)]) if len(g) else 1.0
    if mode == 1 and len(P):
        qlim = max(1.15 * float(np.linalg.norm(P, axis=1).max()), 1e-3)
    if rings is not None:
        t = np.linspace(0, 2 * np.pi, 200)
        for r, wi in zip(rings, w):
            if 1e-9 < r <= qlim:
                ax.plot(r * np.cos(t), r * np.sin(t), color="#C8553D", alpha=0.15 + 0.7 * wi, lw=0.6 + 1.6 * wi)
    elif len(P):
        keep = np.linalg.norm(P, axis=1) <= qlim
        ax.scatter(P[keep, 0], P[keep, 1], s=8 + 120 * np.sqrt(w[keep]), c="#C8553D", alpha=0.8, edgecolors="none")
    if mode == 2:
        a2 = np.array([np.cos(np.radians(psi_H)), np.sin(np.radians(psi_H))])
        ax.annotate("", xy=qlim * a2, xytext=-qlim * a2, arrowprops=dict(arrowstyle="<->", color="#ff7f0e"))
    ax.axhline(0, color="0.8", lw=0.6)
    ax.axvline(0, color="0.8", lw=0.6)
    ax.plot([0], [0], "k+")
    ax.set_xlim(-qlim, qlim)
    ax.set_ylim(-qlim, qlim)
    ax.set_aspect("equal")
    ax.set_xlabel("q_y (1/nm)  [detector, horizontal]")
    ax.set_ylabel("q_z (1/nm)  [vertical]")
    ax.set_title("reciprocal lattice on the detector" if mode != 0 else "powder rings at |G|", fontsize=9)


def _title(kw):
    lat = LATTICE_NAMES[int(kw.get("lattice", 5))]
    pt = kw.get("particle")
    extra = f"; particle: {pt['name']}" if pt else ""
    return f"{lat}, a = {kw.get('a', 30.0):g} nm\n{ORIENTATIONS[int(kw.get('orientation', 0))]}{extra}"


def draw(fig=None, view=None, bottom=0.05, reuse=None, **kw):
    """Draw the lattice into a matplotlib figure (created if None) and return it. Keywords as of
    :func:`lattice_sq` (``lattice`` is the index into LATTICE_NAMES), plus ``ncell`` (cells per direction)."""
    import matplotlib.pyplot as plt

    st = dict(_STYLE, **{k: kw.pop(k) for k in list(kw) if k in _STYLE})
    sc, mode, psi_H, _p = scene(**kw)
    if fig is None:
        fig = plt.figure(figsize=(11.5, 6.2))
    if reuse is None:
        fig.clear()
        ax3 = fig.add_subplot(1, 2, 1, projection="3d")
        ax2 = fig.add_subplot(1, 2, 2)
    else:                                                   # redraw into the same axes: a 3D axes that is removed
        ax3, ax2 = reuse                                    # keeps its mouse handlers on the canvas and they then fail
        ax3.clear()
        ax2.clear()
    fig._lv_axes = (ax3, ax2)
    _draw_real(ax3, sc, mode, psi_H, st)
    ax3.view_init(elev=18, azim=-62) if view is None else ax3.view_init(elev=view[0], azim=view[1])
    ax3.set_title(_title(kw), fontsize=10)
    _draw_detector(ax2, sc, mode, psi_H)
    for n in sc.notes[:2]:
        fig.text(0.01, bottom - 0.04 - 0.03 * sc.notes.index(n), n, fontsize=8, color="0.35")
    fig.subplots_adjust(left=0.0, right=0.96, top=0.90, bottom=bottom, wspace=0.05)
    return fig


def show(block=False, **kw):
    """Window with the picture and controls (cells per direction, rotation about the zone axis, direction of the
    field axis, check boxes); the mouse rotates the 3D view. Returns the figure."""
    import matplotlib.pyplot as plt
    from matplotlib.widgets import CheckButtons, Slider

    fig = plt.figure(figsize=(11.5, 7.4))
    state = {"kw": dict(kw), "st": dict(_STYLE), "drawn": False}
    fig.canvas.manager.set_window_title("lattice (pySCAtter): " + _title(kw)) if fig.canvas.manager else None
    fig._lv_axes = (fig.add_subplot(1, 2, 1, projection="3d"), fig.add_subplot(1, 2, 2))   # reused by every redraw

    def redraw(*_):
        axes = getattr(fig, "_lv_axes", None)
        view = (axes[0].elev, axes[0].azim) if state["drawn"] else None
        state["drawn"] = True
        kw2 = dict(state["kw"], **state["st"])
        for t in list(fig.texts):
            t.remove()
        draw(fig=fig, view=view, bottom=0.30, reuse=axes, **kw2)
        fig.canvas.draw_idle()

    rows = [("cells", "ncell", 1, 4, state["kw"].get("ncell", 2), True),
            ("psi_zone [deg]", "psi_zone", -180, 180, state["kw"].get("psi_zone", 0.0), False),
            ("psi_H [deg]", "psi_H", -180, 180, state["kw"].get("psi_H", 0.0), False)]
    sl = []
    for i, (label, key, lo, hi, val, integer) in enumerate(rows):
        sax = fig.add_axes([0.12, 0.215 - i * 0.045, 0.34, 0.03])
        sax._ctl = True
        s = Slider(sax, label, lo, hi, valinit=val, valstep=1 if integer else None)
        s.on_changed(lambda v, k=key, ig=integer: (state["kw"].__setitem__(k, int(round(v)) if ig else float(v)), redraw()))
        sl.append(s)
    cax = fig.add_axes([0.58, 0.04, 0.2, 0.17])
    cax._ctl = True
    cb = CheckButtons(cax, ["particles", "cell edges", "detector plane", "beam / axes"], [True, True, True, True])
    keys = ["particles", "cell", "plane", "axes"]
    cb.on_clicked(lambda lab: (state["st"].__setitem__(keys[["particles", "cell edges", "detector plane",
                                                              "beam / axes"].index(lab)],
                                                       not state["st"][keys[["particles", "cell edges", "detector plane",
                                                                              "beam / axes"].index(lab)]]), redraw()))
    fig._lv_controls = (sl, cb)
    redraw()
    plt.show(block=block)
    return fig


def preview_vector(vec, names, block=False, context=None):
    """F3 hook: open the view for the parameter vector ``vec`` (order ``names`` = PARAMETERS of the plugin)."""
    from . import lattice_sq as _ls

    kw = dict(zip(names, vec)) if vec is not None else {}
    for k in ("lattice", "peak_shape", "broadening", "orientation", "hkl_max", "npsi"):
        if k in kw:
            kw[k] = int(round(kw[k]))
    ff = (context or {}).get("ff")
    if ff:
        kw["particle"] = particle_from_ff(*ff)                  # None if the form factor has no picture
    return show(block=block, **kw)
