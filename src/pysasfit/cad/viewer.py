"""Matplotlib display of the model, I(q) and 2D detector patterns."""
from __future__ import annotations

import os

import numpy as np

ACCENT = "#3A3F47"      # pyCADsas tile colour (graphite): curves
MODEL = "#7C9AB8"       # steel blue: the model
ORANGE = "#E09F1F"      # amber accent of the logo: markers


# ----------------------------------------------------------------------
# small z-buffered software renderer (no OpenGL needed; numba makes it fast)
# ----------------------------------------------------------------------
try:
    if os.environ.get("PYCADSAS_NO_NUMBA"):
        raise ImportError("numba disabled")
    from numba import njit
except Exception:                                    # pragma: no cover
    def njit(*a, **k):
        if len(a) == 1 and callable(a[0]):
            return a[0]
        return lambda f: f


@njit(cache=True)
def _raster(V, T, shade, cols, tid, W, H, zbuf, img, idb):
    """z-buffered flat-shaded triangles: colour cols[t] * shade[t]; idb gets the surface id tid[t]."""
    for t in range(T.shape[0]):
        a, b, c = T[t, 0], T[t, 1], T[t, 2]
        x0, y0, z0 = V[a, 0], V[a, 1], V[a, 2]
        x1, y1, z1 = V[b, 0], V[b, 1], V[b, 2]
        x2, y2, z2 = V[c, 0], V[c, 1], V[c, 2]
        den = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2)
        if abs(den) < 1e-12:
            continue
        xmin = max(int(np.floor(min(x0, min(x1, x2)))), 0)
        xmax = min(int(np.ceil(max(x0, max(x1, x2)))), W - 1)
        ymin = max(int(np.floor(min(y0, min(y1, y2)))), 0)
        ymax = min(int(np.ceil(max(y0, max(y1, y2)))), H - 1)
        s = shade[t]
        for py in range(ymin, ymax + 1):
            for px in range(xmin, xmax + 1):
                fx, fy = px + 0.5, py + 0.5
                l0 = ((y1 - y2) * (fx - x2) + (x2 - x1) * (fy - y2)) / den
                l1 = ((y2 - y0) * (fx - x2) + (x0 - x2) * (fy - y2)) / den
                l2 = 1.0 - l0 - l1
                if l0 >= -1e-9 and l1 >= -1e-9 and l2 >= -1e-9:
                    z = l0 * z0 + l1 * z1 + l2 * z2
                    if z > zbuf[py, px]:
                        zbuf[py, px] = z
                        img[py, px, 0] = cols[t, 0] * s
                        img[py, px, 1] = cols[t, 1] * s
                        img[py, px, 2] = cols[t, 2] * s
                        img[py, px, 3] = 1.0
                        idb[py, px] = tid[t]


@njit(cache=True)
def _lines(S, W, H, zbuf, img, col, bias, width):
    for k in range(S.shape[0]):
        x0, y0, z0, x1, y1, z1 = S[k, 0, 0], S[k, 0, 1], S[k, 0, 2], S[k, 1, 0], S[k, 1, 1], S[k, 1, 2]
        n = int(max(abs(x1 - x0), abs(y1 - y0))) * 2 + 2
        for i in range(n + 1):
            u = i / n
            x, y, z = x0 + u * (x1 - x0), y0 + u * (y1 - y0), z0 + u * (z1 - z0)
            for dy in range(-width, width + 1):
                for dx in range(-width, width + 1):
                    px, py = int(x) + dx, int(y) + dy
                    if 0 <= px < W and 0 <= py < H and z + bias >= zbuf[py, px]:
                        img[py, px, 0], img[py, px, 1], img[py, px, 2], img[py, px, 3] = col[0], col[1], col[2], 1.0


def view_matrix(azim, elev):
    """Rows x', y', z' of the camera frame (x' right, y' up, z' towards the viewer); world z is up."""
    az, el = np.radians(azim), np.radians(np.clip(elev, -89.5, 89.5))
    z = np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
    x = np.cross([0, 0, 1.0], z); x /= np.linalg.norm(x)
    return np.stack([x, np.cross(z, x), z])


#: how the bodies are shown (ModelView.mode)
MODES = {
    "solid": "all opaque",
    "xray": "selection opaque, others transparent",
    "isolate": "selection only",
    "glass": "all transparent",
}
HIGHLIGHT = np.array([0.91, 0.20, 0.45])          # outline of the selection (magenta, visible on any colour map)
PLANE = np.array([0.88, 0.62, 0.12])              # cutting plane of the Slice panel (amber)
GHOST_ALPHA = {"xray": 0.16, "glass": 0.24}


def _as_model(P):
    if hasattr(P, "surfaces"):
        return P
    from .bodies import Model
    return Model.from_polyhedron(P)


class ModelView:
    """Shaded orthographic view of a model (a Polyhedron or a :class:`~pysasfit.cad.bodies.Model` of several bodies)
    with sharp edges; drag = rotate, scroll = zoom, r = reset, click = select a body (``on_pick``).

    Every surface (outside of a body, wall of a void) has its own colour (:meth:`set_colours`); :attr:`mode`
    (:data:`MODES`) shows the selected surfaces opaque and the others transparent, only the selection, or all
    transparent; :attr:`outline` draws the edges and the silhouette of the selection on top of everything, so it can
    be found also inside other bodies."""

    def __init__(self, P, ax=None, azim=-55.0, elev=28.0, color=MODEL, edge_angle=25.0,
                 size=520, interactive=True):
        import matplotlib.pyplot as plt
        import trimesh
        from matplotlib.colors import to_rgb
        self.P = P
        self.model = M = _as_model(P)
        self.size = size or 520
        self.azim0, self.elev0 = azim, elev
        self.azim, self.elev, self.zoom = azim, elev, 1.0
        self.model_R = np.eye(3)           # orientation of the particle in the laboratory frame (z = beam)
        self.mode, self.outline = "solid", True
        self.selected = set()              # surface indices
        self.plane = None                  # (4, 3) corners of the cutting plane (Slice panel), model coordinates
        self.on_pick = None                # callable(surface index or -1)
        ns = len(M.surfaces)
        self.colours = np.tile(np.array(to_rgb(color)), (ns, 1))
        self.surface_visible = np.ones(ns, bool)
        Vs, Ts, sid, E, Es, adj, adjv = [], [], [], [], [], [], []
        base = 0
        for k, s in enumerate(M.surfaces):
            V = s.poly.vertices + s.d
            T = s.poly.triangles
            tm = trimesh.Trimesh(V, T, process=False)
            fa = tm.face_adjacency
            sharp = tm.face_adjacency_angles > np.radians(edge_angle)
            e = V[tm.face_adjacency_edges[sharp]] if sharp.any() else np.zeros((0, 2, 3))
            if len(e) > 20000:
                e = e[:: len(e) // 20000 + 1]
            Vs.append(V)
            Ts.append(T + base)
            nt0 = sum(len(t) for t in Ts[:-1])
            adj.append(fa + nt0)
            adjv.append(tm.face_adjacency_edges + base)
            sid.append(np.full(len(T), k))
            E.append(e)
            Es.append(np.full(len(e), k))
            base += len(V)
        self.V, self.T = np.vstack(Vs), np.vstack(Ts)
        self.tri_surface = np.concatenate(sid)
        self.edges, self.edge_surface = np.concatenate(E), np.concatenate(Es)
        self.adj_faces, self.adj_verts = np.vstack(adj), np.vstack(adjv)
        n = np.cross(self.V[self.T[:, 1]] - self.V[self.T[:, 0]], self.V[self.T[:, 2]] - self.V[self.T[:, 0]])
        self.normals = n / (np.linalg.norm(n, axis=1)[:, None] + 1e-300)
        self.rmax = M.rmax
        self._ids = None                   # surface id per pixel of the last render
        self._ss = 2
        self.ax = ax if ax is not None else plt.figure(figsize=(5, 5)).add_subplot()
        self.ax.set_axis_off()
        self.im = self.ax.imshow(self.render(self.size, 2), interpolation='bilinear')
        self.triad = [self.ax.plot([], [], '-', lw=1.6, color=c, transform=self.ax.transAxes)[0]
                      for c in ('#d62728', '#2ca02c', '#1f77b4')]
        self.labels = [self.ax.text(0, 0, l, color=c, fontsize=8, transform=self.ax.transAxes, ha='center', va='center')
                       for l, c in zip('xyz', ('#d62728', '#2ca02c', '#1f77b4'))]
        self.legend = self.ax.text(0.01, 0.99, "", transform=self.ax.transAxes, ha='left', va='top', fontsize=8,
                                   family='monospace')
        self._update_triad()
        self._drag = None
        if interactive:
            c = self.ax.figure.canvas
            c.mpl_connect('button_press_event', self._press)
            c.mpl_connect('button_release_event', self._release)
            c.mpl_connect('motion_notify_event', self._motion)
            c.mpl_connect('scroll_event', self._scroll)
            c.mpl_connect('key_press_event', self._key)
            c.mpl_connect('resize_event', self._resized)

    # -- appearance ----------------------------------------------------
    def set_colours(self, colours, redraw=True):
        """RGB (0..1) per surface (shape (n_surfaces, 3)), e.g. from the SLDs through a colour map."""
        self.colours = np.asarray(colours, float).reshape(len(self.model.surfaces), 3)
        if redraw:
            self.redraw()

    def set_display(self, mode=None, selected=None, outline=None, visible=None, redraw=True):
        """mode: a key of :data:`MODES`; selected: surface indices; visible: bool per surface."""
        if mode is not None:
            self.mode = mode if mode in MODES else "solid"
        if selected is not None:
            self.selected = set(int(k) for k in selected)
        if outline is not None:
            self.outline = bool(outline)
        if visible is not None:
            self.surface_visible = np.asarray(visible, bool)
        if redraw:
            self.redraw()

    def set_plane(self, corners, redraw=True):
        """Show the cutting plane of the Slice panel as a frame (corners (4, 3) in model coordinates; None: off)."""
        self.plane = None if corners is None else np.asarray(corners, float).reshape(4, 3)
        if redraw:
            self.redraw()

    def set_legend(self, entries):
        """[(text, rgb)] shown at the top left (one line per body)."""
        self.legend.set_text("\n".join(t for t, _c in entries))
        # one coloured square per line in front of the text
        for a in getattr(self, "_legend_marks", []):
            a.remove()
        self._legend_marks = []
        for i, (_t, c) in enumerate(entries):
            self._legend_marks.append(self.ax.text(0.0, 0.99, "\n" * i + "■", transform=self.ax.transAxes,
                                                   ha='right', va='top', fontsize=8, family='monospace', color=c))
        self.ax.figure.canvas.draw_idle()

    # -- rendering -----------------------------------------------------
    def set_orientation(self, R):
        """Show the particle rotated by R (r -> R r) in the laboratory frame; the triad shows the lab axes."""
        self.model_R = np.asarray(R, float)
        self.redraw()

    def _resized(self, _event=None):
        """Re-render at the size of the axes (sharp image on any window size)."""
        try:
            bb = self.ax.get_window_extent()
            new = int(max(160, min(bb.width, bb.height)))
        except Exception:  # noqa: BLE001
            return
        if abs(new - self.size) > 12:
            self.size = new
            self.redraw()

    def _sets(self):
        """(opaque, ghost) surface masks of the current mode."""
        vis = self.surface_visible.copy()
        sel = np.zeros(len(vis), bool)
        for k in self.selected:
            if 0 <= k < len(sel):
                sel[k] = True
        sel &= vis
        if self.mode == "solid" or not sel.any() and self.mode in ("xray", "isolate"):
            return vis, np.zeros_like(vis)
        if self.mode == "xray":
            return sel, vis & ~sel
        if self.mode == "isolate":
            return sel, np.zeros_like(vis)
        return np.zeros_like(vis), vis                                   # glass

    def render(self, size=None, ss=2, edges=True):
        size = size or self.size
        N = int(size * ss)
        R = view_matrix(self.azim, self.elev) @ self.model_R
        scale = 0.46 * N * self.zoom / self.rmax

        def project(P):
            Pc = P @ R.T
            out = np.empty_like(Pc)
            out[..., 0] = N / 2 + Pc[..., 0] * scale
            out[..., 1] = N / 2 - Pc[..., 1] * scale
            out[..., 2] = Pc[..., 2] * scale
            return out

        Vs = np.ascontiguousarray(project(self.V))
        nz = self.normals @ R.T
        L = np.array([-0.35, 0.45, 0.82]); L /= np.linalg.norm(L)
        shade = 0.30 + 0.70 * np.clip(nz @ L, 0, 1)
        front = nz[:, 2] > 0
        cols = np.ascontiguousarray(self.colours[self.tri_surface])
        tid = np.ascontiguousarray(self.tri_surface.astype(np.int64))
        opaque, ghost = self._sets()
        edge_col = np.array([0.08, 0.06, 0.20])
        width = max(ss // 2, 0)

        def draw(tri_mask, surf_mask):
            zb = np.full((N, N), -1e30)
            im = np.zeros((N, N, 4))
            ib = np.full((N, N), -1, np.int64)
            m = tri_mask & front
            _raster(Vs, np.ascontiguousarray(self.T[m]), np.ascontiguousarray(shade[m]),
                    np.ascontiguousarray(cols[m]), np.ascontiguousarray(tid[m]), N, N, zb, im, ib)
            if edges and len(self.edges):
                em = surf_mask[self.edge_surface]
                if em.any():
                    _lines(np.ascontiguousarray(project(self.edges[em])), N, N, zb, im, edge_col, 0.012 * N, width)
            return zb, im, ib

        zb, img, ids = draw(opaque[self.tri_surface], opaque)
        # transparent surfaces: each one rendered on its own (its front side and edges), blended order-independently
        # (weighted average of the colours, coverage 1 - prod(1 - alpha)) in front of the opaque image
        gk = np.where(ghost)[0]
        if len(gk):
            acc = np.zeros((N, N, 3))
            wsum = np.zeros((N, N))
            keep = np.ones((N, N))
            for k in gk:
                one = np.zeros(len(ghost), bool)
                one[k] = True
                z1, im1, ib1 = draw(self.tri_surface == k, one)
                a = GHOST_ALPHA.get(self.mode, 0.2) * (2.2 if self.mode == "glass" and k in self.selected else 1.0)
                hit = (im1[..., 3] > 0) & (z1 >= zb - 1e-9)
                acc[hit] += a * im1[hit, :3]
                wsum[hit] += a
                keep[hit] *= (1.0 - a)
                ids = np.where((ib1 >= 0) & (z1 > zb) & (ids < 0), ib1, ids)
            cov = 1.0 - keep
            ghost_rgb = acc / np.maximum(wsum, 1e-12)[..., None]
            base_a = img[..., 3:4]
            prem = img[..., :3] * base_a * (1 - cov[..., None]) + ghost_rgb * cov[..., None]
            alpha = base_a[..., 0] * (1 - cov) + cov
            img = np.concatenate([prem / np.maximum(alpha, 1e-12)[..., None], alpha[..., None]], -1)
        # the cutting plane of the Slice panel: a frame (hidden behind opaque bodies) and its cut through them on top
        if self.plane is not None:
            c = self.plane
            frame = np.array([[c[i], c[(i + 1) % 4]] for i in range(4)])
            grid = [[c[0] + t * (c[1] - c[0]), c[3] + t * (c[2] - c[3])] for t in (0.25, 0.5, 0.75)] + \
                   [[c[0] + t * (c[3] - c[0]), c[1] + t * (c[2] - c[1])] for t in (0.25, 0.5, 0.75)]
            _lines(np.ascontiguousarray(project(frame)), N, N, zb, img, PLANE, 0.01 * N, max(ss // 2, 1))
            _lines(np.ascontiguousarray(project(np.array(grid))), N, N, zb, img, PLANE * 0.5 + 0.5, 0.01 * N, 0)
        # outline of the selection on top of everything: sharp edges and silhouette
        sel = np.zeros(len(opaque), bool)
        for k in self.selected:
            if 0 <= k < len(sel):
                sel[k] = self.surface_visible[k]
        if self.outline and sel.any():
            segs = [self.edges[sel[self.edge_surface]]]
            fa = self.adj_faces
            m = sel[self.tri_surface[fa[:, 0]]] & (front[fa[:, 0]] != front[fa[:, 1]])
            if m.any():
                segs.append(self.V[self.adj_verts[m]])
            S = np.concatenate(segs)
            if len(S):
                _lines(np.ascontiguousarray(project(S)), N, N, zb, img, HIGHLIGHT, 1e30, max(ss // 2, 1))
        self._ids, self._ss = ids, ss
        if ss > 1:                                     # box-filter anti-aliasing (premultiplied alpha)
            img[..., :3] *= img[..., 3:]
            img = img.reshape(size, ss, size, ss, 4).mean((1, 3))
            img[..., :3] /= np.maximum(img[..., 3:], 1e-9)
        return np.clip(img, 0, 1)

    def redraw(self, fast=False):
        self.im.set_data(self.render(self.size if not fast else self.size // 2, 1 if fast else 2, edges=True))
        self._update_triad()
        self.ax.figure.canvas.draw_idle()

    def pick(self, x, y):
        """Surface at the image position (x, y) (data coordinates of the axes, as in a mouse event), -1: none."""
        if self._ids is None or x is None or y is None:
            return -1
        n = self._ids.shape[0]
        f = n / self.im.get_array().shape[0]
        i, j = int(y * f + 0.5 * f), int(x * f + 0.5 * f)
        if 0 <= i < n and 0 <= j < n:
            return int(self._ids[i, j])
        return -1

    def _update_triad(self):
        R = view_matrix(self.azim, self.elev)
        o = np.array([0.10, 0.10])
        for k, (ln, tx) in enumerate(zip(self.triad, self.labels)):
            d = R[:2, k] * 0.085
            ln.set_data([o[0], o[0] + d[0]], [o[1], o[1] + d[1]])
            tx.set_position((o[0] + 1.45 * d[0], o[1] + 1.45 * d[1]))

    # -- mouse / keys ---------------------------------------------------
    def _press(self, e):
        if e.inaxes is self.ax and e.button == 1:
            self._drag = (e.x, e.y, self.azim, self.elev)
            self._moved = False

    def _release(self, e):
        if self._drag is not None:
            x0, y0 = self._drag[:2]
            self._drag = None
            if not self._moved and e.inaxes is self.ax and abs((e.x or x0) - x0) + abs((e.y or y0) - y0) < 4:
                self.redraw()                        # full resolution, also refreshes the id buffer
                k = self.pick(e.xdata, e.ydata)
                if self.on_pick is not None:
                    self.on_pick(k)
                return
            self.redraw()

    def _motion(self, e):
        if self._drag is not None and e.x is not None:
            x0, y0, a0, el0 = self._drag
            if abs(e.x - x0) + abs(e.y - y0) >= 4:
                self._moved = True
            if self._moved:
                self.azim = a0 - 0.5 * (e.x - x0)
                self.elev = float(np.clip(el0 - 0.5 * (e.y - y0), -89.5, 89.5))
                self.redraw(fast=True)

    def _scroll(self, e):
        if e.inaxes is self.ax:
            self.zoom = float(np.clip(self.zoom * (1.15 if e.button == 'up' else 1 / 1.15), 0.3, 8))
            self.redraw()

    def _key(self, e):
        if e.key == 'r':
            self.azim, self.elev, self.zoom = self.azim0, self.elev0, 1.0
            self.redraw()


def sld_colours(values, cmap=None, vmin=None, vmax=None):
    """RGB per value from a colour map; equal SLDs get equal colours. Returns (colours, (vmin, vmax))."""
    v = np.asarray(values, float)
    lo = np.nanmin(v) if vmin is None else vmin
    hi = np.nanmax(v) if vmax is None else vmax
    from ..core import colormaps                 # registers the pySASfit maps; default CET-L20

    cm = colormaps.get(cmap or colormaps.DEFAULT)
    if not np.isfinite(lo) or hi - lo < 1e-12 * max(1.0, abs(hi)):
        x = np.full(len(v), 0.6)
        lo, hi = lo - 1, hi + 1
    else:
        x = 0.12 + 0.76 * np.clip((v - lo) / (hi - lo), 0, 1)   # keep away from the darkest / lightest ends
    return np.array([cm(t)[:3] for t in x]), (lo, hi)


def plot_model(P, ax=None, **kw):
    """Draw the polyhedron into a 2D axes (interactive on GUI backends). Returns the ModelView."""
    return ModelView(P, ax, **kw)


def plot_iq(q, I, ax=None, label=None, ylabel='I(q) / cm$^{-1}$', **kw):
    import matplotlib.pyplot as plt
    if ax is None:
        ax = plt.figure().add_subplot()
    ax.loglog(q, I, color=kw.pop('color', ACCENT), lw=1.8, label=label, **kw)
    ax.set_xlabel('q / nm$^{-1}$')
    ax.set_ylabel(ylabel)
    ax.grid(True, which='both', alpha=0.25)
    return ax


def plot_pattern2d(qmax, Pimg, ax=None, vmin_decades=6, cmap=None):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    if ax is None:
        ax = plt.figure().add_subplot()
    vmax = Pimg.max()
    from ..core import colormaps

    im = ax.imshow(np.maximum(Pimg, vmax * 10.0 ** -vmin_decades), origin='lower',
                   cmap=colormaps.get(cmap or colormaps.DEFAULT),
                   extent=(-qmax, qmax, -qmax, qmax), norm=LogNorm(vmin=vmax * 10.0 ** -vmin_decades, vmax=vmax))
    ax.set_xlabel('q$_x$ / nm$^{-1}$'); ax.set_ylabel('q$_y$ / nm$^{-1}$')
    ax.figure.colorbar(im, ax=ax, label='I / cm$^{-1}$', fraction=0.046)
    return ax


def report_figure(P, q, I, I2d=None, qmax2d=None, title=None):
    """Composite figure: model | I(q) | (optional) detector pattern."""
    import matplotlib.pyplot as plt
    ncol = 3 if I2d is not None else 2
    fig = plt.figure(figsize=(5.2 * ncol, 4.6), constrained_layout=True)
    mv = plot_model(P, fig.add_subplot(1, ncol, 1))
    ax = fig.add_subplot(1, ncol, 2)
    plot_iq(q, I, ax)
    ax.axvline(np.pi / P.rg, color=ORANGE, ls=':', lw=1)
    ax.text(np.pi / P.rg, ax.get_ylim()[0], r'  $\pi/R_g$', color=ORANGE, va='bottom', fontsize=8)
    ax.set_title(f'V = {P.volume:.4g} nm$^3$,  R$_g$ = {P.rg:.4g} nm', fontsize=10)
    if I2d is not None:
        plot_pattern2d(qmax2d, I2d, fig.add_subplot(1, ncol, 3))
    if title:
        fig.suptitle(title)
    fig._modelview = mv                    # keep the event handlers alive
    return fig
