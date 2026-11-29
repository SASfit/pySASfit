"""Polyhedron preprocessing for Wuttke's form-factor method.

The surface of a closed, outward-oriented triangle mesh is reduced to

* planar faces (adjacent coplanar triangles are merged), and
* for every face the *directed boundary edges* (an edge shared by two triangles
  of the same face cancels, so no explicit polygon outline is needed).

Everything is stored relative to the centre of mass, which keeps the phases
small and the numerics stable.  Lengths are in nm (see :func:`pysasfit.cad.io.load`).
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np


@dataclass
class Polyhedron:
    # triangle mesh (centred, outward oriented) -- kept for display
    vertices: np.ndarray          # (n,3)
    triangles: np.ndarray         # (m,3) int
    tri_group: np.ndarray         # (m,) face id of every triangle
    # planar faces
    gn: np.ndarray                # (G,3) outward unit normals
    gc: np.ndarray                # (G,3) face centroids
    gA: np.ndarray                # (G,) areas
    gJ: np.ndarray                # (G,3,3) in-plane second moments about gc
    gR: np.ndarray                # (G,) max distance vertex-centroid
    goff: np.ndarray              # (G+1,) offsets into the edge arrays
    # boundary edges, sorted by face
    em: np.ndarray                # (E,3) edge mid points
    ev: np.ndarray                # (E,3) edge vectors (counter-clockwise seen from outside)
    # body properties
    volume: float
    Q: np.ndarray                 # (3,3) second moment  int r r^T dV  about the centroid
    offset: np.ndarray            # original position of the centroid
    watertight: bool = True
    n_bodies: int = 1             # separate solid bodies (closed surfaces enclosing material; ONE common SLD)
    n_cavities: int = 0           # closed inner surfaces bounding a void (counted with negative volume)
    n_nested: int = 0             # solid bodies lying completely inside another solid body (volume counted twice)
    flipped: int = 0              # surfaces whose orientation in the file was wrong and has been reversed

    # ------------------------------------------------------------------
    @property
    def n_faces(self):
        return len(self.gA)

    @property
    def n_edges(self):
        return len(self.ev)

    @property
    def surface(self):
        return float(self.gA.sum())

    @property
    def rg(self):
        """Orientation-averaged radius of gyration (homogeneous body)."""
        return float(np.sqrt(np.trace(self.Q) / self.volume))

    @property
    def dmax(self):
        """Largest vertex-vertex distance bound (2 * max |r|)."""
        return float(2 * np.linalg.norm(self.vertices, axis=1).max())

    @property
    def rmax(self):
        return float(np.linalg.norm(self.vertices, axis=1).max())

    def summary(self) -> str:
        ext = self.vertices.max(0) - self.vertices.min(0)
        return (f"{len(self.vertices)} vertices, {len(self.triangles)} triangles -> "
                f"{self.n_faces} planar faces, {self.n_edges} boundary edges\n"
                f"volume = {self.volume:.6g} nm^3, surface = {self.surface:.6g} nm^2, "
                f"Rg = {self.rg:.6g} nm\n"
                f"bounding box = {ext[0]:.4g} x {ext[1]:.4g} x {ext[2]:.4g} nm"
                + ("" if not self.n_cavities else f"\n{self.n_cavities} inner void(s) (cavities)")
                + ("" if not self.flipped else f"\n{self.flipped} surface(s) with reversed orientation corrected")
                + ("" if self.watertight else "\nWARNING: mesh is not watertight")
                + ("" if self.n_bodies <= 1 else
                   f"\nWARNING: {self.n_bodies} separate bodies are treated as ONE particle with one SLD; "
                   "regions where bodies overlap count twice (see README: overlapping bodies)")
                + ("" if not self.n_nested else
                   f"\nWARNING: {self.n_nested} body/bodies lie completely inside another body: their volume "
                   "is counted twice (density 2). Model a core inside a shell as a shell with a void plus the core."))

    # ------------------------------------------------------------------
    @classmethod
    def from_mesh(cls, vertices, triangles, merge_coplanar=True, plane_tol=1e-6):
        import trimesh

        # process=True merges duplicate vertices; NOT validate=True: that also calls fix_normals, which turns
        # the inward-pointing surface of a void outward (a hollow particle would become solid + solid)
        mesh = trimesh.Trimesh(np.asarray(vertices, float), np.asarray(triangles, int), process=True)
        mesh.update_faces(_cancel_coincident(np.asarray(mesh.faces)))
        mesh.update_faces(mesh.nondegenerate_faces())
        mesh.remove_unreferenced_vertices()
        watertight = _closed(mesh.faces)
        if not watertight:
            trimesh.repair.fill_holes(mesh)
            watertight = _closed(mesh.faces)
        if not watertight:
            warnings.warn("mesh is not watertight: Wuttke's method needs a closed surface; "
                          "results may be wrong", RuntimeWarning)

        V = np.array(mesh.vertices, float)
        T, orient = orient_surfaces(mesh)
        a, b, c = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]

        # volume and centre of mass from signed tetrahedra
        sv = np.einsum('ij,ij->i', a, np.cross(b, c)) / 6.0
        vol = sv.sum()
        if vol <= 0:
            raise ValueError("the model encloses no volume (only voids or a surface that is not closed)")
        com = (sv[:, None] * (a + b + c) / 4).sum(0) / vol
        V = V - com
        a, b, c = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
        sv = np.einsum('ij,ij->i', a, np.cross(b, c)) / 6.0
        s = a + b + c
        Q = (sv[:, None, None] / 20.0 * (np.einsum('ni,nj->nij', a, a) + np.einsum('ni,nj->nij', b, b)
                                          + np.einsum('ni,nj->nij', c, c) + np.einsum('ni,nj->nij', s, s))).sum(0)

        # ---- planar faces ------------------------------------------------
        m = len(T)
        nrm_t = np.cross(b - a, c - a)
        area_t = 0.5 * np.linalg.norm(nrm_t, axis=1)
        nrm_t = nrm_t / (2 * area_t)[:, None]
        label = np.arange(m)
        if merge_coplanar:
            tm = trimesh.Trimesh(V, T, process=False)
            for facet in tm.facets:
                label[facet] = facet[0]
        _, label = np.unique(label, return_inverse=True)
        label = _validate_planarity(V, T, label, area_t, nrm_t, plane_tol)
        _, label = np.unique(label, return_inverse=True)
        G = label.max() + 1

        gA = np.bincount(label, area_t, G)
        gn = np.zeros((G, 3))
        for k in range(3):
            gn[:, k] = np.bincount(label, area_t * nrm_t[:, k], G)
        gn /= np.linalg.norm(gn, axis=1)[:, None]
        cen_t = (a + b + c) / 3
        gc = np.zeros((G, 3))
        for k in range(3):
            gc[:, k] = np.bincount(label, area_t * cen_t[:, k], G) / gA

        gJ = np.zeros((G, 3, 3))
        ra, rb, rc = a - gc[label], b - gc[label], c - gc[label]
        rs = ra + rb + rc
        Jt = (area_t[:, None, None] / 12.0) * (np.einsum('ni,nj->nij', ra, ra) + np.einsum('ni,nj->nij', rb, rb)
                                                + np.einsum('ni,nj->nij', rc, rc) + np.einsum('ni,nj->nij', rs, rs))
        for i in range(3):
            for j in range(3):
                gJ[:, i, j] = np.bincount(label, Jt[:, i, j], G)
        gR = np.zeros(G)
        for r_ in (ra, rb, rc):
            np.maximum.at(gR, label, np.linalg.norm(r_, axis=1))

        # ---- boundary edges: directed edges without a partner in the same face
        i0 = np.concatenate([T[:, 0], T[:, 1], T[:, 2]])
        i1 = np.concatenate([T[:, 1], T[:, 2], T[:, 0]])
        tri = np.concatenate([np.arange(m)] * 3)
        nv = len(V)
        key = i0.astype(np.int64) * nv + i1
        rkey = i1.astype(np.int64) * nv + i0
        order = np.argsort(key)
        skey = key[order]
        pos = np.searchsorted(skey, rkey)
        pos[pos >= len(skey)] = len(skey) - 1
        found = skey[pos] == rkey
        partner = tri[order[pos]]
        internal = found & (label[tri] == label[partner])
        sel = np.where(~internal)[0]
        g_e = label[tri[sel]]
        o = np.argsort(g_e, kind='stable')
        sel, g_e = sel[o], g_e[o]
        p0, p1 = V[i0[sel]], V[i1[sel]]
        em = 0.5 * (p0 + p1)
        ev = p1 - p0
        goff = np.concatenate([[0], np.cumsum(np.bincount(g_e, minlength=G))])
        if np.any(np.diff(goff) < 3):
            raise ValueError("degenerate face encountered while building boundary edges")

        return cls(V, T, label, gn, gc, gA, gJ, gR, goff, em, ev, float(vol), Q, com, watertight,
                   orient["bodies"], orient["cavities"], orient["nested"], orient["flipped"])


def _sign(F):
    """+1 / -1: orientation of every triangle relative to its sorted vertex triple."""
    F = np.asarray(F, int)
    r = np.argmin(F, axis=1)
    rot = np.stack([np.take_along_axis(F, ((r + k) % 3)[:, None], 1)[:, 0] for k in range(3)], 1)
    return np.where(rot[:, 1] < rot[:, 2], 1, -1)


def _edges(F):
    F = np.asarray(F, np.int64)
    a = np.concatenate([F[:, 0], F[:, 1], F[:, 2]])
    b = np.concatenate([F[:, 1], F[:, 2], F[:, 0]])
    return a, b


def _closed(F):
    """Every edge is used by an even number of triangles: the surface (or several surfaces that touch along
    edges, also non-manifold) is closed. Stricter than needed and weaker than trimesh's is_watertight, which
    rejects two bodies touching along an edge or a face although their surface integrals are exact."""
    if len(F) == 0:
        return False
    a, b = _edges(F)
    _, cnt = np.unique(np.minimum(a, b) * (int(max(a.max(), b.max())) + 1) + np.maximum(a, b), return_counts=True)
    return bool(np.all(cnt % 2 == 0))


def _balanced(F):
    """Every edge is traversed equally often in both directions: the triangles are consistently wound."""
    a, b = _edges(F)
    nv = int(max(a.max(), b.max())) + 1
    key = np.minimum(a, b) * nv + np.maximum(a, b)
    d = np.where(a < b, 1, -1)
    _, inv = np.unique(key, return_inverse=True)
    return bool(np.all(np.bincount(inv.ravel(), d) == 0))


def _surface_labels(F):
    """Connected surfaces: triangles sharing an edge (also a non-manifold edge) belong to the same surface."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    a, b = _edges(F)
    n = len(F)
    nv = int(max(a.max(), b.max())) + 1
    _, eid = np.unique(np.minimum(a, b) * nv + np.maximum(a, b), return_inverse=True)
    eid = eid.ravel()
    tri = np.tile(np.arange(n), 3)
    ne = int(eid.max()) + 1
    g = coo_matrix((np.ones(len(tri)), (tri, n + eid)), shape=(n + ne, n + ne))
    _, lab = connected_components(g, directed=False)
    _, lab = np.unique(lab[:n], return_inverse=True)
    return lab.ravel()


def _cancel_coincident(F):
    """Mask of the triangles to keep: a triangle repeated with the same orientation is kept once; two
    triangles on the same three vertices with opposite orientation (the shared face of two touching bodies)
    cancel in the surface integrals and are both removed, which leaves the closed surface of the union."""
    F = np.asarray(F, int)
    keep = np.zeros(len(F), bool)
    if len(F) == 0:
        return keep
    sign = _sign(F)
    key = np.sort(F, axis=1)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    net = np.bincount(inv, sign)
    first = {}
    for t in range(len(F)):
        g = inv[t]
        if net[g] != 0 and np.sign(net[g]) == sign[t] and g not in first:
            first[g] = t
            keep[t] = True
    return keep


# ----------------------------------------------------------------------
# orientation of the closed surfaces: solids outward, voids inward
# ----------------------------------------------------------------------
def winding_number(p, V, T):
    """Generalised winding number of the closed, oriented surface (V, T) around the point p
    (1 inside an outward-oriented surface, -1 inside an inward-oriented one, 0 outside)."""
    a, b, c = V[T[:, 0]] - p, V[T[:, 1]] - p, V[T[:, 2]] - p
    la, lb, lc = (np.linalg.norm(x, axis=1) for x in (a, b, c))
    num = np.einsum('ij,ij->i', a, np.cross(b, c))
    den = (la * lb * lc + np.einsum('ij,ij->i', a, b) * lc + np.einsum('ij,ij->i', b, c) * la
           + np.einsum('ij,ij->i', c, a) * lb)
    ang = np.arctan2(num, den)
    # a point in the plane of a triangle (num = 0): solid angle 0, not the +-pi that arctan2 gives for den < 0
    ang[np.abs(num) <= 1e-12 * np.maximum(la * lb * lc, 1e-300)] = 0.0
    return float(ang.sum() / (2 * np.pi))


def orient_surfaces(mesh):
    """Triangles of ``mesh`` with every closed surface oriented so that the divergence theorem gives the
    volume of the material: a surface bounding a solid points outward, a surface bounding a void inside
    a solid (the inner wall of a hollow particle, a pore) points into the void.

    The orientation written in the file is kept when it is consistent: STEP solids with voids and STL files
    from CAD programs carry it (a void surface is wound the other way round). Only what is evidently wrong
    is corrected:

    * a surface whose triangles are wound inconsistently gets the orientation of the majority of its
      triangles (by area); if there is no clear majority, it is oriented by its nesting depth
      (outermost = solid, inside one other surface = void, ...);
    * a whole file written inside out (negative total volume) is reversed;
    * a void that lies inside no solid (impossible: a body of negative density) is reversed into a solid.

    Returns (triangles, info) with info = {bodies, cavities, nested, flipped}.
    """
    import trimesh

    T0 = np.array(mesh.faces, int)
    V = np.array(mesh.vertices, float)
    n = len(T0)
    if n == 0:
        raise ValueError("no triangles")
    lab = _surface_labels(T0)
    ncomp = int(lab.max()) + 1
    area = np.linalg.norm(np.cross(V[T0[:, 1]] - V[T0[:, 0]], V[T0[:, 2]] - V[T0[:, 0]]), axis=1)

    T = T0.copy()
    flipped = 0
    trusted = np.ones(ncomp, bool)
    for k in range(ncomp):
        m = np.where(lab == k)[0]
        if _balanced(T0[m]):                          # consistently wound: keep it as it is
            continue
        sub = trimesh.Trimesh(V, T0[m].copy(), process=False)
        trimesh.repair.fix_winding(sub)
        Tk = np.array(sub.faces, int)
        changed = _sign(Tk) != _sign(T0[m])
        frac = area[m][changed].sum() / max(area[m].sum(), 1e-300)
        if frac > 0.5:                                # keep the orientation of the majority
            Tk = Tk[:, ::-1]
            frac = 1.0 - frac
        T[m] = Tk
        flipped += 1                                  # some triangles of this surface were reversed
        if frac > 0.35:                               # no clear majority: orientation unknown
            trusted[k] = False

    def signed_volumes(T):
        a, b, c = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
        sv = np.einsum('ij,ij->i', a, np.cross(b, c)) / 6.0
        return np.bincount(lab, sv, ncomp)

    vols = signed_volumes(T)
    if vols.sum() < 0 and trusted.all():             # the whole file inside out
        T = T[:, ::-1].copy()
        vols = -vols
        flipped += ncomp

    # nesting: which surfaces enclose which (one probe point on every surface)
    probe = np.empty((ncomp, 3))
    for k in range(ncomp):
        idx = np.where(lab == k)[0]
        t = idx[np.argmax(area[idx])]
        probe[k] = V[T[t]].mean(0)
    inside = np.zeros((ncomp, ncomp), bool)          # inside[i, j]: surface i lies inside surface j
    if ncomp > 1:
        tris = [T[lab == k] for k in range(ncomp)]
        for j in range(ncomp):
            for i in range(ncomp):
                if i != j:
                    inside[i, j] = abs(winding_number(probe[i], V, tris[j])) > 0.5
    depth = inside.sum(1)

    for k in range(ncomp):
        want = None
        if not trusted[k]:
            want = 1.0 if depth[k] % 2 == 0 else -1.0
        elif vols[k] < 0 and depth[k] == 0:          # a void outside every solid
            want = 1.0
        if want is not None and np.sign(vols[k]) != want:
            m = lab == k
            T[m] = T[m][:, ::-1]
            vols[k] = -vols[k]
            flipped += 1
    solid = vols > 0
    nested = int(sum(1 for i in range(ncomp) if solid[i] and any(inside[i, j] and solid[j] and not any(
        inside[i, v] and inside[v, j] and not solid[v] for v in range(ncomp)) for j in range(ncomp))))
    return T, {"bodies": int(solid.sum()), "cavities": int((~solid).sum()), "nested": nested,
               "flipped": int(min(flipped, ncomp)), "labels": lab, "solid": solid, "inside": inside,
               "volumes": vols}


def _validate_planarity(V, T, label, area_t, nrm_t, tol):
    """Split any merged face whose vertices are not planar within tol * extent."""
    extent = np.ptp(V, axis=0).max()
    G = label.max() + 1
    out = label.copy()
    nxt = G
    order = np.argsort(label, kind='stable')
    bounds = np.searchsorted(label[order], np.arange(G + 1))
    for g in range(G):
        idx = order[bounds[g]:bounds[g + 1]]
        if len(idx) < 2:
            continue
        n = (area_t[idx, None] * nrm_t[idx]).sum(0)
        n /= np.linalg.norm(n)
        pts = V[np.unique(T[idx])]
        if np.abs((pts - pts[0]) @ n).max() > tol * extent:
            for t in idx[1:]:
                out[t] = nxt
                nxt += 1
    return out
