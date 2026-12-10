"""Particles made of several bodies, each with its own scattering length density (SLD).

A CAD model is split into closed surfaces. Every surface encloses a volume V_k (filled, outward oriented) and is
either the outside of a *solid* or the wall of a *void* (cavity). The surfaces are nested: the *parent* of a surface
is the smallest surface that encloses it. The SLD inside surface k but outside its children is the SLD of its
*region*: the SLD of the body for a solid, the SLD of the void (default: the solvent) for a void. Then

    rho(r) - rho_solvent = sum_k (rho_region(k) - rho_region(parent(k))) * chi_k(r)

and the amplitude is F(q) = sum_k c_k F_k(q) e^{i q.d_k} with c_k = rho_region(k) - rho_region(parent(k)) and d_k the
position of surface k. No boolean operation is needed:

* a body inside another body (a core drawn inside a full sphere) REPLACES the SLD of its container there;
* a void contains the solvent unless it gets its own SLD (air, a filling, ...);
* bodies that only touch are separate surfaces, each with its own SLD.

Partial overlaps (two solids that intersect without one containing the other) are not resolved: the overlap
counts for both. They are detected on a sample of points and reported in :attr:`Model.warnings`.

Where the bodies come from: the solids of a STEP file and the ``solid ... endsolid`` blocks of an ASCII STL file
(:func:`pysasfit.cad.io.load_model`); otherwise (binary STL, a single mesh) every separate closed solid surface is a
body, and the voids inside it belong to it.

Units: lengths in nm, SLDs in 1e-6 A^-2. ``amplitude`` is in nm^3 * 1e-6 A^-2, so :func:`pysasfit.cad.formfactor.to_cm1`
with ``drho=1`` gives I(q) in 1/cm.
"""
from __future__ import annotations

import itertools
import warnings
from dataclasses import dataclass, field

import numpy as np

from .polyhedron import Polyhedron, _cancel_coincident, _closed, _edges, orient_surfaces, winding_number

__all__ = ["Surface", "Body", "Overlap", "Model"]


#: containers with more triangles than this are tested with rays (trimesh) instead of the winding number
BIG_CONTAINER = 20000


def _contains(j, tris, cache):
    """Function points -> bool array (inside surface j): parity of the crossings of a ray along +z, with the
    triangles pre-selected by their bounding boxes in x, y (cached). Cheap for surfaces with very many facets."""
    if j not in cache:
        V, T = tris[j]
        tri = V[T]                                                # n x 3 x 3
        xy_lo, xy_hi = tri[:, :, :2].min(1), tri[:, :, :2].max(1)
        eps = 1e-7 * float(np.ptp(V, axis=0).max())
        shift = eps * np.array([0.7234, 0.3141])                  # a ray through an edge or vertex is a rare accident

        def contains(P):
            out = np.zeros(len(P), bool)
            for m, p in enumerate(np.asarray(P, float)):
                q = p[:2] + shift
                c = np.nonzero(np.all((xy_lo <= q) & (xy_hi >= q), axis=1))[0]
                if len(c) == 0:
                    continue
                t = tri[c]
                a, b2, c2 = t[:, 0, :2], t[:, 1, :2], t[:, 2, :2]
                d = (b2[:, 1] - c2[:, 1]) * (a[:, 0] - c2[:, 0]) + (c2[:, 0] - b2[:, 0]) * (a[:, 1] - c2[:, 1])
                ok = np.abs(d) > 1e-300
                l1 = ((b2[:, 1] - c2[:, 1]) * (q[0] - c2[:, 0]) + (c2[:, 0] - b2[:, 0]) * (q[1] - c2[:, 1])) / np.where(ok, d, 1)
                l2 = ((c2[:, 1] - a[:, 1]) * (q[0] - c2[:, 0]) + (a[:, 0] - c2[:, 0]) * (q[1] - c2[:, 1])) / np.where(ok, d, 1)
                l3 = 1.0 - l1 - l2
                hit = ok & (l1 > 0) & (l2 > 0) & (l3 > 0)
                z = l1 * t[:, 0, 2] + l2 * t[:, 1, 2] + l3 * t[:, 2, 2]
                out[m] = int(np.count_nonzero(hit & (z > p[2]))) % 2 == 1
            return out

        cache[j] = contains
    return cache[j]


def _weld(V, T):
    """Merge vertices closer than 1e-6 x the size of the model (rounding differences of the faces of a tessellated
    STEP solid at their common edges); returns the new vertices and triangles (degenerate ones are still in)."""
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    V = np.asarray(V, float)
    tol = 1e-6 * float(np.linalg.norm(V.max(0) - V.min(0))) if len(V) else 0.0
    pairs = cKDTree(V).query_pairs(tol, output_type="ndarray") if tol > 0 else np.zeros((0, 2), int)
    if len(pairs):
        g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(V), len(V)))
        _, lab = connected_components(g, directed=False)
    else:
        lab = np.arange(len(V))
    keep, first = np.unique(lab, return_index=True)
    Vn = V[first]
    return Vn, lab[np.asarray(T, int)]


def _boundary_loops(T):
    """The boundary of a triangle surface (edges used more often in one direction than in the other) arranged in
    loops: lists of vertex indices in the direction of the boundary edges."""
    from collections import Counter, defaultdict
    cnt = Counter()
    for a, b, c in np.asarray(T, int).tolist():
        cnt[(a, b)] += 1
        cnt[(b, c)] += 1
        cnt[(c, a)] += 1
    nxt = defaultdict(list)
    for (a, b), n in cnt.items():
        for _ in range(max(n - cnt.get((b, a), 0), 0)):
            nxt[a].append(b)
    loops = []
    while nxt:
        a0 = next(iter(nxt))
        loop, a = [a0], a0
        while True:
            b = nxt[a].pop()
            if not nxt[a]:
                del nxt[a]
            if b == a0:
                break
            loop.append(b)
            a = b
            if a not in nxt:                                     # a broken chain: leave it
                break
        if len(loop) >= 3:
            loops.append(loop)
    return loops


def _ear_fill(V, loop):
    """Triangles that close a boundary loop: ear clipping, the shortest diagonal first, so that a thin slit is zipped
    up from its narrow side and a planar loop is capped by a plane."""
    import heapq
    P = loop[::-1]                                               # the cap runs against the boundary edges
    n = len(P)
    prv, nxt = [(i - 1) % n for i in range(n)], [(i + 1) % n for i in range(n)]
    alive, ver = [True] * n, [0] * n
    cost = lambda i: float(np.linalg.norm(V[P[prv[i]]] - V[P[nxt[i]]]))
    heap = [(cost(i), i, 0) for i in range(n)]
    heapq.heapify(heap)
    tris, left = [], n
    while left > 3 and heap:
        _, i, v = heapq.heappop(heap)
        if not alive[i] or v != ver[i]:
            continue
        p, q = prv[i], nxt[i]
        tris.append((P[p], P[i], P[q]))
        alive[i] = False
        left -= 1
        nxt[p], prv[q] = q, p
        for j in (p, q):
            ver[j] += 1
            heapq.heappush(heap, (cost(j), j, ver[j]))
    rest = [P[i] for i in range(n) if alive[i]]
    if len(rest) == 3:
        tris.append(tuple(rest))
    return tris


def _close_holes(V, T):
    """Close the holes of a triangle surface: the boundary loops (edges used by one triangle only) are capped.
    Returns (triangles, text describing what was closed or '' if nothing could be done)."""
    import trimesh
    T = np.asarray(T, int)
    area = lambda F: 0.5 * np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), axis=1).sum()
    m = trimesh.Trimesh(V, T, process=False)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            trimesh.repair.fix_winding(m)
    except Exception:
        pass
    W = np.asarray(m.faces, int)                                 # consistently wound
    loops = _boundary_loops(W)
    if not loops:
        return T, "", 0.0
    caps = [t for loop in loops for t in _ear_fill(V, loop)]
    F = np.vstack([W, np.array(caps, int)]) if caps else W
    if not caps or not _closed(F):
        return T, "", 0.0
    frac = area(np.array(caps, int)) / area(W)
    return F, (f"{len(loops)} hole(s) in the surface closed with caps (cap area {area(np.array(caps, int)):.4g} nm², "
               f"{100 * frac:.2g} % of the surface); check the CAD model"), frac


def _signed_volume(V, T):
    T = np.asarray(T, int)
    return float(np.einsum("ij,ij->", V[T[:, 0]], np.cross(V[T[:, 1]], V[T[:, 2]])) / 6.0)


def _convex_hull(V, T):
    """Outward oriented triangles of the convex hull of the vertices used by T (indices into V)."""
    from scipy.spatial import ConvexHull
    idx = np.unique(np.asarray(T, int))
    hull = ConvexHull(V[idx])
    F = idx[hull.simplices]
    centre = V[idx].mean(0)
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    flip = np.einsum("ij,ij->i", n, V[F[:, 0]] - centre) < 0
    F[flip] = F[flip][:, ::-1]
    return F


def _nholes(T):
    """Number of boundary loops (edges used an odd number of times)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    a, b = _edges(T)
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    key = lo.astype(np.int64) * (int(hi.max()) + 1) + hi
    u, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    odd = u[cnt % 2 == 1]
    if len(odd) == 0:
        return 0
    n = int(hi.max()) + 1
    e0, e1 = odd // n, odd % n
    g = coo_matrix((np.ones(len(odd)), (e0, e1)), shape=(n, n))
    nc, lab = connected_components(g, directed=False)
    return len(set(lab[np.concatenate([e0, e1])].tolist()))



@dataclass
class Surface:
    poly: Polyhedron              # the volume enclosed by the surface (filled, outward oriented, centred)
    kind: str                     # 'solid', 'void' or 'overlap' (common part of overlapping bodies)
    body: int                     # index of the body it belongs to (-1 for an overlap)
    d: np.ndarray                 # centroid of ``poly`` relative to the centre of the model (nm)
    parent: int = -1              # enclosing surface (-1: the solvent)
    sld: float | None = None      # voids only: SLD of the void, None = the solvent
    name: str = ""
    overlap: int = -1             # overlaps only: index into Model.overlaps

    @property
    def volume(self):
        return self.poly.volume


@dataclass
class Overlap:
    """Common part of two or more bodies that overlap partly (not one inside the other)."""
    members: tuple                # body indices
    volume: float                 # nm^3 (exact for engine 'brep')
    area: float = 0.0             # surface of the common part, nm^2
    engine: str = ""              # 'brep', 'manifold' or 'sampling' (depth only)
    depth: float = float("nan")   # sampling: largest penetration depth found, nm
    surface: int = -1             # index of its Surface (-1: no geometry, e.g. volume 0 or sampling only)
    include: bool = True          # resolve with the priorities (False: the SLDs add up there)

    @property
    def thickness(self):
        """Mean thickness 2V/A (a thin sliver of area a has V = t a and A = 2 a); sampling: the depth."""
        if self.engine == "sampling":
            return self.depth
        return 2.0 * self.volume / self.area if self.area > 0 else 0.0


@dataclass
class Body:
    name: str
    surfaces: list = field(default_factory=list)   # indices into Model.surfaces (outer surface(s) first)
    sld: float = 1.0
    visible: bool = True
    priority: int = 0             # in a partial overlap the body with the highest priority sets the SLD
    source: int = -1              # index of the solid / block in the file


def _probes(poly, n, rng):
    """Up to n points on the surface (triangle centroids, largest triangles first) in the coordinates of poly."""
    V, T = poly.vertices, poly.triangles
    c = V[T].mean(1)
    a = np.linalg.norm(np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]), axis=1)
    if len(T) <= n:
        return c
    big = np.argsort(a)[::-1][: max(1, n // 2)]
    rest = rng.choice(len(T), n - len(big), replace=False)
    return c[np.unique(np.concatenate([big, rest]))]


class Model:
    """Several bodies with their own SLDs in a solvent (see the module docstring)."""

    def __init__(self, surfaces, bodies, solvent=0.0, warnings_=(), centre=None, watertight=True, flipped=0):
        self.surfaces = list(surfaces)
        self.bodies = list(bodies)
        self.solvent = float(solvent)
        self.warnings = list(warnings_)
        self.centre = np.zeros(3) if centre is None else np.asarray(centre, float)
        self.watertight = bool(watertight)
        self.flipped = int(flipped)
        self.partial_overlaps = []         # (body i, body j) pairs found
        self.overlaps = []                 # Overlap records (after find_overlaps)
        self.overlap_engine = ""           # engine of the last overlap analysis ('' = not analysed)
        self.artefact_thickness = 0.0      # overlaps thinner than this (nm) count as tessellation artefacts
        self._rmax = None

    # ------------------------------------------------------------------ construction
    @classmethod
    def from_polyhedron(cls, P, sld=1.0, name="body 1"):
        """One homogeneous body (e.g. the result of :func:`pysasfit.cad.io.load`)."""
        s = Surface(P, "solid", 0, np.zeros(3), name=name)
        return cls([s], [Body(name, [0], sld)], centre=P.offset, watertight=P.watertight)

    #: a body whose holes had to be closed with caps of more than this fraction of its surface is replaced by its
    #: convex hull (the caps are then not a repair but a guess)
    HULL_FRACTION = 0.10

    @classmethod
    def from_mesh(cls, vertices, triangles, body_ids=None, names=None, merge_coplanar=True):
        """Model from a triangle mesh; ``body_ids`` (one per triangle) groups the triangles into bodies (STEP solids,
        STL solid blocks). Without them every separate solid surface is a body."""
        import trimesh

        V0 = np.asarray(vertices, float)
        T0 = np.asarray(triangles, int)
        ids = np.zeros(len(T0), int) if body_ids is None else np.asarray(body_ids, int)
        V, T = _weld(V0, T0)
        ok = (T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 0] != T[:, 2])
        T, ids = T[ok], ids[ok]
        rng = np.random.default_rng(0)
        warns, watertight, flipped, hulled, gvol = [], True, 0, [], []
        raw = []                           # (oriented filled triangles, kind, group, polyhedron)
        groups = list(dict.fromkeys(ids.tolist()))
        for g in groups:
            Tg = T[ids == g]
            Tg = Tg[_cancel_coincident(Tg)]
            if len(Tg) == 0:
                continue
            label = names[g] if names is not None and g < len(names) and names[g] else f"body {g + 1}"
            if not _closed(Tg):
                Tclosed, note, frac = _close_holes(V, Tg)
                if note:
                    warns.append(f"{label}: {note}")
                if note and frac > cls.HULL_FRACTION:        # most of the surface is missing: the caps are nonsense
                    try:
                        Th = _convex_hull(V, Tg)
                        hulled.append((label, abs(_signed_volume(V, Tclosed)), abs(_signed_volume(V, Th)), len(warns)))
                        Tclosed = Th
                    except Exception:                        # noqa: BLE001 -- degenerate: keep the closed surface
                        pass
                Tg = Tclosed
                if not _closed(Tg):
                    watertight = False
                    warns.append(f"{label}: surface not closed, results may be wrong")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                To, info = orient_surfaces(trimesh.Trimesh(V, Tg, process=False))
            flipped += info["flipped"]
            gvol.append(abs(_signed_volume(V, To)))
            lab, solid = info["labels"], info["solid"]
            for k in range(len(solid)):
                Tk = To[lab == k]
                kind = "solid" if solid[k] else "void"
                if kind == "void":
                    Tk = Tk[:, ::-1]
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    try:
                        P = Polyhedron.from_mesh(V, Tk, merge_coplanar=merge_coplanar)
                    except ValueError as exc:
                        warns.append(f"{label}: a surface was skipped ({exc})")
                        continue
                raw.append((kind, g, P))
        total = float(sum(gvol)) or 1.0
        for label, v_closed, v_hull, pos in reversed(hulled):
            warns[pos - 1] = (f"{label}: {warns[pos - 1].split(': ', 1)[1]}; MORE THAN {100 * cls.HULL_FRACTION:.0f} % "
                              f"of the surface is missing in the CAD model, so the body is replaced by its convex hull "
                              f"(volume {v_hull:.4g} nm³ instead of {v_closed:.4g} nm³ with the caps; the hull "
                              f"overestimates, the volume of the whole model is uncertain by up to "
                              f"{100 * abs(v_hull - v_closed) / total:.2g} %)")
        if not raw:
            raise ValueError("the model contains no closed surface")

        allv = np.vstack([P.vertices + P.offset for _, _, P in raw])
        centre = 0.5 * (allv.min(0) + allv.max(0))
        surfaces = [Surface(P, kind, -1, P.offset - centre) for kind, g, P in raw]
        n = len(surfaces)

        # nesting: inside[i, j] = surface i lies inside the volume of surface j
        tris = [(s.poly.vertices + s.d, s.poly.triangles) for s in surfaces]
        probes = [_probes(s.poly, 9, rng) + s.d for s in surfaces]
        inside = np.zeros((n, n), bool)
        vols = np.array([s.volume for s in surfaces])
        cache = {}
        lo = [tv[0].min(0) for tv in tris]
        hi = [tv[0].max(0) for tv in tris]
        for i in range(n):
            for j in range(n):
                if i == j or vols[j] <= vols[i] * (1 + 1e-9):
                    continue
                if np.any(probes[i] < lo[j] - 1e-9) or np.any(probes[i] > hi[j] + 1e-9):
                    continue                                     # a probe outside the bounding box: not enclosed
                if len(tris[j][1]) > BIG_CONTAINER:           # many facets: parity of a ray count is much cheaper
                    cont = _contains(j, tris, cache)
                    if cont is not None:
                        inside[i, j] = bool(np.all(cont(probes[i])))
                        continue
                inn = 0
                for p in probes[i]:                           # a single point outside: not enclosed, stop there
                    w = abs(winding_number(p, *tris[j]))
                    if w < 0.25:
                        inn = -1
                        break
                    inn += w > 0.75
                inside[i, j] = inn > 0
        for i in range(n):
            cont = [j for j in range(n) if inside[i, j]]
            surfaces[i].parent = min(cont, key=lambda j: vols[j]) if cont else -1

        # bodies
        bodies = []
        if body_ids is not None:
            gindex = {}
            for k, (kind, g, _P) in enumerate(raw):
                if g not in gindex:
                    gindex[g] = len(bodies)
                    label = names[g] if names is not None and g < len(names) and names[g] else f"body {len(bodies) + 1}"
                    bodies.append(Body(label, [], source=int(g)))
                surfaces[k].body = gindex[g]
                bodies[gindex[g]].surfaces.append(k)
        else:
            order = sorted([k for k in range(n) if surfaces[k].kind == "solid"], key=lambda k: -vols[k])
            for k in order:
                surfaces[k].body = len(bodies)
                bodies.append(Body(f"body {len(bodies) + 1}", [k]))
            for k in range(n):
                if surfaces[k].kind == "void":
                    p = surfaces[k].parent
                    while p >= 0 and surfaces[p].kind != "solid":
                        p = surfaces[p].parent
                    if p < 0:                          # cannot happen after orientation; keep it visible anyway
                        surfaces[k].body = len(bodies)
                        bodies.append(Body(f"body {len(bodies) + 1}", [k]))
                    else:
                        surfaces[k].body = surfaces[p].body
                        bodies[surfaces[p].body].surfaces.append(k)
        for b in bodies:                               # outer surfaces first
            b.surfaces.sort(key=lambda k: (surfaces[k].kind != "solid", -vols[k]))
        nv = 0
        for k, s in enumerate(surfaces):
            if s.kind == "void":
                nv += 1
                s.name = f"void {nv}"
            else:
                s.name = bodies[s.body].name

        model = cls(surfaces, bodies, warnings_=warns, centre=centre, watertight=watertight, flipped=flipped)
        model._check_partial_overlaps(rng)
        return model

    def _check_partial_overlaps(self, rng):
        """Solids of different bodies that intersect without one containing the other (sampled)."""
        sol = [k for k, s in enumerate(self.surfaces) if s.kind == "solid"]
        if len(sol) > 60:
            return
        pts = {k: _probes(self.surfaces[k].poly, 40, rng) + self.surfaces[k].d for k in sol}
        tris = {k: (self.surfaces[k].poly.vertices + self.surfaces[k].d, self.surfaces[k].poly.triangles) for k in sol}
        lo = {k: tris[k][0].min(0) - 1e-9 for k in sol}
        hi = {k: tris[k][0].max(0) + 1e-9 for k in sol}
        cache = {}
        for a in sol:
            for b in sol:
                if a >= b or self.surfaces[a].body == self.surfaces[b].body:
                    continue
                for i, j in ((a, b), (b, a)):
                    if self._encloses(j, i) or self._encloses(i, j):
                        continue
                    near = pts[i][np.all((pts[i] >= lo[j]) & (pts[i] <= hi[j]), axis=1)]     # only these can be inside
                    if len(near) == 0:
                        continue
                    cont = _contains(j, tris, cache) if len(tris[j][1]) > BIG_CONTAINER else None
                    if cont is not None:
                        hit = bool(np.any(cont(near)))
                    else:
                        hit = any(abs(winding_number(p, *tris[j])) > 0.75 for p in near)
                    if hit:
                        pair = (self.surfaces[a].body, self.surfaces[b].body)
                        if pair not in self.partial_overlaps:
                            self.partial_overlaps.append(pair)
                            self.warnings.append(
                                f"{self.bodies[pair[0]].name} and {self.bodies[pair[1]].name} seem to overlap partly. "
                                "Check overlaps (Bodies panel): a tessellation artefact, or a real overlap to resolve "
                                "with priorities.")
                        break

    def _encloses(self, j, i):
        p = self.surfaces[i].parent
        while p >= 0:
            if p == j:
                return True
            p = self.surfaces[p].parent
        return False

    def snapshot(self):
        """Copy with its own SLDs (the geometry is shared): for a calculation in the background while the SLDs
        on the screen may be edited."""
        import copy
        m = copy.copy(self)
        m.bodies = [copy.copy(b) for b in self.bodies]
        m.surfaces = [copy.copy(s) for s in self.surfaces]
        m.overlaps = [copy.copy(o) for o in self.overlaps]
        m.warnings = list(self.warnings)
        return m

    def sld_state(self):
        """SLDs, names and visibility as plain data (sessions, scripts)."""
        return {"solvent": self.solvent,
                "bodies": [{"name": b.name, "sld": b.sld, "visible": b.visible, "priority": b.priority}
                           for b in self.bodies],
                "voids": [self.surfaces[k].sld for k in self.voids()]}

    def apply_sld_state(self, st):
        """Inverse of :meth:`sld_state`; ignored where the number of bodies / voids does not match."""
        if not isinstance(st, dict):
            return False
        try:
            self.solvent = float(st.get("solvent", self.solvent))
        except (TypeError, ValueError):
            pass
        bl = st.get("bodies") or []
        if len(bl) == len(self.bodies):
            for b, d in zip(self.bodies, bl):
                b.name = str(d.get("name", b.name))
                b.sld = float(d.get("sld", b.sld))
                b.visible = bool(d.get("visible", True))
                b.priority = int(d.get("priority", 0))
        vl = st.get("voids")
        vs = self.voids()
        if isinstance(vl, list) and len(vl) == len(vs):
            for k, v in zip(vs, vl):
                self.surfaces[k].sld = None if v is None else float(v)
        for s in self.surfaces:
            if s.kind == "solid":
                s.name = self.bodies[s.body].name
        return len(bl) == len(self.bodies)

    # ------------------------------------------------------------------ SLDs
    def set_sld(self, values):
        """SLDs of the bodies (1e-6 A^-2): a list in body order or a dict {index or name: value}."""
        items = values.items() if isinstance(values, dict) else enumerate(values)
        for key, v in items:
            self.body(key).sld = float(v)
        return self

    def set_priority(self, values):
        """Priorities of the bodies (list in body order or dict {index or name: value}): in the common part of
        partly overlapping bodies the one with the highest priority sets the SLD, equal priorities share the mean."""
        items = values.items() if isinstance(values, dict) else enumerate(values)
        for key, v in items:
            self.body(key).priority = int(v)
        return self

    def set_void_sld(self, values):
        """SLDs of the voids (None = solvent): a list in the order of :meth:`voids` or a dict {index or name: value}."""
        vs = self.voids()
        items = values.items() if isinstance(values, dict) else enumerate(values)
        for key, v in items:
            k = vs[key] if isinstance(key, (int, np.integer)) else next(
                i for i in vs if self.surfaces[i].name == key)
            self.surfaces[k].sld = None if v is None else float(v)
        return self

    def body(self, key):
        if isinstance(key, (int, np.integer)):
            return self.bodies[int(key)]
        for b in self.bodies:
            if b.name == key:
                return b
        raise KeyError(key)

    def voids(self):
        """Indices of the void surfaces."""
        return [k for k, s in enumerate(self.surfaces) if s.kind == "void"]

    def region_sld(self, k):
        """SLD inside surface k (outside its children); -1: the solvent. Overlaps: the SLD set by the priorities."""
        if k < 0:
            return self.solvent
        s = self.surfaces[k]
        if s.kind == "solid":
            return self.bodies[s.body].sld
        if s.kind == "overlap":
            return self.overlap_sld(self.overlaps[s.overlap].members)
        return self.solvent if s.sld is None else s.sld

    def surface_visible(self, k):
        """Surface k takes part in the calculation: its body is shown (an overlap: all its bodies are shown)."""
        if k < 0:
            return True
        s = self.surfaces[k]
        if s.kind == "overlap":
            return all(self.bodies[b].visible for b in self.overlaps[s.overlap].members)
        return self.bodies[s.body].visible

    def effective_parent(self, k):
        """The enclosing surface that takes part in the calculation (hidden bodies are skipped: their space belongs
        to the region around them)."""
        p = self.surfaces[k].parent
        while p >= 0 and not self.surface_visible(p):
            p = self.surfaces[p].parent
        return p

    def set_visible(self, values):
        """Which bodies take part (list in body order or dict {index or name: bool}); hidden bodies are left out of
        the view and of the scattering, as if they were not in the file."""
        items = values.items() if isinstance(values, dict) else enumerate(values)
        for key, v in items:
            self.body(key).visible = bool(v)
        return self

    def overlap_sld(self, members):
        """SLD in the common part of ``members``: that of the body with the highest priority; with equal highest
        priorities the mean of their SLDs."""
        bs = [self.bodies[b] for b in members]
        top = max(b.priority for b in bs)
        return float(np.mean([b.sld for b in bs if b.priority == top]))

    def _outer(self, b):
        return self.bodies[b].surfaces[0]

    def _excess(self, members):
        """Excess SLD of the region covered exactly by ``members`` relative to the region around the first one."""
        ref = self.region_sld(self.effective_parent(self._outer(members[0])))
        if len(members) == 1:
            return self.bodies[members[0]].sld - ref
        return self.overlap_sld(members) - ref

    def resolved(self, i):
        """Overlap i is resolved with the priorities: it is included, has geometry, and so have all overlaps of
        its sub-sets (inclusion-exclusion needs the complete chain)."""
        o = self.overlaps[i]
        if not o.include or o.surface < 0:
            return False
        idx = {ov.members: j for j, ov in enumerate(self.overlaps)}
        for r in range(2, len(o.members)):
            for sub in itertools.combinations(o.members, r):
                j = idx.get(sub)
                if j is not None and not (self.overlaps[j].include and self.overlaps[j].surface >= 0):
                    return False
        return True

    def coefficients(self):
        """c_k = SLD of the region of surface k minus that of its parent region; for the common part of the bodies S
        the inclusion-exclusion weight g(S) = sum_{T in S} (-1)^{|S|-|T|} e(T), so that every region covered by
        several bodies gets the SLD of the priorities (``e(T)``: excess SLD of the region covered exactly by T)."""
        c = np.zeros(len(self.surfaces))
        for k, s in enumerate(self.surfaces):
            if not self.surface_visible(k):                   # hidden bodies do not scatter
                continue
            if s.kind != "overlap":
                c[k] = self.region_sld(k) - self.region_sld(self.effective_parent(k))
            elif self.resolved(s.overlap):
                S = self.overlaps[s.overlap].members
                g = 0.0
                for r in range(1, len(S) + 1):
                    for T in itertools.combinations(S, r):
                        g += (-1) ** (len(S) - r) * self._excess(T)
                c[k] = g
        return c

    # ------------------------------------------------------------------ geometry and scattering
    def region_volume(self, k, visible_only=True):
        """Volume inside surface k but outside the surfaces directly inside it (only those that take part, unless
        ``visible_only`` is False)."""
        if visible_only:
            inner = [j for j, s in enumerate(self.surfaces)
                     if s.kind != "overlap" and self.surface_visible(j) and self.effective_parent(j) == k]
        else:
            inner = [j for j, s in enumerate(self.surfaces) if s.kind != "overlap" and s.parent == k]
        return self.surfaces[k].volume - sum(self.surfaces[j].volume for j in inner)

    @property
    def volume(self):
        """Volume of the material of the bodies that take part (visible): solid regions without voids, nested
        bodies not counted twice, the common parts of overlapping bodies once if they are resolved."""
        v = sum(self.region_volume(k) for k, s in enumerate(self.surfaces)
                if s.kind == "solid" and self.surface_visible(k))
        for i, o in enumerate(self.overlaps):
            if self.resolved(i) and self.surface_visible(o.surface):
                v += (-1) ** (len(o.members) - 1) * self.surfaces[o.surface].volume
        return float(v)

    def body_volume(self, b):
        """Material volume of body b (its voids and the bodies nested in it removed), shown or not."""
        return float(sum(self.region_volume(k, visible_only=False) for k in self.bodies[b].surfaces
                         if self.surfaces[k].kind == "solid"))

    @property
    def rmax(self):
        if self._rmax is None:
            self._rmax = float(max(np.linalg.norm(s.poly.vertices + s.d, axis=1).max() for s in self.surfaces))
        return self._rmax

    @property
    def dmax(self):
        return 2 * self.rmax

    @property
    def forward(self):
        """F(0) = sum of excess SLD x volume (nm^3 * 1e-6 A^-2)."""
        return float(np.dot(self.coefficients(), [s.volume for s in self.surfaces]))

    @property
    def rg(self):
        """Radius of gyration of the excess SLD (nan when F(0) = 0, e.g. at the match point)."""
        c = self.coefficients()
        F0 = self.forward
        if abs(F0) < 1e-12 * max(1.0, np.abs(c).max() * self.volume):
            return float("nan")
        m1 = sum(ck * s.volume * s.d for ck, s in zip(c, self.surfaces)) / F0
        m2 = sum(ck * (np.trace(s.poly.Q) + s.volume * s.d @ s.d) for ck, s in zip(c, self.surfaces)) / F0
        v = m2 - m1 @ m1
        return float(np.sqrt(v)) if v > 0 else float("nan")

    @property
    def n_bodies(self):
        return len(self.bodies)

    @property
    def n_cavities(self):
        return len(self.voids())

    @property
    def n_faces(self):
        return int(sum(s.poly.n_faces for s in self.surfaces))

    def amplitude(self, q, rotation=None, use_numba=True):
        """Complex amplitude sum_k c_k F_k(q) e^{i q.d_k} (nm^3 * 1e-6 A^-2) for q vectors (N,3) in nm^-1."""
        from . import formfactor as ff
        q = np.atleast_2d(np.asarray(q, float))
        if rotation is not None:
            q = q @ np.asarray(rotation, float)
        out = np.zeros(len(q), complex)
        for ck, s in zip(self.coefficients(), self.surfaces):
            if ck != 0.0:
                out += ck * ff.amplitude(s.poly, q, use_numba=use_numba) * np.exp(1j * (q @ s.d))
        return out

    # ------------------------------------------------------------------ overlaps of bodies
    def candidate_pairs(self, tol=1e-6):
        """Pairs of bodies whose bounding boxes meet, without the pairs where one lies inside the other (nested
        bodies replace the SLD of their container, they need no priority)."""
        boxes = []
        for b in self.bodies:
            P = np.vstack([self.surfaces[k].poly.vertices + self.surfaces[k].d for k in b.surfaces])
            boxes.append((P.min(0), P.max(0)))
        pad = tol * self.dmax
        out = []
        for i, j in itertools.combinations(range(len(self.bodies)), 2):
            (lo1, hi1), (lo2, hi2) = boxes[i], boxes[j]
            if np.any(lo1 > hi2 + pad) or np.any(lo2 > hi1 + pad):
                continue
            oi, oj = self._outer(i), self._outer(j)
            if self._encloses(oi, oj) or self._encloses(oj, oi):
                continue
            out.append((i, j))
        return out

    def body_mesh(self, b):
        """Closed mesh (V, T) of body b in model coordinates: its outer surface(s) outward, its voids inward."""
        Vs, Ts, base = [], [], 0
        for k in self.bodies[b].surfaces:
            s = self.surfaces[k]
            T = s.poly.triangles if s.kind == "solid" else s.poly.triangles[:, ::-1]
            Vs.append(s.poly.vertices + s.d)
            Ts.append(T + base)
            base += len(s.poly.vertices)
        return np.vstack(Vs), np.vstack(Ts)

    def own_volume(self, b):
        """Volume and centroid of the material of body b alone (its voids removed, bodies nested in it not)."""
        v, m = 0.0, np.zeros(3)
        for k in self.bodies[b].surfaces:
            s = self.surfaces[k]
            sg = 1.0 if s.kind == "solid" else -1.0
            v += sg * s.volume
            m += sg * s.volume * s.d
        return v, (m / v if v else m)

    def is_artefact(self, i):
        """Overlap i is a tessellation artefact: the exact (B-rep) solids only touch, or its mean thickness is below
        :attr:`artefact_thickness`."""
        o = self.overlaps[i]
        if o.engine == "brep" and o.surface < 0 and o.volume <= 1e-9 * max(1.0, self.volume):
            return True
        return o.thickness <= self.artefact_thickness

    def clear_overlaps(self):
        n = len([s for s in self.surfaces if s.kind != "overlap"])
        del self.surfaces[n:]
        self.overlaps = []
        self.overlap_engine = ""

    def set_overlaps(self, records, engine, artefact_thickness=None):
        """Overlap records (dicts: members = body indices, volume, area, vertices/triangles in model coordinates
        before centring, or depth for 'sampling'); replaces earlier ones. Artefacts are not included by default."""
        self.clear_overlaps()
        self.overlap_engine = engine
        if artefact_thickness is not None:
            self.artefact_thickness = float(artefact_thickness)
        for r in sorted(records, key=lambda r: (len(r["members"]), tuple(r["members"]))):
            o = Overlap(tuple(int(b) for b in r["members"]), float(r.get("volume", 0.0)), float(r.get("area", 0.0)),
                        r.get("engine", engine), float(r.get("depth", float("nan"))))
            V, T = r.get("vertices"), r.get("triangles")
            if V is not None and T is not None and len(T) >= 4:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    try:
                        P = Polyhedron.from_mesh(np.asarray(V, float), np.asarray(T, int))
                        o.surface = len(self.surfaces)
                        self.surfaces.append(Surface(P, "overlap", -1, P.offset - self.centre,
                                                     name=" & ".join(self.bodies[b].name for b in o.members),
                                                     overlap=len(self.overlaps)))
                    except ValueError:
                        o.surface = -1
            self.overlaps.append(o)
            o.include = not self.is_artefact(len(self.overlaps) - 1)
        self._rmax = None
        return self

    def sample_overlaps(self, n=200):
        """Without a boolean engine: penetration depths of the partly overlapping pairs (vertices of one body
        inside the other, their distance to its surface). Records for :meth:`set_overlaps` (engine 'sampling')."""
        recs = []
        for i, j in self.candidate_pairs():
            depth = 0.0
            for a, b in ((i, j), (j, i)):
                Va, _ = self.body_mesh(a)
                Vb, Tb = self.body_mesh(b)
                sel = Va if len(Va) <= n else Va[np.random.default_rng(0).choice(len(Va), n, replace=False)]
                inside = np.array([winding_number(p, Vb, Tb) > 0.5 for p in sel])
                if inside.any():
                    depth = max(depth, float(_point_mesh_distance(sel[inside], Vb, Tb).max()))
            if depth > 0:
                recs.append(dict(members=(i, j), volume=0.0, area=0.0, depth=depth, engine="sampling"))
        return recs

    # ------------------------------------------------------------------ cross sections
    def plane_basis(self, normal, up=None):
        """Orthonormal (u, v, n) for a cutting plane with normal ``normal``; ``up`` (optional) fixes v."""
        n = np.asarray(normal, float)
        n = n / np.linalg.norm(n)
        if up is None:
            up = np.array([0.0, 0.0, 1.0]) if abs(n[2]) < 0.9 else np.array([0.0, 1.0, 0.0])
        v = np.asarray(up, float) - np.dot(up, n) * n
        v /= np.linalg.norm(v)
        u = np.cross(v, n)
        return u, v, n

    @staticmethod
    def _fill_rows(a, b, grid):
        """Even-odd fill of the closed contour given by the segments a->b, row by row (pixel rows = v)."""
        n = len(grid)
        chi = np.zeros((n, n), bool)
        for j, y in enumerate(grid):
            m = (a[:, 1] <= y) != (b[:, 1] <= y)                                 # half-open: no double count
            if not m.any():
                continue
            t = (y - a[m, 1]) / (b[m, 1] - a[m, 1])
            xs = np.sort(a[m, 0] + t * (b[m, 0] - a[m, 0]))
            chi[j] = (np.searchsorted(xs, grid) % 2) == 1
        return chi

    @classmethod
    def _fill(cls, a, b, grid):
        """Even-odd fill in both directions (rows and columns); a pixel is inside only if both agree.  For a closed
        contour the two are identical; where the surface has a hole the fill of one direction runs out to the border
        of the picture, the other one does not, so the leak is removed."""
        rows = cls._fill_rows(a, b, grid)
        cols = cls._fill_rows(a[:, ::-1], b[:, ::-1], grid).T
        return rows & cols

    @staticmethod
    def _open_ends(a, b, tol):
        """End points of the cut lines that are not shared with a second line: the cut of a hole in the surface."""
        pts = np.vstack([a, b])
        key = np.round(pts / tol).astype(np.int64)
        _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        return pts[cnt[inv.ravel()] % 2 == 1]

    def slice(self, normal=(0, 0, 1), offset=0.0, n=300, half=None, up=None, basis=None, solvent=False):
        """SLD in the plane {r : r.n = offset} (model coordinates, centred; nm).

        Returns a dict: ``rho`` (n x n; outside every body that takes part: NaN, or with ``solvent=True`` the solvent
        SLD), ``inside`` (n x n bool, True inside a body), ``extent`` (u_min, u_max, v_min, v_max
        for imshow, origin='lower'), ``segments`` {surface index: (m, 2, 2) array of the cut lines in (u, v)},
        ``basis`` (u, v, n). The SLD is the one of the scattering calculation: rho = solvent + sum_k c_k chi_k with
        the coefficients of :meth:`coefficients` (priorities, voids, hidden bodies included); every closed surface is
        filled row by row with the even-odd rule."""
        import trimesh
        u, v, nn = basis if basis is not None else self.plane_basis(normal, up)
        half = float(half or 1.02 * self.rmax)
        h = 2 * half / n
        grid = -half + h * (np.arange(n) + 0.5)
        c = self.coefficients()
        rho = np.full((n, n), self.solvent, float)
        inside_any = np.zeros((n, n), bool)
        segments = {}
        gaps, open_surfaces = [], []
        origin = offset * nn
        for k, sf in enumerate(self.surfaces):
            if not self.surface_visible(k):
                continue
            tm = trimesh.Trimesh(sf.poly.vertices + sf.d, sf.poly.triangles, process=False)
            seg3 = trimesh.intersections.mesh_plane(tm, nn, origin)
            if len(seg3) == 0:
                continue
            seg = np.stack([(seg3 - origin) @ u, (seg3 - origin) @ v], -1)      # (m, 2, 2)
            if sf.kind != "overlap":
                segments[k] = seg
            if c[k] == 0.0 and sf.kind == "overlap":
                continue
            a, b = seg[:, 0], seg[:, 1]
            chi = self._fill(a, b, grid)
            gap = self._open_ends(a, b, 1e-6 * half)
            if len(gap):
                gaps.append(gap)
                open_surfaces.append(k)
            rho += c[k] * chi
            if sf.kind == "solid":
                inside_any |= chi
        if not solvent:
            rho[~inside_any] = np.nan
        return {"rho": rho, "inside": inside_any, "extent": (-half, half, -half, half), "segments": segments,
                "basis": (u, v, nn), "offset": float(offset),
                "gaps": np.vstack(gaps) if gaps else np.zeros((0, 2)), "open_surfaces": open_surfaces}

    # ------------------------------------------------------------------ text
    def summary(self) -> str:
        allv = np.vstack([s.poly.vertices + s.d for s in self.surfaces])
        ext = allv.max(0) - allv.min(0)
        ntri = sum(len(s.poly.triangles) for s in self.surfaces)
        rg = self.rg
        lines = [f"{len(self.bodies)} bodies, {self.n_cavities} voids, {ntri} triangles -> {self.n_faces} planar faces",
                 f"material volume = {self.volume:.6g} nm^3, bounding box = {ext[0]:.4g} x {ext[1]:.4g} x "
                 f"{ext[2]:.4g} nm",
                 f"solvent SLD = {self.solvent:g}, F(0) = {self.forward:.6g} nm^3 x 1e-6 A^-2, "
                 + (f"Rg = {rg:.6g} nm (of the excess SLD)" if np.isfinite(rg) else "Rg undefined (F(0) = 0)"),
                 ""]
        for b, body in enumerate(self.bodies):
            lines.append(f"  {body.name:16s} SLD {body.sld:8.4g}   V = {self.body_volume(b):.6g} nm^3"
                         + ("" if body.visible else "   (hidden: not in the calculation)"))
            for k in body.surfaces:
                s = self.surfaces[k]
                if s.kind == "void":
                    sld = "solvent" if s.sld is None else f"{s.sld:g}"
                    lines.append(f"     {s.name:13s} SLD {sld:>8s}   V = {s.volume:.6g} nm^3")
            p = self.surfaces[body.surfaces[0]].parent
            if p >= 0:
                lines.append(f"     inside {self.surfaces[p].name} (replaces its SLD there)")
        if self.overlaps:
            lines.append(f"\noverlaps ({self.overlap_engine}):")
            for i, o in enumerate(self.overlaps):
                names = " & ".join(self.bodies[b].name for b in o.members)
                state = ("tessellation artefact" if self.is_artefact(i) else "real") + \
                    (", resolved: SLD " + f"{self.overlap_sld(o.members):g}" if self.resolved(i) else
                     ", not resolved: SLDs add up")
                size = (f"V = {o.volume:.4g} nm^3, thickness {o.thickness:.3g} nm" if o.engine != "sampling" else
                        f"depth {o.depth:.3g} nm")
                lines.append(f"  {names}: {size}, {state}")
        if self.flipped:
            lines.append(f"\n{self.flipped} surface(s) with reversed orientation corrected")
        for w in self.warnings:
            lines.append(f"WARNING: {w}")
        return "\n".join(lines)


def _point_mesh_distance(P, V, T, chunk=200000):
    """Distance of every point P to the triangles (V, T) (exact point-triangle distance, vectorised)."""
    A, B, C = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    out = np.full(len(P), np.inf)
    step = max(1, chunk // max(len(T), 1))
    for s in range(0, len(P), step):
        p = P[s:s + step, None, :]
        ab, ac, ap = B - A, C - A, p - A
        d1, d2 = (ab * ap).sum(-1), (ac * ap).sum(-1)
        bp = p - B
        d3, d4 = (ab * bp).sum(-1), (ac * bp).sum(-1)
        cp = p - C
        d5, d6 = (ab * cp).sum(-1), (ac * cp).sum(-1)
        va = d3 * d6 - d5 * d4
        vb = d5 * d2 - d1 * d6
        vc = d1 * d4 - d3 * d2
        den = np.where(np.abs(va + vb + vc) < 1e-300, 1e-300, va + vb + vc)
        v = vb / den
        w = vc / den
        q = A + v[..., None] * ab + w[..., None] * ac                    # interior projection
        # regions (Ericson, Real-Time Collision Detection 5.1.5)
        with np.errstate(divide="ignore", invalid="ignore"):
            cases = [
                ((d1 <= 0) & (d2 <= 0), A + 0 * p),
                ((d3 >= 0) & (d4 <= d3), B + 0 * p),
                ((d6 >= 0) & (d5 <= d6), C + 0 * p),
                ((vc <= 0) & (d1 >= 0) & (d3 <= 0), A + (d1 / (d1 - d3))[..., None] * ab),
                ((vb <= 0) & (d2 >= 0) & (d6 <= 0), A + (d2 / (d2 - d6))[..., None] * ac),
                ((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0),
                 B + ((d4 - d3) / ((d4 - d3) + (d5 - d6)))[..., None] * (C - B)),
            ]
        done = np.zeros(d1.shape, bool)
        for m, val in cases:
            m = m & ~done
            q = np.where(m[..., None], val, q)
            done |= m
        out[s:s + step] = np.sqrt(((p - q) ** 2).sum(-1)).min(1)
    return out
