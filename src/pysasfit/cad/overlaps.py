"""Intersections of overlapping bodies (for pyCADsas priorities).  Stand-alone like ``step_to_stl.py``: it can be run
by another Python that has OCP or manifold3d (``python overlaps.py job.npz result.npz``).

Two engines:

``brep``      OpenCASCADE boolean *common* of the solids of a STEP file (exact B-rep geometry). The volume of the
              common part is exact, so a pair whose B-rep solids only touch (volume 0) is recognised as a
              *tessellation artefact*: their meshes overlap only because curved faces were tessellated separately.
              The common solids are tessellated for the scattering correction.
``manifold``  manifold3d boolean intersection of the (closed) triangle meshes. Exact for the meshes; slivers of
              tessellation show up as very thin parts (see ``thickness``).

A result is a list of dicts: ``members`` (indices of the overlapping solids / meshes, two or more),
``volume`` (exact for brep, of the meshes for manifold), ``area`` (surface of the common part),
``vertices``/``triangles`` (its mesh, None when the volume is 0) and ``engine``. Higher orders (three or more
bodies) are the commons of lower-order commons with a further body, up to ``max_order``.
"""
import itertools
import os
import sys

import numpy as np


# ------------------------------------------------------------------------------------------------- availability
def have_manifold():
    try:
        import manifold3d  # noqa: F401
        return True
    except ImportError:
        return False


def have_ocp():
    import importlib.util
    try:
        return importlib.util.find_spec("OCP") is not None
    except (ImportError, ValueError):
        return False


# ------------------------------------------------------------------------------------------------- manifold3d
def _to_manifold(V, T):
    import manifold3d as mf
    V = np.ascontiguousarray(V, np.float64)
    T = np.ascontiguousarray(T, np.uint32)
    if hasattr(mf, "Mesh64"):
        m = mf.Manifold(mf.Mesh64(vert_properties=V, tri_verts=T))
    else:
        m = mf.Manifold(mf.Mesh(vert_properties=V.astype(np.float32), tri_verts=T))
    return m


def _from_manifold(m):
    mesh = m.to_mesh64() if hasattr(m, "to_mesh64") else m.to_mesh()
    V = np.asarray(mesh.vert_properties, float)[:, :3]
    T = np.asarray(mesh.tri_verts, np.int64)
    return V, T


def _area(V, T):
    return float(0.5 * np.linalg.norm(np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]), axis=1).sum())


def mesh_overlaps(meshes, pairs=None, max_order=4, vol_tol=0.0):
    """Intersections of closed meshes [(V, T), ...] with manifold3d. ``pairs``: candidate pairs (default all)."""
    ms = [_to_manifold(V, T) for V, T in meshes]
    bad = [i for i, m in enumerate(ms) if str(m.status()) not in ("Error.NoError", "NoError")]
    if pairs is None:
        pairs = list(itertools.combinations(range(len(ms)), 2))
    out, level = [], {}
    for i, j in pairs:
        if i in bad or j in bad:
            continue
        c = ms[i] ^ ms[j]
        v = float(c.volume())
        if v > vol_tol:
            level[(i, j)] = c
            V, T = _from_manifold(c)
            out.append(dict(members=(i, j), volume=v, area=float(c.surface_area()) if hasattr(c, "surface_area")
                            else _area(V, T), vertices=V, triangles=T, engine="manifold"))
    for _order in range(3, max_order + 1):
        nxt = {}
        for S, c in level.items():
            for k in range(max(S) + 1, len(ms)):
                if k in bad or any(tuple(sorted((a, k))) not in {o["members"] for o in out if len(o["members"]) == 2}
                                   for a in S):
                    continue
                c2 = c ^ ms[k]
                v = float(c2.volume())
                if v > vol_tol:
                    key = S + (k,)
                    nxt[key] = c2
                    V, T = _from_manifold(c2)
                    out.append(dict(members=key, volume=v, area=_area(V, T), vertices=V, triangles=T,
                                    engine="manifold"))
        level = nxt
        if not level:
            break
    return out, bad


# ------------------------------------------------------------------------------------------------- OpenCASCADE
def _props(shape):
    from OCP.GProp import GProp_GProps
    from OCP.BRepGProp import BRepGProp
    g = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, g)
    a = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, a)
    c = g.CentreOfMass()
    return float(g.Mass()), float(a.Mass()), np.array([c.X(), c.Y(), c.Z()])


def brep_solids(path):
    """[(solid, volume, centroid)] of a STEP file (the same solids as the reader 'ocp', in the same order)."""
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    import step_to_stl as s2s
    out = []
    for s, _name in s2s.solids_of(path):
        v, _a, c = _props(s)
        out.append((s, abs(v), c))
    return out


def brep_overlaps(path, pairs=None, max_order=4, deflection=1e-3, angular=0.1, vol_rel_tol=1e-9):
    """Commons of the solids of a STEP file (OpenCASCADE). Indices refer to :func:`brep_solids`.
    Also returns the solids' (volume, centroid) so that the caller can match them to its bodies."""
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    import step_to_stl as s2s
    sol = brep_solids(path)
    shapes = [s for s, _v, _c in sol]
    diag = s2s._diag(shapes)
    if pairs is None:                                  # only solids whose bounding boxes meet
        from OCP.Bnd import Bnd_Box
        from OCP.BRepBndLib import BRepBndLib
        boxes = []
        for s in shapes:
            b = Bnd_Box()
            BRepBndLib.Add_s(s, b)
            b.Enlarge(1e-6 * diag)
            boxes.append(b)
        pairs = [(i, j) for i, j in itertools.combinations(range(len(shapes)), 2) if not boxes[i].IsOut(boxes[j])]
    vmin = vol_rel_tol * max((v for _s, v, _c in sol), default=1.0)
    out, level, pairset = [], {}, set()

    def common(a, b):
        op = BRepAlgoAPI_Common(a, b)
        op.Build()
        if not op.IsDone():
            return None
        return op.Shape()

    def add(key, shp):
        v, area, _c = _props(shp)
        v = abs(v)
        rec = dict(members=key, volume=v, area=area, vertices=None, triangles=None, engine="brep")
        if v > vmin:
            from OCP.BRepMesh import BRepMesh_IncrementalMesh
            BRepMesh_IncrementalMesh(shp, deflection * diag, False, angular, True)
            V, T = s2s.triangles(shp)
            if len(T):
                rec["vertices"], rec["triangles"] = V, T
        out.append(rec)
        return v > vmin

    for i, j in pairs:
        shp = common(shapes[i], shapes[j])
        if shp is not None and add((i, j), shp):
            level[(i, j)] = shp
            pairset.add((i, j))
    for _order in range(3, max_order + 1):
        nxt = {}
        for S, shp in level.items():
            for k in range(max(S) + 1, len(shapes)):
                if any(tuple(sorted((a, k))) not in pairset for a in S):
                    continue
                s2 = common(shp, shapes[k])
                if s2 is not None and add(S + (k,), s2):
                    nxt[S + (k,)] = s2
        level = nxt
        if not level:
            break
    return out, [(v, c) for _s, v, c in sol]


# ------------------------------------------------------------------------------------------------- job files
def save_result(path, res, solids=None, bad=()):
    d = {"n": np.array(len(res)), "bad": np.array(list(bad), int)}
    for i, r in enumerate(res):
        d[f"members_{i}"] = np.array(r["members"], int)
        d[f"volume_{i}"] = np.array(r["volume"])
        d[f"area_{i}"] = np.array(r["area"])
        d[f"engine_{i}"] = np.array(r["engine"])
        if r["vertices"] is not None:
            d[f"V_{i}"] = np.asarray(r["vertices"], float)
            d[f"T_{i}"] = np.asarray(r["triangles"], np.int64)
    if solids is not None:
        d["solid_vol"] = np.array([v for v, _c in solids])
        d["solid_cen"] = np.array([c for _v, c in solids]).reshape(-1, 3)
    np.savez(path, **d)


def load_result(path):
    z = np.load(path, allow_pickle=False)
    res = []
    for i in range(int(z["n"])):
        res.append(dict(members=tuple(int(x) for x in z[f"members_{i}"]), volume=float(z[f"volume_{i}"]),
                        area=float(z[f"area_{i}"]), engine=str(z[f"engine_{i}"]),
                        vertices=z[f"V_{i}"] if f"V_{i}" in z else None,
                        triangles=z[f"T_{i}"] if f"T_{i}" in z else None))
    solids = None
    if "solid_vol" in z:
        solids = list(zip(z["solid_vol"].tolist(), list(z["solid_cen"])))
    return res, solids, [int(b) for b in z["bad"]]


def run_job(job, result):
    """Job file (npz): mode 'brep' (path, deflection, angular, max_order, pairs) or 'mesh' (V_i, T_i, pairs)."""
    z = np.load(job, allow_pickle=False)
    mode = str(z["mode"])
    pairs = [tuple(p) for p in z["pairs"].tolist()] if "pairs" in z and len(z["pairs"]) else None
    max_order = int(z["max_order"])
    if mode == "brep":
        res, solids = brep_overlaps(str(z["path"]), None, max_order, float(z["deflection"]), float(z["angular"]))
        save_result(result, res, solids)
    else:
        n = int(z["n"])
        meshes = [(z[f"V_{i}"], z[f"T_{i}"]) for i in range(n)]
        res, bad = mesh_overlaps(meshes, pairs, max_order)
        save_result(result, res, None, bad)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    run_job(sys.argv[1], sys.argv[2])
