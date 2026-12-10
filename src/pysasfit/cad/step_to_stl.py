"""Convert a STEP file to STL with OpenCASCADE.  Stand-alone: needs only the module ``OCP``
(pip: ``cadquery-ocp``, conda-forge: ``ocp``).

    python step_to_stl.py model.step model.stl [deflection [angular [solids [repair]]]]

deflection  tessellation tolerance relative to the bounding-box diagonal (default 1e-3)
angular     largest angle between neighbouring facets in rad (default 0.1)
solids      write every solid of the file to its own file model_000.stl, model_001.stl, ... and their names
            (assembly / product names of the STEP file) to model.names.txt, one per line, so that pyCADsas can give
            every body its own scattering length density
repair      (after solids) make solids of the parts that are modelled as loose surfaces, see repair_loose()

Run it with any Python that has OCP (a conda environment with ``ocp``, a python.org Python with ``cadquery-ocp``).
pyCADsas calls it by itself (reader "python", see :mod:`pysasfit.cad.io`) and imports it for the reader "ocp".
Coordinates are written as OpenCASCADE hands them out (millimetres for STEP files).
"""
import os
import sys


def _label_seq():
    try:                                                  # OCP 7.7 / 7.8
        from OCP.TDF import TDF_LabelSequence
        return TDF_LabelSequence()
    except ImportError:                                   # OCP 8
        from OCP.collections import Sequence_TDF_Label
        return Sequence_TDF_Label()


def _clean(name):
    name = (name or "").strip()
    return "" if not name or name.lower().startswith("open cascade step translator") else name


def loose_surfaces(shape):
    """A compound of the shells that belong to no solid (and the faces that belong to no shell) of ``shape``,
    or None. Parts modelled as closed shells instead of solids (screws, nuts of many CAD exports) are such."""
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE
    from OCP.TopoDS import TopoDS_Compound
    from OCP.BRep import BRep_Builder
    comp, bld, n = TopoDS_Compound(), BRep_Builder(), 0
    bld.MakeCompound(comp)
    for kind, avoid in ((TopAbs_SHELL, TopAbs_SOLID), (TopAbs_FACE, TopAbs_SHELL)):
        exp = TopExp_Explorer(shape, kind, avoid)
        while exp.More():
            bld.Add(comp, exp.Current())
            n += 1
            exp.Next()
    return comp if n else None


#: BRepFill_Filling: points per edge and iterations of the filling surfaces of non-planar holes (speed against shape)
FILL_POINTS, FILL_ITER = 15, 2

#: diagonal of the model as read (before a repair: the caps of a repair may reach far outside), set by solids_of()
LAST_DIAG = None
#: shapes made by the repair (approximations: tessellated more coarsely), set by solids_of()
REPAIRED = []
#: factor on the tessellation tolerance and angle of the repaired parts
REPAIR_COARSER = 10.0

#: notes of the last repair (one line per part), see repair_loose()
REPAIR_NOTES = []


def _cast(name, shape):
    from OCP.TopoDS import TopoDS
    return (getattr(TopoDS, name + "_s", None) or getattr(TopoDS, name))(shape)


def _children(shape, kind):
    from OCP.TopExp import TopExp_Explorer
    exp, out = TopExp_Explorer(shape, kind), []
    while exp.More():
        out.append(exp.Current())
        exp.Next()
    return out


def _free_wires(shell, tol):
    """Closed wires of the free boundary (edges used by one face only) of a shell."""
    from OCP.ShapeAnalysis import ShapeAnalysis_FreeBounds
    from OCP.TopAbs import TopAbs_WIRE
    fb = ShapeAnalysis_FreeBounds(shell, tol, False, False)
    return _children(fb.GetClosedWires(), TopAbs_WIRE)


def _cap(wire, tol, filling=True):
    """A face closing the wire: a plane if the wire is planar, else a smooth filling surface."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from OCP.BRepFill import BRepFill_Filling
    from OCP.GeomAbs import GeomAbs_C0
    from OCP.TopAbs import TopAbs_EDGE
    w = _cast("Wire", wire)
    mk = BRepBuilderAPI_MakeFace(w, True)
    if mk.IsDone():
        return mk.Face()
    if not filling:
        return None                                              # the mesh repair closes it (pysasfit.cad.bodies)
    try:
        fill = BRepFill_Filling(3, FILL_POINTS, FILL_ITER, False, tol * 10, tol * 100, 0.01, 0.1, 8, 9)
        for e in _children(w, TopAbs_EDGE):
            fill.Add(_cast("Edge", e), GeomAbs_C0)
        fill.Build()
        return fill.Face() if fill.IsDone() else None
    except Exception:                                            # no surface for this loop: leave it open
        return None


def repair_loose(loose, rel_tol=1e-4, diag=None, thorough=False, fix_shell=None, fix_solid=None, fix_shape=None):
    """Closed solids made of the loose surfaces (a compound of shells and faces that belong to no solid): the faces
    are sewn together, every free boundary loop gets a cap, and each resulting shell becomes a solid. Parts of
    the CAD model that are missing are replaced by caps: an approximation. One line per solid is added to
    :data:`REPAIR_NOTES`.

    Fast by default: only planar caps and no ShapeFix; what remains open or inverted is handled afterwards on the
    mesh (hole closing, orientation, convex hull). ``thorough=True`` also builds filling surfaces for the non-planar
    holes and runs ShapeFix on shells, solids and invalid results (about 40 times slower, and the filling surfaces
    can reach far outside the part)."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing, BRepBuilderAPI_MakeSolid
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRep import BRep_Builder
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    from OCP.ShapeFix import ShapeFix_Solid, ShapeFix_Shell, ShapeFix_Shape
    from OCP.TopAbs import TopAbs_SHELL, TopAbs_FACE
    d = diag if diag else _diag([loose])
    tol = rel_tol * d
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Copy
    loose = BRepBuilderAPI_Copy(loose, True).Shape()             # sewing changes the shared edges of the original
    sew = BRepBuilderAPI_Sewing(tol)
    sew.Add(loose)
    sew.Perform()
    out = []
    for sh in _children(sew.SewedShape(), TopAbs_SHELL):
        shell = _cast("Shell", sh)
        shell.Free(True)
        caps = 0
        for w in _free_wires(shell, tol):
            f = _cap(w, tol, thorough)
            if f is not None:
                BRep_Builder().Add(shell, f)
                caps += 1
        if thorough if fix_shell is None else fix_shell:
            fix = ShapeFix_Shell(shell)
            fix.Perform()
            shell = fix.Shell()
        mk = BRepBuilderAPI_MakeSolid(shell)
        if not mk.IsDone():
            REPAIR_NOTES.append(f"a shell of {len(_children(shell, TopAbs_FACE))} faces could not be made a solid")
            continue
        solid = mk.Solid()
        if thorough if fix_solid is None else fix_solid:
            sf = ShapeFix_Solid(solid)
            sf.Perform()
            solid = sf.Solid()
        g = GProp_GProps()
        BRepGProp.VolumeProperties_s(solid, g)
        vol = g.Mass()
        if vol < 0:
            solid, vol = solid.Reversed(), -vol
        if (thorough if fix_shape is None else fix_shape) and not BRepCheck_Analyzer(solid).IsValid():
            fx = ShapeFix_Shape(solid)
            fx.Perform()
            if BRepCheck_Analyzer(fx.Shape()).IsValid():
                solid = fx.Shape()
        if vol < 1e-9 * d ** 3:
            continue                                            # a skin without volume (a sheet): no solid
        left = len(_free_wires(_cast("Shell", _children(solid, TopAbs_SHELL)[0]), tol)) if _children(solid, TopAbs_SHELL) else 0
        REPAIR_NOTES.append(f"{len(_children(shell, TopAbs_FACE))} faces, {caps} cap(s)"
                            + (f", {left} loop(s) still open" if left else ""))
        out.append(solid)
    return out


def named_solids(path, repair=False):
    """[(solid, name)] of a STEP file, with the placements of an assembly applied; names from the assembly
    structure (product name, else instance name; '' when the file has none). [] when the file has no solids."""
    from OCP.TDocStd import TDocStd_Document
    from OCP.TCollection import TCollection_ExtendedString
    from OCP.XCAFDoc import XCAFDoc_DocumentTool, XCAFDoc_ShapeTool
    from OCP.TDataStd import TDataStd_Name
    from OCP.TDF import TDF_Label
    from OCP.STEPCAFControl import STEPCAFControl_Reader
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_SOLID
    from OCP.TopLoc import TopLoc_Location

    doc = TDocStd_Document(TCollection_ExtendedString("pycadsas"))
    r = STEPCAFControl_Reader()
    r.SetNameMode(True)
    if r.ReadFile(str(path)) != IFSelect_RetDone or not r.Transfer(doc):
        raise OSError(f"cannot read STEP file {path}")
    st = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())

    def name(lab):
        a = TDataStd_Name()
        return _clean(a.Get().ToExtString()) if lab.FindAttribute(TDataStd_Name.GetID_s(), a) else ""

    out = []
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    box = Bnd_Box()

    def walk(lab, loc, label_name):
        if XCAFDoc_ShapeTool.IsAssembly_s(lab):
            comps = _label_seq()
            XCAFDoc_ShapeTool.GetComponents_s(lab, comps, False)
            for i in range(1, comps.Length() + 1):
                c = comps.Value(i)
                ref = TDF_Label()
                XCAFDoc_ShapeTool.GetReferredShape_s(c, ref)
                cl = XCAFDoc_ShapeTool.GetShape_s(c).Location()
                walk(ref, loc.Multiplied(cl), name(ref) or name(c))
            return
        shape = XCAFDoc_ShapeTool.GetShape_s(lab)
        if not loc.IsIdentity():
            shape = shape.Moved(loc)
        BRepBndLib.Add_s(shape, box)
        exp = TopExp_Explorer(shape, TopAbs_SOLID)
        sol = []
        while exp.More():
            sol.append(exp.Current())
            exp.Next()
        nm = label_name or name(lab)
        for k, s in enumerate(sol):
            out.append((s, nm if len(sol) == 1 or not nm else f"{nm} {k + 1}"))
        loose = loose_surfaces(shape)                        # screws etc. modelled as shells, not as solids
        if loose is not None and repair:
            for k, sol in enumerate(repair_loose(loose)):
                REPAIRED.append(sol)
                out.append((sol, f"{nm} surface part {k + 1}" if nm else ""))
        elif loose is not None:
            out.append((loose, (nm + " (surfaces)") if nm else ""))

    free = _label_seq()
    st.GetFreeShapes(free)
    for i in range(1, free.Length() + 1):
        lab = free.Value(i)
        walk(lab, TopLoc_Location(), name(lab))
    global LAST_DIAG
    if not box.IsVoid():
        lo, hi = box.CornerMin(), box.CornerMax()
        LAST_DIAG = ((hi.X() - lo.X()) ** 2 + (hi.Y() - lo.Y()) ** 2 + (hi.Z() - lo.Z()) ** 2) ** 0.5
    return out


def read_shape(path):
    from OCP.STEPControl import STEPControl_Reader
    from OCP.IFSelect import IFSelect_RetDone
    reader = STEPControl_Reader()
    if reader.ReadFile(str(path)) != IFSelect_RetDone:
        raise OSError(f"cannot read STEP file {path}")
    reader.TransferRoots()
    shape = reader.OneShape()
    if shape.IsNull():
        raise ValueError("STEP file contains no shape")
    return shape


def solids_of(path, repair=False):
    """[(solid or whole shape, name)]: the named solids (XCAF), else the solids of the plain reader, else the
    whole shape as one part."""
    global LAST_DIAG
    LAST_DIAG = None
    del REPAIRED[:]
    try:
        parts = named_solids(path, repair)
    except (ImportError, AttributeError, TypeError):         # an OCP without XCAF bindings
        parts = []
    if parts:
        return parts
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_SOLID
    shape = read_shape(path)
    LAST_DIAG = _diag([shape])
    exp = TopExp_Explorer(shape, TopAbs_SOLID)
    parts = []
    while exp.More():
        parts.append((exp.Current(), ""))
        exp.Next()
    loose = loose_surfaces(shape)
    if loose is not None and repair:
        for sol in repair_loose(loose):
            REPAIRED.append(sol)
            parts.append((sol, ""))
    elif loose is not None:
        parts.append((loose, ""))
    return parts or [(shape, "")]


def _diag(shapes):
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    box = Bnd_Box()
    for s in shapes:
        BRepBndLib.Add_s(s, box)
    lo, hi = box.CornerMin(), box.CornerMax()
    return ((hi.X() - lo.X()) ** 2 + (hi.Y() - lo.Y()) ** 2 + (hi.Z() - lo.Z()) ** 2) ** 0.5


def mesh(shapes, deflection=1e-3, angular=0.1, diag=None):
    """Tessellate every shape (tolerance relative to ``diag``, default the diagonal of all of them)."""
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    d = diag if diag else _diag(shapes)
    for s in shapes:
        BRepMesh_IncrementalMesh(s, deflection * d, False, angular, True)


def mesh_parts(parts, deflection=1e-3, angular=0.1):
    """Tessellate the shapes of ``parts`` ([(shape, name)] from solids_of): relative to the diagonal of the model as
    it was read; the parts made by a repair are approximations anyway and get a tolerance and angle
    :data:`REPAIR_COARSER` times coarser (their threads would otherwise take a million facets)."""
    shapes = [sh for sh, _ in parts]
    d = LAST_DIAG or _diag(shapes)
    fine = [sh for sh in shapes if not any(sh.IsSame(r) for r in REPAIRED)]
    coarse = [sh for sh in shapes if any(sh.IsSame(r) for r in REPAIRED)]
    mesh(fine, deflection, angular, d)
    mesh(coarse, deflection * REPAIR_COARSER, min(angular * REPAIR_COARSER, 0.6), d)


def triangles(shape):
    """(vertices, triangles) of a meshed shape; reversed faces are flipped (outward orientation)."""
    import numpy as np
    from OCP.BRep import BRep_Tool
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_FACE, TopAbs_REVERSED
    from OCP.TopoDS import TopoDS
    from OCP.TopLoc import TopLoc_Location
    verts, tris, base = [], [], 0
    exp = TopExp_Explorer(shape, TopAbs_FACE)
    while exp.More():
        face = TopoDS.Face_s(exp.Current()) if hasattr(TopoDS, "Face_s") else TopoDS.Face(exp.Current())
        loc = TopLoc_Location()
        tri = BRep_Tool.Triangulation_s(face, loc)
        if tri is not None:
            trsf = loc.Transformation()
            pts = np.array([[p.X(), p.Y(), p.Z()] for p in
                            (tri.Node(i).Transformed(trsf) for i in range(1, tri.NbNodes() + 1))])
            idx = np.array([tri.Triangle(i).Get() for i in range(1, tri.NbTriangles() + 1)]) - 1
            if face.Orientation() == TopAbs_REVERSED:
                idx = idx[:, ::-1]
            verts.append(pts)
            tris.append(idx + base)
            base += len(pts)
        exp.Next()
    if not verts:
        return np.zeros((0, 3)), np.zeros((0, 3), int)
    return np.vstack(verts), np.vstack(tris)


def write_stl(shape, dst):
    from OCP.StlAPI import StlAPI_Writer
    w = StlAPI_Writer()
    w.ASCIIMode = False
    if not w.Write(shape, dst):
        raise OSError(f"cannot write {dst}")


def convert(src, dst, deflection=1e-3, angular=0.1, solids=False, repair=False):
    parts = solids_of(src, repair) if solids else [(read_shape(src), "")]
    mesh_parts(parts, deflection, angular)
    if not solids:
        write_stl(parts[0][0], dst)
        return
    stem = os.path.splitext(dst)[0]
    for i, (s, _n) in enumerate(parts):
        write_stl(s, f"{stem}_{i:03d}.stl")
    with open(stem + ".names.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(n.replace("\n", " ") for _s, n in parts) + "\n")
    if REPAIR_NOTES:
        with open(stem + ".repair.txt", "w", encoding="utf-8") as fh:
            fh.write("\n".join(REPAIR_NOTES) + "\n")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    nums = [float(a) for a in sys.argv[3:5]]
    convert(sys.argv[1], sys.argv[2], *nums, solids=len(sys.argv) > 5 and sys.argv[5] == "solids",
            repair=len(sys.argv) > 6 and sys.argv[6] == "repair")
