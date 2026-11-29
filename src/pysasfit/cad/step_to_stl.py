"""Convert a STEP file to STL with OpenCASCADE.  Stand-alone: needs only the module ``OCP``
(pip: ``cadquery-ocp``, conda-forge: ``ocp``).

    python step_to_stl.py model.step model.stl [deflection [angular [solids]]]

deflection  tessellation tolerance relative to the bounding-box diagonal (default 1e-3)
angular     largest angle between neighbouring facets in rad (default 0.1)
solids      write every solid of the file to its own file model_000.stl, model_001.stl, ... and their names
            (assembly / product names of the STEP file) to model.names.txt, one per line, so that pyCADsas can give
            every body its own scattering length density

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


def named_solids(path):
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
        exp = TopExp_Explorer(shape, TopAbs_SOLID)
        sol = []
        while exp.More():
            sol.append(exp.Current())
            exp.Next()
        nm = label_name or name(lab)
        for k, s in enumerate(sol):
            out.append((s, nm if len(sol) == 1 or not nm else f"{nm} {k + 1}"))

    free = _label_seq()
    st.GetFreeShapes(free)
    for i in range(1, free.Length() + 1):
        lab = free.Value(i)
        walk(lab, TopLoc_Location(), name(lab))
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


def solids_of(path):
    """[(solid or whole shape, name)]: the named solids (XCAF), else the solids of the plain reader, else the
    whole shape as one part."""
    try:
        parts = named_solids(path)
    except (ImportError, AttributeError, TypeError):         # an OCP without XCAF bindings
        parts = []
    if parts:
        return parts
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopAbs import TopAbs_SOLID
    shape = read_shape(path)
    exp = TopExp_Explorer(shape, TopAbs_SOLID)
    parts = []
    while exp.More():
        parts.append((exp.Current(), ""))
        exp.Next()
    return parts or [(shape, "")]


def _diag(shapes):
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    box = Bnd_Box()
    for s in shapes:
        BRepBndLib.Add_s(s, box)
    lo, hi = box.CornerMin(), box.CornerMax()
    return ((hi.X() - lo.X()) ** 2 + (hi.Y() - lo.Y()) ** 2 + (hi.Z() - lo.Z()) ** 2) ** 0.5


def mesh(shapes, deflection=1e-3, angular=0.1):
    """Tessellate every shape (tolerance relative to the diagonal of all of them)."""
    from OCP.BRepMesh import BRepMesh_IncrementalMesh
    d = _diag(shapes)
    for s in shapes:
        BRepMesh_IncrementalMesh(s, deflection * d, False, angular, True)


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


def convert(src, dst, deflection=1e-3, angular=0.1, solids=False):
    parts = solids_of(src) if solids else [(read_shape(src), "")]
    mesh([s for s, _ in parts], deflection, angular)
    if not solids:
        write_stl(parts[0][0], dst)
        return
    stem = os.path.splitext(dst)[0]
    for i, (s, _n) in enumerate(parts):
        write_stl(s, f"{stem}_{i:03d}.stl")
    with open(stem + ".names.txt", "w", encoding="utf-8") as fh:
        fh.write("\n".join(n.replace("\n", " ") for _s, n in parts) + "\n")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    nums = [float(a) for a in sys.argv[3:5]]
    convert(sys.argv[1], sys.argv[2], *nums, solids=len(sys.argv) > 5 and sys.argv[5] == "solids")
