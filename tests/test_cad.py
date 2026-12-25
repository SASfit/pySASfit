import os
import numpy as np
import pytest
import trimesh

import pysasfit.cad as pc
from pysasfit.cad import formfactor as ff
from pysasfit.cad.polyhedron import Polyhedron

rng = np.random.default_rng(1)


def box(a=2.0, b=3.0, c=5.0):
    m = trimesh.creation.box((a, b, c))
    return Polyhedron.from_mesh(m.vertices, m.faces), (a, b, c)


def box_amp(q, dims):
    a, b, c = dims
    return (a * np.sinc(q[:, 0] * a / 2 / np.pi) * b * np.sinc(q[:, 1] * b / 2 / np.pi)
            * c * np.sinc(q[:, 2] * c / 2 / np.pi))


def test_box_properties():
    P, (a, b, c) = box()
    assert P.n_faces == 6 and P.n_edges == 24          # merged coplanar triangles -> 6 quads
    assert P.volume == pytest.approx(a * b * c)
    assert P.surface == pytest.approx(2 * (a * b + b * c + a * c))
    assert P.rg ** 2 == pytest.approx((a * a + b * b + c * c) / 12)
    assert P.watertight


@pytest.mark.parametrize("use_numba", [True, False])
def test_box_amplitude_analytic(use_numba):
    P, dims = box()
    q = rng.normal(size=(400, 3)) * rng.choice([0.01, 0.3, 2, 8, 30], size=(400, 1))
    F = ff.amplitude(P, q, use_numba=use_numba)
    ref = box_amp(q, dims)
    assert np.allclose(F, ref, rtol=1e-8, atol=1e-9 * P.volume)


def test_special_directions_and_small_q():
    P, dims = box()
    # q along face normals, edges, diagonals, and tiny q: all limits that need expansions
    q = []
    for d in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 1, 1), (1, 0, 1e-9)]:
        d = np.array(d, float) / np.linalg.norm(d)
        for m in [1e-9, 1e-5, 5e-4, 2e-3, 0.1, 3.0, 40.0]:
            q.append(m * d)
    q = np.array(q)
    for nb in (True, False):
        F = ff.amplitude(P, q, use_numba=nb)
        assert np.allclose(F, box_amp(q, dims), rtol=1e-7, atol=1e-8 * P.volume), nb


def test_numba_equals_numpy_on_general_shape():
    pts = rng.normal(size=(14, 3))
    h = trimesh.convex.convex_hull(pts)
    P = Polyhedron.from_mesh(h.vertices, h.faces)
    q = rng.normal(size=(300, 3)) * 3
    assert np.allclose(ff.amplitude(P, q), ff.amplitude(P, q, use_numba=False), rtol=1e-9, atol=1e-10)


def test_translation_and_rotation_invariance():
    pts = rng.normal(size=(12, 3))
    h = trimesh.convex.convex_hull(pts)
    P0 = Polyhedron.from_mesh(h.vertices, h.faces)
    P1 = Polyhedron.from_mesh(h.vertices + [10, -4, 7], h.faces)
    q = rng.normal(size=(50, 3)) * 2
    assert np.allclose(np.abs(ff.amplitude(P0, q)), np.abs(ff.amplitude(P1, q)), rtol=1e-8)
    R = ff.rotation_matrix(30, 50, 70)
    Pr = Polyhedron.from_mesh(h.vertices @ R.T, h.faces)
    assert np.allclose(np.abs(ff.amplitude(P0, q, rotation=R)), np.abs(ff.amplitude(Pr, q)), rtol=1e-8)


def test_merged_equals_triangulated():
    m = trimesh.creation.box((1, 2, 3))
    A = Polyhedron.from_mesh(m.vertices, m.faces, merge_coplanar=True)
    B = Polyhedron.from_mesh(m.vertices, m.faces, merge_coplanar=False)
    assert B.n_faces == 12 and A.n_faces == 6
    q = rng.normal(size=(100, 3)) * 5
    assert np.allclose(ff.amplitude(A, q), ff.amplitude(B, q), rtol=1e-9, atol=1e-10)


def test_nonconvex_with_hole_in_face():
    """L-shape (non-convex face) and a plate with a square hole through it (face with inner loop)."""
    outer = trimesh.creation.box((4, 4, 1))
    hole = trimesh.creation.box((1, 1, 3))
    plate = outer.difference(hole, engine="manifold") if _has_boolean() else None
    if plate is None:
        pytest.skip("no boolean engine")
    P = Polyhedron.from_mesh(plate.vertices, plate.faces)
    assert P.volume == pytest.approx(16 - 1)
    # analytic: F_plate = F_outer - F_hole (both centred at origin; same centre of mass)
    q = rng.normal(size=(100, 3)) * 3
    ref = box_amp(q, (4, 4, 1)) - box_amp(q, (1, 1, 1))
    Fq = ff.amplitude(P, q)
    # plate centroid is at the origin by symmetry, so phases agree
    assert np.allclose(Fq, ref, rtol=1e-7, atol=1e-8)


def _has_boolean():
    try:
        trimesh.creation.box().difference(trimesh.creation.box(), engine="manifold")
        return True
    except Exception:
        return False


def test_powder_average_box_converges_to_quadrature():
    P, dims = box(1.0, 1.0, 1.0)
    q = np.array([0.05, 1.0, 5.0, 15.0])
    Ia = ff.powder_average(P, q)
    # reference: dense Gauss-Legendre x uniform phi quadrature over the full sphere
    xg, wg = np.polynomial.legendre.leggauss(160)
    phis = np.linspace(0, 2 * np.pi, 320, endpoint=False)
    ref = []
    for qm in q:
        z, ph = np.meshgrid(xg, phis, indexing='ij')
        r = np.sqrt(1 - z ** 2)
        qv = qm * np.stack([r * np.cos(ph), r * np.sin(ph), z], -1).reshape(-1, 3)
        w = np.repeat(wg, len(phis)) / (2 * len(phis))
        ref.append((w * np.abs(box_amp(qv, dims)) ** 2).sum() / wg.sum() * 2)
    assert np.allclose(Ia, ref, rtol=1e-6)


def test_guinier_radius():
    P, (a, b, c) = box(2, 3, 5)
    q = np.array([1e-4, 1e-3])
    I = ff.powder_average(P, q)
    # I/V^2 ~ 1 - q^2 Rg^2 / 3
    est = 3 * (1 - I / P.volume ** 2) / q ** 2
    assert est[0] == pytest.approx(P.rg ** 2, rel=1e-5)


def test_sphere_vs_analytic():
    s = trimesh.creation.icosphere(subdivisions=4, radius=1.0)
    P = Polyhedron.from_mesh(s.vertices, s.faces)
    q = np.array([0.1, 1.0, 3.0, 6.0])
    Ip = ff.powder_average(P, q) / P.volume ** 2
    R = (3 * P.volume / (4 * np.pi)) ** (1 / 3)       # equal-volume sphere
    x = q * R
    Is = (3 * (np.sin(x) - x * np.cos(x)) / x ** 3) ** 2
    assert np.allclose(Ip[:2], Is[:2], rtol=2e-2)
    assert np.allclose(Ip[2], Is[2], atol=2e-3)


def test_convex_hull_vs_voxel_integration():
    pts = rng.uniform(-1, 1, size=(9, 3))
    h = trimesh.convex.convex_hull(pts)
    P = Polyhedron.from_mesh(h.vertices, h.faces)
    n = 90
    g = (np.arange(n) + 0.5) / n * 2 - 1
    X = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
    from scipy.spatial import Delaunay
    inside = Delaunay(h.vertices).find_simplex(X) >= 0
    dv = (2 / n) ** 3
    Xin = X[inside] - P.offset
    q = np.array([[1.3, -0.7, 2.1], [0.4, 0.2, -1.0], [3.0, 1.0, 0.5]])
    for qq in q:
        ref = np.exp(1j * Xin @ qq).sum() * dv
        assert ff.amplitude(P, qq[None])[0] == pytest.approx(ref, rel=3e-2, abs=3e-3)


def test_absolute_scale_sphere():
    P, _ = box(10, 10, 10)
    # I(0) = phi * V * drho^2  (units: 1/cm, V in nm^3, drho in 1e-6/A^2)
    I0 = ff.intensity_1d(P, np.array([1e-5]), phi=0.01, drho=2.0)[0]
    assert I0 == pytest.approx(1e7 * 0.01 * P.volume * (2e-4) ** 2, rel=1e-6)


def test_io_stl_roundtrip(tmp_path):
    m = trimesh.creation.box((2, 3, 5))
    for fmt in ('stl', ):
        p = tmp_path / f"b.{fmt}"
        m.export(p)
        P = pc.load(p, unit='A')                       # 1 coordinate unit = 0.1 nm
        assert P.volume == pytest.approx(30 * 0.1 ** 3)
    p = tmp_path / "ascii.stl"
    p.write_text(trimesh.exchange.stl.export_stl_ascii(m))
    assert pc.load(p).volume == pytest.approx(30)


def test_step_roundtrip(tmp_path):
    pytest.importorskip("OCP")
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeCylinder
    from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs

    def write(shape, name):
        w = STEPControl_Writer()
        w.Transfer(shape, STEP_AS_IS)
        p = str(tmp_path / name)
        assert w.Write(p)
        return p

    STEP_AS_IS = STEPControl_AsIs
    p = write(BRepPrimAPI_MakeBox(10, 20, 30).Shape(), "box.step")
    P = pc.load(p)
    assert P.n_faces == 6 and P.volume == pytest.approx(6000, rel=1e-9)
    q = rng.normal(size=(20, 3)) * 0.2
    assert np.allclose(np.abs(ff.amplitude(P, q)), np.abs(box_amp(q, (10, 20, 30))), rtol=1e-7)

    # curved body: converges with tessellation fineness
    ps = write(BRepPrimAPI_MakeSphere(5.0).Shape(), "sphere.step")
    v_true = 4 / 3 * np.pi * 125
    err = [abs(pc.load(ps, angular=a).volume / v_true - 1) for a in (0.4, 0.1, 0.05)]
    assert err[0] > err[1] > err[2] and err[1] < 3e-3     # defaults are good to ~0.1-0.3 % in volume
    pcyl = write(BRepPrimAPI_MakeCylinder(3.0, 12.0).Shape(), "cyl.step")
    assert pc.load(pcyl, deflection=1e-3).volume == pytest.approx(np.pi * 9 * 12, rel=2e-3)


def test_cli_and_viewer_smoke(tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    from pysasfit.cad import cli, viewer
    m = trimesh.creation.box((5, 6, 7))
    stl = tmp_path / "b.stl"
    m.export(stl)
    out, png = tmp_path / "iq.txt", tmp_path / "r.png"
    assert cli.main(["calc", str(stl), "--nq", "20", "--out", str(out), "--save", str(png)]) == 0
    d = np.loadtxt(out)
    assert d.shape == (20, 3) and d[0, 2] == pytest.approx(1.0, abs=1e-3)      # P(q->0) = 1
    assert png.stat().st_size > 5000
    P = pc.load(stl)
    img = viewer.ModelView(P, interactive=False).render(200, 2)
    assert img.shape == (200, 200, 4) and 0.15 < img[..., 3].mean() < 0.9      # something drawn, background transparent


def test_step_without_ocp_uses_external_python(tmp_path, monkeypatch):
    """No OpenCASCADE in this interpreter: PYCADSAS_STEP_PYTHON converts via a second Python; else a helpful error."""
    pytest.importorskip("OCP")
    import sys
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
    from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs
    w = STEPControl_Writer()
    w.Transfer(BRepPrimAPI_MakeBox(10, 20, 30).Shape(), STEPControl_AsIs)
    p = str(tmp_path / "box.step")
    assert w.Write(p)
    for k in [k for k in sys.modules if k == "OCP" or k.startswith("OCP.")]:
        monkeypatch.delitem(sys.modules, k)                     # forget what earlier tests imported
    monkeypatch.setitem(sys.modules, "OCP", None)               # import OCP now fails in this process
    monkeypatch.delenv("PYCADSAS_STEP_PYTHON", raising=False)
    monkeypatch.delenv("PYCADSAS_STEP_CONVERTER", raising=False)
    monkeypatch.delenv("PYCADSAS_FREECAD", raising=False)
    monkeypatch.setattr("pysasfit.cad.io._find_converter", lambda: None)
    monkeypatch.setattr("pysasfit.cad.io._find_freecad", lambda: None)     # an installed FreeCAD would read it
    monkeypatch.setattr("pysasfit.cad.io._conda_envs", lambda: [])         # ... and so would a conda cadquery
    with pytest.raises(ImportError, match="PYCADSAS_STEP_PYTHON"):
        pc.load(p)
    monkeypatch.setenv("PYCADSAS_STEP_PYTHON", sys.executable)  # a Python that has OCP (here: the same one)
    P = pc.load(p)
    assert P.n_faces == 6 and P.volume == pytest.approx(6000, rel=1e-9)


def test_step_via_cpp_converter(tmp_path, monkeypatch):
    """The step2stl converter (C++ against OpenCASCADE, for Pythons without OCP) is found and used."""
    import shutil, subprocess, sys
    inc = "/usr/include/opencascade"
    if shutil.which("g++") is None or not os.path.isdir(inc):
        pytest.skip("no C++ compiler / OpenCASCADE headers")
    pytest.importorskip("OCP")
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
    from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs
    w = STEPControl_Writer()
    w.Transfer(BRepPrimAPI_MakeBox(10, 20, 30).Shape(), STEPControl_AsIs)
    p = str(tmp_path / "box.step")
    assert w.Write(p)
    cpp = os.path.join(os.path.dirname(pc.__file__), "cpp", "build_step2stl.sh")
    exe = str(tmp_path / "step2stl")
    env = dict(os.environ, PREFIX="/usr", OCC_INCLUDE=inc)
    subprocess.run(["sh", cpp, exe], check=True, env=env, capture_output=True)
    for k in [k for k in sys.modules if k == "OCP" or k.startswith("OCP.")]:
        monkeypatch.delitem(sys.modules, k)
    monkeypatch.setitem(sys.modules, "OCP", None)
    monkeypatch.setenv("PYCADSAS_STEP_CONVERTER", exe)
    P = pc.load(p)
    assert P.n_faces == 6 and P.volume == pytest.approx(6000, rel=1e-9)


# ---------------------------------------------------------------------------------------------- voids, touching bodies
def _box(e, c=(0, 0, 0)):
    return trimesh.creation.box(e, transform=trimesh.transformations.translation_matrix(c))


def test_hollow_particle_keeps_its_void():
    """The inner surface of a hollow particle points into the void: it must not be turned outward (that made a
    hollow box solid + solid, volume 1064 instead of 936)."""
    o, i = _box((10, 10, 10)), _box((4, 4, 4))
    i.invert()
    m = trimesh.util.concatenate([o, i])
    P = Polyhedron.from_mesh(m.vertices, m.faces)
    assert P.volume == pytest.approx(936) and P.n_bodies == 1 and P.n_cavities == 1 and P.n_nested == 0
    q = rng.normal(size=(30, 3))
    assert np.allclose(ff.amplitude(P, q), box_amp(q, (10, 10, 10)) - box_amp(q, (4, 4, 4)), atol=1e-9)
    m.invert()                                              # whole file inside out: corrected
    assert Polyhedron.from_mesh(m.vertices, m.faces).volume == pytest.approx(936)


def test_orientation_repairs():
    # a separate body written inside out is a solid, not a void (a void outside every solid is impossible)
    b = _box((2, 2, 2), (5, 0, 0))
    b.invert()
    P = Polyhedron.from_mesh(*(lambda m: (m.vertices, m.faces))(trimesh.util.concatenate([_box((2, 2, 2)), b])))
    assert P.volume == pytest.approx(16) and P.n_bodies == 2 and P.flipped == 1
    # inconsistently wound triangles: the majority wins
    bb = _box((2, 3, 4))
    F = bb.faces.copy()
    F[:3] = F[:3, ::-1]
    assert Polyhedron.from_mesh(bb.vertices, F).volume == pytest.approx(24)
    # a void whose winding has no majority: oriented by nesting
    s, v = trimesh.creation.icosphere(3, radius=5), trimesh.creation.icosphere(3, radius=2)
    F = v.faces.copy()
    F[::2] = F[::2, ::-1]
    m = trimesh.util.concatenate([s, trimesh.Trimesh(v.vertices, F, process=False)])
    assert Polyhedron.from_mesh(m.vertices, m.faces).volume == pytest.approx(s.volume - v.volume)
    # core in the void of a shell: shell - void + core; a solid drawn inside a solid is flagged
    o, i, c = _box((10, 10, 10)), _box((4, 4, 4)), _box((2, 2, 2))
    i.invert()
    P = Polyhedron.from_mesh(*(lambda m: (m.vertices, m.faces))(trimesh.util.concatenate([o, i, c])))
    assert P.volume == pytest.approx(944) and P.n_nested == 0
    P = Polyhedron.from_mesh(*(lambda m: (m.vertices, m.faces))(trimesh.util.concatenate([o, c])))
    assert P.volume == pytest.approx(1008) and P.n_nested == 1 and "counted twice" in P.summary()


def test_touching_bodies_are_one_closed_surface():
    m = trimesh.util.concatenate([_box((2, 2, 2)), _box((2, 2, 2), (2, 0, 0))])
    P = Polyhedron.from_mesh(m.vertices, m.faces)
    assert P.watertight and P.n_bodies == 1 and P.volume == pytest.approx(16)
    q = rng.normal(size=(30, 3))
    assert np.allclose(np.abs(ff.amplitude(P, q)), np.abs(box_amp(q, (4, 2, 2))), atol=1e-9)


def test_hollow_step_solid(tmp_path):
    pytest.importorskip("OCP")
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeSphere
    from OCP.gp import gp_Pnt
    from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
    shape = BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(gp_Pnt(-5, -5, -5), 10, 10, 10).Shape(),
                            BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 0), 3).Shape()).Shape()
    w = STEPControl_Writer()
    w.Transfer(shape, STEPControl_AsIs)
    p = str(tmp_path / "hollow.step")
    assert w.Write(p)
    P = pc.load(p, reader="ocp")
    assert P.n_cavities == 1 and P.volume == pytest.approx(1000 - 4 / 3 * np.pi * 27, rel=1e-3)


# ---------------------------------------------------------------------------------------------- STEP readers
FAKE_FREECAD = {
    "FreeCAD.py": "",
    "Part.py": '''
from OCP.STEPControl import STEPControl_Reader
from OCP.Bnd import Bnd_Box
from OCP.BRepBndLib import BRepBndLib
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID, TopAbs_SHELL
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
class _BB:
    def __init__(s, d): s.DiagonalLength = d
class Shape:
    def __init__(s, sh):
        s.sh = sh; b = Bnd_Box(); BRepBndLib.Add_s(sh, b); lo, hi = b.CornerMin(), b.CornerMax()
        s.BoundBox = _BB(((hi.X()-lo.X())**2 + (hi.Y()-lo.Y())**2 + (hi.Z()-lo.Z())**2) ** 0.5)
    def _sub(s, kind):
        out, e = [], TopExp_Explorer(s.sh, kind)
        while e.More():
            out.append(Shape(e.Current())); e.Next()
        return out
    Solids = property(lambda s: s._sub(TopAbs_SOLID))      # the script splits the model into its solids
    Shells = property(lambda s: s._sub(TopAbs_SHELL))
    def isSame(s, o): return s.sh.IsSame(o.sh)
    @property
    def Volume(s):
        g = GProp_GProps(); BRepGProp.VolumeProperties_s(s.sh, g); return g.Mass()
def read(p):
    r = STEPControl_Reader(); r.ReadFile(p); r.TransferRoots(); return Shape(r.OneShape())
''',
    "MeshPart.py": '''
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.StlAPI import StlAPI_Writer
class _M:
    def __init__(s, sh): s.sh = sh
    def write(s, p):
        w = StlAPI_Writer(); w.ASCIIMode = False; w.Write(s.sh, p)
def meshFromShape(Shape, LinearDeflection, AngularDeflection, Relative):
    BRepMesh_IncrementalMesh(Shape.sh, LinearDeflection, Relative, AngularDeflection, True)
    return _M(Shape.sh)
''',
}


def test_step_via_freecad(tmp_path, monkeypatch):
    """The FreeCAD reader: a FreeCADCmd stand-in (a Python with FreeCAD-like Part / MeshPart modules built on OCP)
    runs the generated script, which writes one STL per solid and ends the program itself. The stand-in has no
    Import module, so the names of the assembly are not read and the solids of Part.read are used."""
    pytest.importorskip("OCP")
    import sys
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
    from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs
    w = STEPControl_Writer()
    w.Transfer(BRepPrimAPI_MakeBox(10, 20, 30).Shape(), STEPControl_AsIs)
    p = str(tmp_path / "box.step")
    assert w.Write(p)
    mods = tmp_path / "fc"
    mods.mkdir()
    for name, text in FAKE_FREECAD.items():
        (mods / name).write_text(text)
    if sys.platform == "win32":
        exe = tmp_path / "FreeCADCmd.bat"
        exe.write_text(f'@set PYTHONPATH={mods}\n@"{sys.executable}" %*\n')
    else:
        exe = tmp_path / "FreeCADCmd"
        exe.write_text(f'#!/bin/sh\nPYTHONPATH="{mods}" exec "{sys.executable}" "$@"\n')
        exe.chmod(0o755)
    monkeypatch.setenv("PYCADSAS_FREECAD", str(exe))
    P = pc.load(p, reader="freecad")
    assert P.n_faces == 6 and P.volume == pytest.approx(6000, rel=1e-9)
    names = [n for n, ok, _ in pc.io.step_readers() if ok]
    assert "freecad" in names
    monkeypatch.setenv("PYCADSAS_FREECAD", str(tmp_path / "missing.exe"))
    with pytest.raises(ImportError, match="FreeCAD"):
        pc.load(p, reader="freecad")


def test_converter_failure_is_explained(tmp_path, monkeypatch):
    import sys
    bad = tmp_path / ("bad.bat" if sys.platform == "win32" else "bad")
    bad.write_text("@exit /b 1\n" if sys.platform == "win32" else "#!/bin/sh\necho broken >&2\nexit 3\n")
    if sys.platform != "win32":
        bad.chmod(0o755)
    step = tmp_path / "x.step"
    step.write_text("ISO-10303-21;")
    monkeypatch.setenv("PYCADSAS_STEP_CONVERTER", str(bad))
    with pytest.raises(RuntimeError, match="failed"):
        pc.io.read_step(str(step), reader="converter")
    assert pc.io._explain(0xC0000135).startswith(" (a DLL")


def test_conda_environment_with_ocp_is_found(tmp_path, monkeypatch):
    """A conda environment with the conda-forge package 'ocp' (OCP.*.pyd in Lib/site-packages) is found and run
    with its DLL folders on the PATH, without activation."""
    import sys
    from pysasfit.cad import io as cio
    env = tmp_path / "miniforge3" / "envs" / "cq"
    (env / "conda-meta").mkdir(parents=True)
    (env / "Library" / "bin").mkdir(parents=True)
    (env / "Lib" / "site-packages").mkdir(parents=True)
    (env / "Lib" / "site-packages" / "OCP.cp312-win_amd64.pyd").write_bytes(b"")
    (env / "python.exe").write_bytes(b"")
    monkeypatch.setattr(cio, "_home", lambda: str(tmp_path))
    monkeypatch.delenv("PYCADSAS_STEP_PYTHON", raising=False)
    monkeypatch.setattr(sys, "executable", str(tmp_path / "other" / "python.exe"))
    assert cio._find_python() == str(env / "python.exe")
    e = cio._run_env(str(env / "python.exe"))
    assert e["PATH"].split(os.pathsep)[:2] == [str(env), str(env / "Library" / "bin")]
    assert e["CONDA_DLL_SEARCH_MODIFICATION_ENABLE"] == "1"
    assert "PYTHONPATH" not in e


# ---------------------------------------------------------------------------------------------- bodies with own SLDs
def _bodies(*meshes):
    m = trimesh.util.concatenate(list(meshes))
    ids = np.concatenate([np.full(len(x.faces), i) for i, x in enumerate(meshes)])
    return m.vertices, m.faces, ids


def test_model_core_replaces_sld_of_container():
    """A core drawn inside a full box replaces the SLD there: F = (rho_box - rho_s) F_box + (rho_core - rho_box) F_core."""
    from pysasfit.cad.bodies import Model
    v, f, ids = _bodies(_box((10, 10, 10)), _box((4, 4, 4), (1, 0, 0)))
    M = Model.from_mesh(v, f, body_ids=ids, names=["box", "core"])
    M.set_sld({"box": 1.0, "core": 3.0})
    M.solvent = 0.5
    q = rng.normal(size=(30, 3))
    ref = 0.5 * box_amp(q, (10, 10, 10)) + 2.0 * box_amp(q, (4, 4, 4)) * np.exp(1j * q[:, 0])
    assert np.allclose(np.abs(M.amplitude(q)), np.abs(ref), atol=1e-9)
    assert M.volume == pytest.approx(1000) and M.forward == pytest.approx(0.5 * 1000 + 2 * 64)
    assert not M.warnings and M.surfaces[1].parent == 0


def test_model_touching_bodies_and_overlaps():
    from pysasfit.cad.bodies import Model
    q = rng.normal(size=(30, 3))
    v, f, ids = _bodies(_box((2, 2, 2)), _box((2, 2, 2), (2, 0, 0)))
    M = Model.from_mesh(v, f, body_ids=ids).set_sld([1.0, 4.0])
    ref = box_amp(q, (2, 2, 2)) * np.exp(-1j * q[:, 0]) + 4 * box_amp(q, (2, 2, 2)) * np.exp(1j * q[:, 0])
    assert np.allclose(M.amplitude(q), ref, atol=1e-9) and not M.warnings
    v, f, ids = _bodies(_box((4, 4, 4)), _box((4, 4, 4), (3, 0, 0)))
    M = Model.from_mesh(v, f, body_ids=ids)
    assert M.partial_overlaps == [(0, 1)] and "overlap partly" in M.warnings[0]


def test_model_void_sld_and_rg():
    from pysasfit.cad.bodies import Model
    o, i = _box((10, 10, 10)), _box((4, 4, 4))
    i.invert()
    m = trimesh.util.concatenate([o, i])
    M = Model.from_mesh(m.vertices, m.faces)                 # no body ids: one body with its void
    assert M.n_bodies == 1 and M.n_cavities == 1 and M.volume == pytest.approx(936)
    M.set_void_sld([1.0])                                    # void filled with the body's SLD: a full box
    q = rng.normal(size=(20, 3))
    assert np.allclose(M.amplitude(q), box_amp(q, (10, 10, 10)), atol=1e-9)
    assert M.rg == pytest.approx(np.sqrt(3 * 100 / 12))
    M.set_void_sld([None])
    M.solvent = 1.0                                          # body matched: only the void (empty = solvent) ... 0
    assert np.allclose(M.amplitude(q), 0, atol=1e-9) and not np.isfinite(M.rg)
    st = M.sld_state()
    M2 = Model.from_mesh(m.vertices, m.faces)
    assert M2.apply_sld_state(st) and M2.solvent == 1.0


def test_load_model_bodies_from_stl_and_step(tmp_path):
    txt = "".join(trimesh.exchange.stl.export_stl_ascii(x).replace("solid ", f"solid {n} ", 1)
                  for n, x in (("a", _box((2, 2, 2))), ("b", _box((2, 2, 2), (5, 0, 0)))))
    p = tmp_path / "two.stl"
    p.write_text(txt)
    M = pc.load_model(str(p), sld=[1.0, 2.0])
    assert [b.name for b in M.bodies] == ["a", "b"] and M.forward == pytest.approx(8 + 16)
    pytest.importorskip("OCP")
    from OCP.TDocStd import TDocStd_Document
    from OCP.TCollection import TCollection_ExtendedString
    from OCP.XCAFDoc import XCAFDoc_DocumentTool
    from OCP.TDataStd import TDataStd_Name
    from OCP.STEPCAFControl import STEPCAFControl_Writer
    from OCP.STEPControl import STEPControl_AsIs
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeSphere
    from OCP.gp import gp_Pnt, gp_Trsf, gp_Vec
    from OCP.TopLoc import TopLoc_Location
    doc = TDocStd_Document(TCollection_ExtendedString("XmlOcaf"))
    st = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    asm = st.NewShape()
    TDataStd_Name.Set_s(asm, TCollection_ExtendedString("assembly"))
    bx = st.AddShape(BRepPrimAPI_MakeBox(gp_Pnt(-5, -5, -5), 10, 10, 10).Shape(), False)
    TDataStd_Name.Set_s(bx, TCollection_ExtendedString("matrix"))
    sp = st.AddShape(BRepPrimAPI_MakeSphere(2.0).Shape(), False)
    TDataStd_Name.Set_s(sp, TCollection_ExtendedString("core"))
    t = gp_Trsf()
    t.SetTranslation(gp_Vec(1, 0, 0))
    st.AddComponent(asm, bx, TopLoc_Location())
    st.AddComponent(asm, sp, TopLoc_Location(t))
    st.UpdateAssemblies()
    w = STEPCAFControl_Writer()
    w.Transfer(doc, STEPControl_AsIs)
    ps = str(tmp_path / "asm.step")
    assert w.Write(ps)
    M = pc.load_model(ps, unit="nm", reader="ocp", deflection=1e-3, angular=0.1)   # the sphere volume to 0.5 %
    assert [b.name for b in M.bodies] == ["matrix", "core"]
    assert M.surfaces[M.bodies[1].surfaces[0]].parent == M.bodies[0].surfaces[0]       # core inside the matrix
    assert M.body_volume(1) == pytest.approx(4 / 3 * np.pi * 8, rel=5e-3)
    assert M.body_volume(0) == pytest.approx(1000 - M.body_volume(1), rel=1e-9)


# ---------------------------------------------------------------------------------------------- overlaps, priorities
def _three_boxes():
    from pysasfit.cad.bodies import Model
    v, f, ids = _bodies(_box((4, 4, 4)), _box((4, 4, 4), (3, 0, 0)), _box((4, 4, 4), (1.5, 3, 0)))
    return Model.from_mesh(v, f, body_ids=ids, names=["A", "B", "C"]).set_sld([1.0, 2.0, 4.0])


def test_priorities_resolve_overlaps_manifold():
    """Highest priority sets the SLD in a common part, equal priorities share the mean; checked against a direct
    integration of the SLD field (F(0)) and the analytic amplitude of two overlapping boxes."""
    pytest.importorskip("manifold3d")
    from pysasfit.cad import io
    from pysasfit.cad.bodies import Model
    v, f, ids = _bodies(_box((4, 4, 4)), _box((4, 4, 4), (3, 0, 0)))
    M = Model.from_mesh(v, f, body_ids=ids).set_sld([1.0, 3.0])
    assert io.find_overlaps(M, engine="manifold")[0] == "manifold"
    assert [o.members for o in M.overlaps] == [(0, 1)] and M.overlaps[0].volume == pytest.approx(16)
    q = rng.normal(size=(30, 3)) * 0.7
    common = 16 * np.sinc(q[:, 0] / 2 / np.pi) * np.sinc(q[:, 1] * 2 / np.pi) * np.sinc(q[:, 2] * 2 / np.pi) \
        * np.exp(1.5j * q[:, 0])
    for prio, rho in (((0, 1), 3.0), ((1, 0), 1.0), ((0, 0), 2.0)):
        M.set_priority(prio)
        ref = box_amp(q, (4, 4, 4)) + 3 * box_amp(q, (4, 4, 4)) * np.exp(3j * q[:, 0]) + (rho - 4) * common
        assert np.allclose(np.abs(M.amplitude(q)), np.abs(ref), atol=1e-9)
        assert M.volume == pytest.approx(112)
    M.overlaps[0].include = False                            # not resolved: the SLDs add up
    assert M.forward == pytest.approx(64 + 3 * 64) and M.volume == pytest.approx(128)
    # three bodies, also the triple common part
    M = _three_boxes()
    io.find_overlaps(M, engine="manifold")
    assert sorted(o.members for o in M.overlaps) == [(0, 1), (0, 1, 2), (0, 2), (1, 2)]
    pts = np.random.default_rng(0).uniform([-2, -2, -2], [5, 5, 2], size=(1_000_000, 3))
    inb = lambda c: np.all(np.abs(pts - np.array(c)) <= 2, axis=1)  # noqa: E731
    mem = np.stack([inb((0, 0, 0)), inb((3, 0, 0)), inb((1.5, 3, 0))], 1)
    for prios in ((0, 0, 1), (0, 0, 0), (2, 1, 0)):
        M.set_priority(prios)
        P = np.where(mem, np.array(prios)[None, :], -99)
        sel = mem & (P == P.max(1)[:, None])
        rho = np.where(sel.any(1), (sel * [1.0, 2.0, 4.0]).sum(1) / np.maximum(sel.sum(1), 1), 0)
        assert M.forward == pytest.approx(rho.mean() * 7 * 7 * 4, rel=3e-3)
        assert M.volume == pytest.approx(mem.any(1).mean() * 7 * 7 * 4, rel=3e-3)


def _pocket_step(path):
    from OCP.TDocStd import TDocStd_Document
    from OCP.TCollection import TCollection_ExtendedString
    from OCP.XCAFDoc import XCAFDoc_DocumentTool
    from OCP.TDataStd import TDataStd_Name
    from OCP.STEPCAFControl import STEPCAFControl_Writer
    from OCP.STEPControl import STEPControl_AsIs
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeCylinder
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
    from OCP.gp import gp_Pnt, gp_Ax2, gp_Dir
    from OCP.TopLoc import TopLoc_Location
    doc = TDocStd_Document(TCollection_ExtendedString("XmlOcaf"))
    st = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    asm = st.NewShape()
    ball = BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 5), 3.0).Shape()
    block = BRepAlgoAPI_Cut(BRepPrimAPI_MakeBox(gp_Pnt(-5, -5, 0), 10, 10, 5).Shape(), ball).Shape()
    rod = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(4, 0, -2), gp_Dir(0, 0, 1)), 1.0, 4.0).Shape()
    for shp, n in ((block, "block"), (ball, "ball"), (rod, "rod")):
        lab = st.AddShape(shp, False)
        TDataStd_Name.Set_s(lab, TCollection_ExtendedString(n))
        st.AddComponent(asm, lab, TopLoc_Location())
    st.UpdateAssemblies()
    w = STEPCAFControl_Writer()
    w.Transfer(doc, STEPControl_AsIs)
    assert w.Write(str(path))


def test_tessellation_artefact_vs_real_overlap(tmp_path, monkeypatch):
    """A ball in a spherical pocket only touches the block (B-rep common volume 0): the overlap of the meshes is a
    tessellation artefact; a rod pushed into the block is a real overlap (pi r^2 h)."""
    pytest.importorskip("OCP")
    import sys
    from pysasfit.cad import io
    p = tmp_path / "pocket.step"
    _pocket_step(p)
    engines = ["brep", "python", "sampling"] + (["manifold"] if pytest.importorskip("trimesh") and
                                                 __import__("importlib").util.find_spec("manifold3d") else [])
    monkeypatch.setenv("PYCADSAS_STEP_PYTHON", sys.executable)
    for eng in engines:
        M = pc.load_model(str(p), unit="nm", reader="ocp")
        assert io.find_overlaps(M, str(p), engine=eng)[0] == eng
        res = {tuple(M.bodies[b].name for b in o.members): (M.is_artefact(i), o) for i, o in enumerate(M.overlaps)}
        art, o = res[("block", "ball")]
        assert art and not M.resolved(list(res).index(("block", "ball"))), eng
        art, o = res[("block", "rod")]
        assert not art, eng
        if eng != "sampling":
            assert o.volume == pytest.approx(2 * np.pi, rel=2e-3) and o.include
        if eng in ("brep", "python"):
            assert res[("block", "ball")][1].volume == pytest.approx(0, abs=1e-6)


def test_hidden_bodies_equal_model_without_them():
    """Hidden bodies take no part: nesting, priorities and overlaps then act as for a model made of the shown bodies
    only (amplitude, F(0), volume)."""
    pytest.importorskip("manifold3d")
    from pysasfit.cad import io
    from pysasfit.cad.bodies import Model
    q = rng.normal(size=(25, 3)) * 0.6
    M = _three_boxes()                                       # A, B, C overlapping, also all three
    io.find_overlaps(M, engine="manifold")
    M.set_priority([0, 1, 2])
    M.bodies[2].visible = False                              # hide C (highest priority)
    v, f, ids = _bodies(_box((4, 4, 4)), _box((4, 4, 4), (3, 0, 0)))
    R = Model.from_mesh(v, f, body_ids=ids).set_sld([1.0, 2.0]).set_priority([0, 1])
    io.find_overlaps(R, engine="manifold")
    assert M.forward == pytest.approx(R.forward) and M.volume == pytest.approx(R.volume)
    assert np.allclose(np.abs(M.amplitude(q)), np.abs(R.amplitude(q)), atol=1e-8)
    # a hidden container: the body inside it sits in the solvent
    v, f, ids = _bodies(_box((10, 10, 10)), _box((4, 4, 4), (1, 0, 0)))
    N = Model.from_mesh(v, f, body_ids=ids).set_sld([1.0, 3.0])
    N.solvent = 0.5
    N.bodies[0].visible = False
    assert N.forward == pytest.approx((3.0 - 0.5) * 64) and N.volume == pytest.approx(64)
    sl = N.slice((0, 0, 1), 0.0, n=60)
    assert np.nanmax(sl["rho"]) == pytest.approx(3.0) and np.isnan(sl["rho"][0, 0])


def test_hole_in_surface_is_closed_and_slice_does_not_leak(tmp_path):
    """A triangle missing in a hollow box: the hole is capped (volume 1000 - 216), the slice fill stays inside."""
    outer, inner = trimesh.creation.box((10, 10, 10)), trimesh.creation.box((6, 6, 6))
    inner.invert()
    m = trimesh.util.concatenate([outer, inner])
    tri = m.vertices[m.faces]
    k = next(i for i in range(len(tri)) if np.allclose(tri[i][:, 1], 5) and tri[i][:, 0].min() < 0 < tri[i][:, 0].max())
    keep = np.arange(len(tri)) != k
    path = tmp_path / "open.stl"
    trimesh.Trimesh(tri[keep].reshape(-1, 3), np.arange(3 * keep.sum()).reshape(-1, 3), process=False).export(path)
    M = pc.io.load_model(str(path))
    assert any("hole" in w for w in M.warnings)
    assert M.volume == pytest.approx(784.0)
    s = M.slice(normal=(1, 0, 0), n=40, solvent=True)
    assert (s["rho"] > 0.5).sum() * (2 * 1.02 * M.rmax / 40) ** 2 == pytest.approx(100 - 36, rel=0.15)
