"""Pictures for the pyCADsas documentation (docs/cad/pycadsas_examples.md and pycadsas_bodies.md).

    python tools/cad_screenshots.py [outdir]        # default: docs/_static/cad

Writes small example models (STL, nm) to a temporary folder, drives the real pyCADsas window and saves it after each
step; the Python plots are made with the library. Run it again after a change of the GUI. Needs the GUI, trimesh and,
for the overlap example, manifold3d (without it that picture is skipped). A display is not needed (offscreen)."""
import os
import sys
import tempfile
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np
import trimesh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))


# ------------------------------------------------------------------------------------------------ example models
def _sphere(r, c=(0, 0, 0), inward=False, sub=3):
    m = trimesh.creation.icosphere(subdivisions=sub, radius=r)
    m.apply_translation(c)
    if inward:
        m.invert()
    return m


def _box(size, c=(0, 0, 0), inward=False):
    m = trimesh.creation.box(size)
    m.apply_translation(c)
    if inward:
        m.invert()
    return m


def _join(meshes):
    V, F, o = [], [], 0
    for m in meshes:
        V.append(m.vertices)
        F.append(m.faces + o)
        o += len(m.vertices)
    return trimesh.Trimesh(np.vstack(V), np.vstack(F), process=False)


def _write_blocks(path, blocks):
    """ASCII STL with one ``solid name ... endsolid`` block per body: the file keeps the bodies apart."""
    with open(path, "w") as fh:
        for name, meshes in blocks:
            m = _join(meshes)
            fh.write(f"solid {name}\n")
            for t, n in zip(m.triangles, m.face_normals):
                fh.write(f"facet normal {n[0]:.9g} {n[1]:.9g} {n[2]:.9g}\n outer loop\n")
                for p in t:
                    fh.write(f"  vertex {p[0]:.9g} {p[1]:.9g} {p[2]:.9g}\n")
                fh.write(" endloop\nendfacet\n")
            fh.write(f"endsolid {name}\n")


CENTRES = [(4, 0, 0), (-4, 2, 0), (0, -5, 3), (0, 3, -5), (-3, -3, -3)]


def models(folder):
    """The example files, {name: path} (lengths in nm)."""
    out = {k: os.path.join(folder, k + ".stl") for k in
           ("box", "cylinder", "box_with_cavity", "sphere_with_cavities", "core_shell", "core_in_box", "overlap")}
    _box((20, 10, 6)).export(out["box"])
    trimesh.creation.cylinder(radius=5, height=30, sections=64).export(out["cylinder"])
    _join([_box((20, 20, 20)), _box((8, 8, 8), inward=True)]).export(out["box_with_cavity"])
    _join([_sphere(10)] + [_sphere(1.5, c, inward=True) for c in CENTRES]).export(out["sphere_with_cavities"])
    _write_blocks(out["core_shell"], [("shell", [_sphere(10), _sphere(6, inward=True)]), ("core", [_sphere(6)])])
    _write_blocks(out["core_in_box"], [("matrix", [_box((20, 20, 20))]), ("inclusion", [_box((8, 8, 8), (3, 0, 0))])])
    _write_blocks(out["overlap"], [("A", [_box((12, 12, 12))]), ("B", [_box((12, 12, 12), (7, 0, 0))])])
    return out


# ------------------------------------------------------------------------------------------------ driving the window
def wait(app, win, timeout=180):
    t0 = time.time()
    while (win._job is not None or win._threads) and time.time() - t0 < timeout:
        app.processEvents()
        time.sleep(0.02)
    for _ in range(15):
        app.processEvents()
        time.sleep(0.01)


def main(out):
    from PySide6 import QtWidgets
    from pysasfit.cad import gui
    os.makedirs(out, exist_ok=True)
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tmp = os.path.join(tempfile.mkdtemp(prefix="cadshots_"), "models")
    os.makedirs(tmp)
    files = models(tmp)

    win = gui.MainWindow()
    win.unit.setCurrentText("nm")
    win.resize(1450, 900)
    win.show()
    app.processEvents()

    def shot(name):
        win.file_label.setText("models/" + os.path.basename(win.path))
        wait(app, win)
        win.grab().save(os.path.join(out, name + ".png"))
        print("saved", name)

    def load(key):
        win.open_file(files[key])
        wait(app, win)

    def slds(values, solvent=0.0, voids=None, priority=None):
        M = win.P
        M.solvent = solvent
        M.set_sld(values)
        if voids is not None:
            M.set_void_sld(voids)
        if priority is not None:
            M.set_priority(priority)
        win.bodies_panel.set_model(M)
        win._slds_changed()
        win._draw_model()
        wait(app, win)

    def sliced(axis="z", pos=0.0):
        win.slice_panel.axis.setCurrentIndex(["x", "y", "z", "beam"].index(axis))
        win.slice_panel.pos.setValue(pos)
        win.docks["slice"].raise_()
        wait(app, win)
        win.slice_panel.draw()
        wait(app, win)

    shot("window_empty")

    # 1. a hollow particle: the cavity is a void of the body
    load("box_with_cavity")
    shot("bodies_box_with_cavity")
    sliced("z")
    shot("slice_box_with_cavity")
    win.docks["iq"].raise_()
    win.calculate_iq()
    wait(app, win)
    shot("iq_box_with_cavity")

    # 2. five cavities in a sphere
    load("sphere_with_cavities")
    shot("bodies_sphere_with_cavities")
    sliced("z", 0.0)
    shot("slice_sphere_with_cavities")

    # 3. core / shell: two bodies with their own SLD
    load("core_shell")
    slds([2.0, 5.0])
    win.bodies_panel.select_surface(win.P.bodies[1].surfaces[0])       # the core: opaque, the shell transparent
    shot("bodies_core_shell")
    sliced("y")
    shot("slice_core_shell")
    win.docks["iq"].raise_()
    win.calculate_iq()
    wait(app, win)
    shot("iq_core_shell")

    # 4. a body inside another replaces its SLD
    load("core_in_box")
    slds([2.0, 5.0])
    sliced("z")
    shot("slice_core_in_box")

    # 5. partial overlap: check it, then the priorities
    load("overlap")
    slds([2.0, 5.0])
    shot("bodies_overlap_unchecked")
    try:
        win.check_overlaps()
        wait(app, win)
        shot("bodies_overlap_checked")
        slds([2.0, 5.0], priority=[0, 1])
        sliced("z")
        shot("slice_overlap_priority")
    except Exception as exc:                                 # no boolean engine: the other pictures stay valid
        print("overlap example skipped:", exc)

    # 6. a cylinder: I(q) and the 2D pattern
    load("cylinder")
    win.beta.setValue(30)
    win.gamma.setValue(20)
    win.show_rot.setChecked(True)
    win.calculate_pattern()
    wait(app, win)
    shot("pattern_cylinder")
    win.close()
    plots(out, files)


def plots(out, files):
    """Python figures: cylinder against the analytic form factor; the same sphere with cavities and with inclusions."""
    import matplotlib.pyplot as plt
    from scipy import integrate, special
    from pysasfit.cad import formfactor as ff, io

    P = io.load(files["cylinder"], unit="nm")
    q = np.geomspace(0.02, 1.5, 120)
    I_cad = ff.powder_average(P, q) / P.volume ** 2
    Rv, Hh = np.sqrt(P.volume / (np.pi * 30.0)), 30.0       # the prism has the volume of this cylinder

    def analytic(qq):
        th = np.linspace(1e-6, np.pi / 2, 4001)
        x, y = qq * Rv * np.sin(th), qq * Hh * np.cos(th) / 2
        return integrate.simpson((2 * special.j1(x) / x * np.sinc(y / np.pi)) ** 2 * np.sin(th), x=th)
    I_ana = np.array([analytic(x) for x in q])
    fig, (a, b) = plt.subplots(2, 1, figsize=(6.2, 5.6), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.2]))
    a.loglog(q, I_ana, "k-", lw=3, alpha=0.35, label="analytic cylinder")
    a.loglog(q, I_cad, "C1-", lw=1.4, label="pyCADsas, 64-sided prism")
    a.set_ylabel("P(q) = ⟨|F|²⟩ / V²")
    a.legend()
    b.semilogx(q, I_cad / I_ana - 1, "C1-")
    b.set_ylabel("relative deviation")
    b.set_xlabel("q / nm$^{-1}$")
    b.axhline(0, color="k", lw=0.5)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "accuracy_cylinder.png"), dpi=130)
    plt.close(fig)
    print("saved accuracy_cylinder")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "docs", "_static", "cad"))
