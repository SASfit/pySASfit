"""3D lattice view (F3 of the lattice plugin): geometry from pySCAtter, all lattices and orientations draw."""
import matplotlib

matplotlib.use("Agg")
import numpy as np
import pytest

from pysasfit.studio import lattice_sq as ls
from pysasfit.studio import lattice_view as lv


@pytest.mark.parametrize("lat", range(len(ls.LATTICE_NAMES)))
@pytest.mark.parametrize("orientation", [0, 1, 2, 3])
def test_every_lattice_and_orientation_draws(lat, orientation):
    fig = lv.draw(lattice=lat, a=20.0, orientation=orientation, u=0, v=0, w=1, psi_H=20.0)
    assert len(fig.axes) == 2
    import matplotlib.pyplot as plt
    plt.close(fig)


def test_zone_axis_is_along_the_beam():
    """oriented FCC [001]: the cell vectors a, b lie in the detector plane, c along the beam (x)."""
    sc, mode, _, _ = lv.scene(lattice=ls.LATTICE_NAMES.index("FCC (Fm3m)"), a=20.0, orientation=1, u=0, v=0, w=1)
    assert mode == 1
    assert np.allclose(np.abs(sc.cell[:, 2] / np.linalg.norm(sc.cell[:, 2])), [1, 0, 0], atol=1e-9)
    assert np.allclose(sc.cell[0, :2], 0, atol=1e-9)


def test_fibre_axis_follows_psi_H():
    sc, mode, psiH, _ = lv.scene(lattice=ls.LATTICE_NAMES.index("SC (Pm3m)"), a=20.0, orientation=2, u=0, v=0, w=1,
                                 psi_H=30.0)
    c = sc.cell[:, 2] / np.linalg.norm(sc.cell[:, 2])
    assert np.allclose(c, [0, np.cos(np.radians(30)), np.sin(np.radians(30))], atol=1e-9)


def test_hexagonal_detector_pattern_has_six_fold_symmetry():
    sc, mode, psiH, _ = lv.scene(lattice=ls.LATTICE_NAMES.index("HCP (P6/mmc)"), a=20.0, orientation=1, u=0, v=0, w=1)
    P, w, rings = lv._detector_spots(sc, mode, psiH)
    r = np.linalg.norm(P, axis=1)
    first = P[(r > 1e-6) & (r < 1.05 * r[r > 1e-6].min())]
    assert len(first) == 6


def test_form_factor_picture_true_size_and_frame():
    """Polyhedron form factors are drawn at the lattice points in their true size (frame: polyhedra beam z -> lattice x)."""
    from pysasfit.studio.ports import get

    pt = lv.particle_from_ff("ff_py_ba_box_oriented", list(get("ff_py_ba_box_oriented").defaults()))   # L, W, H = 12, 6, 8
    assert np.allclose(np.ptp(pt["V"], axis=0), [8, 12, 6])        # x (beam) = H, y = L, z = W
    sph = lv.particle_from_ff("ff_py_sphere", [7.0, 0, 0, 1.0] + [0] * 46)
    assert np.isclose(np.abs(sph["V"]).max(), 7.0)
    assert lv.particle_from_ff("ff_py_gauss", None) is None        # no picture: the generic spheres are used
    assert lv.particle_from_ff("", None) is None


def test_form_factor_particle_used_for_3d_lattices_only():
    pt = lv.particle_from_ff("ff_py_sphere", [3.0, 0, 0, 1.0] + [0] * 46)
    sc3, *_ = lv.scene(lattice=ls.LATTICE_NAMES.index("SC (Pm3m)"), a=20.0, orientation=1, particle=pt)
    assert sc3.ffmesh is pt
    scr, *_ = lv.scene(lattice=ls.LATTICE_NAMES.index("Lamellae"), a=20.0, orientation=1, particle=pt)
    assert scr.ffmesh is None
    fig = lv.draw(lattice=ls.LATTICE_NAMES.index("SC (Pm3m)"), a=20.0, orientation=1, particle=pt)
    import matplotlib.pyplot as plt
    plt.close(fig)


def test_redraw_leaves_no_stale_mouse_handlers():
    """Moving a slider rebuilds the 3D axes; the removed axes must not keep reacting to mouse events (matplotlib
    raised "AttributeError: 'NoneType' object has no attribute 'canvas'" on every button release)."""
    import matplotlib.pyplot as plt
    from matplotlib.backend_bases import MouseEvent

    fig = lv.show(lattice=ls.LATTICE_NAMES.index("HCP (P6/mmc)"), a=20.0, orientation=1)
    for v in (10, 20, 30):
        fig._lv_controls[0][1].set_val(v)
    fig.canvas.callbacks.process("button_release_event", MouseEvent("button_release_event", fig.canvas, 100, 100, button=1))
    fig.canvas.callbacks.process("button_press_event", MouseEvent("button_press_event", fig.canvas, 100, 100, button=1))
    assert sum(a.name == "3d" for a in fig.axes) == 1
    plt.close(fig)
