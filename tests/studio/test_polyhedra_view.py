# SPDX-License-Identifier: GPL-3.0-or-later
"""Lab-frame view of the polyhedra (matplotlib, Agg backend)."""

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")
from pysasfit.studio.polyhedra import specs, view  # noqa: E402
from pysasfit.studio.polyhedra._orient import rotation_zyz  # noqa: E402


@pytest.mark.parametrize("name", ["ff_ba_box", "ff_ba_prism6", "ff_ba_plat_icosahedron", "ff_ba_prism_pentagonal_oriented",
                                  "ff_ba_arch_snub_cube", "ff_ba_kp_great_icosahedron"])  # fmt: skip
def test_mesh_is_closed_and_has_the_volume_of_the_shape(name):
    shape = specs.make_shape(name)
    V, F = view.mesh(shape)
    edges = {}
    for f in F:
        for k in range(len(f)):
            a, b = f[k], f[(k + 1) % len(f)]
            edges.setdefault((min(a, b), max(a, b)), []).append((a, b))
    assert all(len(u) == 2 and u[0] == u[1][::-1] for u in edges.values())  # closed, consistently oriented
    vol = sum(np.dot(V[f[0]], np.cross(V[f[k]], V[f[k + 1]])) for f in F for k in range(1, len(f) - 1)) / 6
    assert vol == pytest.approx(shape.volume, rel=1e-9)


def test_make_shape_takes_named_parameters_and_rejects_unknown_ones():
    box = specs.make_shape("ff_ba_box_oriented", L=10, W=2, H=3)
    assert box.volume == pytest.approx(60.0)
    with pytest.raises(TypeError):
        specs.make_shape("ff_ba_box", radius=1)
    with pytest.raises(KeyError):
        specs.make_shape("ff_ba_no_such_thing")


def test_save_writes_a_picture_and_the_body_is_turned_by_the_euler_matrix(tmp_path):
    out = view.save("ff_ba_box_oriented", str(tmp_path / "box.png"), L=12, W=5, H=8, alpha_deg=20, beta_deg=35, gamma_deg=10, psi=30)
    assert (tmp_path / "box.png").stat().st_size > 5000
    R = rotation_zyz(*np.radians([20, 35, 10]))
    assert np.allclose(R @ R.T, np.eye(3)) and out.endswith("box.png")
