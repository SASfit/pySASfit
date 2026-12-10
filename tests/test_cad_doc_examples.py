"""The numbers quoted in docs/cad/pycadsas_bodies.md and pycadsas_examples.md, with the example models of
tools/cad_screenshots.py (no GUI needed)."""
import importlib.util
import pathlib
import warnings

import pytest

pytest.importorskip("trimesh")
from pysasfit.cad import io  # noqa: E402


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    p = pathlib.Path(__file__).parents[1] / "tools" / "cad_screenshots.py"
    spec = importlib.util.spec_from_file_location("cad_screenshots", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.models(str(tmp_path_factory.mktemp("models")))


def _load(files, key):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return io.load_model(files[key], unit="nm")


def test_cavity_is_a_void_of_the_body(files):
    M = _load(files, "box_with_cavity")
    assert M.n_bodies == 1 and M.n_cavities == 1 and M.volume == pytest.approx(20 ** 3 - 8 ** 3)


def test_sphere_with_five_cavities(files):
    M = _load(files, "sphere_with_cavities")
    assert M.n_bodies == 1 and M.n_cavities == 5 and M.volume == pytest.approx(4082.66, abs=0.01)


def test_nested_body_replaces_the_sld(files):
    M = _load(files, "core_in_box")
    M.set_sld([2.0, 5.0])
    assert M.volume == pytest.approx(8000.0) and M.forward == pytest.approx(2 * 7488 + 5 * 512)


def test_core_shell_touching_bodies(files):
    M = _load(files, "core_shell")
    M.set_sld([2.0, 5.0])
    assert M.n_bodies == 2 and M.n_cavities == 1
    assert M.forward == pytest.approx(2 * M.body_volume(0) + 5 * M.body_volume(1))


def test_overlap_priorities(files):
    pytest.importorskip("manifold3d")
    M = _load(files, "overlap")
    M.set_sld([2.0, 5.0])
    assert M.volume == pytest.approx(3456.0) and M.forward == pytest.approx(12096.0)     # unresolved: counted twice
    io.find_overlaps(M, files["overlap"], engine="manifold")
    assert M.overlaps[0].volume == pytest.approx(720.0)
    assert M.volume == pytest.approx(2736.0) and M.forward == pytest.approx(9576.0) and M.overlap_sld((0, 1)) == 3.5
    M.set_priority([0, 1])
    assert M.forward == pytest.approx(10656.0) and M.overlap_sld((0, 1)) == 5.0
