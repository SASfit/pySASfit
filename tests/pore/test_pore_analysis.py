"""pyPOREsas: mercury intrusion, pore sizes and tortuosity of voxel structures."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

from pysasfit.pore import analysis as P
from pysasfit.pore.analysis import analyse_pores, porespy_version, tortuosity, washburn
from pysasfit.pore.model3d import CLOSED, OPEN, PoreStructure

needs = pytest.mark.skipif(porespy_version() is None, reason="PoreSpy is optional")


def test_tortuosity_of_known_structures():
    im = np.zeros((24, 24, 24), bool)
    im[:, 4:10, 4:10] = True
    tau, D = tortuosity(im, 0)
    assert tau == pytest.approx(1, abs=1e-4) and D == pytest.approx(36 / 576, rel=1e-4)
    assert tortuosity(im, 1) == (np.inf, 0.0)
    # dead ends count as pore volume but carry no flux
    im[8:12, 10:20, 4:10] = True
    assert tortuosity(im, 0)[0] > 1.2
    # layers in series: D = 1/sum(f/D_i) for a plate with an opening is below the parallel value
    im = np.ones((24, 24, 24), bool)
    im[11:13] = False
    im[11:13, 8:16, 8:16] = True
    assert 1.0 < tortuosity(im, 0)[0] < 3.5 and tortuosity(im, 1)[0] < 1.15


def test_washburn():
    assert washburn(10.0) == pytest.approx(124.7, rel=1e-3)      # the usual 1247 MPa nm


def _structure(labels, voxel=2.0):
    return SimpleNamespace(labels=np.asarray(labels, np.int8), voxel_size=voxel, oriented=False)


@needs
def test_cylinder_and_bottleneck():
    n = 48
    y, z = np.meshgrid(*[np.arange(n) - n / 2 + 0.5] * 2, indexing="ij")
    rho = np.hypot(y, z)
    im = np.broadcast_to(rho <= 7, (n, n, n)).copy()
    r = analyse_pores(_structure(im))
    assert r.thickness_median == pytest.approx(28, abs=4.1) and r.mercury_median == pytest.approx(28, abs=4.1)
    assert r.tau[0] == pytest.approx(1, abs=0.01) and not np.isfinite(r.tau[1]) and r.warnings
    # a wide chamber behind narrow necks: mercury sees the necks, the inscribed spheres the chamber
    im[:] = rho <= 3
    im[12:36] = rho <= 11
    r = analyse_pores(_structure(im), tau=False)
    assert r.mercury_median < 16 and r.thickness_median > 34 and r.tau == ()
    assert "mercury" in r.report()


def grid(n):
    """Distances along x, y, z to the middle of a box of n voxels."""
    return np.stack(np.meshgrid(*[np.arange(n) + 0.5 - n / 2] * 3, indexing="ij"))


@needs
def test_same_diffusion_as_porespy():
    """PoreSpy fixes the concentration on two faces and closes the side walls: the periodic structure of mirror images."""
    pytest.importorskip("openpnm")
    import porespy as ps
    from scipy.ndimage import gaussian_filter

    z = gaussian_filter(np.random.default_rng(1).normal(size=(30, 26, 32)), 2.0)
    im = z > np.quantile(z, 0.6)
    for a in range(3):
        m = np.moveaxis(im, a, 0)
        m = np.concatenate([m, m[-2:0:-1]], 0)
        m = np.concatenate([m, m[:, ::-1]], 1)
        m = np.concatenate([m, m[:, :, ::-1]], 2)
        want = 1 / ps.simulations.tortuosity_fd(im, axis=a, ftol=1e-5).formation_factor
        assert P.diffusion(m, (0,), tol=1e-6)[0][0] == pytest.approx(want, rel=1e-3)


def test_winding_channel():
    """One voxel wide; 8 voxels forward need 16 steps, 4 of them up and 4 down."""
    m = np.zeros((16, 8, 8), bool)
    for x0 in (0, 8):
        m[x0 : x0 + 4, 1, 3] = m[x0 + 3, 1:6, 3] = m[x0 + 3 : x0 + 8, 5, 3] = m[x0 + 7, 1:6, 3] = True
    D, part = P.diffusion(m)
    np.testing.assert_allclose(D, [8 / 16 / 64, 0, 0], rtol=1e-6)
    assert part == 1 and tortuosity(m)[0] == pytest.approx(m.mean() * 64 * 2)
    m[1, 1, 3] = False                                          # interrupted
    assert not P.diffusion(m)[0].any() and P.diffusion(m)[1] == 0
    np.testing.assert_allclose(P.diffusion(np.ones((12,) * 3, bool))[0], 1.0, rtol=1e-6)


@pytest.mark.parametrize("f", [0.1, 0.3])
def test_lattice_of_spheres(f):
    """Solid spheres on a simple cubic lattice: Rayleigh (1892), McPhedran and McKenzie (1978)."""
    n = 40
    r = n * (3 * f / (4 * np.pi)) ** (1 / 3)
    D, _part = P.diffusion((grid(n) ** 2).sum(0) >= r**2)
    np.testing.assert_allclose(D, 1 - 3 * f / (2 + f - 0.978 * f ** (10 / 3)), rtol=0.025)   # voxel steps: too low


def test_isolated_pores_carry_nothing():
    m = np.zeros((24,) * 3, bool)
    m[:, 2:8, 2:8] = True
    free = P.diffusion(m)[0]
    m[10:16, 14:20, 14:20] = True
    D, part = P.diffusion(m)
    np.testing.assert_allclose(D, free, rtol=1e-6)
    assert part == pytest.approx(36 * 24 / (36 * 24 + 216))


def test_ways_through_a_periodic_box():
    n = 12
    m = np.zeros((n,) * 3, bool)
    m[10:, 5, 5] = m[:3, 5, 5] = True                           # crosses a face, but ends
    assert not P._through(m).any()
    m[:, 5, 5] = True
    assert P._through(m).sum() == n
    s = np.zeros((n,) * 3, bool)                                # leaves the box at another height than it enters
    s[:6, 1, 4] = s[5, 1:8, 4] = s[5:, 7, 4] = True
    assert not P._through(s).any()
    s[:6, 7, 4] = s[5, 7:, 4] = s[5, 0, 4] = s[5:, 1, 4] = True
    assert P._through(s).sum() == s.sum()
    ring = np.zeros((n,) * 3, bool)                             # a ring across a corner of the box
    for a, b in ((10, slice(10, None)), (10, slice(0, 3)), (2, slice(10, None)), (2, slice(0, 3))):
        ring[a, b, 6] = ring[b, a, 6] = True
    assert not P._through(ring).any()


# ------------------------------------------------------------------------------------- voxels
def field(n=32, phi=0.3, seed=0):
    """Structure with the Gaussian field it was cut from, voxels of 2 nm."""
    from scipy.ndimage import gaussian_filter

    psi = gaussian_filter(np.random.default_rng(seed).normal(size=(n,) * 3), 2.5, mode="wrap")
    st = PoreStructure((psi > np.quantile(psi, 1 - phi)).astype(np.int8), 2.0)
    st.open_field = psi
    return st


def test_finer_voxels_of_the_same_structure():
    st = field()
    im, v = P.fine_pores(st, 1)
    assert v == 2.0 and im.shape == (32,) * 3
    fine, v = P.fine_pores(st, 3)
    assert v == pytest.approx(2.0 / 3) and fine.shape == (96,) * 3 and fine.mean() == pytest.approx(0.3, abs=1e-4)
    assert np.mean(fine[::3, ::3, ::3] == im) > 0.98             # the same surface
    assert P.fine_pores(st, largest=100)[0].shape == (96,) * 3 and P.fine_pores(st, largest=20)[1] == 2.0
    st.open_field = None
    assert P.fine_pores(st)[1] == 2.0
    with pytest.raises(ValueError, match="divided"):
        P.fine_pores(st, 2)


def test_extrapolation_to_vanishing_voxels(monkeypatch):
    """Smooth pores (Schwarz P surface): the error of the voxel steps is proportional to the voxel size."""
    x = 2 * np.pi * (np.arange(24) + 0.5) / 24
    psi = np.cos(x)[:, None, None] + np.cos(x)[None, :, None] + np.cos(x)
    st = PoreStructure((psi > np.quantile(psi, 0.6)).astype(np.int8), 1.0)
    st.open_field = psi
    D = {f: P.diffusion(P.fine_pores(st, f)[0], (0,))[0][0] for f in (1, 2, 4, 6)}
    monkeypatch.setattr(P, "porespy_version", lambda: None)     # the tortuosity only
    a = analyse_pores(st, finer=2)
    assert a.phi / a.tau_voxels[0] == pytest.approx(D[2], rel=1e-9) and D[1] < D[2] < D[4] < D[6]
    limit = D[6] + (D[6] - D[4]) * 2                            # 6 and 4: voxels in the ratio 1.5
    assert abs(a.D[0] - limit) < 0.6 * (limit - D[2]) and a.D[0] == pytest.approx(limit, rel=0.025)
    assert "vanishing voxels" in a.report() and "vanishing" not in analyse_pores(st, finer=1).report()


def test_the_3d_model_keeps_its_field_also_with_closed_pores():
    from pysasfit.pore import Options, analyse, simulated_series
    from pysasfit.pore.model3d import build

    st = build(analyse(simulated_series(), Options(scan=False)), n=64)
    assert np.any(st.labels == CLOSED) and st.psi is None
    im, _v = P.fine_pores(st, 1)
    np.testing.assert_array_equal(im, st.open_field > np.quantile(st.open_field, 1 - im.mean()) - 1e-9)
    np.testing.assert_array_equal(im, st.labels == OPEN)


# ------------------------------------------------------------------------------------- mercury and pore sizes
def test_shares_and_distribution():
    a = P.PoreAnalysis(np.array([8.0, 4.0, 2.0]), np.zeros(3), np.array([0.5, 0.75, 1.0]), 1.0, 0.3, 1.0)
    assert a.thickness_median == 8.0 and 4.0 < a._at(a.d, a.thickness, 0.6) < 8.0 and np.isnan(a.mercury_median)
    for width, edges in ((1.0, [2, 4, 8, 8.4]), (2.0, [2, 4, 8.4]), (3.0, [2, 8.4])):          # no volume is lost
        e, y = a.distribution("thickness", width)
        np.testing.assert_allclose(e, edges)
        assert np.sum(y * np.diff(np.log10(e))) == pytest.approx(1.0)


def ink_bottles(n=48, R=14.0, r=4.0):
    """Cavities of the radius R on a cubic lattice, joined by channels of the radius r."""
    x, y, z = grid(n)
    return (x**2 + y**2 + z**2 < R**2) | (y**2 + z**2 < r**2) | (x**2 + z**2 < r**2) | (x**2 + y**2 < r**2)


@needs
def test_ink_bottles():
    """Mercury fills the cavities only when it passes the channels; the pore sizes show the cavities."""
    r = analyse_pores(_structure(ink_bottles(), 0.5), tau=False)
    assert r.enters == pytest.approx(4.0, abs=0.75) and r.mercury_median == r.enters           # channels: 8 voxels
    k = int(np.argmin(np.abs(r.d - r.enters)))
    assert r.intruded[k] > 0.9 and not r.intruded[:k].any() and r.intruded[-1] > 0.99
    assert r.thickness_median == pytest.approx(14.0, abs=1.0)                                  # cavities: 28 voxels
    assert np.all(r.thickness >= r.intruded - 1e-9) and np.all(np.diff(r.d) < 0) and np.all(np.diff(r.thickness) >= 0)


@needs
def test_a_closed_cavity_is_not_reached():
    x, y, z = grid(40)
    m = y**2 + z**2 < 5**2                                                                     # a channel along x
    m[np.sqrt(x**2 + (np.abs(y) - 20) ** 2 + (np.abs(z) - 20) ** 2) < 9] = True                # cavity at an edge of the box
    r = analyse_pores(_structure(m, 1.0))
    assert r.intruded[-1] == pytest.approx(np.sum(y**2 + z**2 < 5**2) / m.sum(), abs=0.02) and r.thickness[-1] > 0.98
    assert r.connected == pytest.approx(r.intruded[-1], abs=0.02) and r.d[0] == pytest.approx(17, abs=1)
    r = analyse_pores(_structure(m & (np.abs(x) > 3), 1.0))                                    # the channel is blocked
    assert np.isnan(r.enters) and not r.intruded.any() and "cannot enter" in r.report() and np.all(np.isinf(r.tau))


@needs
def test_the_position_of_the_box_does_not_matter():
    """The box is a piece of an endless sample: moving it changes nothing (mercury entering at its faces would)."""
    m, _v = P.fine_pores(field(phi=0.35), 2)
    m2 = np.roll(m, (9, 23, 40), (0, 1, 2))
    (_d, a, e), (_d2, b, e2) = P.mercury_intrusion(m), P.mercury_intrusion(m2)
    assert e == e2
    np.testing.assert_allclose(a, b, atol=0.05)
    np.testing.assert_allclose(P.pore_sizes(m)[1], P.pore_sizes(m2)[1], atol=5e-3)
    np.testing.assert_allclose(P.diffusion(m)[0], P.diffusion(m2)[0], rtol=1e-3)


def _window(tmp_path, monkeypatch):
    pytest.importorskip("PySide6")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from pysasfit.pore.gui import MainWindow

    monkeypatch.setattr(MainWindow, "_session_path", staticmethod(lambda: str(tmp_path / "pore_session.json")))
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.load_example("simulated")
    w.n_box.setCurrentIndex(w.n_box.findData(64))
    w.pore_voxels.setCurrentIndex(1)                            # voxels of the 3D model: fast
    return w


@needs
def test_panel(tmp_path, monkeypatch):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from pycode_util import run_script

    w = _window(tmp_path, monkeypatch)
    w.e_hg.setText("16")
    p = w.analyse_pores(wait=True)                              # builds the 3D model first
    assert p is not None and w.structure is not None and len(p.tau) == 3
    assert "tortuosity" in w.pore_text.toPlainText() and len(w.pore_canvas.figure.axes) == 3
    a1, a2, top = w.pore_canvas.figure.axes
    assert any("measured" in str(ln.get_label()) for ln in a2.lines)
    a1.set_xlim(2, 20)                                          # the pressure axis follows
    np.testing.assert_allclose(top.get_xlim(), washburn(np.array([2, 20])))
    ns = run_script(w.python_code(), tmp_path)
    assert ns["pores"].mercury_median == pytest.approx(p.mercury_median)
    w.export_pores(str(tmp_path / "p.txt"))
    np.testing.assert_allclose(np.loadtxt(tmp_path / "p.txt")[:, 1], washburn(p.d), rtol=1e-4)
    assert np.loadtxt(tmp_path / "p.txt").shape == (p.d.size, 4)
    w.save_session()
    w.pore_voxels.setCurrentIndex(0)
    w.e_hg.setText("")
    assert w.restore_session() and w.pore_voxels.currentData() == 1 and w.e_hg.text() == "16"
    w.build(wait=True)
    assert w.pores is None and "New 3D model" in w.pore_text.toPlainText()
    w.close()


def test_the_panel_in_the_background_without_porespy(tmp_path, monkeypatch):
    """Without PoreSpy the panel says how to get it and calculates the tortuosity."""
    import time

    from PySide6 import QtWidgets

    monkeypatch.setattr(P, "porespy_version", lambda: None)
    w = _window(tmp_path, monkeypatch)
    assert w.pore_button.isEnabled() and "porespy" in w.pore_text.toPlainText()
    w.analyse_pores()                                           # the 3D model first, then the analysis
    assert w._busy and "building" in w.pore_text.toPlainText()
    t0 = time.time()
    while (w._busy or w._then_pores or w._pores_busy) and time.time() - t0 < 120:
        QtWidgets.QApplication.processEvents()
        time.sleep(0.01)
    p = w.pores
    assert w.structure is not None and p is not None and p.d is None and len(p.tau) == 3 and np.isnan(p.mercury_median)
    assert "tortuosity" in w.pore_text.toPlainText() and "porespy" in w.pore_text.toPlainText()
    w.export_pores(str(tmp_path / "p.txt"))
    assert "tortuosity" in (tmp_path / "p.txt").read_text(encoding="utf-8")
    w.pore_tau.setChecked(False)                                # nothing left to calculate
    assert w.analyse_pores(wait=True) is None and "PoreSpy is not installed" in w.pore_text.toPlainText()
    w.close()


def test_a_porespy_that_cannot_be_loaded(monkeypatch):
    """Installed, but the import fails (an old dask with NumPy 2): the reason is told, the tortuosity is calculated."""
    monkeypatch.setattr(P, "porespy_version", lambda: "3.3.1")
    monkeypatch.setitem(sys.modules, "porespy", None)           # makes the import fail
    r = analyse_pores(_structure(np.ones((16,) * 3, bool)))
    assert r.d is None and r.tau == pytest.approx((1, 1, 1)) and "cannot be loaded" in r.report() and "dask" in r.report()
    with pytest.raises(ImportError, match="cannot be loaded"):
        analyse_pores(_structure(np.ones((16,) * 3, bool)), tau=False)


def test_arguments_from_the_preferences(tmp_path, monkeypatch):
    from pysasfit.core import settings as prefs

    w = _window(tmp_path, monkeypatch)
    assert w._pore_args() == {"finer": 1}
    w.pore_voxels.setCurrentIndex(0)
    assert w._pore_args() == {}
    for k, v in (("pore.fine_voxels", 192), ("pore.hg_gamma", 0.48), ("pore.hg_angle", 140.0)):
        prefs.set_value(k, v)
    try:
        assert w._pore_args() == {"largest": 192, "gamma": 0.48, "angle": 140.0}
    finally:
        for k in ("pore.fine_voxels", "pore.hg_gamma", "pore.hg_angle"):
            prefs.set_value(k, prefs.find(k).default)
    w.close()
