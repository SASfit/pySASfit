"""Window and launcher integration of pyCADsas (needs PySide6; runs headless)."""
import os
import time

import numpy as np
import pytest
import trimesh

pytest.importorskip("PySide6")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtWidgets  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def wait(app, cond, t=60):
    t0 = time.time()
    while not cond() and time.time() - t0 < t:
        app.processEvents()
        time.sleep(0.01)
    return cond()


@pytest.fixture()
def stl(tmp_path):
    p = tmp_path / "b.stl"
    trimesh.creation.box((4, 5, 6)).export(p)
    return str(p)


def test_launcher_has_pycadsas_tab(app, monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    monkeypatch.setenv("APPDATA", str(tmp_path))
    from pysasfit.gui.launcher import TOOLS, Launcher
    assert ("pyCADsas", "pysasfit.cad.gui", "MainWindow") in TOOLS
    w = Launcher()
    win = w.show_tool("pyCADsas")
    assert win is not None and "error" not in w.tabs.tabText(w.tabs.currentIndex())
    w.close()


def test_window_workflow(app, stl, monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    monkeypatch.setenv("APPDATA", str(tmp_path))
    from pysasfit.cad.gui import MainWindow
    win = MainWindow()
    win.show()
    assert win.open_file(stl)
    assert wait(app, lambda: win.P is not None)
    assert win.P.volume == pytest.approx(120)
    win.nq.setValue(30)
    win.calculate_iq()
    assert wait(app, lambda: win.curve is not None and win._job is None and not win._threads)
    q, form2, I = win.curve
    assert len(q) == 30 and form2[0] / win.P.volume ** 2 == pytest.approx(1.0, abs=2e-3)
    win.alpha.setValue(30)
    win.show_rot.setChecked(True)
    win.pix.setValue(64)
    win.calculate_pattern()
    assert wait(app, lambda: win.pattern is not None and win._job is None and not win._threads)
    assert win.pattern[1].shape == (64, 64) and np.isfinite(win.pattern[1]).all()
    code = win.python_code()
    assert "cad.intensity_1d" in code and "PLOT = True" in code
    from tests.pycode_util import run_script
    ns = run_script(code, tmp_path)
    assert np.allclose(ns["I"], I, rtol=1e-6) and ns["I2"].shape == (64, 64)
    assert win.copy_python_action.shortcut().toString() == "Ctrl+Shift+C"
    # panels as in the other tools: Input, Model, I(q), 2D pattern, Bodies & SLDs, Model info, each in the View menu
    assert set(win.docks) == {"input", "model", "iq", "pattern", "slice", "bodies", "info"}
    assert set(win.view_actions) == set(win.docks)
    assert "planar faces" in win.info_text.toPlainText()
    win.cmap.setCurrentText("viridis")
    win._draw_pattern()
    assert win.fig_pat.axes[0].images[0].get_cmap().name == "viridis"
    # session round trip
    win.save_session()
    w2 = MainWindow()
    assert w2.restore_session()
    assert w2.alpha.value() == 30 and w2.nq.value() == 30 and w2.cmap.currentText() == "viridis"
    w2.shutdown()
    win.shutdown()
    for w in (win, w2):                      # top-level windows are deleted here, in the GUI thread
        w.deleteLater()
    app.processEvents()


def test_cancel(app, stl, monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("XDG_CONFIG_HOME", str(tmp_path))
    monkeypatch.setenv("APPDATA", str(tmp_path))
    from pysasfit.cad.gui import MainWindow
    win = MainWindow()
    win.open_file(stl)
    assert wait(app, lambda: win.P is not None)
    win.q_auto.setChecked(False)
    win.qmin.setValue(0.01)
    win.qmax.setValue(20)
    win.nq.setValue(2000)
    win.calculate_iq()
    app.processEvents()
    win._cancel()
    assert wait(app, lambda: win._job is None and not win._threads)
    assert win.curve is None
    win.shutdown()


def test_gc_does_not_run_in_calculation_thread(tmp_path):
    """Regression: the cyclic garbage collector freed a dead window inside the worker thread -> segfault."""
    import subprocess
    import sys
    import textwrap
    code = textwrap.dedent("""
        import gc, os, sys, time
        os.environ["QT_QPA_PLATFORM"] = "offscreen"
        import trimesh
        from PySide6 import QtWidgets
        app = QtWidgets.QApplication([])
        from pysasfit.cad.gui import MainWindow
        trimesh.creation.box((4, 5, 6)).export(sys.argv[1])
        w = MainWindow(); w.self_ref = w; del w          # dead window, only reachable for the cyclic collector
        gc.disable()
        import pysasfit.cad.formfactor as ff
        orig = ff.powder_average
        def pa(*a, **k):
            gc.collect()                                 # what the automatic collector may do in the worker thread
            return orig(*a, **k)
        ff.powder_average = pa
        win = MainWindow()
        win.open_file(sys.argv[1])
        t0 = time.time()
        while (win.P is None or win._threads) and time.time() - t0 < 60:
            app.processEvents(); time.sleep(0.005)
        win.q_auto.setChecked(False); win.qmin.setValue(0.01); win.qmax.setValue(5); win.nq.setValue(300)
        win.calculate_iq()
        while (win.curve is None or win._threads) and time.time() - t0 < 120:
            app.processEvents(); time.sleep(0.005)
        assert win.curve is not None
        win.shutdown()
        print("OK")
    """)
    stl = tmp_path / "b.stl"
    r = subprocess.run([sys.executable, "-c", code, str(stl)], capture_output=True, text=True, timeout=240,
                       env=dict(os.environ, QT_QPA_PLATFORM="offscreen", HOME=str(tmp_path)))
    assert r.returncode == 0 and "OK" in r.stdout, r.stderr[-800:]


def test_hollow_model_and_step_readers_dialog(app, tmp_path, monkeypatch):
    """A hollow particle (inner surface wound inward) keeps its void; the STEP readers dialog lists the readers."""
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("APPDATA", str(tmp_path))
    o = trimesh.creation.box((10, 10, 10))
    i = trimesh.creation.box((4, 4, 4))
    i.invert()
    p = tmp_path / "hollow.stl"
    trimesh.util.concatenate([o, i]).export(p)
    from pysasfit.cad.gui import MainWindow, StepReadersDialog
    win = MainWindow()
    win.open_file(str(p))
    assert wait(app, lambda: win.P is not None and not win._threads)
    assert win.P.volume == pytest.approx(936) and win.P.n_cavities == 1
    assert "1 voids" in win.info_text.toPlainText()
    d = StepReadersDialog(win)
    assert d.table.rowCount() == 4
    d.deleteLater()
    win.shutdown()
    win.deleteLater()
    app.processEvents()


def test_bodies_slds_and_highlighting(app, tmp_path, monkeypatch):
    """Per-body SLDs from the Bodies panel: a core (SLD 4) in the void of a shell (SLD 1) in a solvent (0.5);
    colours follow the SLDs, the selection is highlighted, a click in the 3D view selects the row."""
    monkeypatch.setenv("HOME", str(tmp_path))
    from PySide6 import QtCore
    shell, void, core = trimesh.creation.box((10, 10, 10)), trimesh.creation.box((6, 6, 6)), \
        trimesh.creation.box((2, 2, 2))
    void.invert()
    txt = "".join(trimesh.exchange.stl.export_stl_ascii(m).replace("solid ", f"solid {n} ", 1)
                  for n, m in (("shell", trimesh.util.concatenate([shell, void])), ("core", core)))
    p = tmp_path / "coreshell.stl"
    p.write_text(txt)
    from pysasfit.cad.gui import MainWindow
    from pysasfit.cad import formfactor as ff
    win = MainWindow()
    win.show()
    win.open_file(str(p))
    assert wait(app, lambda: win.P is not None and not win._threads)
    M = win.P
    assert [b.name for b in M.bodies] == ["shell", "core"] and M.n_cavities == 1
    tree = win.bodies_panel.tree
    assert tree.topLevelItemCount() == 2 and tree.topLevelItem(0).childCount() == 1
    tree.topLevelItem(1).setText(1, "4")                    # edit the SLD of the core
    win.bodies_panel.solvent.setValue(0.5)
    assert M.bodies[1].sld == 4 and M.solvent == 0.5
    c = M.coefficients()
    assert sorted(np.round(c, 6)) == sorted([0.5, -0.5, 3.5])  # shell 1-0.5, void 0.5-1, core 4-0.5
    q = np.array([[0.3, 0.1, 0.2]])
    box = lambda a: a ** 3 * np.prod(np.sinc(q[0] * a / 2 / np.pi))
    assert abs(ff.amplitude(M, q)[0]) == pytest.approx(abs(0.5 * box(10) - 0.5 * box(6) + 3.5 * box(2)), rel=1e-9)
    # colours: different SLDs, different colours; the panel shows them
    cols = win.mv.colours
    assert not np.allclose(cols[M.bodies[0].surfaces[0]], cols[M.bodies[1].surfaces[0]])
    # selection -> highlight; display modes
    tree.topLevelItem(1).setSelected(True)
    assert win.mv.selected == set(M.bodies[1].surfaces)
    for i in range(win.view_mode.count()):
        win.view_mode.setCurrentIndex(i)
        img = win.mv.render(120, 2)
        assert img.shape == (120, 120, 4) and img[..., 3].max() > 0
    # hide the shell: the core stays visible
    tree.topLevelItem(0).setCheckState(0, QtCore.Qt.CheckState.Unchecked)
    assert not M.bodies[0].visible
    win.view_mode.setCurrentIndex(0)
    win.mv.redraw()
    c = win.mv.im.get_array().shape[0] / 2                 # the centre of the view is the core
    assert win.mv.pick(c, c) == M.bodies[1].surfaces[0]
    win._picked(M.bodies[1].surfaces[0])
    assert tree.topLevelItem(1).isSelected()
    # calculation uses the SLDs; P(q -> 0) = 1 with F(0) normalisation; script reproduces it
    win.nq.setValue(20)
    win.calculate_iq()
    assert wait(app, lambda: win.curve is not None and not win._threads)
    q1, form2, I = win.curve
    assert form2[0] / win._f0sq() == pytest.approx(1.0, abs=2e-3)
    code = win.python_code()
    assert "P.set_sld([1.0, 4.0])" in code and "P.solvent = 0.5" in code
    from tests.pycode_util import run_script
    ns = run_script(code, tmp_path)
    assert np.allclose(ns["I"], I, rtol=1e-6)
    # session keeps the SLDs
    win.save_session()
    w2 = MainWindow()
    assert w2.restore_session()
    assert wait(app, lambda: w2.P is not None and not w2._threads)
    assert w2.P.bodies[1].sld == 4 and w2.P.solvent == 0.5 and not w2.P.bodies[0].visible
    for w in (win, w2):
        w.shutdown()
        w.deleteLater()
    app.processEvents()


def test_overlaps_priorities_in_window(app, tmp_path, monkeypatch):
    pytest.importorskip("manifold3d")
    monkeypatch.setenv("HOME", str(tmp_path))
    from PySide6 import QtCore
    a = trimesh.creation.box((4, 4, 4))
    b = trimesh.creation.box((4, 4, 4), transform=trimesh.transformations.translation_matrix((3, 0, 0)))
    txt = "".join(trimesh.exchange.stl.export_stl_ascii(m).replace("solid ", f"solid {n} ", 1)
                  for n, m in (("A", a), ("B", b)))
    p = tmp_path / "overlap.stl"
    p.write_text(txt)
    from pysasfit.cad.gui import MainWindow
    win = MainWindow()
    win.show()
    win.open_file(str(p))
    assert wait(app, lambda: win.P is not None and not win._threads)
    bp = win.bodies_panel
    assert "seem to overlap" in bp.ov_status.text()
    bp.engine.setCurrentIndex(bp.engine.findData("manifold"))
    win.check_overlaps()
    assert wait(app, lambda: win.P.overlap_engine and not win._threads)
    M = win.P
    assert bp.ov_tree.topLevelItemCount() == 1 and "real" in bp.ov_tree.topLevelItem(0).text(3)
    assert M.overlaps[0].include and M.surfaces[M.overlaps[0].surface].kind == "overlap"
    bp.tree.topLevelItem(1).setText(1, "3")                 # SLD of B
    bp.tree.topLevelItem(1).setText(2, "1")                 # priority of B
    app.processEvents()
    assert M.bodies[1].priority == 1 and bp.ov_tree.topLevelItem(0).text(4) == "3"
    assert M.forward == pytest.approx(64 + 3 * 64 - 16)     # common part: SLD 3 instead of 1 + 3
    bp.tree.topLevelItem(1).setText(2, "0")                 # equal priorities: mean 2
    assert M.forward == pytest.approx(64 + 3 * 64 - 2 * 16)
    bp.ov_tree.topLevelItem(0).setCheckState(0, QtCore.Qt.CheckState.Unchecked)
    assert M.forward == pytest.approx(64 + 3 * 64)
    app.processEvents()
    bp.ov_tree.topLevelItem(0).setCheckState(0, QtCore.Qt.CheckState.Checked)
    app.processEvents()
    bp.ov_tree.topLevelItem(0).setSelected(True)            # the common part is highlighted
    assert win.mv.selected == {M.overlaps[0].surface}
    code = win.python_code()
    assert "cad.io.find_overlaps" in code
    from tests.pycode_util import run_script
    ns = run_script(code, tmp_path)
    assert ns["P"].forward == pytest.approx(M.forward)
    # artefact threshold above the thickness: not resolved any more
    bp.artefact.setValue(1.0)
    assert not M.overlaps[0].include and "artefact" in bp.ov_tree.topLevelItem(0).text(3)
    bp.artefact.setValue(0.01)
    # the session checks the overlaps again
    win.save_session()
    w2 = MainWindow()
    assert w2.restore_session()
    assert wait(app, lambda: w2.P is not None and w2.P.overlap_engine and not w2._threads)
    assert len(w2.P.overlaps) == 1
    for w in (win, w2):
        w.shutdown()
        w.deleteLater()
    app.processEvents()


def test_hidden_bodies_do_not_scatter_and_slice(app, tmp_path, monkeypatch):
    """Unticked bodies are left out of the calculation; the Slice panel shows the SLD of the calculation."""
    monkeypatch.setenv("HOME", str(tmp_path))
    from PySide6 import QtCore
    shell, void, core = trimesh.creation.box((10, 10, 10)), trimesh.creation.box((6, 6, 6)), \
        trimesh.creation.box((2, 2, 2))
    void.invert()
    txt = "".join(trimesh.exchange.stl.export_stl_ascii(m).replace("solid ", f"solid {n} ", 1)
                  for n, m in (("shell", trimesh.util.concatenate([shell, void])), ("core", core)))
    p = tmp_path / "coreshell.stl"
    p.write_text(txt)
    from pysasfit.cad.gui import MainWindow
    win = MainWindow()
    win.show()
    win.open_file(str(p))
    assert wait(app, lambda: win.P is not None and not win._threads)
    M, tree = win.P, win.bodies_panel.tree
    tree.topLevelItem(1).setText(1, "4")
    assert M.forward == pytest.approx(1000 - 216 + 4 * 8)
    tree.topLevelItem(0).setCheckState(0, QtCore.Qt.CheckState.Unchecked)       # hide the shell
    assert M.forward == pytest.approx(4 * 8) and M.volume == pytest.approx(8)
    win.nq.setValue(10)
    win.calculate_iq()
    assert wait(app, lambda: win.curve is not None and not win._threads)
    assert win.curve[1][0] == pytest.approx(32 ** 2, rel=1e-3)                  # only the core scatters
    assert "P.set_visible([False, True])" in win.python_code()
    tree.topLevelItem(0).setCheckState(0, QtCore.Qt.CheckState.Checked)
    # slice through the centre: shell 1, void = solvent 0, core 4; outside NaN ("solvent" off)
    win.docks["slice"].raise_()
    app.processEvents()
    sp = win.slice_panel
    sp.axis.setCurrentIndex(sp.axis.findData("z"))
    sp.pos.setValue(0.0)
    sp.matrix.setChecked(False)
    sp.draw()
    rho = sp.last["rho"]
    n = rho.shape[0]
    g = np.linspace(*sp.last["extent"][:2], n + 1)
    g = 0.5 * (g[1:] + g[:-1])
    at = lambda x, y: rho[np.argmin(abs(g - y)), np.argmin(abs(g - x))]  # noqa: E731
    assert at(0, 0) == pytest.approx(4) and at(-2, -2.5) == pytest.approx(0) and at(-4, -4.2) == pytest.approx(1)
    assert not np.isfinite(at(5.5, 0))
    sp.matrix.setChecked(True)                                                # outside coloured with the solvent SLD
    sp.draw()
    rho = sp.last["rho"]
    assert at(5.5, 0) == pytest.approx(win.P.solvent) and at(0, 0) == pytest.approx(4)
    assert not sp.last["inside"][np.argmin(abs(g - 0)), np.argmin(abs(g - 5.5))]
    sp.matrix.setChecked(False)
    assert win.mv.plane is not None                                          # the plane shown in 3D
    sp.pos.setValue(3.5)                                                      # above the core and the void
    sp.draw()
    assert np.nanmin(sp.last["rho"]) == pytest.approx(1)
    win.shutdown()
    win.deleteLater()
    app.processEvents()
