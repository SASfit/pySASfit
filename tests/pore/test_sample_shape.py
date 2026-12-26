"""Sample shapes: path lengths and refraction (independent ray marching, random walk, closed forms), correction, panel."""
import os
import sys
from dataclasses import replace

import numpy as np
import pytest
from scipy.special import k1

from pysasfit.core.sample_shape import SampleShape
from pysasfit.pore import (
    Sesans,
    SesansSet,
    analyse,
    load_series,
    save_series,
    simulated_cylinder,
    simulated_texture_sesans,
)

SHAPES = [SampleShape("slab", (12, 9, 1.5), tilt_x=35, tilt_y=-50, turn=20, sld=4.0),
          SampleShape("box", (2, 3, 1), tilt_x=20, tilt_y=40, width=2, height=2, sld=4.0),
          SampleShape("cylinder", (2, 6), tilt_x=30, tilt_y=15, turn=-40, width=2.5, height=4, sld=4.0),
          SampleShape("cylinder", (4, 1), tilt_x=80, width=3, height=3, sld=4.0)]


def inside(s, p):
    """Point (laboratory) in the body, without the formulas of the module."""
    a, b, c = np.radians([s.tilt_x, s.tilt_y, s.turn])
    x, y, z = p
    x, y = x * np.cos(c) + y * np.sin(c), -x * np.sin(c) + y * np.cos(c)          # undo the rotations one by one
    x, z = x * np.cos(b) - z * np.sin(b), x * np.sin(b) + z * np.cos(b)
    y, z = y * np.cos(a) + z * np.sin(a), -y * np.sin(a) + z * np.cos(a)
    if s.body == "cylinder":
        return (np.hypot(x, z) < s.size[0] / 2) & (np.abs(y) < s.size[1] / 2)
    return (np.abs(x) < s.size[0] / 2) & (np.abs(y) < s.size[1] / 2) & (np.abs(z) < s.size[2] / 2)


@pytest.mark.parametrize("s", SHAPES, ids=lambda s: f"{s.body}{s.size}")
def test_path_against_marching(s):
    rng = np.random.default_rng(1)
    x, y = rng.uniform(-2, 2, (2, 60))
    z = np.linspace(-12, 12, 48001)
    ref = np.array([inside(s, (a, b, z)).sum() for a, b in zip(x, y)]) * (z[1] - z[0])
    t, gx, gy = s.path(x, y)
    assert t == pytest.approx(ref, abs=2e-3) and (t > 0).any()
    h = 1e-6
    ok = (t > 1e-3) & (np.minimum.reduce([s.path(x + a, y + b)[0] for a, b in ((h, 0), (-h, 0), (0, h), (0, -h))]) > 0)
    fx = (s.path(x + h, y)[0] - s.path(x - h, y)[0]) / (2 * h)
    fy = (s.path(x, y + h)[0] - s.path(x, y - h)[0]) / (2 * h)
    assert gx[ok] == pytest.approx(fx[ok], rel=1e-3, abs=1e-5) and gy[ok] == pytest.approx(fy[ok], rel=1e-3, abs=1e-5)


@pytest.mark.parametrize("s", SHAPES[1:3], ids=lambda s: s.body)
def test_polarisation_against_random_walk(s):
    """Neutrons one by one: random position, number of scattering events from their path, random q; the refraction from the
    phase difference between the two spin states, which cross the sample at points a distance delta apart."""
    rng = np.random.default_rng(3)
    n, lam, a, chi = 1_000_000, 0.5, 300.0, 25.0
    e = np.array([np.cos(np.radians(chi)), np.sin(np.radians(chi))])
    u, v = rng.uniform(-0.5, 0.5, (2, n)) * [[s.width], [s.height]]
    x, y = u * e[0] - v * e[1], u * e[1] + v * e[0]
    t = s.path(x, y)[0]
    N = rng.poisson(1.2 * t)                                   # 1.2 events per mm
    q = np.zeros(n)
    for j in range(1, N.max() + 1):
        i = np.flatnonzero(N >= j)
        w = rng.random(i.size)
        q[i] += np.sqrt(w / (1 - w)) / a * np.cos(2 * np.pi * rng.random(i.size))
    d = np.array([200.0, 1000.0, 4000.0])
    g0 = 1.2 * 10 / lam**2
    P = []
    for z in d:
        t2 = s.path(x + z * 1e-6 * e[0], y + z * 1e-6 * e[1])[0]
        P.append(np.mean(np.cos(q * z + lam * s.contrast * 1e-4 * (t2 - t) * 1e6)))
    model = s.polarisation(d, -g0 * (1 - d / a * k1(d / a)), lam, chi)
    assert model == pytest.approx(P, abs=4e-3)


def test_closed_forms():
    c = SampleShape("cylinder", (1, 20), width=1, height=5, sld=6.43)
    d = np.array([500.0, 2000.0, 5000.0])
    k = 2 * 0.3 * 6.43e-4 * d                                  # < cos(k x/sqrt(1 - x^2)) > = k K1(k)
    assert c.polarisation(d, 0.0, 0.3) == pytest.approx(k * k1(k), abs=0.002)
    assert c.polarisation(d, 0.0, 0.3, angle=90, n=50) == pytest.approx(1)      # along the axis
    assert c.summary()["mean"] == pytest.approx(np.pi / 4, rel=1e-3)
    assert replace(c, size=(3, 20), width=3).polarisation(d, 0.0, 0.3) == pytest.approx(c.polarisation(d, 0.0, 0.3))
    assert replace(c, surroundings=6.43).polarisation(d, 0.0, 0.3) == pytest.approx(1)
    s = SampleShape("slab", (30, 30, 0.5), tilt_y=60, sld=6.43)
    assert s.summary()["mean"] == pytest.approx(1.0) and s.polarisation(d, 0.0, 0.3) == pytest.approx(1)
    g = np.array([-5.0, -20.0, -30.0])
    assert s.polarisation(d, g, 0.3) == pytest.approx(np.exp(0.09 * 0.1 * g))
    half = SampleShape("slab", (10, 10, 1), width=4, height=4, offset=(5, 0), sld=0, attenuation=5)
    T = np.exp(-0.5)
    assert half.summary()["share"] == pytest.approx(0.5, abs=0.01)
    assert half.polarisation([1e3], -100.0, 0.5)[0] == pytest.approx((1 + T * np.exp(-2.5)) / (1 + T), abs=0.01)


@pytest.mark.parametrize("s", SHAPES, ids=lambda s: f"{s.body}{s.size}")
def test_material_inverts_polarisation(s):
    d = np.array([100.0, 500.0, 1000.0])
    G = np.array([-3.0, -10.0, -15.0])
    P = s.polarisation(d, G, 0.4, 10)
    g, dg = s.material(d, P, 0.002, 0.4, 10)
    assert g == pytest.approx(G, rel=1e-6)
    up = s.material(d, P + 0.0001, 0.002, 0.4, 10)[0]
    assert (up - g) / 0.0001 * 0.002 == pytest.approx(dg, rel=0.02)
    assert np.isnan(s.material(d[:1], -0.5, 0.002, 0.4, 10)[0][0])


def test_errors_and_dictionary():
    with pytest.raises(ValueError, match="body"):
        SampleShape("sphere")
    with pytest.raises(ValueError, match="positive"):
        SampleShape("slab", (1, 1, 0))
    with pytest.raises(ValueError, match="mean SLD"):
        SampleShape().polarisation([100], 0, 0.5)
    with pytest.raises(ValueError, match="misses"):
        SampleShape("slab", (1, 1, 1), offset=(20, 0), sld=1).material([100], 0.5, 0.01, 0.5)
    assert all(SampleShape.from_dict(s.to_dict()) == s for s in SHAPES)
    with pytest.raises(ValueError, match="wavelength"):
        Sesans(np.arange(1, 7), -np.ones(6), np.ones(6)).with_shape(SHAPES[0])


# ------------------------------------------------------------------------------------------------ pyPOREsas
def test_porosity_with_sesans_on_a_cylinder(tmp_path):
    curves, o = simulated_cylinder()
    r = analyse(curves, o)
    assert r.phi_open == pytest.approx(0.30, abs=0.015)
    assert "corrected for the sample shape: cylinder 1 × 20 mm" in r.report()
    assert abs(analyse(curves, replace(o, shape=None)).phi_open - 0.30) > 0.06
    known = {**o.shape, "sld": 0.7 * 3.47}                     # right for air, wrong for D2O
    assert analyse(curves[:1], replace(o, shape=known, model="single")).phi_open == pytest.approx(0.30, abs=0.02)
    c2, o2 = load_series(save_series(tmp_path / "x.pores", curves, o))
    assert o2 == o and analyse(c2, o2).phi_open == pytest.approx(r.phi_open, rel=1e-6)


def test_every_direction_has_its_own_correction():
    """Refraction across a cylinder makes a sample look textured in SESANS; the correction removes it."""
    curves, o = simulated_texture_sesans(size=60, multiple=False)
    shape = SampleShape("cylinder", (1, 20), width=0.9, height=0.9)
    rng = np.random.default_rng(0)
    lam, t, sets = 0.6, 0.1, []
    real = replace(shape, sld=0.7 * 3.47 + 0.3 * 6.36)
    clean = simulated_texture_sesans(size=60, multiple=False, noise=0.02)[0][0].sesans.sets
    for s in clean:
        P = np.clip(real.polarisation(s.delta, s.G, lam, s.angle) + rng.normal(0, 0.002, s.delta.size), 1e-3, None)
        sets.append(Sesans(s.delta, np.log(P) / (lam**2 * t), 0.002 / P / (lam**2 * t), s.name, angle=s.angle,
                           wavelength=lam, thickness=t))
    curves[0].sesans = SesansSet(sets)
    true = 0.21 * (6.36 - 3.47) ** 2
    r = analyse(curves, replace(o, shape=shape.to_dict()))
    assert r.variance[0] == pytest.approx(true, rel=0.03)

    def off(sets):                                             # deviation from the material in every direction, in errors
        return [np.sqrt(np.mean((np.interp(s.delta, c.delta, c.G) - s.G) ** 2 / s.dG**2)) for s, c in zip(sets, clean)]

    before, after = off(sets), off(r.curves[0].sesans.sets)
    assert max(after) < 1.6 and min(before) > 10


def test_panel(tmp_path, monkeypatch):
    pytest.importorskip("PySide6")
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from pycode_util import run_script

    from pysasfit.pore.gui import MainWindow
    monkeypatch.setattr(MainWindow, "_session_path", staticmethod(lambda: str(tmp_path / "s.json")))
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    p = w.shape_panel
    assert not p.canvas.figure.axes                            # drawn when it is seen
    monkeypatch.setattr(type(p), "isVisible", lambda self: True)
    assert w.options().shape is None
    assert w.load_example("cylinder") and w.options().shape["body"] == "cylinder"
    r = w.calculate()
    assert r.phi_open == pytest.approx(0.30, abs=0.015) and w.result is r
    p.lam.setText("0.8")                                       # a field of the plan: the result stays
    p._edited()
    assert w.result is r and p.plan()["wavelength"] == 0.8
    p._fill()
    # 2 int C dr of the air curve: 2 * 0.1 phi (1 - phi) rho^2 * 400 nm, per mm
    assert float(p.strength.text()) == pytest.approx(0.8**2 * 0.1 * 80 * 0.21 * 3.47**2, rel=0.06)
    ns = run_script(w.python_code(), tmp_path)
    assert ns["res"].phi_open == pytest.approx(r.phi_open, rel=1e-3)
    w.save_session()
    v = MainWindow()
    assert v.restore_session() and v.options() == w.options() and v.shape_panel.lam.text() == "0.8"
    p.tilt_x.setText("20")                                     # the shape itself: calculate again
    p._edited()
    assert w.result is None and w.calc_button.text().endswith("*")
    p.off_x.setText("5")
    p._edited()
    assert "misses" in p.text.text()
    p.width_.setText("x")
    p._edited()
    assert "a number is needed" in p.text.text() and w.calculate() is None and "number" in w.status.text()
    p.width_.setText("1")
    p._edited()
    assert "100 % of the beam misses" in p.text.text() and p.canvas.figure.axes
    p.off_x.setText("0")
    p._edited()
    for i in range(p.scan.count()):
        p.scan.setCurrentIndex(i)
        assert len(p.canvas.figure.axes) == 5
    v.close()
    w.close()
