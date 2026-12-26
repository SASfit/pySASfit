"""Series files, example data and simulated contrast series of pyPOREsas."""

from __future__ import annotations

import json
import os

import numpy as np
from scipy.special import k1

from .core import Curve, Options, d2o_sld
from .sesans import Sesans, SesansSet

__all__ = ["save_series", "load_series", "example_path", "simulated_series", "simulated_multiple_scattering",
           "simulated_coarse_pores", "simulated_time_of_flight", "simulated_cylinder", "simulated_texture", "simulated_texture_sesans",
           "FORMAT"]

FORMAT = "pyporesas_series_v1"


def _relative(path, base):
    p = os.path.abspath(path)
    if base:
        try:
            rel = os.path.relpath(p, base)
            p = rel if not rel.startswith("..") else p
        except ValueError:                                     # other drive (Windows)
            pass
    return p.replace("\\", "/")


def pack(**arrays):
    """Arrays as compressed text (for simulated two-dimensional patterns in series files and scripts)."""
    import base64
    import io

    b = io.BytesIO()
    np.savez_compressed(b, **{k: np.asarray(v, np.float32) for k, v in arrays.items() if v is not None})
    return base64.b64encode(b.getvalue()).decode()


def unpack_pattern(text, name=""):
    """Pattern written by :func:`pack`."""
    import base64
    import io

    from ..morph.anisotropic import Data2D

    z = np.load(io.BytesIO(base64.b64decode(text)))
    return Data2D(z["qx"], z["qy"], z["I"], z["sigma"] if "sigma" in z else None, name, None, None, "nm")


def series_dict(curves, options, base=None):
    """JSON-able description; file names relative to the folder ``base`` when they are below it. Curves without a file
    are stored with their data."""
    out = []
    for c in curves:
        d = {"name": c.name, "rho": float(c.rho), "background": c.background, "use": bool(c.use), "q_scale": c.q_scale}
        if c.path:
            d["file"] = _relative(c.path, base)
        elif c.pattern is None:
            d["data"] = np.column_stack([c.q, c.I, c.dI]).tolist()
        if c.pattern is not None:
            d["kind"] = "2d"
            if not c.path:
                d["pattern"] = pack(qx=c.pattern.qx, qy=c.pattern.qy, I=c.pattern.I, sigma=c.pattern.sigma)
        if c.sesans is not None:
            many = isinstance(c.sesans, SesansSet)
            z = [_sesans_dict(p, base) for s in (c.sesans.sets if many else [c.sesans]) for p in (s.parts or [s])]
            d["sesans"] = z if many or len(z) > 1 else z[0]
        out.append(d)
    return {"format": FORMAT, "options": options.to_dict(), "curves": out}


def _sesans_dict(s, base):
    z = {"name": s.name, "options": s.load_options}
    if s.angle is not None:
        z["angle"] = float(s.angle)
    if s.path:
        z["file"] = _relative(s.path, base)
    else:
        z["data"] = np.column_stack([s.delta, s.G, s.dG]).tolist()
        if s.wavelength is not None:
            z["wavelength"] = np.asarray(s.wavelength, float).tolist()
        if s.thickness is not None:
            z["thickness"] = np.asarray(s.thickness, float).tolist()
        if s.acceptance is not None:
            z["acceptance"] = s.angles()
    return z


def from_dict(d, base=None):
    """(curves, options, missing files) of :func:`series_dict`."""
    if d.get("format") != FORMAT:
        raise ValueError("not a pyPOREsas series")
    known = Options.__dataclass_fields__
    options = Options(**{k: v for k, v in d.get("options", {}).items() if k in known})
    curves, missing = [], []
    def find(p):
        p = p if os.path.isabs(p) or not base else os.path.join(base, p)
        if not os.path.isfile(p):
            missing.append(p)
            return None
        return p

    for c in d.get("curves", []):
        kw = dict(name=c.get("name"), background=c.get("background"), use=c.get("use", True))
        rho = float(c["rho"])
        two = c.get("kind") == "2d"
        if "pattern" in c:
            cv = Curve.from_pattern(unpack_pattern(c["pattern"], kw["name"] or ""), rho, **kw)
        elif "data" in c:
            q, I, s = np.array(c["data"], float).T
            cv = Curve(q, I, s, rho, kw["name"] or "", kw["background"], kw["use"])
        else:
            p = find(c["file"])
            if p is None:
                continue
            cv = (Curve.load_2d(p, rho, q_scale=c.get("q_scale"), **kw) if two else
                  Curve.load(p, rho, q_scale=c.get("q_scale", 1.0), **kw))
        z = c.get("sesans")
        if z:
            sets = []
            for s in z if isinstance(z, list) else [z]:
                if "data" in s:
                    sets.append(Sesans(*np.array(s["data"], float).T, name=s.get("name", ""), angle=s.get("angle"),
                                       wavelength=s.get("wavelength"), thickness=s.get("thickness"),
                                       acceptance=s.get("acceptance")))
                else:
                    p = find(s["file"])
                    if p:
                        sets.append(Sesans.load(p, angle=s.get("angle"), **s.get("options", {})))
            if sets:
                oriented = two or any(s.angle is not None for s in sets)
                cv.sesans = sets[0] if not isinstance(z, list) else SesansSet(sets) if oriented else Sesans.join(sets)
        curves.append(cv)
    return curves, options, missing


def save_series(path, curves, options=None):
    """Write a ``.pores`` file (JSON): the curves with their SLDs and backgrounds, and the options."""
    d = series_dict(curves, options or Options(), os.path.dirname(os.path.abspath(path)))
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    return path


def load_series(path):
    """(curves, options) of a ``.pores`` file."""
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    curves, options, missing = from_dict(d, os.path.dirname(os.path.abspath(path)))
    if missing:
        raise FileNotFoundError("missing data file(s): " + ", ".join(missing))
    return curves, options


def example_path(name="CPG20_air_D2O.pores"):
    """File ``name`` of the example data ``examples/pores`` (source checkout), or None."""
    root = os.path.abspath(__file__)
    for _ in range(4):
        root = os.path.dirname(root)
    p = os.path.join(root, "examples", "pores", name)
    return p if os.path.isfile(p) else None


def simulated_series(phi_open=0.30, phi_closed=0.05, rho_solid=3.47, d2o=(0, 1 / 6, 1 / 3, 0.5, 2 / 3, 5 / 6, 1),
                     size_open=6.0, size_closed=2.5, noise=0.02, background=True, seed=0):
    """Contrast series with known porosities: exponential (Debye-Bueche) correlations of length ``size_open`` and
    ``size_closed`` [nm] for the open-pore and the closed-pore term, incoherent background and ``noise``."""
    rng = np.random.default_rng(seed)
    q = np.geomspace(0.02, 4.0, 160)
    x = phi_closed / (1 - phi_open)
    db = lambda a: 8 * np.pi * a**3 / (1 + (q * a) ** 2) ** 2  # noqa: E731 -- int q² db dq = 2 pi²
    out = []
    for f in d2o:
        rho = float(d2o_sld(f))
        I = 0.1 * (phi_open * (1 - phi_open) * (rho - (1 - x) * rho_solid) ** 2 * db(size_open)
                   + (1 - phi_open) * x * (1 - x) * rho_solid**2 * db(size_closed))
        b = 0.05 + phi_open * (1 - f) if background else 0.0
        s = np.hypot(noise * (I + b), 1e-3)
        out.append(Curve(q, I + b + rng.normal(0, s) * (noise > 0), s, rho, f"{100 * f:.0f} % D2O",
                         None if background else 0.0))
    return out


def _db(q, a):
    """Debye-Bueche: 4 pi int r² exp(-r/a) sin(qr)/(qr) dr."""
    return 8 * np.pi * a**3 / (1 + (np.asarray(q) * a) ** 2) ** 2


def simulated_multiple_scattering(phi=0.35, rho_solid=3.47, size=25.0, wavelength=0.6, thickness=0.12,
                                  norm="transmission", d2o=None, noise=0.02, seed=0):
    """(curves, options) of an open porous solid (exponential correlation of length ``size`` [nm]) in air and D2O
    (or the SLDs ``d2o``), with multiple scattering calculated by pySASstudio."""
    from ..core.hankel import MSASTransform

    rng = np.random.default_rng(seed)
    q = np.geomspace(0.008, 2.0, 120)
    T = MSASTransform(thickness, wavelength, norm, method="fftlog")
    k = T.weights(q)[0]
    out = []
    for rho, name in zip((0.0, 6.36) if d2o is None else d2o, ("air", "D2O") if d2o is None else map(str, d2o)):
        A = 0.1 * phi * (1 - phi) * (rho - rho_solid) ** 2
        I = T.multiple(q, A * _db(k, size), A * _db(q, size))
        s = np.hypot(noise * I, 1e-4)
        out.append(Curve(q, I + rng.normal(0, s) * (noise > 0), s, float(rho), name, 0.0))
    return out, Options(wavelength=wavelength, thickness=thickness, ms_correct=True, ms_norm=norm, rho_solid=rho_solid)


def simulated_coarse_pores(phi=0.30, rho_solid=3.47, size=400.0, wavelength=0.5, thickness=0.02, multiple=True,
                           norm="transmission", noise=0.02, seed=0):
    """(curves, options) of a solid with coarse pores (``size``: correlation length [nm]) in air and D2O. SANS starts at
    q = 0.02 1/nm and misses the largest part of the invariant; every curve has SESANS data (thinner sample)."""
    from ..morph.sesans import dab_sesans
    from ..core.hankel import MSASTransform

    rng = np.random.default_rng(seed)
    q = np.geomspace(0.004, 1.0, 100)
    delta = np.geomspace(30.0, 8000.0, 45)
    T = MSASTransform(thickness, wavelength, norm, method="fftlog")      # keeps the range of I(q) of such large pores
    k = T.weights(q)[0]
    out = []
    for rho, name in ((0.0, "air"), (6.36, "D2O")):
        A = 0.1 * phi * (1 - phi) * (rho - rho_solid) ** 2
        I = T.multiple(q, A * _db(k, size), A * _db(q, size)) if multiple else A * _db(q, size)
        s = np.hypot(noise * I, 1e-4)
        G = dab_sesans(delta, size, A)
        dG = np.full(delta.size, 0.01 * A * 2 * size)
        out.append(Curve(q, I + rng.normal(0, s) * (noise > 0), s, rho, name, 0.0,
                         sesans=Sesans(delta, G + rng.normal(0, dG) * (noise > 0), dG, name + " SESANS",
                                       wavelength=wavelength, thickness=0.2 * thickness)))
    return out, Options(wavelength=wavelength, thickness=thickness, ms_correct=multiple, ms_norm=norm, rho_solid=rho_solid)


def simulated_time_of_flight(phi=0.30, rho_solid=3.47, size=100.0, wavelengths=(0.25, 1.0), settings=(500.0, 2000.0, 8000.0),
                             acceptance=(4.8e-3, 6.3e-3), thickness=0.03, points=40, noise=0.003, seed=0):
    """(curves, options): pores of the correlation length ``size`` in air and D2O; SESANS on a time-of-flight instrument, where the
    spin-echo length grows as the square of the wavelength up to one of the ``settings`` [nm], with a detector of limited size
    (``acceptance``: largest angles [rad] along and across the spin-echo length)."""
    from ..core import ms2d

    curves, options = simulated_coarse_pores(phi, rho_solid, size)
    rng = np.random.default_rng(seed)
    lam = np.linspace(*wavelengths, points)
    k = ms2d.log_grid(1e-5, 1.0)
    for c in curves:
        I = 0.1 * phi * (1 - phi) * (c.rho - rho_solid) ** 2 * _db(k, size)[:, None]
        parts = []
        for top in settings:
            d = top * (lam / lam[-1]) ** 2
            P = ms2d.sesans_polarisation(k, I, d, 0.0, lam, thickness, acceptance)
            P = np.maximum(P + rng.normal(0, noise, P.size), 1e-3)
            f = lam**2 * thickness
            parts.append(Sesans(d, np.log(P) / f, noise / P / f, f"{c.name}, up to {top:g} nm", wavelength=lam, thickness=thickness,
                                acceptance=acceptance))
        c.sesans = Sesans.join(parts)
    return curves, options


def simulated_cylinder(phi=0.30, rho_solid=3.47, size=400.0, wavelength=0.25, noise=0.003, seed=0):
    """(curves, options): :func:`simulated_coarse_pores` with SESANS curves measured on a cylinder of 1 mm diameter in air, across
    its axis, and reduced as if it were a flat plate of 1 mm. The options contain the shape."""
    from dataclasses import replace

    from ..core.sample_shape import SampleShape
    from ..morph.sesans import dab_sesans

    curves, options = simulated_coarse_pores(phi, rho_solid, size)
    shape = SampleShape("cylinder", (1.0, 20.0), width=1.0, height=5.0)
    rng = np.random.default_rng(seed)
    for c in curves:
        s = c.sesans
        G = dab_sesans(s.delta, size, 0.1 * phi * (1 - phi) * (c.rho - rho_solid) ** 2)
        P = replace(shape, sld=(1 - phi) * rho_solid + phi * c.rho).polarisation(s.delta, G, wavelength)
        P = np.maximum(P + rng.normal(0, noise, P.size), 1e-3)
        k = wavelength**2 * 0.1
        c.sesans = Sesans(s.delta, np.log(P) / k, noise / P / k, s.name, wavelength=wavelength, thickness=0.1)
    options.shape = shape.to_dict()
    return curves, options


def simulated_texture(phi_open=0.30, phi_closed=0.05, rho_solid=3.47, stretch_open=3.0, stretch_closed=1.0,
                      size_open=6.0, size_closed=2.5, axis=30.0, d2o=(0, 0.25, 0.5, 0.75, 1.0), pixels=128, noise=0.03,
                      background=0.05, seed=0):
    """(curves, options) of two-dimensional patterns: open and closed pores whose correlations are stretched along the
    symmetry axis by ``stretch_open`` and ``stretch_closed`` (< 1: flattened)."""
    from ..morph.anisotropic import Data2D, axis_coordinates

    rng = np.random.default_rng(seed)
    x = np.linspace(-2.2, 2.2, pixels)
    y = np.linspace(-0.22, 0.22, pixels)                       # two detector distances
    parts = [np.meshgrid(v, v) for v in (x, y)]
    qx, qy = (np.concatenate([p[i].ravel() for p in parts]) for i in (0, 1))
    r = np.hypot(qx, qy)
    far = np.arange(r.size) >= pixels**2
    keep = np.where(far, (r > 0.012) & (r < 0.22), (r > 0.18) & (r < 2.2))
    qx, qy = qx[keep], qy[keep]
    qp, qs = axis_coordinates(qx, qy, axis)
    f = lambda a, s: s * _db(np.sqrt((s * qp) ** 2 + qs**2), a)  # noqa: E731
    c = phi_closed / (1 - phi_open)
    So, Sc = phi_open * (1 - phi_open) * f(size_open, stretch_open), (1 - phi_open) * c * (1 - c) * f(size_closed, stretch_closed)
    out = []
    for v in d2o:
        rho = float(d2o_sld(v))
        I = 0.1 * ((rho - (1 - c) * rho_solid) ** 2 * So + rho_solid**2 * Sc) + background
        s = noise * I
        p = Data2D(qx, qy, I + rng.normal(0, s), s, f"{100 * v:.0f} % D2O", None, None, "nm")
        out.append(Curve.from_pattern(p, rho))
    return out, Options(texture="fibre" if stretch_open > 1 else "layer", rho_solid=rho_solid)


def simulated_texture_sesans(phi=0.30, rho_solid=3.47, stretch=3.0, size=60.0, axis=30.0, wavelength=0.6, tau=1.0,
                             angles=(0, 30, 60, 90), norm="transmission", multiple=True, pixels=128, noise=0.02,
                             background=0.05, seed=0):
    """(curves, options): pattern of oriented open pores filled with D2O, with ``tau`` scattering events per neutron, and
    SESANS curves with the spin-echo length at ``angles`` [deg] to the symmetry axis. The pores are too large for the pattern."""
    from ..core.ms2d import at, log_grid, multiple_pattern, psi_grid
    from ..morph.anisotropic import Data2D

    rng = np.random.default_rng(seed)
    rho, t0 = float(d2o_sld(1.0)), np.radians(axis)
    A = 0.1 * (rho - rho_solid) ** 2 * phi * (1 - phi)
    thickness = tau / (wavelength**2 * 2 * A * size)
    k = log_grid(0.012, 2.2)
    p = psi_grid(64)[None, :] - t0
    y = A * stretch * _db(k[:, None] * np.sqrt((stretch * np.cos(p)) ** 2 + np.sin(p) ** 2), size)
    if multiple:
        y = multiple_pattern(k, y, wavelength, thickness, norm)[0]
    parts = [np.meshgrid(v, v) for v in (np.linspace(-2.2, 2.2, pixels), np.linspace(-0.22, 0.22, pixels))]
    qx, qy = (np.concatenate([g[i].ravel() for g in parts]) for i in (0, 1))
    r = np.hypot(qx, qy)
    far = np.arange(r.size) >= pixels**2
    keep = np.where(far, (r > 0.012) & (r < 0.22), (r > 0.18) & (r < 2.2))
    qx, qy, r = qx[keep], qy[keep], r[keep]
    I = at(k, y, r, np.arctan2(qy, qx)) + background
    s = noise * np.abs(I)
    c = Curve.from_pattern(Data2D(qx, qy, I + rng.normal(0, s), s, "D2O", None, None, "nm"), rho)
    d = np.geomspace(size / 8, 30 * size, 30)
    sets = []
    for a in angles:
        x = d / size * np.sqrt((np.cos(np.radians(a)) / stretch) ** 2 + np.sin(np.radians(a)) ** 2)
        G = -2 * A * size * (1 - x * k1(x))
        e = np.full(d.size, 0.005 * 2 * A * size)
        sets.append(Sesans(d, G + rng.normal(0, e), e, f"SESANS at {a:g} deg", angle=axis + a, wavelength=wavelength,
                           thickness=float(thickness)))
    c.sesans = SesansSet(sets)
    return [c], Options(model="single", rho_solid=rho_solid, wavelength=wavelength, thickness=float(thickness),
                        ms_correct=multiple, ms_norm=norm)
