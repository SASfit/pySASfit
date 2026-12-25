"""Lattice structure factor S(q) for pySASstudio, computed by the engine of pySCAtter (:mod:`pysasfit.scatter.engine`,
Foerster et al.): the same lattices, peak shapes and CrystalScatter peak form as the SASfit plugins, so that the two
can be compared. The names of the lattices and peak shapes are those of pySCAtter (:data:`LATTICE_NAMES`,
:data:`PEAK_NAMES`).

S(q) = 1 + (Z(q) - 1) G(q)  with the lattice factor Z (average 1 over reciprocal space) and the Debye-Waller factor
G(q) = exp(-(sigma_DW abar q)^2) with the relative root-mean-square displacement sigma_DW of the particles from
their lattice points, in units of the nearest-neighbour distance abar (SASfit / Foerster et al. 2005, the
convention of pySCAtter since 2026-12-13; before 2026-12-24 this module documented exp(-sigma_DW^2 q^2 / 3) with
sigma_DW in nm, while the engine already read it as relative: sigma_rel = sigma_nm / (sqrt(3) abar)): the
decoupling form I = <P> [1 + beta (Z - 1) G] of pySCAtter, with beta supplied by
the studio ("decoupling approximation").

Orientation (:data:`ORIENTATIONS`):

* ``isotropic (powder)``                         Debye-Scherrer rings, S(|q|);
* ``oriented: zone axis along the beam``         one domain, [uvw] along the beam turned by ``psi_zone`` about it,
                                                 azimuthal domain size ``D_psi`` (arcs), as pySCAtter 'orientation'
                                                 other than isotropic; S(q_y, q_z) of the detector;
* ``fibre texture (rotation about the field axis)``  [uvw] along the field axis (direction ``psi_H`` on the detector),
                                                 domains rotated at random about it: chains along a field, packed
                                                 hexagonally or tetragonally around each other. The Gaussian peak is
                                                 averaged exactly, other shapes numerically (``npsi`` rotations); the
                                                 peak form is that of the Crystal class, not the CrystalScatter form.
* ``fiber pattern (rotation about the beam)``  pySCAtter's 'fiber pattern' (Ordis 13): the lattice (as in pySCAtter, unrotated)
  averaged about the beam; no dependence on psi, so it is a pure S(q).

Flat-Ewald-sphere (small-angle) geometry as in pySCAtter: beam along x, detector plane (y, z); q = |q| (cos psi,
sin psi) with ``psi`` the direction of q on the detector (set by the 2D map panel). Lengths in nm, q in 1/nm, angles
in degrees.

Lamellae (code ``Lamellae``): the layer normal is the cell axis a, the repeat distance is a. Zone axis [001] puts the
normal in the detector plane; in the fibre texture [100] puts the normal along the field axis and [001] perpendicular
to it. The powder average of the layers gives Bragg orders at q = 2 pi n / a of equal weight (Z = 0 in between before
the Debye-Waller factor and peak broadening): the powder factor is (2 pi/q)^(d-1) of Foerster et al. 2005 (eq. 23)
with d = 1, as in SASfit and pySCAtter since 2026-12-13; the 1/q^2 Lorentz factor of a lamellar powder belongs to
the form factor of the layers.
"""

from __future__ import annotations

from collections import OrderedDict

import numpy as np

__all__ = ["LATTICE_NAMES", "PEAK_NAMES", "ORIENTATIONS", "BROADENING", "lattice_sq", "make_params"]


def _tables():
    from pysasfit.scatter import params as sp

    lat = [(i, n) for i, n in enumerate(sp.LTYPES) if sp.LTYPE_KIND.get(i) is not None and "GISAXS" not in n]
    return lat, list(sp.PEAKS)


_LAT, PEAK_NAMES = _tables()
#: lattices of pySCAtter (names as in its GUI, in its order; 'None', 'CP-Layers', 'LDQ12' and the GISAXS variants left out)
LATTICE_NAMES = [n for _i, n in _LAT]
#: pySCAtter peak shapes (names as in its GUI)
ORIENTATIONS = ["isotropic (powder)", "oriented: zone axis along the beam",
                "fibre texture (rotation about the field axis)",
                "fiber pattern (rotation about the beam)"]
BROADENING = ["Debye-Scherrer: delta = 4/D", "paracrystal: delta = 4/D + sigma_DW^2 abar q^2"]

_CACHE = OrderedDict()


def make_params(lattice=5, a=30.0, b=30.0, c=30.0, alpha=90.0, beta=90.0, gamma=90.0, D=400.0, peak_shape=1,
                peak_par=0.0, broadening=0, sigma_DW=0.05, hkl_max=3, orientation=0, u=0.0, v=0.0, w=1.0,
                psi_zone=0.0, D_psi=180.0):
    """The pySCAtter parameter dict (:func:`pysasfit.scatter.params.defaults`) for these plugin parameters."""
    from pysasfit.scatter import params as sp

    if not 0 <= int(lattice) < len(_LAT):
        raise ValueError(f"lattice must be 0..{len(_LAT) - 1}")
    if not 0 <= int(peak_shape) < len(PEAK_NAMES):
        raise ValueError(f"peak_shape must be 0..{len(PEAK_NAMES) - 1}")
    if a <= 0 or D <= 0:
        raise ValueError("a and D must be > 0")
    p = sp.defaults()
    p.update(LType=_LAT[int(lattice)][0], uca=a, ucb=b, ucc=c, ucalpha=alpha, ucbeta=beta, ucgamma=gamma,
             EditDomainSize=D, ComboBoxPeak=int(peak_shape), EditPeakPar=peak_par,
             RadButDebyeScherrer=int(broadening) == 0, RadioButtonPara=int(broadening) == 1,
             EditDebyeWaller=sigma_DW, HKLmax=int(hkl_max), Ordis={0: 7, 3: 13}.get(int(orientation), 6),
             ucn1=u, ucn2=v, ucn3=w, ucpsi=psi_zone, EditAzi=D_psi, I0=1.0, Base=0.0)
    return p


def _key(p, extra=()):
    return tuple(sorted((k, v) for k, v in p.items() if not callable(v))) + tuple(extra)


def _crystal(p, mode, psi_H=0.0):
    """(unrotated crystal, rotated crystal for ``mode``); cached (small LRU)."""
    from pysasfit.scatter import engine
    from pysasfit.scatter.lattices import Crystal, zone_axis_rotation

    key = _key(p, (mode, round(float(psi_H), 9)))
    hit = _CACHE.get(key)
    if hit is not None:
        _CACHE.move_to_end(key)
        return hit
    c = engine.make_lattice(p)
    if c is None:
        raise ValueError("this lattice is not calculated")
    cc = c
    if mode == 1:
        cc = engine._oriented_lattice(p, c)
    elif mode == 2:
        ax = (0.0, np.cos(np.radians(psi_H)), np.sin(np.radians(psi_H)))
        R = zone_axis_rotation(c.M, (p["ucn1"], p["ucn2"], p["ucn3"]), to=ax)
        cc = Crystal(kind=c.kind, a=c.cellpar[0], b=c.cellpar[1], c=c.cellpar[2], alpha=c.cellpar[3],
                     beta=c.cellpar[4], gamma=c.cellpar[5], Rot=R, width=c.width, peak=c.peak_shape, m=c.m,
                     eta=c.eta, nu=c.nu, dw=c.dw, hmax=c.hmax, para=c.para, powder_mode=c.powder_mode)
        cc._fibre_axis = ax
    _CACHE[key] = (c, cc)
    while len(_CACHE) > 8:
        _CACHE.popitem(last=False)
    return c, cc


def _fibre_gaussian(cr, q, dpsi):
    """Exact rotation average about the fibre axis of the Gaussian 3D peaks (no sampling of the rotation angle):

        <exp(-|q - R G|^2 / 2 s^2)>_R = exp(-[(q_par - G_par)^2 + (q_perp - G_perp)^2] / 2 s^2) i0e(q_perp G_perp / s^2)

    with the components parallel / perpendicular to the axis. q is in the detector plane, the axis too:
    q_par = q cos(dpsi), q_perp = q |sin(dpsi)|, dpsi = angle between q and the axis."""
    from scipy.special import i0e

    ax = np.asarray(cr._fibre_axis, float)
    G = cr.G                                           # lab frame, [uvw] along the axis
    Gpar = ax @ G
    Gperp = np.sqrt(np.maximum((G * G).sum(0) - Gpar**2, 0.0))
    qpar = q * np.cos(dpsi)
    qperp = np.abs(q * np.sin(dpsi))
    s = cr._width0 + (cr.para * q * q if cr.para else 0.0)
    s = np.broadcast_to(np.asarray(s, float), q.shape)[:, None]
    qp, qq = qpar[:, None], qperp[:, None]
    e = np.exp(-0.5 * ((qp - Gpar[None, :]) ** 2 + (qq - Gperp[None, :]) ** 2) / s**2) * i0e(qq * Gperp[None, :] / s**2)
    out = (e * cr.weights[None, :] / (2 * np.pi * s**2) ** 1.5).sum(1)
    return (2 * np.pi) ** 3 / cr.v0 * out


def lattice_sq(q, lattice=5, a=30.0, b=30.0, c=30.0, alpha=90.0, beta=90.0, gamma=90.0, D=400.0, peak_shape=1,
               peak_par=0.0, broadening=0, sigma_DW=0.05, hkl_max=3, orientation=0, u=0.0, v=0.0, w=1.0,
               psi_zone=0.0, D_psi=180.0, psi_H=0.0, psi=0.0, npsi=90):
    """S(q) = 1 + (Z - 1) G of the lattice; see the module docstring. ``lattice``, ``peak_shape``, ``broadening`` and
    ``orientation`` are indices into :data:`LATTICE_NAMES`, :data:`PEAK_NAMES`, :data:`BROADENING`, :data:`ORIENTATIONS`."""
    from pysasfit.scatter import engine

    q = np.atleast_1d(np.asarray(q, float))
    mode = int(orientation)
    if mode not in (0, 1, 2, 3):
        raise ValueError("orientation must be 0, 1, 2 or 3")
    p = make_params(lattice, a, b, c, alpha, beta, gamma, D, peak_shape, peak_par, broadening, sigma_DW, hkl_max,
                    mode, u, v, w, psi_zone, D_psi)
    cr0, cc = _crystal(p, 0 if mode == 3 else mode, psi_H)
    zero = np.zeros_like(q)
    if mode == 0:                                       # powder: as pySCAtter with Ordis 'isotropic'
        if engine._uses_cpp_lattice(p):
            Z = engine.cpp_lattice_factor(p, cc, q, zero, zero)
        else:
            Z = cc.Z_powder(q)
    elif mode == 3:                                     # pySCAtter 'fiber pattern': uniform rotation about the beam
        Z = cc.Z_fiber(q, zero, zero, npsi=240)         # (pySCAtter frame: beam = z); independent of psi
    else:
        ps = np.radians(psi)
        qy, qz = q * np.cos(ps), q * np.sin(ps)
        if mode == 1:                                   # one oriented domain, as pySCAtter with Ordis != isotropic
            if engine._uses_cpp_lattice(p):
                Z = engine.cpp_lattice_factor(p, cc, zero, qy, qz)
            else:
                Z = cc.Z(zero, qy, qz)
        else:                                           # fibre texture about the field axis
            if cc.dim == 3 and cc.peak_shape == "gaussian":
                Z = _fibre_gaussian(cc, q, np.radians(psi - psi_H))
            else:
                Z = cc.Z_fiber(zero, qy, qz, axis=cc._fibre_axis, npsi=int(npsi))
    return 1.0 + (Z - 1.0) * engine.debye_waller(p, q)
