"""SASstudio Python plugin: lattice

Plugin type (form factor 'ff', structure factor 'sq', size distribution 'sd'): sq
Author name: pySASfit
Plugin tags: lattice, crystal, powder, oriented, fibre, ferrofluid, paracrystal, pySCAtter, 2D

Lattice structure factor S(q) = 1 + (Z(q) - 1) G(q) computed by the engine of pySCAtter (Foerster et al.): the same
lattices, peak shapes and CrystalScatter peak form as the SASfit plugins, so that the two can be compared. The
lattice, peak shape, peak width model and orientation are chosen by name in the model explorer; the names are those of
pySCAtter. Z is the lattice factor (average 1 over reciprocal space), G = exp(-(sigma_DW abar q)^2) the Debye-Waller
factor (sigma_DW relative to the nearest-neighbour distance abar, SASfit convention); with the decoupling
approximation of the studio this is pySCAtter's I = <P>[1 + beta (Z - 1) G].

Orientation: isotropic (powder) | oriented (zone axis [uvw] along the beam, turned by psi_zone about it, arcs of the
azimuthal domain size D_psi) | fibre texture about the field axis ([uvw] along the field axis, direction psi_H on the
detector; chains along a field packed hexagonally or tetragonally). 'psi' is the direction of q on the detector and
is set by the 2D map panel (leave it at 0 in 1D curves).

Parameters: a, b, c (nm) and alpha, beta, gamma (degrees) of the cell (only those that the lattice uses, as in
pySCAtter); D domain size (nm), peak width delta = 4/D; peak_par the peak parameter of Pseudo-Voigt (eta in %),
Pearson VII (exponent) and Gamma; sigma_DW relative Debye-Waller displacement (units of abar, typically 0.02 - 0.1);
hkl_max highest Miller index.

See pysasfit.studio.lattice_sq for the details. Copy this file to ~/.pysasfit/studio_plugins (or a folder in
PYSASFIT_STUDIO_PLUGINS); it appears in the structure-factor menu under Python plugins | scatter.
"""

import math

from pysasfit.studio.lattice_sq import BROADENING, LATTICE_NAMES, ORIENTATIONS, PEAK_NAMES, lattice_sq

LABEL = "Lattice (pySCAtter)"
GROUP = "menu:Python plugins/scatter"

_INF = math.inf
PARAMETERS = [
    ("lattice", "lattice (names of pySCAtter)", LATTICE_NAMES.index("FCC (Fm3m)"), (0, len(LATTICE_NAMES) - 1),
     LATTICE_NAMES),
    ("a", "unit cell dimension a (nm); lamellae: repeat distance", 30.0, (0.01, 1000.0)),
    ("b", "unit cell dimension b (nm)", 30.0, (0.01, 1000.0)),
    ("c", "unit cell dimension c (nm)", 30.0, (0.01, 1000.0)),
    ("alpha", "unit cell angle alpha (deg)", 90.0, (0.0, 360.0)),
    ("beta", "unit cell angle beta (deg)", 90.0, (0.0, 360.0)),
    ("gamma", "unit cell angle gamma (deg)", 90.0, (0.0, 360.0)),
    ("D", "domain size D (nm): peak width delta = 4/D", 400.0, (0.0, _INF)),
    ("peak_shape", "peak shape (names of pySCAtter)", 1, (0, len(PEAK_NAMES) - 1), PEAK_NAMES),
    ("peak_par", "peak parameter: Pseudo-Voigt eta in %, Pearson VII exponent, Gamma nu", 0.0, (0.0, _INF)),
    ("broadening", "peak width model", 0, (0, len(BROADENING) - 1), BROADENING),
    ("sigma_DW", "Debye-Waller sigma_DW, relative to the nearest-neighbour distance; also the paracrystal distortion",
     0.05, (0.0, 1.0)),
    ("hkl_max", "highest Miller index |h|, |k|, |l|", 3, (1, 12)),
    ("orientation", "orientation of the lattice", 0, (0, len(ORIENTATIONS) - 1), ORIENTATIONS),
    ("u", "zone axis / fibre axis [uvw]: u", 0.0, (-_INF, _INF)),
    ("v", "zone axis / fibre axis [uvw]: v", 0.0, (-_INF, _INF)),
    ("w", "zone axis / fibre axis [uvw]: w", 1.0, (-_INF, _INF)),
    ("psi_zone", "oriented: rotation of the lattice about the zone axis (deg)", 0.0, (-_INF, _INF)),
    ("D_psi", "oriented: azimuthal domain size (nm), arcs of the reflections", 180.0, (0.0, _INF)),
    ("psi_H", "fibre texture: direction of the field axis on the detector (deg)", 0.0, (-_INF, _INF)),
    ("psi", "direction of q on the detector (deg), set by the 2D map", 0.0, (-_INF, _INF)),
    ("npsi", "fibre texture: rotations for peak shapes other than Gaussian", 90, (4, 2000)),
]


def scattering_intensity_lattice(q, p):
    v = [float(x) for x in p[: len(PARAMETERS)]]
    return lattice_sq(q, v[0], *v[1:7], D=v[7], peak_shape=v[8], peak_par=v[9], broadening=v[10], sigma_DW=v[11],
                      hkl_max=v[12], orientation=v[13], u=v[14], v=v[15], w=v[16], psi_zone=v[17], D_psi=v[18],
                      psi_H=v[19], psi=v[20], npsi=v[21])


scattering_intensity_lattice.vectorized = True


def _f3_view(vector, context=None):
    """F3 over the entry (or on the picker button): 3D view of the lattice in the instrument frame."""
    from pysasfit.studio import lattice_view

    names = [p[0] for p in PARAMETERS]
    lattice_view.preview_vector(vector if vector is not None else [p[2] for p in PARAMETERS], names, context=context)


try:
    from pysasfit.studio import previews as _previews

    _previews.register("sq_lattice", _f3_view)
except Exception:  # noqa: BLE001 -- an older studio without the F3 hook: the plugin works without the picture
    pass
