"""SASstudio Python plugin: hayter_pynn

Plugin type (form factor 'ff', structure factor 'sq', size distribution 'sd'): sq
Author name: pySASfit
Plugin tags: ferrofluid, dipolar, anisotropic, aligned, MSA, 2D

Structure factor of a MAGNETICALLY SATURATED ferrofluid: hard spheres with a central point dipole, all moments
parallel to the field (J. B. Hayter and R. Pynn, Phys. Rev. Lett. 49, 1103 (1982), mean spherical approximation,
hard-sphere case). S depends on the angle between q and the field: chains along the field give a sharper and higher
first peak for q || H than for q perpendicular to H.

Parameters
    R        hard-sphere radius (nm); sigma = 2 R is the diameter
    eta      hard-sphere volume fraction (0 < eta < 0.5)
    mu2      reduced dipole moment mu*^2 = mu^2 / (kT sigma^3) (0 = Percus-Yevick hard spheres); no solution for
             strong coupling at low eta (an error is reported; the MSA is unreliable for mu2 well above ~5)
    psi      direction of q on the detector, degrees from +q_x: set by the 2D map panel (leave it at 0 in 1D)
    psi_H    direction of the field on the detector (degrees from +q_x); S uses cos(phi) = cos(psi - psi_H)
    cos_phi  used instead of psi when 'use_cos_phi' is not 0: fixed cos of the angle between q and H (1D curves:
             1 = q parallel to H, 0 = perpendicular); the field is along the detector plane in the 2D map

Only fully aligned moments in a field are covered (thermal fluctuations of the moment direction neglected, see
the paper: beta mu H >> 1); the isotropic (zero-field) dipolar fluid has no angle dependence in this theory's
S(q) beyond the hard-sphere one. The decoupling approximation with the form factor is meaningful for spheres only.

Copy this file to ~/.pysasfit/studio_plugins (or a folder in PYSASFIT_STUDIO_PLUGINS) and use sq_hayter_pynn (menu: Python plugins | ferrofluid).
"""

import math

import numpy as np

from pysasfit.studio.hayter_pynn import hayter_pynn_sq

LABEL = "Ferrofluid, saturated (Hayter-Pynn MSA)"
GROUP = "menu:Python plugins/ferrofluid"

PARAMETERS = [
    ("R", "hard-sphere radius (nm)", 5.0, (0.0, math.inf)),
    ("eta", "volume fraction", 0.2, (0.0, 0.5)),
    ("mu2", "reduced dipole moment mu^2/(kT sigma^3)", 2.0, (0.0, math.inf)),
    ("psi", "direction of q on the detector (deg), set by the 2D map", 0.0, (-math.inf, math.inf)),
    ("psi_H", "direction of the field on the detector (deg)", 0.0, (-math.inf, math.inf)),
    ("use_cos_phi", "1: use cos_phi instead of psi - psi_H", 0.0, (0.0, 1.0)),
    ("cos_phi", "cos of the angle between q and H (if use_cos_phi)", 1.0, (-1.0, 1.0)),
]


def scattering_intensity_hayter_pynn(q, p):
    R, eta, mu2, psi, psi_H, use_cos, cphi = (float(p[i]) for i in range(7))
    if R <= 0:
        raise ValueError(f"R({R}) <= 0")
    c = cphi if use_cos else math.cos(math.radians(psi - psi_H))
    return hayter_pynn_sq(np.atleast_1d(q), 2.0 * R, eta, mu2, c)


scattering_intensity_hayter_pynn.vectorized = True
