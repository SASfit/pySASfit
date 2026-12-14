"""Common core of the lattice factors of ordered particle systems, shared by pySCAtter (:mod:`.engine`) and the
pySASstudio ports of SASfit's plugin *ordered_particle_systems* (:mod:`pysasfit.studio.ports.lattice`).

Conventions: those of SASfit and of Förster et al., J. Phys. Chem. B 109, 1347 (2005) (eqs. 23-28); pySCAtter
adopted them on 2026-12-13 (see ``docs/scatter/theory.md``, section "Conventions of the lattice factor").

* Radial peaks ``L(x)``, ``x = |q| - g_hkl``, normalised to unit area, width ``delta``:

  - Gaussian ``2/(pi delta) exp(-4 x^2/(pi delta^2))`` (standard deviation ``sqrt(pi/8) delta``);
  - Lorentzian ``2/(pi delta) / (1 + 4 x^2/delta^2)`` (``delta`` = FWHM);
  - Pearson VII ``(1 + (B x/delta)^2)^-nu / delta``, ``B = B(nu - 1/2, 1/2)`` (``delta`` = integral breadth;
    nu = 1: Lorentzian of FWHM ``2 delta/pi``, nu -> inf: Gaussian); the modified Lorentzians of CrystalScatter
    are nu = 2 and nu = 3/2;
  - pseudo-Voigt ``eta L_Lorentz + (1 - eta) L_Gauss`` with the same ``delta``.

* Azimuthal peaks of oriented lattices, ``x = |q| psi``, ``psi`` = angle between q and g_hkl, width ``dpsi``:
  Gaussian ``exp(-4 x^2/(pi dpsi^2))``, Lorentzian ``1/(1 + 4 x^2/dpsi^2)``, Pearson VII
  ``(1 + (B x/dpsi)^2)^-nu``, pseudo-Voigt (both parts normalised separately), each normalised on the sphere of
  radius g:  ``L_psi = f / (2 pi g^2 K)``,  ``K = int_0^pi f(psi; g) sin psi dpsi``.

  **K is evaluated in closed form** (SASfit's ``K()``, derived with Maple, in place of the numerical normalisation
  of Förster et al. 2011 / CrystalScatter):

  - Gaussian, ``f = exp(-a psi^2)``:  ``K = F(y)/sqrt(a) + sqrt(pi)/(2 sqrt(a)) exp(-pi^2 a) Im w(y + i pi sqrt(a))``,
    ``y = 1/(2 sqrt(a))``, F = Dawson's integral, w = Faddeeva function (no cancellation for any a);
  - power law ``f = (1 + a psi^2)^-b`` (Lorentzian b = 1, Pearson VII b = nu): Taylor series of sin psi with the
    exact moments ``int_0^pi psi^(2n+1) (1 + a psi^2)^-b dpsi`` (Gauss hypergeometric function, or the incomplete
    beta function for large a; b = 1: recursion).  Relative accuracy <= 4e-13 for 1e-10 <= a <= 1e10,
    1 <= b <= 100 (checked against mpmath quadrature in ``tests/scatter/test_ops_core.py``).

* Debye-Waller factor (static disorder of the first kind) ``G = exp(-(sigma_a abar q)^2)`` with the relative
  root-mean-square displacement ``sigma_a`` and the nearest-neighbour distance ``abar`` (Förster 2005, eq. 25,
  Table 3); the lattice factor becomes ``Z0 G + 1 - G``.

* Lattice factors:

  - powder (isotropic): ``Z0 = (2 pi/q)^(d-1) c_L/(n V_d Omega_d) sum_hkl |F_hkl|^2 L(q - g_hkl)`` (eq. 23),
    Omega_3 = 4 pi, Omega_2 = 2 pi, Omega_1 = 2 (sum over +-h; SASfit: Omega_1 = 1 with h > 0); c_L = 2 pi
    normalises the average of Z0 over q to 1 (SASfit keeps c_L as a parameter);
  - oriented: ``Z0 = (2 pi)^3/(n V_d) sum_hkl |F_hkl|^2 L_q(q - g_hkl) L_psi(q psi_hkl)``.
"""

from __future__ import annotations

import functools
import math

import numpy as np
from scipy import special

#: shapes of this module
SHAPES = ("gaussian", "lorentzian", "pearson", "voigt")

#: solid angle Omega_d of the powder average in d dimensions (sum over all hkl != 0)
OMEGA = {1: 2.0, 2: 2.0 * math.pi, 3: 4.0 * math.pi}

#: nearest-neighbour distance abar / a (Förster 2005, Table 3; SASfit init_osp).  Lattices that are not in that
#: table: diamond (Fd3m) a sqrt3/4, the bicontinuous cubic phases as in CrystalScatter, centred rectangular
#: min(a, b) (SASfit), orthorhombic min(a, b, c)
ABAR = {"sc": 1.0, "bcc": math.sqrt(3.0) / 2, "bct": math.sqrt(3.0) / 2, "fcc": math.sqrt(2.0) / 2, "hcp": 1.0,
        "hex": 1.0, "hexcyl": 1.0, "sq": 1.0, "squarecyl": 1.0, "lam": 1.0, "lamellae": 1.0,
        "fd3m": math.sqrt(3.0) / 4, "gyroid": math.sqrt(3.0) / 2, "ia3d": math.sqrt(3.0) / 2,
        "plumbers": math.sqrt(3.0) / 2, "im3m": math.sqrt(3.0) / 2, "obdd": 1.0, "pn3m": 1.0}  # fmt: skip


def nearest_neighbour(kind, a, b=None, c=None):
    """abar of the lattice ``kind`` with the cell a (, b, c)."""
    kind = kind.lower()
    if kind in ("crec", "centered_rect"):
        return min(a, b if b else a)
    if kind == "orthorhombic":
        return min(v for v in (a, b, c) if v) if (b or c) else a
    return ABAR[kind] * a


# ================================================================================================== radial peaks
def pearson_b(nu):
    """B(nu - 1/2, 1/2) of the Pearson VII shape (nu > 1/2)."""
    return special.beta(nu - 0.5, 0.5)


def radial_peak(shape, x, delta, nu=None, eta=None):
    """Unit-area peak L(x) of width ``delta`` (see the module docstring); ``delta`` may be an array."""
    x = np.asarray(x, float)
    if shape == "gaussian":
        return 2.0 / (np.pi * delta) * np.exp(-4.0 * x * x / (np.pi * delta * delta))
    if shape == "lorentzian":
        return 2.0 / (np.pi * delta) / (1.0 + 4.0 * x * x / (delta * delta))
    if shape == "pearson":
        return (1.0 + (pearson_b(nu) * x / delta) ** 2) ** (-nu) / delta
    if shape == "voigt":
        return eta * radial_peak("lorentzian", x, delta) + (1.0 - eta) * radial_peak("gaussian", x, delta)
    raise ValueError(f"unknown peak shape {shape!r}")


# ============================================================================== azimuthal peaks and their norm K
def k_gauss(a):
    """K(a) = int_0^pi exp(-a psi^2) sin psi dpsi (closed form, a > 0; a = 0: 2)."""
    a = float(a)
    if a <= 0.0:
        return 2.0
    r = math.sqrt(a)
    y = 0.5 / r
    t2 = 0.0
    if math.pi * math.pi * a < 745.0:
        t2 = 0.5 * math.sqrt(math.pi) / r * math.exp(-math.pi * math.pi * a) * special.wofz(y + 1j * math.pi * r).imag
    return float(special.dawsn(y) / r + t2)


def _moment(n, a, b):
    """int_0^pi psi^(2n+1) (1 + a psi^2)^-b dpsi."""
    z = a * math.pi * math.pi
    q = b - n - 1.0
    if q > 0.5 and z > 1.0:
        return 0.5 * a ** -(n + 1) * special.betainc(n + 1, q, z / (1.0 + z)) * special.beta(n + 1, q)
    return math.pi ** (2 * n + 2) / (2 * n + 2) * special.hyp2f1(b, n + 1, n + 2, -z)


def k_power(a, b):
    """K(a, b) = int_0^pi (1 + a psi^2)^-b sin psi dpsi (b > 0; a = 0: 2)."""
    a, b = float(a), float(b)
    if a <= 0.0:
        return 2.0
    s = 0.0
    if b == 1.0 and a > 1.0:      # Lorentzian: I_n = pi^(2n)/(2n a) - I_(n-1)/a, stable for a > 1
        mom = math.log1p(a * math.pi * math.pi) / (2.0 * a)
        s = mom
        for n in range(1, 40):
            mom = math.pi ** (2 * n) / (2 * n * a) - mom / a
            t = (-1) ** n * mom / math.factorial(2 * n + 1)
            s += t
            if abs(t) < 1e-17 * abs(s):
                break
        return s
    for n in range(40):
        t = (-1) ** n * _moment(n, a, b) / math.factorial(2 * n + 1)
        s += t
        if n > 2 and abs(t) < 1e-17 * abs(s):
            break
    return s


def azimuthal_arg(shape, g, dpsi, nu=None):
    """Argument a of K for the reflection |g_hkl| = g (Gaussian: 4 g^2/(pi dpsi^2); Lorentzian: 4 g^2/dpsi^2;
    Pearson VII: (B g/dpsi)^2)."""
    if shape == "gaussian":
        return 4.0 * (g / dpsi) ** 2 / math.pi
    if shape == "lorentzian":
        return 4.0 * (g / dpsi) ** 2
    if shape == "pearson":
        return (pearson_b(nu) * g / dpsi) ** 2
    raise ValueError(shape)


@functools.lru_cache(maxsize=65536)
def azimuthal_norm(shape, g, dpsi, nu=None, eta=None):
    """2 pi g^2 K: the integral of the azimuthal profile over the sphere of radius g (dpsi = inf: 4 pi g^2)."""
    if not math.isfinite(dpsi):
        return 4.0 * math.pi * g * g
    if shape == "voigt":
        raise ValueError("voigt: normalise the two parts separately (azimuthal_peak)")
    a = azimuthal_arg(shape, g, dpsi, nu)
    K = k_gauss(a) if shape == "gaussian" else k_power(a, 1.0 if shape == "lorentzian" else nu)
    return 2.0 * math.pi * g * g * K


def azimuthal_profile(shape, x, dpsi, nu=None):
    """Unnormalised azimuthal profile f(x = |q| psi) (1 at psi = 0)."""
    x = np.asarray(x, float)
    if shape == "gaussian":
        return np.exp(-4.0 * x * x / (np.pi * dpsi * dpsi))
    if shape == "lorentzian":
        return 1.0 / (1.0 + 4.0 * x * x / (dpsi * dpsi))
    if shape == "pearson":
        return (1.0 + (pearson_b(nu) * x / dpsi) ** 2) ** (-nu)
    raise ValueError(shape)


def azimuthal_peak(shape, x, g, dpsi, nu=None, eta=None):
    """Azimuthal peak L_psi(x = |q| psi) of the reflection g, normalised on the sphere of radius g."""
    if not math.isfinite(dpsi):
        return np.full(np.shape(x), 1.0 / (4.0 * math.pi * g * g))
    if shape == "voigt":
        return (eta * azimuthal_peak("lorentzian", x, g, dpsi)
                + (1.0 - eta) * azimuthal_peak("gaussian", x, g, dpsi))  # fmt: skip
    return azimuthal_profile(shape, x, dpsi, nu) / azimuthal_norm(shape, float(g), float(dpsi), nu)


# =========================================================================================== disorder and sums
def debye_waller(q, sigma_a, abar):
    """G(q) = exp(-(sigma_a abar q)^2) (Förster 2005, eq. 25)."""
    return np.exp(-((sigma_a * abar * np.asarray(q, float)) ** 2))


def powder_prefactor(q, dim, n, vd, c_l=2.0 * math.pi, omega=None):
    """(2 pi/q)^(d-1) c_L/(n V_d Omega_d) of the powder lattice factor (eq. 23)."""
    q = np.asarray(q, float)
    om = OMEGA[dim] if omega is None else omega
    return (2.0 * math.pi / q) ** (dim - 1) * c_l / (n * vd * om)


def oriented_prefactor(n, vd):
    """(2 pi)^3/(n V_d) of the oriented lattice factor."""
    return (2.0 * math.pi) ** 3 / (n * vd)
