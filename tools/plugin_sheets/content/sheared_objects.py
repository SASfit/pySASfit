"""Sheets of the plugin sheared_objects (core-shell cylinders and spheroids with an orientation distribution, 26
functions incl. the Schulz-Zimm versions) and of the azimuthal plugin (I(ψ) at fixed q: 28 functions).
Ports: pysasfit.studio.ports.sheared and pysasfit.studio.ports.aniso."""

import numpy as np

from ..model import Plot, Ref
from .common import curves, mk

HP80 = Ref("Hayter, J. B. & Penfold, J. (1984). Use of viscous shear alignment to study anisotropic micellar "
           "structure by small-angle neutron scattering. J. Phys. Chem. 88, 4589–4593.", doi="10.1021/j150664a028")
MAIER59 = Ref("Maier, W. & Saupe, A. (1959). Eine einfache molekular-statistische Theorie der nematischen "
              "kristallinflüssigen Phase. Teil I. Z. Naturforsch. A 14, 882–889.")
ONSAGER49 = Ref("Onsager, L. (1949). The effects of shape on the interaction of colloidal particles. Ann. N. Y. "
                "Acad. Sci. 51, 627–659.", doi="10.1111/j.1749-6632.1949.tb27296.x")
KOHL_SHEAR = Ref("Förster, S., Konrad, M. & Lindner, P. (2005). Shear thinning and orientational ordering of wormlike "
                 "micelles. Phys. Rev. Lett. 94, 017803.", doi="10.1103/PhysRevLett.94.017803")
KRATKY33 = Ref("Kratky, O. (1933). Zum Deformationsmechanismus der Faser, I. Kolloid-Z. 64, 213–222.")
LN79 = Ref("Leadbetter, A. J. & Norris, E. K. (1979). Distribution functions in three liquid crystals from X-ray "
           "diffraction measurements. Mol. Phys. 38, 669–686.", doi="10.1080/00268977900101961")
BURGER10 = Ref("Burger, C., Hsiao, B. S. & Chu, B. (2010). Preferred orientation in polymer fiber scattering. "
               "Polym. Rev. 50, 91–111.", doi="10.1080/15583720903503460")

SHEETS = []

_KINDS = [("maier_saupe", "Maier–Saupe"), ("gauss", "Gauss"), ("boltzmann", "Boltzmann"), ("onsager", "Onsager"),
          ("heavyside", "Heaviside"), ("hayterpenfold", "Hayter–Penfold"), ("legendre", "Legendre")]

_ODF = r"""
**Orientation distributions.** The particle axis $\hat{\mathbf u}(\theta,\varphi)$ has the distribution $p$ with
$\int p\,\mathrm d\Omega = 1$; the axially symmetric ones depend on θ (the angle to the director) through
$t = \min(\theta, \pi-\theta)$ and κ = p[8]:

| suffix | $p(\theta)$ (unnormalised) |
|---|---|
| `maier_saupe` | $\exp(\kappa\cos^2\theta)$; κ < 0 favours the plane perpendicular to the director |
| `gauss` | κ > 0: $\exp(-(\kappa t)^2)$; κ < 0: $\exp(-(\lvert\kappa\rvert(\pi/2-t))^2)$ |
| `boltzmann` | $\exp(-\kappa t)$ |
| `onsager` | κ > 0: $\cosh(\kappa\cos\theta)$; κ < 0: $\cosh(\kappa\sin\theta)$ |
| `heavyside` | κ > 0: 1 for $t < 1/\kappa$ (cone); κ < 0: 1 for $\lvert\theta-\pi/2\rvert < 1/\lvert\kappa\rvert$ (band); $\lvert\kappa\rvert < 0.1$ uniform |
| `legendre` | $\frac{1}{4\pi}\big[1 + \sum_{l=2,4,6}(2l+1)\,S_l\,P_l(\cos\theta)\big]$, $S_2, S_4, S_6$ = p[8], p[9], p[10] (absolute values) |
| `hayterpenfold` | $\frac{(1-\cos2\varphi_0)(1+\sin^2\theta\cos2\varphi_0)^{3/2}}{4\pi\,(1-\sin^2\theta\cos2\varphi_0\cos2(\varphi-\varphi_0))^2}$, $2\varphi_0 = \arctan(8/\kappa)$ |

The axially symmetric distributions are normalised numerically. For them the director lies in the detector plane
along ψ = 0 ($q_x$ in the maps), $\cos\gamma = \cos\psi\cos\theta + \sin\psi\sin\theta\cos\varphi$, so aligned rods
give a streak along ψ = 90°. Hayter–Penfold describes rods in a Couette flow seen along the velocity gradient, with
$\cos\gamma = \cos\psi\sin\theta\cos\varphi + \sin\psi\cos\theta$; the rods are tilted by $\varphi_0$ from the flow
direction ψ = 0 in the plane of flow and vorticity, and $\varphi_0 \to 0$ for large κ.
"""

_SIZE = r"""
**Size distribution.** A scale factor ν multiplies all lengths. In the plain versions ν has a log-normal distribution
of width σ and median 1 (24-point Gauss–Hermite quadrature in ln ν); σ = 0 is monodisperse. The `_schulz_` versions
use a Schulz–Zimm distribution of mean 1 and relative standard deviation σ (< 1) instead; they exist only in
pySASstudio.
"""

_SH_HIST = ["2026-11-17: the C plugin was corrected (integer abs() of θ in five distributions, a quarter of the sphere "
            "without the factor 4, an extra factor 2 in the cylinder amplitude, the missing half of Hayter–Penfold, "
            "uninitialised pointers, wrong Heaviside limits for |κ| > 2/π); older SASfit builds give different "
            "results."]
_SH_NOTES = ["For σ > 0 the C code integrates ν up to the 99.9 % point of the ν⁶-weighted log-normal; the port agrees "
             "to ≈ 1e-5 then (≈ 1e-13 for σ = 0).",
             "ff_sheared_cylinders__legendre_ is not exported by the C plugin (it did not compile); it exists in the "
             "port.",
             "The port evaluates the orientation average by a Legendre expansion of p and of |A|², which makes 2D maps "
             "fast."]

_SHP = {0: ("R: core radius (spheroid: equatorial core semi-axis R_eq)", "nm", "[0, ∞)"),
        1: ("t: shell thickness", "nm", "[0, ∞)"),
        2: ("L: cylinder length (spheroid: polar core semi-axis R_pol, along the axis)", "nm", "[0, ∞)"),
        3: ("η_core: scattering length density of the core", "nm⁻²", "ℝ"),
        4: ("η_shell: scattering length density of the shell", "nm⁻²", "ℝ"),
        5: ("η_solv: scattering length density of the solvent", "nm⁻²", "ℝ"),
        6: ("ψ: direction of q on the detector", "deg", "ℝ"),
        7: ("σ: width of the size distribution (0: monodisperse)", "–", "[0, ∞)"),
        8: ("κ: width parameter of the orientation distribution (Legendre: S₂)", "–", "ℝ"),
        9: ("unused (Legendre: S₄)", "–", ""),
        10: ("unused (Legendre: S₆)", "–", "")}


def _odf_plot(fig, spec, p):
    from pysasfit.studio.ports import sheared

    from .. import figures

    ax = fig.add_subplot(111)
    th = np.linspace(0.0, 0.5 * np.pi, 400)
    for k, (kind, label) in enumerate(_KINDS[:5]):
        pv = np.zeros(11)
        pv[8] = 3.0
        y = sheared._shape(kind, th, pv) / sheared.orientation_norm(kind, pv)
        ax.plot(np.degrees(th), y, color=figures.INK if k == 0 else figures.SERIES[(k - 1) % 3],
                lw=1.5 if k == 0 else 1.2, ls="-" if k < 4 else "--", label=label)
    ax.set_xlabel(r"$\theta$ [deg]")
    ax.set_ylabel(r"$p(\theta)$")
    ax.legend(fontsize=8, title="κ = 3", title_fontsize=8)


def _shvariants(shape, title):
    base = f"ff_sheared_{shape}s__"
    v = {}
    kinds = _KINDS if shape == "cylinder" else _KINDS[:6]
    for kind, lab in kinds:
        if kind != "maier_saupe":
            v[base + kind + "_"] = f"{title}, {lab} orientation distribution"
        v[base + kind + "__schulz_"] = f"{title}, {lab} orientation distribution, Schulz–Zimm sizes"
    return v


_MAPS = [("κ = 2", {8: 2.0}), ("κ = 10", {8: 10.0})]

SHEETS.append(mk(
    "ff_sheared_cylinders__maier_saupe_", "Sheared core-shell cylinders",
    "Core-shell cylinders partly aligned by shear or a field: the form factor averaged over an orientation "
    "distribution of the cylinder axes (Maier–Saupe, Gauss, Boltzmann, Onsager, Heaviside, Legendre or "
    "Hayter–Penfold) and over a size distribution, as a 2D detector pattern.",
    _SHP,
    r"""
$$
I(q,\psi) = \Big\langle \int_{S^2} p(\hat{\mathbf u})\,\big|A(q,\gamma)\big|^2\,\mathrm d\Omega \Big\rangle_\nu
$$

with γ the angle between $\mathbf q$ and the cylinder axis and

$$
A = (\eta_c-\eta_s)\,\pi R^2L\,\Lambda_1(qR\sin\gamma)\,j_0\big(\tfrac{qL}{2}\cos\gamma\big)
 + (\eta_s-\eta_{\rm solv})\,\pi(R+t)^2L\,\Lambda_1(q(R+t)\sin\gamma)\,j_0\big(\tfrac{qL}{2}\cos\gamma\big),
$$

$\Lambda_1(x) = 2J_1(x)/x$, $j_0(x) = \sin x/x$. Core and shell have the same length (no end caps), so
$I(0) = (\Delta\eta V)^2$ with the shell-weighted contrast.
""" + _ODF + _SIZE,
    Plot(kind="2d", qmax=0.3, maps=_MAPS),
    variants=_shvariants("cylinder", "Sheared core-shell cylinders"),
    notes=_SH_NOTES, history=_SH_HIST, refs=[MAIER59, ONSAGER49, HP80, KOHL_SHEAR],
    kw=["form factor", "anisotropic", "shear", "orientation distribution", "cylinder"],
    extra_plots=[("odf", "Normalised orientation distributions p(θ) for κ = 3.", _odf_plot, (5.2, 3.2))],
    see=["ff_sheared_spheroids__maier_saupe_", "ff_azimuthal_sheared_cylinders_maier_saupe", "ff_cylinder_opo"]))

SHEETS.append(mk(
    "ff_sheared_spheroids__maier_saupe_", "Sheared core-shell spheroids",
    "Core-shell spheroids partly aligned by shear or a field: the form factor averaged over an orientation "
    "distribution of the symmetry axes and over a size distribution, as a 2D detector pattern.",
    _SHP,
    r"""
$$
I(q,\psi) = \Big\langle \int_{S^2} p(\hat{\mathbf u})\,\big|A(q,\gamma)\big|^2\,\mathrm d\Omega \Big\rangle_\nu,\qquad
A = (\eta_c-\eta_s)\,V_c\,\Phi(x_c) + (\eta_s-\eta_{\rm solv})\,V_t\,\Phi(x_t),
$$

$\Phi(x) = 3(\sin x - x\cos x)/x^3$, $x_c = q\sqrt{R_{\rm pol}^2\cos^2\gamma + R_{\rm eq}^2\sin^2\gamma}$, and the same
with $R_{\rm pol}+t$, $R_{\rm eq}+t$ for the outer surface ($V_c = \frac{4\pi}{3}R_{\rm eq}^2R_{\rm pol}$). γ is the
angle between $\mathbf q$ and the symmetry axis. The Schulz–Zimm versions average analytically over the size.
""" + _ODF.replace(r"| `legendre` | $\frac{1}{4\pi}\big[1 + \sum_{l=2,4,6}(2l+1)\,S_l\,P_l(\cos\theta)\big]$, $S_2, S_4, S_6$ = p[8], p[9], p[10] (absolute values) |" + "\n", "") + _SIZE,
    Plot(kind="2d", qmax=0.3, maps=_MAPS),
    variants=_shvariants("spheroid", "Sheared core-shell spheroids"),
    notes=_SH_NOTES[:1] + _SH_NOTES[2:], history=_SH_HIST, refs=[MAIER59, ONSAGER49, HP80],
    kw=["form factor", "anisotropic", "shear", "orientation distribution", "spheroid"],
    see=["ff_sheared_cylinders__maier_saupe_", "ff_azimuthal_sheared_spheroid_maier_saupe"]))

# ------------------------------------------------------------------------------------- azimuthal: sheared at fixed q
_azv = {}
for _shape, _t in (("cylinders", "cylinders"), ("spheroid", "spheroids")):
    for _k, _lab in _KINDS[:6]:
        n = f"ff_azimuthal_sheared_{_shape}_{_k}"
        if n != "ff_azimuthal_sheared_cylinders_maier_saupe":
            _azv[n] = f"Azimuthal intensity of sheared {_t}, {_lab}"
_AZP = dict(_SHP)
_AZP[6] = ("Q: fixed modulus of the scattering vector", "nm⁻¹", "(0, ∞)")
SHEETS.append(mk(
    "ff_azimuthal_sheared_cylinders_maier_saupe", "Azimuthal intensity I(ψ) of sheared cylinders and spheroids",
    "The intensity of the sheared core-shell cylinders or spheroids along a ring of fixed Q as a function of the "
    "detector angle ψ, for fitting azimuthal profiles (e.g. extracted from a 2D pattern in a q band).",
    _AZP,
    r"""
$I(\psi) = I_{\rm sheared}(Q, \psi)$ of {ref}`ff_sheared_cylinders__maier_saupe_` (shape `cylinders`) or
{ref}`ff_sheared_spheroids__maier_saupe_` (shape `spheroid`) with the same orientation distribution (suffix), at
the fixed modulus Q = p[6]. The abscissa is ψ in degrees.
""",
    Plot(kind="xy", q=(0.0, 360.0), vary=(8, [0.5, 10.0]), xlabel=r"$\psi$ [deg]", ylabel=r"$I(Q,\psi)$",
         semilogy=True),
    variants=_azv, history=_SH_HIST, refs=[MAIER59, HP80],
    kw=["form factor", "azimuthal", "shear", "orientation distribution"],
    see=["ff_sheared_cylinders__maier_saupe_", "ff_maiersaupe__deg_"]))

# ------------------------------------------------------------------------------------- azimuthal: simple functions
_U = r"""
**deg / rad.** Each function exists with the angle in degrees (`_deg`) and in radians (`_rad`); the offset δ (Δ) is
in the same unit as the abscissa.
"""
SHEETS.append(mk(
    "ff_maiersaupe__deg_", "Azimuthal profiles: Maier–Saupe, A + B sin² + C sin⁴, affine, elliptical",
    "Empirical and simple model functions for azimuthal intensity profiles I(ψ) of oriented samples: a Maier–Saupe "
    "peak, a polynomial in sin²(ψ − Δ), the affine-shrinkage profile and the elliptically averaged power law.",
    {0: ("I₀: isotropic background", "–", "ℝ"),
     1: ("A: amplitude of the oriented part", "–", "ℝ"),
     2: ("κ: Maier–Saupe orientation parameter", "–", "ℝ"),
     3: ("δ: direction of the maximum", "deg", "ℝ")},
    r"""
**Maier–Saupe** (`ff_maiersaupe__deg_`, `_rad_`):

$$
I(\psi) = I_0 + A\,\frac{\exp\big(\kappa\cos^2(\psi-\delta)\big)}{e^{\kappa/2}\,I_0(\kappa/2)},
$$

normalised so that the oriented part has the mean A over ψ ($I_0(\cdot)$ the modified Bessel function).

**Polynomial** (`ff_a_bsin2_csin4__deg_`, parameters A, B, C, Δ): $I = A + B\sin^2(\psi-\Delta) + C\sin^4(\psi-\Delta)$,
the general form of the ψ dependence of polarised SANS of magnetic samples (nuclear, interference and magnetic terms).

**Affine shrinkage** (`ff_affine_shrinkage_deg`, parameters I₀, A, λ, δ): the projected orientation of rods in a
network deformed affinely by the stretch ratio λ,

$$
I = I_0 + A\,\frac{\pi}{2}\,\frac{k(d)}{\int_0^{\pi/2}k\,\mathrm dd},\qquad
k(d) = \frac{\lambda^2}{(\cos^2d + \lambda^2\sin^2d)^{3/2}},
$$

with $d$ = ψ − δ folded into [0, π/2] (λ = 0 is refused).

**Elliptically averaged** (`ff_elliptically_averaged_deg_`, parameters A, B, C, N, Δ): a power law $q^{-N}$ of an
affinely deformed sample on a ring, $I = \big[(\cos(\psi-\Delta)/A)^2 + (\sin(\psi-\Delta)/B)^2\big]^{-N/2} + C$.
""" + _U,
    Plot(kind="xy", q=(0.0, 360.0), vary=(2, [0.5, 10.0]), xlabel=r"$\psi$ [deg]", ylabel=r"$I(\psi)$"),
    variants={"ff_maiersaupe__rad_": "Maier–Saupe azimuthal profile (rad)",
              "ff_a_bsin2_csin4__deg_": "Azimuthal profile A + B sin² + C sin⁴ (deg)",
              "ff_a_bsin2_csin4__rad_": "Azimuthal profile A + B sin² + C sin⁴ (rad)",
              "ff_affine_shrinkage_deg": "Affine-shrinkage azimuthal profile (deg)",
              "ff_affine_shrinkage_rad": "Affine-shrinkage azimuthal profile (rad)",
              "ff_elliptically_averaged_deg_": "Elliptically averaged power law (deg)",
              "ff_elliptically_averaged_rad_": "Elliptically averaged power law (rad)"},
    history=["2026-11-25: affine_shrinkage_rad converted ψ as if in degrees; elliptically_averaged_rad raised the "
             "root to −N/2 instead of −N; maiersaupe_rad was not normalised like "
             "the deg version (C fixed)."],
    refs=[MAIER59], kw=["azimuthal", "orientation", "empirical"],
    extra_plots=[("others", "The other profiles with their default parameters (deg versions).",
                  curves([("ff_a_bsin2_csin4__deg_", "A + B sin² + C sin⁴", None),
                          ("ff_affine_shrinkage_deg", "affine shrinkage", None),
                          ("ff_elliptically_averaged_deg_", "elliptically averaged", None)],
                         np.linspace(0.0, 360.0, 721), r"$\psi$ [deg]", r"$I(\psi)$", scale="lin"), (5.2, 3.0))],
    see=["ff_longstructures__kratky_ms_deg_", "ff_azimuthal_sheared_cylinders_maier_saupe"]))

_lsv = {}
for _k, _kl in (("kratky", "Kratky"), ("ln", "Leadbetter–Norris")):
    for _o, _ol in (("ms", "Maier–Saupe"), ("onsager", "Onsager")):
        for _u in ("deg", "rad"):
            n = f"ff_longstructures__{_k}_{_o}_{_u}_"
            if n != "ff_longstructures__kratky_ms_deg_":
                _lsv[n] = f"Azimuthal profile of long structures, {_kl} kernel, {_ol} ODF ({_u})"
SHEETS.append(mk(
    "ff_longstructures__kratky_ms_deg_", "Azimuthal profiles of oriented long structures (Kratky, Leadbetter–Norris)",
    "Azimuthal intensity of the equatorial streak of oriented fibrils or rods: the orientation distribution "
    "(Maier–Saupe or Onsager) projected on the detector with the Kratky or the Leadbetter–Norris kernel.",
    {0: ("I₀: isotropic background", "–", "ℝ"),
     1: ("A: amplitude (the oriented part has the mean A over ψ)", "–", "ℝ"),
     2: ("κ: width parameter of the orientation distribution", "–", "ℝ"),
     3: ("Δ: offset of the director from the vertical", "deg", "ℝ")},
    r"""
For long objects the scattering is concentrated in the plane perpendicular to the object axis. The azimuthal
intensity of the equatorial reflection is a projection of the orientation distribution $f(\theta)$:

$$
\text{Kratky:}\quad I(\psi) \propto \int_{\psi}^{\pi/2} \frac{f(\theta)\,\sin\theta}{\sqrt{\sin^2\theta - \sin^2\psi}}\,\mathrm d\theta,
\qquad
\text{Leadbetter–Norris:}\quad I(\psi) \propto \int_{\psi}^{\pi/2} \frac{f(\theta)\,\sin\theta\,\sec^2\psi}{\sqrt{\tan^2\theta - \tan^2\psi}}\,\mathrm d\theta,
$$

with ψ measured from the director (ψ − 90° − Δ folded into [0, 90°]). The ODF is
$f = \exp(\kappa\cos^2\theta)$ (Maier–Saupe, `_ms_`) or $\cosh(\kappa\cos\theta)$ (κ > 0), $\cosh(\kappa\sin\theta)$
(κ < 0) (Onsager). The result is $I = I_0 + A\,I_{\rm kernel}/\langle I_{\rm kernel}\rangle_\psi$. For the Kratky
kernel with the Maier–Saupe ODF the integral is analytic,
$I \propto e^{\kappa\cos^2\psi/2}\,I_0(\kappa\cos^2\psi/2)$ (used by the deg version).
""" + _U,
    Plot(kind="xy", q=(0.0, 360.0), vary=(2, [0.5, 10.0]), xlabel=r"$\psi$ [deg]", ylabel=r"$I(\psi)$"),
    variants=_lsv,
    notes=["The port substitutes u = tan θ to remove the inverse square-root end-point singularity and reduces the "
           "normalisation to a single integral."],
    history=["2026-11-25: OnsagerODF used the integer abs on a double (θ truncated to 0 or 1 rad) (C fixed)."],
    refs=[KRATKY33, LN79, BURGER10, MAIER59, ONSAGER49], kw=["azimuthal", "orientation", "fibre"],
    extra_plots=[("kernels", "Kernel and ODF combinations for κ = 5 (deg versions).",
                  curves([(f"ff_longstructures__{k}_{o}_deg_", lab, lambda p: [0.0, 1.0, 5.0, 0.0])
                          for k, o, lab in (("kratky", "ms", "Kratky, Maier–Saupe"), ("kratky", "onsager", "Kratky, Onsager"),
                                            ("ln", "ms", "Leadbetter–Norris, Maier–Saupe"),
                                            ("ln", "onsager", "Leadbetter–Norris, Onsager"))],
                         np.linspace(0.0, 360.0, 361), r"$\psi$ [deg]", r"$I(\psi)$", scale="lin"), (5.2, 3.0))],
    see=["ff_maiersaupe__deg_"]))
