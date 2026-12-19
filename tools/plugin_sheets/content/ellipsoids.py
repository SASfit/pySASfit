"""Sheets of the ellipsoidal form factors: plugins triax_ellip_shell (12), ellipsoidal_shell (11), spheroid_sz (2),
vifor (akaganeite) and the structure factors of baba_ahmed (3).
Ports: pysasfit.studio.ports.triax_ellip_shell, ellipsoidal_shell, opo, aniso and sqliquid."""

import numpy as np

from ..model import Plot, Ref
from .common import PEDERSEN, curves, mk

BABA05 = Ref("Baba-Ahmed et al.: the plugin is named after this work; the SASfit header gives no reference. The "
             "direct correlation function is the Percus–Yevick hard-sphere term plus the Yukawa tail of the MSA.")
HP81 = Ref("Hayter, J. B. & Penfold, J. (1981). An analytic structure factor for macroion solutions. Mol. Phys. 42, "
           "109–118.", doi="10.1080/00268978100100091")
FEIGIN87 = Ref("Feigin, L. A. & Svergun, D. I. (1987). Structure Analysis by Small-Angle X-Ray and Neutron "
               "Scattering. New York: Plenum.")

SHEETS = []
_LN = r"""
**Size distribution.** A scale factor ν with a log-normal distribution (median 1, width σ; σ = 0 monodisperse)
multiplies the lengths listed in the table; Gauss–Legendre in ln ν on $[-8\sigma, 6\sigma^2 + 8\sigma]$.
"""

SHEETS.append(mk(
    "ff_triax_ellip_shell", "Core-shell triaxial ellipsoid",
    "Randomly oriented triaxial ellipsoid (core semi-axes a, b, c) with a shell of constant thickness t, optionally "
    "with a log-normal distribution of a scale factor applied to the shell and/or some of the axes.",
    {0: ("a: core semi-axis", "nm", "[0, ∞)"), 1: ("b: core semi-axis", "nm", "[0, ∞)"),
     2: ("c: core semi-axis", "nm", "[0, ∞)"), 3: ("t: shell thickness", "nm", "[0, ∞)"),
     4: ("σ: width of the log-normal of the scale factor ν", "–", "[0, ∞)"),
     5: ("η_c: scattering length density of the core", "nm⁻²", "ℝ"),
     6: ("η_sh: scattering length density of the shell", "nm⁻²", "ℝ"),
     7: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
$$
F(q;\varphi,\mu) = (\eta_c-\eta_{sh})V_c\Phi(qr_c) + (\eta_{sh}-\eta_{sol})V_t\Phi(qr_t),\qquad \Phi(x) = \frac{3(\sin x - x\cos x)}{x^3},
$$

$r_c^2 = (a^2\cos^2\varphi + b^2\sin^2\varphi)(1-\mu^2) + c^2\mu^2$, $r_t$ the same with $a+t, b+t, c+t$,
$V_c = \frac{4\pi}{3}abc$, $V_t = \frac{4\pi}{3}(a+t)(b+t)(c+t)$ and
$P(q) = \frac{2}{\pi}\int_0^{\pi/2}\mathrm d\varphi\int_0^1\mathrm d\mu\,\langle F^2\rangle_\nu$.

| function | lengths scaled by ν |
|---|---|
| `ff_triax_ellip_shell`, `ff_triax_ellip_shell_t` | t |
| `_1` / `_1t` | a / a, t |
| `_2` / `_2t` | a, b / a, b, t |
| `_3` / `_3t` | a, b, c / a, b, c, t |
""" + _LN,
    Plot(kind="ff", q=(1e-2, 5.0), vary=(3, [0.0, 3.0])),
    variants={"ff_triax_ellip_shell_t": "Core-shell triaxial ellipsoid, t distributed",
              "ff_triax_ellip_shell_1": "Core-shell triaxial ellipsoid, a distributed",
              "ff_triax_ellip_shell_1t": "Core-shell triaxial ellipsoid, a and t distributed",
              "ff_triax_ellip_shell_2": "Core-shell triaxial ellipsoid, a and b distributed",
              "ff_triax_ellip_shell_2t": "Core-shell triaxial ellipsoid, a, b and t distributed",
              "ff_triax_ellip_shell_3": "Core-shell triaxial ellipsoid, a, b and c distributed",
              "ff_triax_ellip_shell_3t": "Core-shell triaxial ellipsoid, all lengths distributed"},
    history=["2026-11-24: triax_ellip_shell read a third cubature coordinate for σ = 0 and integrated ν without the "
             "log-normal weight; the volume functions used the ν of the last cubature point; _t_v had the formula "
             "of _1 (C fixed)."],
    refs=[PEDERSEN, FEIGIN87], kw=["form factor", "ellipsoid", "triaxial", "core-shell"],
    see=["ff_ellipsoidal_shell_0", "ff_triax_ellip_shell_syl", "ff_carved_triax_ellip_shell"]))

SHEETS.append(mk(
    "ff_triax_ellip_shell_syl", "Swollen triaxial core-shell ellipsoid (macroscopic cross section)",
    "Triaxial core-shell ellipsoid whose shell is a swollen polymer layer of known polymer volume, returned as a "
    "macroscopic cross section for a given volume fraction; the _sq_baba_ahmed versions multiply it with the "
    "charged-sphere structure factor of Baba-Ahmed.",
    {0: ("a: smallest core semi-axis", "nm", "[0, ∞)"), 1: ("Δb: b = a + Δb", "nm", "[0, ∞)"),
     2: ("Δc: c = b + Δc", "nm", "[0, ∞)"), 3: ("t: shell thickness", "nm", "[0, ∞)"),
     4: ("η_c: scattering length density of the core", "nm⁻²", "ℝ"),
     5: ("η_sh,dry: scattering length density of the dry shell polymer", "nm⁻²", "ℝ"),
     6: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ"),
     7: ("φ: volume fraction of the particles (core + dry polymer)", "–", "[0, 1)"),
     8: ("v_pol/ap: polymer volume per core volume", "–", "[0, ∞)")},
    r"""
With $b = a + \Delta b$, $c = b + \Delta c$, the shell holds the polymer volume $vV_c$, so its solvent fraction is
$w = 1 - vV_c/(V_t - V_c)$ and $\eta_{sh} = (1-w)\eta_{sh,dry} + w\eta_{sol}$. The result is the macroscopic cross
section $I(q) = n\,P(q)$ with $n = \varphi/((1+v)V_c)$ and $P$ of {ref}`ff_triax_ellip_shell` (monodisperse).

**With structure factor** (`ff_triax_ellip_shell_sq_baba_ahmed_1/2`, extra parameters α, z_p, ε_r, m_B, z_B, T):
$I = n P(q)\,S(q)$ with {ref}`sq_baba_ahmed_1` (`syl` version) for
$r_{\rm ref} = c\alpha$, $\eta_{\rm ref} = \varphi r_{\rm ref}^3/(abc)$ (variant 1, as in C) or
$r_{\rm ref} = \alpha(abc)^{1/3}$, $\eta_{\rm ref} = \varphi\alpha^3$ (variant 2).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(8, [0.0, 1.0])),
    variants={"ff_triax_ellip_shell_sq_baba_ahmed_1": "Swollen triaxial ellipsoid × Baba-Ahmed S(q), variant 1",
              "ff_triax_ellip_shell_sq_baba_ahmed_2": "Swollen triaxial ellipsoid × Baba-Ahmed S(q), variant 2"},
    notes=["Variant 1 scales by α twice: r_ref = cα is passed to sq_baba_ahmed_syl, which multiplies it by α again "
           "(r_eff = cα², η_eff = φ c³α⁶/(abc)); listed as an open decision in sasfit_bugs.md."],
    refs=[BABA05], kw=["form factor", "ellipsoid", "triaxial", "swollen shell", "macroscopic"],
    see=["ff_triax_ellip_shell", "sq_baba_ahmed_1"]))

SHEETS.append(mk(
    "ff_carved_triax_ellip_shell", "Carved triaxial ellipsoidal shell (belt)",
    "Shell of a triaxial ellipsoid between the relative radii r₀ and 1, cut to a belt around the equator "
    "(|latitude| ≤ α), randomly oriented; for band- or ring-like particles.",
    {0: ("a: semi-axis", "nm", "(0, ∞)"), 1: ("b: semi-axis", "nm", "(0, ∞)"), 2: ("c: semi-axis (polar)", "nm", "(0, ∞)"),
     3: ("r₀: inner relative radius of the shell (0 ≤ r₀ < 1)", "–", "[0, 1)"),
     4: ("α: half opening of the belt (latitude)", "rad", "[0, π/2]"), 5: ("unused", "–", ""),
     6: ("η_sh: scattering length density of the shell", "nm⁻²", "ℝ"),
     7: ("η_sol: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
In the unit-sphere frame of the ellipsoid ($x/a, y/b, z/c$) the object is $r_0 \le r \le 1$,
$|\pi/2 - \vartheta| \le \alpha$. For the transformed scattering vector $q'$ (direction cosine $\mu$ with the polar
axis) the amplitude is the multipole sum

$$
F = (\eta_{sh}-\eta_{sol})\,abc\;2\pi\sum_{l\ \rm even}(-1)^{l/2}(2l+1)P_l(\mu)\,B_l(\alpha)\int_{r_0}^1 r^2j_l(q'r)\,\mathrm dr,
$$

$B_l$ the belt integrals of $P_l$ over $|\cos\vartheta| \le \sin\alpha$; $I = \langle F^2\rangle$ over the orientations
(octant, Gauss–Legendre). α = π/2 is the full ellipsoidal shell.
""",
    Plot(kind="ff", q=(1e-2, 1.0), vary=(4, [0.3, 1.5707963]), npts=80),
    history=["2026-12-11: the C function (work in progress) was completed."],
    refs=[], kw=["form factor", "ellipsoid", "shell", "belt"], see=["ff_triax_ellip_shell"]))

SHEETS.append(mk(
    "ff_ellipsoidal_shell_0", "Core-shell spheroid with solvent in core and shell",
    "Randomly oriented core-shell spheroid (polar radius R_p, equatorial radius R_e, shell thickness t) whose core "
    "and shell may contain solvent, with optional log-normal distributions of the radii and/or the shell.",
    {0: ("R_polar: polar core radius", "nm", "[0, ∞)"), 1: ("R_equatorial: equatorial core radius", "nm", "[0, ∞)"),
     2: ("unused", "–", ""), 3: ("t: shell thickness", "nm", "[0, ∞)"),
     4: ("σ: width of the log-normal of ν (unused for _0)", "–", "[0, ∞)"),
     5: ("η_core", "nm⁻²", "ℝ"), 6: ("η_shell", "nm⁻²", "ℝ"), 7: ("η_solv", "nm⁻²", "ℝ"),
     8: ("x_core: solvent fraction in the core", "–", "[0, 1]"),
     9: ("x_shell: solvent fraction in the shell", "–", "[0, 1]")},
    r"""
With $\eta' = \eta(1-x) + \eta_{\rm solv}x$, $A = R_p$, $B = R_e$:

$$
F(q,\mu) = (\eta_c'-\eta_{sh}')V_c\Phi(qr_c) + (\eta_{sh}'-\eta_{\rm solv})V_t\Phi(qr_t),
$$

$r_c = \sqrt{A^2\mu^2 + B^2(1-\mu^2)}$, $r_t = \sqrt{(A+t)^2\mu^2 + (B+t)^2(1-\mu^2)}$,
$V_c = \frac{4\pi}{3}AB^2$, $V_t = \frac{4\pi}{3}(A+t)(B+t)^2$, $P = \int_0^1\langle F^2\rangle_\nu\,\mathrm d\mu$.

| function | scaled by ν |
|---|---|
| `_0` | – |
| `_0t` | t |
| `_rp` / `_rp_t` | R_p / R_p, t |
| `_re` / `_re_t` | R_e / R_e, t |
| `_2` / `_2t` | R_p, R_e / R_p, R_e, t |
""" + _LN,
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [2.0, 10.0])),
    variants={"ff_ellipsoidal_shell_0t": "Core-shell spheroid, t distributed",
              "ff_ellipsoidal_shell_rp": "Core-shell spheroid, R_p distributed",
              "ff_ellipsoidal_shell_rp_t": "Core-shell spheroid, R_p and t distributed",
              "ff_ellipsoidal_shell_re": "Core-shell spheroid, R_e distributed",
              "ff_ellipsoidal_shell_re_t": "Core-shell spheroid, R_e and t distributed",
              "ff_ellipsoidal_shell_2": "Core-shell spheroid, both radii distributed",
              "ff_ellipsoidal_shell_2t": "Core-shell spheroid, radii and t distributed"},
    history=["2026-11-24: _re and _re_t scaled the polar radius; several volume functions were wrong (re_v "
             "coefficients, 2t_v = 0, 0_v the core volume) (C fixed)."],
    refs=[PEDERSEN, FEIGIN87], kw=["form factor", "spheroid", "ellipsoid", "core-shell"],
    see=["ff_spheroid_R", "ff_triax_ellip_shell", "ff_akaganeite_ellsh"]))

SHEETS.append(mk(
    "ff_spheroid_R", "Homogeneous spheroid (by radii, volume or axis ratio)",
    "Randomly oriented homogeneous spheroid given by its two radii (spheroid_R), by its volume and equatorial "
    "radius (spheroid_V) or by the axis ratio ν = R_p/R_e and the equatorial radius (spheroid_nu).",
    {0: ("R_polar (spheroid_V: volume V; spheroid_nu: ν = R_p/R_e)", "nm", "[0, ∞)"),
     1: ("R_equatorial", "nm", "[0, ∞)"), 2: ("unused", "–", ""), 3: ("unused", "–", ""), 4: ("unused", "–", ""),
     5: ("η_core: scattering length density", "nm⁻²", "ℝ"), 6: ("unused", "–", ""),
     7: ("η_solv: scattering length density of the solvent", "nm⁻²", "ℝ")},
    r"""
$$
I(q) = \Big[(\eta_{\rm core}-\eta_{\rm solv})\frac{4\pi}{3}R_pR_e^2\Big]^2\int_0^1\Phi^2\Big(q\sqrt{R_p^2\mu^2 + R_e^2(1-\mu^2)}\Big)\mathrm d\mu,
$$

with $R_p = 3V/(4\pi R_e^2)$ (`spheroid_V`) or $R_p = \nu R_e$ (`spheroid_nu`).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(0, [2.0, 30.0])),
    variants={"ff_spheroid_V": "Homogeneous spheroid by volume", "ff_spheroid_nu": "Homogeneous spheroid by axis ratio"},
    history=["2026-11-24: spheroid_V put R_equatorial into the polar axis (I(0) was not (ΔηV)²) (C fixed)."],
    refs=[FEIGIN87], kw=["form factor", "spheroid", "ellipsoid"],
    see=["ff_ellipsoidal_shell_0", "ff_spheroid_w__sz_distr"]))

SHEETS.append(mk(
    "ff_spheroid_w__sz_distr", "Spheroid with Schulz–Zimm size distribution",
    "Randomly oriented homogeneous spheroids with a Schulz–Zimm (gamma) distribution of the equatorial radius at "
    "fixed axis ratio ν, averaged analytically; the dbl version has independent gamma distributions of both axes.",
    {0: ("ν: axis ratio R_p/R_e", "–", "(0, ∞)"), 1: ("R_equatorial: mode of the equatorial radius", "nm", "(0, ∞)"),
     2: ("unused", "–", ""), 3: ("unused", "–", ""), 4: ("k: shape parameter of the gamma distribution (> 1)", "–", "(1, ∞)"),
     5: ("η_core", "nm⁻²", "ℝ"), 6: ("unused", "–", ""), 7: ("η_solv", "nm⁻²", "ℝ")},
    r"""
With $R \sim \Gamma(k, \theta)$, $\theta = R_e/(k-1)$ (mode $R_e$) and $T(y) = \sqrt{1 + (\nu^2-1)y^2}$:

$$
I(q) = \Delta\eta^2\Big(\frac{4\pi\nu}{3}\Big)^2\int_0^1\big\langle R^6\Phi^2(qTR)\big\rangle_R\,\mathrm dy,
$$

the gamma average in closed form (a series in $q\theta$ for small arguments, where the closed form cancels).

**Double distribution** (`ff_spheroid_w_dbl_sz_distr`: R_polar, k_polar, R_equatorial, k_equatorial, Δη):
independent gamma distributions of both semi-axes (modes R, shapes k > 1),
$I = \Delta\eta^2\big\langle\int_0^1[\frac{4\pi}{3}R_e^2R_p\Phi(qr(\mu))]^2\mathrm d\mu\big\rangle$,
$r^2 = R_e^2(1-\mu^2) + R_p^2\mu^2$.
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(4, [3.0, 50.0])),
    variants={"ff_spheroid_w_dbl_sz_distr": "Spheroid with independent Schulz–Zimm distributions of both axes"},
    history=["2026-11-28: the amplitude of spheroid_w__sz_distr was fixed in C.",
             "2026-12-11: spheroid_w_dbl_sz_distr was a C draft (completed)."],
    refs=[], kw=["form factor", "spheroid", "polydisperse", "Schulz–Zimm"], see=["ff_spheroid_R"]))

SHEETS.append(mk(
    "ff_akaganeite_ellsh", "Akaganeite core-shell spheroid in H₂O/D₂O",
    "Contrast-variation model for akaganeite (β-FeOOH) nanoparticles: a core-shell spheroid whose core and shell "
    "SLDs follow from their H and D values and the D₂O content of the solvent, with exchangeable solvent fractions.",
    {0: ("R_polar: polar radius relative to r", "–", "(0, ∞)"), 1: ("R_equatorial: equatorial radius relative to r", "–", "(0, ∞)"),
     2: ("t: shell thickness", "nm", "[0, ∞)"), 3: ("r: length scale (radii = r·R)", "nm", "(0, ∞)"),
     4: ("η_core,H: core SLD in H₂O", "cm⁻²", "ℝ"), 5: ("η_core,D: core SLD in D₂O", "cm⁻²", "ℝ"),
     6: ("η_sh,H: shell SLD in H₂O", "cm⁻²", "ℝ"), 7: ("η_sh,D: shell SLD in D₂O", "cm⁻²", "ℝ"),
     8: ("D₂O: D₂O content of the solvent", "%", "[0, 100]"),
     9: ("x_c,c: core material fraction in the core", "–", "[0, ∞)"),
     10: ("x_c,sh: shell material fraction in the core", "–", "[0, ∞)"),
     11: ("x_c,solv: solvent fraction in the core", "–", "[0, 1]"),
     12: ("x_sh,solv: solvent fraction in the shell", "–", "[0, 1]")},
    r"""
$\eta_{\rm solv} = (D\,\eta_{D_2O} + (100-D)\eta_{H_2O})/100$ with $\eta_{D_2O} = 6.3884\cdot10^{10}$,
$\eta_{H_2O} = -0.56096\cdot10^{10}$ cm⁻²; $\eta_{sh}$ and $\eta_{c}$ interpolate their H and D values in the same
way, and the core SLD is the mixture $\frac{x_{cc}}{x_{cc}+x_{csh}}\eta_c + \frac{x_{csh}}{x_{cc}+x_{csh}}\eta_{sh}$.
The intensity is {ref}`ff_ellipsoidal_shell_0` (`_2` version) with $R_p = rR_{\rm polar}$, $R_e = rR_{\rm equatorial}$,
shell t, the SLDs above and the solvent fractions $x_{c,solv}$, $x_{sh,solv}$.
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(8, [0.0, 50.0])),
    notes=["The SLDs are in cm⁻² as in the C plugin; the intensity scale follows from these units."],
    refs=[], kw=["form factor", "spheroid", "contrast variation", "iron oxide"], see=["ff_ellipsoidal_shell_0"]))

SHEETS.append(mk(
    "sq_baba_ahmed_1", "Baba-Ahmed structure factor of charged spheres",
    "Structure factor of charged colloidal spheres: Percus–Yevick hard spheres plus a screened Coulomb (Yukawa) "
    "tail of the direct correlation function, in the mean-spherical spirit of Hayter–Penfold but in a simple closed "
    "form. Version 1 takes the surface potential and the Debye length, version 2 the particle charge and the salt.",
    {0: ("D_eff: effective hard-sphere diameter", "nm", "(0, ∞)"), 1: ("ψ₀,eff: surface potential", "V", "ℝ"),
     2: ("ε: permittivity of the solvent", "F/m", "(0, ∞)"), 3: ("η: volume fraction", "–", "[0, 1)"),
     4: ("κ_D: inverse Debye length", "nm⁻¹", "[0, ∞)"), 5: ("T: temperature", "K", "(0, ∞)")},
    r"""
$$
S(q) = \frac{1}{1 - nc(q)},\qquad nc(q) = nc_{\rm PY}(x;\eta) - 24\eta\gamma\,\frac{x\cos x + s\sin x}{x(x^2+s^2)},
$$

$x = qD$, $s = \kappa_DD$, $\gamma = \pi\varepsilon D\psi_0^2/(k_BT)$ and the Percus–Yevick hard-sphere term
$nc_{\rm PY}$ with the coefficients $a = -24\eta(1+2\eta)^2/(1-\eta)^4$, $b = 36\eta^2(2+\eta)^2/(1-\eta)^4$.

**Version 2** (`sq_baba_ahmed_2`: r_eff, z_p, ε_r, m_B, z_B, η, T): D = 2r_eff; the ionic strength
$I_m = \frac12(2m_Bz_B^2 + z_p\eta/(V_pN_A))$ (salt molality m_B with valence z_B plus the counter-ions), the Debye
length from $I_m$, and $\psi_0 = z_pe/(\pi\varepsilon D(2+s))$.

**Swelling** (`sq_baba_ahmed_syl`: r_ref, α, …, η_ref, T): version 2 with $r_{\rm eff} = \alpha r_{\rm ref}$ and
$\eta = \eta_{\rm ref}\alpha^3$.
""",
    Plot(kind="sq", q=(0.01, 2.0), vary=(3, [0.05, 0.3])),
    variants={"sq_baba_ahmed_2": "Baba-Ahmed structure factor from charge and salt",
              "sq_baba_ahmed_syl": "Baba-Ahmed structure factor with swelling factor"},
    notes=["Lengths in nm and q in nm⁻¹ (the C code converts to SI internally)."],
    refs=[BABA05, HP81], kw=["structure factor", "charged spheres", "Yukawa", "Percus–Yevick"],
    see=["sq_RMSA", "ff_triax_ellip_shell_syl"]))
