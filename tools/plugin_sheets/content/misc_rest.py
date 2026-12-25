"""Sheets of the remaining small plugins: pearl_necklace, linear_pearls, blob, generalized_formfactor, polynom, cv,
spline (form factors), ribbon, magnetic_shell, superparamagnetic_ff_psi, tiltsans1, rod_micelle_prism,
CoPolymerMicelleSphericalProfile, ry_polydisperse_yukawa, robertus_shs, RFA, sq_of_oz_solver and pickering."""

import numpy as np

from ..model import Plot, Ref
from .common import PEDERSEN, curves, mk

SCHWEINS04 = Ref("Schweins, R. & Huber, K. (2004). Particle scattering factor of pearl necklace chains. Macromol. "
                 "Symp. 211, 25–42.", doi="10.1002/masy.200450702")
BEAUCAGE96 = Ref("Beaucage, G. (1996). Small-angle scattering from polymeric mass fractals of arbitrary "
                 "mass-fractal dimension. J. Appl. Cryst. 29, 134–146.", doi="10.1107/S0021889895011605")
ROBERTUS89 = Ref("Robertus, C., Philipse, W. H., Joosten, J. G. H. & Levine, Y. K. (1989). Solution of the "
                 "Percus–Yevick approximation of the multicomponent adhesive spheres system applied to the small "
                 "angle x-ray scattering from microemulsions. J. Chem. Phys. 90, 4482–4490.",
                 doi="10.1063/1.456635")
SANTOS18 = Ref("Santos, A., Yuste, S. B., López de Haro, M., Ođadžić, V. et al. (2018). Rational-function "
               "approximation for fluids interacting via piecewise-constant potentials. Phys. Rev. E 98, 012138.",
               doi="10.1103/PhysRevE.98.012138")
RY84 = Ref("Rogers, F. J. & Young, D. A. (1984). New, thermodynamically consistent, integral equation for simple "
           "fluids. Phys. Rev. A 30, 999–1007.", doi="10.1103/PhysRevA.30.999")
DAGUANNO91 = Ref("D'Aguanno, B. & Klein, R. (1991). Structural effects of polydispersity in charged colloidal "
                 "dispersions. J. Chem. Soc. Faraday Trans. 87, 379–390.", doi="10.1039/FT9918700379")
WIEDENMANN00 = Ref("Wiedenmann, A. (2000). Small-angle neutron scattering investigations of magnetic nanostructures "
                   "using polarized neutrons. J. Appl. Cryst. 33, 428–432.")
AKIMA = Ref("Akima, H. (1970). A new method of interpolation and smooth curve fitting based on local procedures. "
            "J. ACM 17, 589–602.", doi="10.1145/321607.321609")
STEFFEN = Ref("Steffen, M. (1990). A simple method for monotonic interpolation in one dimension. Astron. Astrophys. "
              "239, 443–450.")

SHEETS = []
_Q = r"$q$ [nm$^{-1}$]"

SHEETS.append(mk(
    "ff_pearl_necklace", "Pearl necklace",
    "Chain of N_p spheres (radius R) connected by N_p − 1 thin rods (length l) with free joints (Schweins & Huber), "
    "e.g. polyelectrolytes in poor solvent; the _ext version has g freely jointed rods between neighbouring pearls, "
    "the _mod version a real-valued N_p.",
    {0: ("R: pearl radius", "nm", "[0, ∞)"), 1: ("unused", "–", ""), 2: ("unused", "–", ""),
     3: ("l: rod length between pearls (surface to surface)", "nm", "[0, ∞)"),
     4: ("β_r: scattering length of one rod", "–", "ℝ"), 5: ("β_s: scattering length of one pearl", "–", "ℝ"),
     6: ("N_p: number of pearls", "–", "[1, ∞)"), 7: ("unused (ext: g, rods per link)", "–", "[1, ∞)")},
    r"""
With $A = l + 2R$, the sphere amplitude $\Phi(qR)$, the rod factors
$\Lambda = \mathrm{Si}(ql)/(ql)$, $\beta = (\mathrm{Si}(q(l+R)) - \mathrm{Si}(qR))/(ql)$ and $\gamma = \sin(qA)/(qA)$,

$$
I = N_p\beta_s^2\Phi^2 + 2\beta_s^2\Phi^2\sum_{k=1}^{N_p-1}(N_p-k)\gamma^k + (\text{rod–rod}) + (\text{rod–sphere}),
$$

the pair sums of freely jointed links (Schweins & Huber), evaluated as finite sums (no cancellation at q → 0).
$I(0) = ((N_p-1)\beta_r + N_p\beta_s)^2$. Non-integer N_p interpolates linearly; `_mod` continues the geometric sums
analytically ($|\gamma|^{N_p}$); `_ext` (p[7] = g) uses g freely jointed rods per link and reduces to the original
for g = 1.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(6, [2.0, 20.0])),
    variants={"ff_pearl_necklace_ext": "Extended pearl necklace (g rods per link)",
              "ff_pearl_necklace_mod": "Pearl necklace with real number of pearls"},
    history=["2026-11-18: the C closed forms cancelled for q → 0 (NaN at q = 0); the C code was normalised to "
             "P(0) = 1; pearl_necklace_ext did not reduce to the original for g = 1 (C rewritten)."],
    refs=[SCHWEINS04], kw=["form factor", "pearl necklace", "polyelectrolyte"],
    see=["ff_linear_pearls", "ff_doubleshellchain"]))

SHEETS.append(mk(
    "ff_linear_pearls", "Linear pearls",
    "N spheres on a straight line with constant edge separation (rigid pearl chain).",
    {0: ("R: pearl radius", "nm", "[0, ∞)"), 1: ("edge_sep: gap between neighbouring pearls", "nm", "[0, ∞)"),
     2: ("N: number of pearls (non-integer: linear interpolation)", "–", "[1, ∞)"),
     3: ("η: SLD of the pearls", "nm⁻²", "ℝ"), 4: ("η_sol: SLD of the solvent", "nm⁻²", "ℝ")},
    r"""
With $d = {\rm edge\_sep} + 2R$:

$$
I = \Big(\Delta\eta\frac{4\pi}{3}R^3\Phi(qR)\Big)^2\Big[N + 2\sum_{k=1}^{N-1}(N-k)\frac{\sin(qdk)}{qdk}\Big],
\qquad I(0) = (\Delta\eta NV)^2 .
$$
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [2.0, 10.0])),
    history=["2026-11-18: the C code divided by N V (SASview convention); now I(0) = (Δη N V)²."],
    refs=[], kw=["form factor", "pearls", "chain"], see=["ff_pearl_necklace"]))

SHEETS.append(mk(
    "ff_blob__beaucage_", "Blob scattering (Beaucage, dendrimer, star)",
    "Internal (blob) scattering terms that add the high-q power law of polymer segments to a particle form factor: "
    "Beaucage's erf-cut power law and the excluded-volume blob terms of dendrimers and stars.",
    {0: ("R_g: radius of gyration of the object", "nm", "(0, ∞)"),
     1: ("P: power-law exponent (dendrimer, star: Flory exponent ν, 1/3 < ν ≤ 1)", "–", "ℝ"),
     2: ("unused (dendrimer: blob size ξ; star: number of arms f)", "–", ""),
     3: ("c_P: amplitude", "–", "[0, ∞)")},
    r"""
**Beaucage:** $I = c_P\big(\mathrm{erf}^3(qR_g/\sqrt6)/q\big)^P$ (0 at q = 0).

**Dendrimer / star:** with $\mu = 1/\nu - 1$ and the blob variable $q_b$,

$$
I = c_\nu\,\frac{4\pi\Gamma(\mu)}{C\,q_b}\,\frac{\sin(\mu\arctan q_b)}{(1+q_b^2)^{\mu/2}},
$$

$q_b = q\xi/\mathrm{erf}^3(qR_g/\sqrt6)$ (dendrimer) or $q_b = 2qR_g/\sqrt f$ (star), $C$ the normalisation of the
blob correlation function $r^{1/\nu-3}e^{-r/\xi}$; ν = 1 gives $\frac{2}{\pi q}\arctan q_b$.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [1.67, 3.0])),
    variants={"ff_blob__dendrimer_": "Blob scattering of a dendrimer", "ff_blob__star_": "Blob scattering of a star"},
    refs=[BEAUCAGE96], kw=["form factor", "polymer", "blob", "dendrimer", "star"],
    see=["ff_beaucage_exppowlaw"]))

SHEETS.append(mk(
    "ff_generalized_form_factor", "Generalised form factor (Bessel family)",
    "Family of form factors whose amplitude is a Bessel-type function ₀F₁(; ν+1; −(qa)²/4) with power-law "
    "prefactors, which contains spheres (ν = 3/2), cylinders' cross sections (ν = 1), plates (ν = 1/2) and "
    "Boucher-type profiles; with optional log-normal size distribution.",
    {0: ("a: size", "nm", "[0, ∞)"), 1: ("σ_a: width of the log-normal of a", "–", "[0, ∞)"),
     2: ("α: exponent of the volume-like prefactor a^α", "–", "(0, ∞)"), 3: ("β: power-law exponent", "–", "[0, ∞)"),
     4: ("γ: unused by the C code", "–", ""), 5: ("ν: Bessel order parameter", "–", "[0, ∞)"),
     6: ("η: contrast", "nm⁻²", "ℝ")},
    r"""
$$
I(q) = \eta^2a^{2\alpha}(qa)^{2\nu-\beta}\,4^{-\nu}\Big(\frac{{}_0F_1(;\nu+1;-(qa)^2/4)}{\Gamma(\nu+1)}\Big)^2,
$$

averaged over a log-normal a for σ_a ≠ 0 (Gauss–Hermite quadrature in ln a). **Lesser generalised form factors** (`ff_lesser_generalized_form_factor`:
a, σ_a, –, dim, s, p, η; `…2`: a, σ_a, α, –, s, p, η): amplitude
$q^{-\gamma/2}\eta a^\alpha2^{-\nu}{}_0F_1(;\nu+1;-(qa)^2/4)/\Gamma(\nu+1)$ with $\gamma = s$, $\beta = p - s - 1$,
$\nu = \beta/2$ and $\alpha = {\rm dim} - s$ (version 1) or α given (version 2): s is the dimensionality of the
power law at low q, p the Porod exponent.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(5, [0.5, 2.5])),
    variants={"ff_lesser_generalized_form_factor": "Lesser generalised form factor (dim, s, p)",
              "ff_lesser_generalized_form_factor2": "Lesser generalised form factor (α, s, p)"},
    notes=["The parameter γ of ff_generalized_form_factor is not used by the C code (open decision in "
           "sasfit_bugs.md)."],
    history=["2026-11-18: generalized_form_factor left its result uninitialised for σ_a ≠ 0 (C fixed: log-normal "
             "average).",
             ("2026-12-23 (C): the log-normal averages of all three functions use 48-point Gauss–Hermite quadrature "
              "in ln a, as the port (were cut at find_LogNorm_int_range, ~3·10⁻⁴); agreement 10⁻¹³.")],
    refs=[], kw=["form factor", "generalised", "Bessel"], see=["ff_boucher_sphere", "ff_sphere"]))

SHEETS.append(mk(
    "ff_polynom", "Polynomial and cusp-like empirical functions",
    "Empirical helper functions: a polynomial of 4th order in q (background or correction terms) and two V-shaped "
    "functions (ff_cv, ff_cv2) for calibration or minimum fitting.",
    {0: ("p₀", "–", "ℝ"), 1: ("p₁", "nm", "ℝ"), 2: ("p₂", "nm²", "ℝ"), 3: ("p₃", "nm³", "ℝ"), 4: ("p₄", "nm⁴", "ℝ")},
    r"""
* `ff_polynom`: $I = p_0 + p_1q + p_2q^2 + p_3q^3 + p_4q^4$;
* `ff_cv` (m, x₀): $I = |m(q - x_0)|$;
* `ff_cv2` (I_bckgr, x_min, I_scaling): $I = I_{\rm bckgr} + I_{\rm scaling}(q - x_{\min})^2$.
""",
    Plot(kind="xy", q=(0.0, 2.0), params={2: -0.5, 4: 0.1}, xlabel=_Q, ylabel=r"$I(q)$"),
    variants={"ff_cv": "V-shaped function |m (q − x₀)|", "ff_cv2": "Parabola around a minimum"},
    refs=[], kw=["empirical", "background", "polynomial"], see=["ff_akima8"]))

SHEETS.append(mk(
    "ff_akima8", "Spline through 8 points (Akima, cubic, Steffen)",
    "Free-form curve through 8 equidistant nodes between x_min and x_max, interpolated by an Akima, a natural cubic "
    "or Steffen's monotonic spline; for model-free backgrounds or shapes. The size-distribution versions are the "
    "sd_*8 functions.",
    {0: ("x_min: position of the first node", "nm⁻¹", "ℝ"), 1: ("x_max: position of the last node", "nm⁻¹", "ℝ"),
     **{i: (f"y{i - 1}: value at node {i - 1}", "–", "ℝ") for i in range(2, 10)}},
    r"""
The nodes are $x_k = x_{\min} + (k-1)(x_{\max} - x_{\min})/7$, $k = 1 \dots 8$, with values $y_k$; the function is
the interpolating spline through them and 0 outside $[x_{\min}, x_{\max}]$:

* `ff_akima8`: Akima spline (local, little overshoot);
* `ff_cspline8`: natural cubic spline;
* `ff_steffen8`: Steffen's monotonic spline (no overshoot between monotonic data).
""",
    Plot(kind="xy", q=(-5.0, 105.0), xlabel=r"$x$", ylabel=r"$f(x)$"),
    variants={"ff_cspline8": "Natural cubic spline through 8 points", "ff_steffen8": "Steffen spline through 8 points"},
    refs=[AKIMA, STEFFEN], kw=["empirical", "spline"],
    extra_plots=[("cmp", "The three interpolants through the default nodes.",
                  curves([("ff_akima8", "Akima", None), ("ff_cspline8", "cubic", None), ("ff_steffen8", "Steffen", None)],
                         np.linspace(-5.0, 105.0, 500), r"$x$", r"$f(x)$", scale="lin"), (5.2, 3.0))],
    see=["sd_akima8", "ff_polynom"]))

SHEETS.append(mk(
    "ff_ribbon_mono", "Ribbon (thin rectangular strip)",
    "Long ribbon of thickness A, width B and length C (A ≪ B ≪ C) in the decoupling approximation; the ff_ribbon_w_sd "
    "version averages over Schulz distributions of A and B.",
    {0: ("A: thickness", "nm", "[0, ∞)"), 1: ("unused (w_sd: σ_A)", "nm", "[0, ∞)"),
     2: ("B: width", "nm", "[0, ∞)"), 3: ("unused (w_sd: σ_B)", "nm", "[0, ∞)"),
     4: ("C: length", "nm", "[0, ∞)"), 5: ("unused", "–", ""), 6: ("η: contrast", "nm⁻²", "ℝ")},
    r"""
$$
I(q) = \eta^2C^2P_{\rm rod}(qC)\,(AB)^2j_0^2(qA/2)\,F(qB/2),\qquad
F(x) = {}_1F_2\big(\tfrac12; \tfrac32, 2; -x^2\big) = \frac{J_1(2x) + 2\sum_{k\ge1}J_{2k+1}(2x)}{x},
$$

$P_{\rm rod}(x) = 2\mathrm{Si}(x)/x - \mathrm{sinc}^2(x/2)$; F is the in-plane orientation average of
$\mathrm{sinc}^2(x\cos\varphi)$ (Miller recurrence for the Bessel sum). $I(0) = (\eta ABC)^2$.

**With size distributions** (`ff_ribbon_w_sd`: Schulz distributions of A and B with standard deviations σ_A,
σ_B): $\langle a^2j_0^2(qa/2)\rangle$ in closed form and $\langle b^2F(qb/2)\rangle$ by a non-oscillating integral;
$I(0) = \eta^2C^2(A^2+\sigma_A^2)(B^2+\sigma_B^2)$.
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(2, [5.0, 50.0])),
    variants={"ff_ribbon_w_sd": "Ribbon with Schulz distributions of thickness and width"},
    history=["2026-11-18: the C code used ₁F₂ for qB/2 ≤ 3 and the asymptote 2/(qB) above (errors up to 2.3 %).",
             ("2026-12-24 (C and Python): peaks_ribbon_w_sd renamed to ff_ribbon_w_sd; the prefix had filed this form "
              "factor among the peaks. Old projects with the old name still load.")],
    refs=[PEDERSEN], kw=["form factor", "ribbon", "thin objects"], see=["ff_parallelepiped_abc", "ff_pcs_homogeneousplate"]))

_MAGP = {0: ("R: core radius", "nm", "[0, ∞)"), 1: ("ΔR: shell thickness", "nm", "[0, ∞)"),
         2: ("η_nuc,core", "nm⁻²", "ℝ"), 3: ("η_nuc,shell", "nm⁻²", "ℝ"), 4: ("η_nuc,matrix", "nm⁻²", "ℝ"),
         5: ("η_mag,core", "nm⁻²", "ℝ"), 6: ("η_mag,shell", "nm⁻²", "ℝ"), 7: ("η_mag,matrix", "nm⁻²", "ℝ"),
         8: ("ψ: angle between q and the field", "deg", "ℝ"),
         9: ("pol: polarisation (+1 / −1 flipper states, 0 unpolarised)", "–", "[−1, 1]")}
_MAG = r"""
With the core-shell amplitudes $K_N$ (nuclear) and $K_M$ (magnetic),
$K = (\eta_{\rm core}-\eta_{\rm shell})V(R)\Phi(qR) + (\eta_{\rm shell}-\eta_{\rm matrix})V(R+\Delta R)\Phi(q(R+\Delta R))$,
the basis terms of the polarised cross sections are

$$
I_{NN} = K_N^2,\quad I_{NM} = K_NK_MS_1\sin^2\psi,\quad I_{MH} = K_M^2\big(S_2\sin^4\psi + \tfrac{1-S_2}{3}\sin^2\psi\big),
$$

$I_{MSF} = K_M^2\big(\tfrac23(1-S_2) - S_2\sin^4\psi + \tfrac{4S_2-1}{3}\sin^2\psi\big)$, combined as
$\frac{1+{\rm pol}}{2}(I_{++}+I_{+-}) + \frac{1-{\rm pol}}{2}(I_{--}+I_{-+})$ with
$I_{\pm\pm} = I_{NN} \mp 2I_{NM} + I_{MH}$, $I_{+-} = I_{MSF}$ (SASfit moment labels; in pySASstudio an active
polarisation setting takes over, see {ref}`ff_ff_chain_rw_psi`).
"""
SHEETS.append(mk(
    "ff_magnetic_shell_psi", "Magnetic core-shell sphere (saturated)",
    "Polarised SANS of a core-shell sphere with nuclear and magnetic contrasts of core, shell and matrix, magnetised "
    "to saturation along the field.",
    _MAGP, _MAG + r"""
Here the moments are saturated: $S_1 = S_2 = 1$.
""",
    Plot(kind="2d", qmax=1.5, maps=[("pol = +1", {9: 1.0}), ("pol = −1", {9: -1.0})]),
    refs=[WIEDENMANN00], kw=["form factor", "magnetic", "SANSPOL", "core-shell"],
    see=["ff_superparamagnetic_ff_psi", "ff_ff_chain_rw_psi"]))

SHEETS.append(mk(
    "ff_superparamagnetic_ff_psi", "Superparamagnetic core-shell sphere",
    "Polarised SANS of a core-shell sphere with a magnetic core whose moment follows the Langevin statistics in the "
    "field (superparamagnetic particles).",
    {**_MAGP, 6: ("R_av: reference radius at which the Langevin parameter is μ/kT", "nm", "(0, ∞)"),
     7: ("μB/kT: Langevin parameter of a particle with radius R_av", "–", "ℝ")},
    _MAG + r"""
Only the core is magnetic ($K_M$ with $\eta_{\rm mag,core}$); the Langevin parameter scales with the core volume,
$\xi = (\mu B/kT)(R/R_{\rm av})^3$, $S_1 = L(\xi)$, $S_2 = 1 - 3L(\xi)/\xi$.
""",
    Plot(kind="2d", qmax=1.5, maps=[("pol = +1", {9: 1.0}), ("pol = −1", {9: -1.0})]),
    refs=[WIEDENMANN00], kw=["form factor", "magnetic", "SANSPOL", "superparamagnetic", "Langevin"],
    see=["ff_magnetic_shell_psi", "ff_ff_chain_rw_psi"]))

SHEETS.append(mk(
    "ff_tiltsans1", "Tilted velocity selector: wavelength calibration",
    "Instrument helper: neutron wavelength of a tilted velocity selector as a function of its rotation speed, or "
    "the scattering angle of the d₀₀₁ reflection (silver behenate) at that wavelength, for calibration fits.",
    {0: ("tilt₀: nominal tilt angle of the selector", "deg", "ℝ"),
     1: ("Δtilt: tilt correction", "deg", "ℝ"),
     2: ("d₀₀₁: lattice spacing of the calibrant (AgBeh 58.38 Å)", "Å", "(0, ∞)"),
     3: ("TOForAgBeh: ≥ 1 returns λ (time-of-flight data), < 1 returns 2θ of the reflection", "–", "")},
    r"""
With the rotation speed ω (rpm, the abscissa) and the tilt $\vartheta = -({\rm tilt}_0 + \Delta{\rm tilt})$:

$$
\lambda(\omega) = \frac{12721 - 611.74\vartheta - 12.444\vartheta^2 - 0.12411\vartheta^3 + 0.00583\vartheta^4}{\omega}
 + 0.0122 + 3.61\cdot10^{-4}\vartheta + 3.14\cdot10^{-4}\vartheta^2 + 3.05\cdot10^{-5}\vartheta^3 + 9.32\cdot10^{-7}\vartheta^4,
$$

(Å; calibration polynomial of the selector), and $2\theta = 2\arcsin(\lambda/2d_{001})$ in degrees.
""",
    Plot(kind="xy", q=(10000.0, 28000.0), vary=(0, [-5.0, 5.0]), xlabel="rotation speed [rpm]", ylabel=r"$\lambda$ [Å]"),
    notes=["The polynomial coefficients are specific to the selector for which the plugin was written."],
    refs=[], kw=["instrument", "velocity selector", "calibration"], see=[]))

SHEETS.append(mk(
    "ff_rodlike_micelle_plusprism", "Rod-like micelle with PRISM structure factor",
    "Core-shell rod with elliptical core (rod-like micelle) multiplied by the PRISM structure factor of rods, for "
    "semidilute solutions of cylindrical micelles; several choices of the excluded-volume parameter.",
    {0: ("R: core radius", "nm", "[0, ∞)"), 1: ("ε: axis ratio of the elliptical core", "–", "(0, ∞)"),
     2: ("L: rod length", "nm", "[0, ∞)"), 3: ("t: shell thickness", "nm", "[0, ∞)"),
     4: ("η_core", "nm⁻²", "ℝ"), 5: ("η_sh", "nm⁻²", "ℝ"), 6: ("η_sol", "nm⁻²", "ℝ"),
     7: ("φ: volume fraction of the rods", "–", "[0, 1)"),
     8: ("d_eff/B₃: effective diameter or B_eff (see 'how')", "nm", "[0, ∞)"),
     9: ("how = 10 j + k: j = 1 decoupled P(q), else orientation average; k = 1 Cotton, 2 Pedersen, 3 B₃ (SPT), "
         "4 B₃ (FMT), 5 B_eff given", "–", "")},
    r"""
$$
I(q) = P(q)\,S_{\rm PRISM}(q),\qquad S_{\rm PRISM} = \frac{1}{1 + \nu\,c(q)P(q)/P(0)},
$$

with $P(q)$ of the core-shell rod (elliptical core, orientation average, or for j = 1 the decoupled
$L^2P_{\rm rod}(qL)P_{cs}(q)$) and the PRISM coupling ν fixed by the low-q limit $S(0) = 1/(1 + 2B\varphi)$ with the
excluded-volume parameter B from Cotton's or Pedersen's expressions, the scaled-particle (SPT) or fundamental-measure
(FMT) third virial coefficient, or given directly (k = 5).
""",
    Plot(kind="ff", q=(1e-3, 3.0), vary=(7, [0.001, 0.05])),
    refs=[PEDERSEN], kw=["form factor", "micelle", "rod", "PRISM", "semidilute"],
    see=["ff_capped_cylinder", "sq_p__q___worm_ps3_"]))

SHEETS.append(mk(
    "ff_CoPolymerMicelleSphericalProfile", "Copolymer micelle with power-law corona profile",
    "Spherical block-copolymer micelle (core radius R_c) with a corona whose density decays as r^(−α), and "
    "semiflexible chains with excluded volume for the self-correlation of the corona chains (libsasfit function).",
    {0: ("R_c: core radius", "nm", "(0, ∞)"), 1: ("V_c: volume of one core block", "nm³", "(0, ∞)"),
     2: ("V_sh: volume of one corona block", "nm³", "[0, ∞)"),
     3: ("ρ_c: SLD of the core block", "nm⁻²", "ℝ"), 4: ("ρ_sh: SLD of the corona block", "nm⁻²", "ℝ"),
     5: ("ρ_solv: SLD of the solvent", "nm⁻²", "ℝ"), 6: ("α: exponent of the corona profile r^(−α)", "–", "[0, ∞)"),
     7: ("t: corona thickness", "nm", "[0, ∞)"), 8: ("L: contour length of a corona chain", "nm", "(0, ∞)"),
     9: ("b: Kuhn length", "nm", "(0, ∞)")},
    r"""
With $N_{\rm agg} = \frac{4\pi}{3}R_c^3/V_c$, $\beta_c = V_c(\rho_c-\rho_{solv})$, $\beta_{sh} = V_{sh}(\rho_{sh}-\rho_{solv})$,
the core amplitude $F_c = \Phi(qR_c)$, the normalised corona amplitude $F_{sh}$ of the profile $r^{-\alpha}$ between
$R_c$ and $R_c + t$ (as {ref}`ff_sphere_r__a_rc`) and the worm-like chain with excluded volume $P_{\rm wlc}(q; L, b)$:

$$
I = N_{\rm agg}^2\beta_c^2F_c^2 + N_{\rm agg}(N_{\rm agg}-1)\beta_{sh}^2F_{sh}^2 + 2N_{\rm agg}^2\beta_c\beta_{sh}F_cF_{sh}
 + N_{\rm agg}\beta_{sh}^2P_{\rm wlc}.
$$
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(6, [0.0, 4.0 / 3.0])),
    refs=[PEDERSEN], kw=["form factor", "micelle", "block copolymer", "corona"],
    see=["ff_sphere_r__a_rc", "ff_sphere_chains_rw_"]))

SHEETS.append(mk(
    "ff_RYPolydisperseYukawa", "Polydisperse charged spheres (Rogers–Young), measurable S(q)",
    "Measurable structure factor of polydisperse charged colloids (screened Coulomb repulsion, DLVO) from the "
    "multicomponent Ornstein–Zernike equation with the Rogers–Young closure; the size distribution is discretised "
    "into classes.",
    {0: ("σ: mean particle diameter", "nm", "(0, ∞)"), 1: ("s_rel: relative width of the Schulz distribution", "–", "[0, 1)"),
     2: ("φ: volume fraction", "–", "(0, 1)"), 3: ("Z: charge of a particle of mean size (elementary charges)", "–", "ℝ"),
     4: ("L_B: Bjerrum length", "nm", "(0, ∞)"), 5: ("α: Rogers–Young mixing parameter", "–", "(0, ∞)"),
     6: ("nclass: number of size classes", "–", "[1, ∞)"),
     7: ("chargeExp: charge scaling Z_i = Z (σ_i/σ)^chargeExp", "–", "ℝ")},
    r"""
The Schulz distribution is replaced by p classes (generalised Gauss–Laguerre nodes, moment matching). The pair
potential is the DLVO repulsion with the factorised amplitudes of D'Aguanno & Klein,
$\beta u_{ij} = A_iA_j\,e^{-\kappa r}/r$, $A_i = Z_i\sqrt{L_B}\,e^{\kappa\sigma_i/2}/(1 + \kappa\sigma_i/2)$,
$\kappa^2 = 4\pi L_B\sum_i\rho_iZ_i$ (counter-ions only), hard cores at $\sigma_{ij}$. The multicomponent OZ equation
with the Rogers–Young closure
$g_{ij} = e^{-\beta u_{ij}}\big[1 + \frac{e^{f(r)\gamma_{ij}} - 1}{f(r)}\big]$, $f = 1 - e^{-\alpha r}$, is solved on
4095 points, and the result is the measurable structure factor
$S^M(q) = \sum_{ij}\sqrt{x_ix_j}F_iF_jS_{ij}/\sum_ix_iF_i^2$ with sphere amplitudes $F_i$.
""",
    Plot(kind="sq", q=(0.0, 0.15), vary=(2, [0.02, 0.1]), npts=200),
    notes=["The port converges the OZ fixed point to 1e-11, the C code stops at 1e-8 and warm-starts from the "
           "previous solve (agreement ≈ 1e-5).", "Despite the ff_ prefix the function returns a structure factor."],
    refs=[RY84, DAGUANNO91], kw=["structure factor", "charged spheres", "Rogers–Young", "polydisperse"],
    see=["sq_RMSA", "sq_baba_ahmed_1"]))

SHEETS.append(mk(
    "ff_RobertusSHS_CoreShell", "Polydisperse sticky hard spheres (Robertus)",
    "Intensity of polydisperse adhesive (sticky) hard spheres from the multicomponent Percus–Yevick solution "
    "(Robertus et al., Perram & Smith), with core-shell or fuzzy-sphere particles; the size distribution is "
    "discretised into classes.",
    {0: ("R: mean radius", "nm", "(0, ∞)"), 1: ("σ_rel: relative width of the size distribution", "–", "[0, 1)"),
     2: ("φ: volume fraction", "–", "(0, 1)"), 3: ("τ: Baxter stickiness parameter (small τ: strong adhesion)", "–", "(0, ∞)"),
     4: ("dist: 1 Schulz–Zimm, 2 log-normal, 3 Gaussian, 4 Weibull, 5 bi-log-normal", "–", ""),
     5: ("nclass: number of size classes", "–", "[1, ∞)"), 6: ("t_shell: shell thickness", "nm", "[0, ∞)"),
     7: ("ρ_core", "nm⁻²", "ℝ"), 8: ("ρ_shell", "nm⁻²", "ℝ"), 9: ("ρ_solv", "nm⁻²", "ℝ"),
     10: ("R_mean2: mean radius of the second mode (dist = 5)", "nm", "(0, ∞)"),
     11: ("σ_rel2: width of the second mode", "–", "[0, 1)"), 12: ("w₁: weight of the first mode", "–", "[0, 1]")},
    r"""
The size distribution is discretised into nclass classes (number fractions $x_i$) on a log-spaced grid; the
quadratic Percus–Yevick equations for the stickiness parameters $\lambda_{ij}$ are solved and the intensity is

$$
I(q) = \sum_{ij}\sqrt{x_ix_j}\,F_iF_j\,S_{ij}(q) = \big|Q^{-T}\mathbf a\big|^2,\qquad a_i = \sqrt{x_i}F_i,
$$

with the Baxter factor matrix Q (Robertus et al. 1989, eq. 14). Particle amplitudes: core-shell sphere (core
$R - t$), or fuzzy sphere $F_{\rm sphere}e^{-q^2\sigma_{\rm fuzzy}^2/2}$ (`ff_RobertusSHS_Fuzzy`: σ_fuzzy,
ρ_particle, ρ_solv at p[6..8]); `ff_RobertusSHS_GenericDemo` (R, σ_rel, φ, τ, nclass, Δρ) demonstrates the generic
interface with homogeneous spheres.
""",
    Plot(kind="ff", q=(1e-2, 1.0), vary=(3, [0.2, 10.0]), params={7: 1.0, 8: 0.5}),
    variants={"ff_RobertusSHS_Fuzzy": "Polydisperse sticky hard spheres, fuzzy spheres",
              "ff_RobertusSHS_GenericDemo": "Polydisperse sticky hard spheres, generic demo"},
    notes=["The default SLDs are 0; the plot uses ρ_core = 1, ρ_shell = 0.5.",
           "The PY system is solved with scipy hybr (nclass ≤ 48) or Newton–Krylov (C: SUNDIALS KINSOL)."],
    refs=[ROBERTUS89], kw=["form factor", "structure factor", "sticky hard spheres", "polydisperse"],
    see=["sq_sticky_hard_sphere", "sq_RFA1"]))

SHEETS.append(mk(
    "sq_RFA1", "Rational-function approximation for square-well/shoulder fluids",
    "Structure factor of hard spheres with a square well or shoulder (one step, or three steps) in the "
    "rational-function approximation of Santos, Yuste and López de Haro; RFA1 fixes the step amplitudes by the "
    "contact values, RFA2 solves for all coefficients.",
    {0: ("RADIUS: hard-sphere radius", "nm", "(0, ∞)"), 1: ("λ: range of the step in units of the diameter (> 1)", "–", "(1, ∞)"),
     2: ("ε/kT: height of the step (> 0 shoulder, < 0 well)", "–", "ℝ"), 3: ("η: volume fraction", "–", "(0, 1)")},
    r"""
In the RFA the Laplace transform of $rg(r)$ is a rational function of s times exponentials,

$$
G(s) = \frac{s\,F(s)e^{-s}}{1 + 12\eta F(s)e^{-s}},\qquad
F(s) = -\sum_j\frac{A_j + B_js}{12\eta(1 + S_1s + S_2s^2 + S_3s^3)}e^{-(\lambda_j-1)s},
$$

with coefficients fixed by the regularity of $\tilde h(k)$ at $k \to 0$ and by the contact conditions of the
piecewise-constant potential; $S(k) = 1 - 2\pi\rho\,(G(ik) - G(-ik))/(ik)$ ($k = 2qR$, series at small k). The
`_3step` versions (λ₁ < λ₂ < λ₃, ε₁, ε₂, ε₃) have three steps. The plugin returns 1 (port: error) when no solution
exists or g(r) < 0 in the first shell.
""",
    Plot(kind="sq", q=(0.0, 0.3), vary=(2, [-1.0, 1.0])),
    variants={"sq_RFA2": "RFA2 for square-well/shoulder fluids", "sq_RFA1_3step": "RFA1 with three potential steps",
              "sq_RFA2_3step": "RFA2 with three potential steps"},
    refs=[SANTOS18], kw=["structure factor", "square well", "RFA"],
    see=["sq_two_piecewise_constant", "sq_square_well_potential"]))

try:  # sq_sq_oz_<n> interpolate tables filled by the OZ solver; give table 1 a Percus-Yevick example for the plot
    from pysasfit.studio import ports as _ports
    from pysasfit.studio.ports import sqliquid as _sql

    _x = np.linspace(0.05, 40.0, 400)
    _sql.set_oz_table(1, _x, _ports.get("sq_hard_sphere__py_").intensity(_x / 100.0, np.array([50.0, 0.3])))
except Exception:  # noqa: BLE001
    pass

SHEETS.append(mk(
    "sq_sq_oz_1", "Structure factor tables of the OZ solver",
    "Six slots for structure factors computed by the Ornstein–Zernike solver of SASfit (or pyOZsolver): the solver "
    "fills a table S(qσ), and sq_sq_oz_n interpolates it at q·2R.",
    {0: ("R: radius of the particles (σ = 2R)", "nm", "(0, ∞)")},
    r"""
$S(q) = S_{\rm table}(q\cdot2R)$ by Akima interpolation of table n (n = 1 … 6); without a table or outside its range
the function returns 1. In pySASstudio the tables are set with `pysasfit.studio.ports.sqliquid.set_oz_table(n,
qsigma, S)`, e.g. from pyOZsolver results. The plot shows table 1 filled with the Percus–Yevick hard-sphere S(q) of
φ = 0.3 as an example.
""",
    Plot(kind="sq", q=(0.0, 0.3)),
    variants={f"sq_sq_oz_{k}": f"Structure factor table {k} of the OZ solver" for k in range(2, 7)},
    refs=[], kw=["structure factor", "Ornstein–Zernike", "table"], see=["sq_hard_sphere__py_"]))

SHEETS.append(mk(
    "sq_s_pp_pickering", "Structure factor of particles on a droplet (Pickering emulsion)",
    "Particle–particle structure factor of n particles (radius R_p) adsorbed at the surface of a droplet of radius "
    "R_o: random positions on the sphere (analytic) or a Monte-Carlo configuration with or without overlap.",
    {0: ("R_o: droplet radius", "nm", "(0, ∞)"), 1: ("R_p: particle radius", "nm", "(0, ∞)"),
     2: ("δ: radial position of the particle centres, R = R_o + δR_p", "–", "ℝ"),
     3: ("n: number of particles", "–", "[1, ∞)")},
    r"""
For independent positions on the sphere of radius $R = R_o + \delta R_p$:

$$
S(q) = 1 + (n-1)\Big(\frac{\sin qR}{qR}\Big)^2 .
$$

`sq_s_pp_mc_pickering` (p[4] = exvol ≠ 0: no overlap of the particles) averages $\frac1n|\sum_je^{i\mathbf q\cdot\mathbf r_j}|^2$
over Monte-Carlo configurations and directions (port: PCG64 with fixed seed, C: GSL with a time seed, so they agree
statistically).
""",
    Plot(kind="sq", q=(0.0, 0.05), vary=(3, [10.0, 200.0])),
    variants={"sq_s_pp_mc_pickering": "Monte-Carlo structure factor of particles on a droplet"},
    refs=[], kw=["structure factor", "Pickering emulsion", "colloidosome"], see=["ff_sphere"]))
