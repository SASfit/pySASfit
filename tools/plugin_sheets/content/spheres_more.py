"""Sheets of the remaining spherical form factors and vesicles (sphericalshells, sphere_with_3_shells,
kratky_sphere, juelichcoreshell, vesicle_peg) and of the plugin helix.
Ports: pysasfit.studio.ports.spheres, vesicles, last, micelles_b10, leftovers and helix."""

import numpy as np

from ..model import Plot, Ref
from .common import GUINIER_FOURNET, PEDERSEN, SPHERE_AMPLITUDE, curves, mk

FRIELINGHAUS07 = Ref("Frielinghaus, H. (2007). Small-angle scattering model for multilamellar vesicles. Phys. Rev. "
                     "E 76, 051603.", doi="10.1103/PhysRevE.76.051603")
PS71 = Ref("Pringle, O. A. & Schmidt, P. W. (1971). Small-angle X-ray scattering from helical macromolecules. "
           "J. Appl. Cryst. 4, 290–293.", doi="10.1107/S002188987100699X")
TEIXEIRA88 = Ref("Teixeira, J. (1988). Small-angle scattering by fractal systems. J. Appl. Cryst. 21, 781–785.",
                 doi="10.1107/S0021889888000263")
BERGSTROM99 = Ref("Bergström, M. & Pedersen, J. S. (1999). Structure of pure SDS and DTAB micelles in brine "
                  "determined by small-angle neutron scattering (SANS). Phys. Chem. Chem. Phys. 1, 4437–4446.",
                  doi="10.1039/a903469b")

SHEETS = []
_Q = r"$q$ [nm$^{-1}$]"

SHEETS.append(mk(
    "ff_spherical_shell_iii", "Spherical shells II and III, hollow sphere",
    "Variants of the concentric core-shell sphere: shell III (core radius R, shell thickness ΔR, two contrasts), "
    "shell II (relative core radius ν and contrast ratio μ) and the hollow sphere (empty core).",
    {0: ("R: core radius", "nm", "[0, ∞)"), 1: ("ΔR: shell thickness", "nm", "[0, ∞)"),
     2: ("η₁: contrast of the core", "nm⁻²", "ℝ"), 3: ("η₂: contrast of the shell", "nm⁻²", "ℝ")},
    r"""
With $F(R, \eta) = \eta\frac{4\pi}{3}R^3\Phi(qR)$:

* **shell III** (`ff_spherical_shell_iii`): $A = F(R+\Delta R, \eta_2) - F(R, \eta_2 - \eta_1)$;
* **shell II** (`ff_spherical_shell_ii`: R, ν, μ, η, 0 ≤ ν < 1): $A = F(R, \eta) - F(\nu R, \eta(1-\mu))$, i.e. outer
  radius R, core radius νR with contrast μη;
* **hollow sphere** (`ff_hollow_sphere`: R, ΔR, –, η): shell III with η₁ = 0.

$I = A^2$.
""" + SPHERE_AMPLITUDE,
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [-5e9, 5e9])),
    variants={"ff_spherical_shell_ii": "Spherical shell II (relative radius and contrast)",
              "ff_hollow_sphere": "Hollow sphere"},
    refs=[GUINIER_FOURNET], kw=["form factor", "sphere", "core-shell"],
    see=["ff_spherical_shell_i", "ff_sphere_with_3_shells"]))

SHEETS.append(mk(
    "ff_sphere_with_3_shells", "Sphere with three shells",
    "Concentric sphere with a core and three shells of individual thicknesses and scattering length densities, "
    "e.g. a stepwise approximation of a radial profile.",
    {0: ("R_core: core radius", "nm", "[0, ∞)"), 1: ("t_sh1: thickness of shell 1", "nm", "[0, ∞)"),
     2: ("t_sh2: thickness of shell 2", "nm", "[0, ∞)"), 3: ("t_sh3: thickness of shell 3", "nm", "[0, ∞)"),
     4: ("η_core", "nm⁻²", "ℝ"), 5: ("η_sh1", "nm⁻²", "ℝ"), 6: ("η_sh2", "nm⁻²", "ℝ"), 7: ("η_sh3", "nm⁻²", "ℝ"),
     8: ("η_sol", "nm⁻²", "ℝ")},
    r"""
With $R_0 = R_{\rm core}$, $R_k = R_{k-1} + t_{sh,k}$ and $\eta_0 = \eta_{\rm core}$:

$$
A = \sum_{k=0}^{3}(\eta_k - \eta_{k+1})\frac{4\pi}{3}R_k^3\Phi(qR_k),\qquad \eta_4 = \eta_{\rm sol},\qquad I = A^2 .
$$
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [0.5, 6.0])),
    refs=[GUINIER_FOURNET], kw=["form factor", "sphere", "multishell"],
    see=["ff_spherical_shell_iii", "ff_linshell"]))

SHEETS.append(mk(
    "ff_multilamellar_vesicle", "Multilamellar vesicle (concentric shells)",
    "Multilamellar vesicle made of n concentric shells of thickness t_sh separated by solvent layers t_sol around a "
    "solvent core; a fractional n mixes n and n + 1 shells.",
    {0: ("R_c: core radius", "nm", "[0, ∞)"), 1: ("t_sh: shell thickness", "nm", "[0, ∞)"),
     2: ("t_sol: thickness of the solvent layers", "nm", "[0, ∞)"),
     3: ("η_shell", "nm⁻²", "[0, ∞)"), 4: ("η_sol", "nm⁻²", "[0, ∞)"), 5: ("n: number of shells", "–", "[1, ∞)")},
    r"""
The shell $j = 0, \dots, n-1$ spans $R_c + j(t_{sh} + t_{sol}) \le r \le R_c + j(t_{sh}+t_{sol}) + t_{sh}$;

$$
A_n = (\eta_{\rm shell} - \eta_{\rm sol})\sum_{j}\big[V(R_{j,o})\Phi(qR_{j,o}) - V(R_{j,i})\Phi(qR_{j,i})\big],
$$

and for $n = N + w$ ($0 \le w < 1$): $I = (1-w)A_N^2 + wA_{N+1}^2$.
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(5, [1.0, 5.0])),
    history=["2026-11-18: the C volume function returned the outer radius (now the volume)."],
    refs=[], kw=["form factor", "vesicle", "multilamellar"],
    see=["ff_rnd_multilamellar_vesicle", "ff_mlv_frielinghaus", "ff_bilayered_vesicle"]))

SHEETS.append(mk(
    "ff_rnd_multilamellar_vesicle", "Multilamellar vesicle with random shell displacements",
    "Multilamellar vesicle whose shell centres are displaced by a random walk (non-concentric onion), averaged "
    "exactly over the displacements, with distributions of the core radius and the solvent layer thickness.",
    {0: ("R_c: core radius", "nm", "[0, ∞)"), 1: ("t_sh: shell thickness", "nm", "[0, ∞)"),
     2: ("t_sol: thickness of the solvent layers", "nm", "[0, ∞)"),
     3: ("Δt_sol: maximal displacement step relative to t_sol", "–", "[0, ∞)"),
     4: ("η_sh", "nm⁻²", "ℝ"), 5: ("η_sol", "nm⁻²", "ℝ"), 6: ("n: number of shells (integer part)", "–", "[1, ∞)"),
     7: ("σ_Rc: width of the distribution of R_c", "–", "[0, ∞)"),
     8: ("σ_tsol: width of the distribution of t_sol", "–", "[0, ∞)")},
    r"""
With the amplitudes $F_i$ of the N concentric shells (as {ref}`ff_multilamellar_vesicle`), random displacements of
the centres with steps uniform in $[0, |\Delta t_{sol}|t_{sol}]$ give

$$
I = \sum_{i,j}F_iF_j\,D^{|i-j|},\qquad D = \frac{\mathrm{Si}(qa)}{qa},\ a = |\Delta t_{sol}|t_{sol},
$$

averaged over R_c and t_sol (Gauss–Hermite).

**Version 2** (`ff_rnd_multilamellar_vesicle_2`: t_sh, σ_tsh, R_c, σ_Rc, n, σ_n, t_sol, σ_tsol, Δt_sol, Δη):
log-normal N and R_c, Gaussian shell and solvent thicknesses; deterministic for σ_tsh = σ_tsol = 0, otherwise a
Monte-Carlo average over configurations (port: PCG64 with fixed seed; C: mt19937, so they agree statistically).
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(3, [0.0, 1.0])),
    variants={"ff_rnd_multilamellar_vesicle_2": "Random multilamellar vesicle, version 2 (Monte Carlo)"},
    history=["2026-12-11: plugin versions of the libsasfit functions RNDMultiLamellarVesicle(2) implemented."],
    refs=[], kw=["form factor", "vesicle", "multilamellar", "disorder"],
    see=["ff_multilamellar_vesicle", "ff_mlv_frielinghaus"]))

SHEETS.append(mk(
    "ff_mlv_frielinghaus", "Multilamellar vesicle (Frielinghaus)",
    "Frielinghaus' model of multilamellar vesicles: n bilayers with Gaussian-smeared head and tail profiles, "
    "shells of variable spacing and polydisperse radius, in absolute units for a fixed volume fraction scale.",
    {0: ("n: number of bilayers", "–", "[1, ∞)"), 1: ("n_w: water parameter of the bilayer", "–", ""),
     2: ("ρ_W: SLD of water", "cm⁻²", "ℝ"), 3: ("ρ₁: SLD of the hydrophobic part", "cm⁻²", "ℝ"),
     4: ("ρ₂: SLD of the head groups", "cm⁻²", "ℝ"), 5: ("σ₁: width of the hydrophobic layer", "Å", "(0, ∞)"),
     6: ("σ₂: width of the head layer", "Å", "(0, ∞)"), 7: ("R_main: mean vesicle radius", "Å", "(0, ∞)"),
     8: ("zz: Schulz–Zimm parameter of the radius distribution", "–", "(−1, ∞)"),
     9: ("R_shift: shell spacing parameter", "Å", "(0, ∞)")},
    r"""
The bilayer profile is built from Gaussian layers (widths σ₁, σ₂); the n shells with spacing $r_0 = R/N$ interfere
with the shell structure factor of Frielinghaus (2007, eq. 11)

$$
s_v = \frac{1}{(qr_0)^2}\sum_{i,j=1}^{n}a_ia_jK^{|i-j|},\qquad a_j = j\sin(jqr_0),\quad
K = \frac{3(\sin x - x\cos x)}{x^3},\ x = q\,\Delta R,
$$

evaluated by the recursion $G_1 = 0$, $G_j = K(G_{j-1} + a_{j-1})$, $s_v = (\sum a_j^2 + 2\sum a_jG_j)/(qr_0)^2$;
the radius is Schulz–Zimm distributed (parameter zz). The C function (theory 36 "vesicle4" of the old Fortran
code, double precision since 2026-12-23) fixes φ = 10²⁰ and the background to 0.
""",
    Plot(kind="ff", q=(1e-3, 0.3), unit="Å", vary=(0, [2.0, 10.0])),
    history=["2026-12-10: the 31-term closed form of the shell structure factor (which lost all digits for K near 1) "
             "was replaced by the recursion in C and port; the clamp R_shift ≥ R_main/2 was removed.",
             ("2026-12-23 (C, libsasfit): th36 computes in double precision; q, ln Γ and the result were rounded to "
              "single precision (errors ~10⁻⁶ … 5·10⁻⁵). C and port agree to 10⁻¹³.")],
    refs=[FRIELINGHAUS07], kw=["form factor", "vesicle", "multilamellar", "bilayer"],
    see=["ff_multilamellar_vesicle", "ff_rnd_multilamellar_vesicle"]))

SHEETS.append(mk(
    "ff_bilayered_vesicle", "Unilamellar vesicle with head/tail bilayer",
    "Unilamellar vesicle whose membrane is a symmetric bilayer of head layers (t_h) and a hydrophobic interior (t_t) "
    "around a solvent core.",
    {0: ("R_c: core (inner) radius", "nm", "[0, ∞)"), 1: ("t_h: head layer thickness", "nm", "[0, ∞)"),
     2: ("t_t: thickness of the hydrophobic interior", "nm", "[0, ∞)"),
     3: ("η_sol", "nm⁻²", "ℝ"), 4: ("η_h: SLD of the heads", "nm⁻²", "ℝ"), 5: ("η_t: SLD of the tails", "nm⁻²", "ℝ")},
    r"""
Radii $R_1 = R_c$, $R_2 = R_1 + t_h$, $R_3 = R_2 + t_t$, $R_4 = R_3 + t_h$:

$$
A = (\eta_h-\eta_{sol})\big[F(R_4) - F(R_3) + F(R_2) - F(R_1)\big] + (\eta_t-\eta_{sol})\big[F(R_3) - F(R_2)\big],
\quad F(R) = \tfrac{4\pi}{3}R^3\Phi(qR),
$$

$I = A^2$.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [1.5, 5.0])),
    history=["2026-12-11: plugin version of the libsasfit function BiLayeredVesicle."],
    refs=[], kw=["form factor", "vesicle", "bilayer"],
    see=["ff_ellsh_sd_bilayergauss", "ff_vesicle_peg_piecew_const"]))

SHEETS.append(mk(
    "ff_kratkysphere", "Slit-smeared sphere with fractal aggregation",
    "Sphere form factor, optionally multiplied by the fractal structure factor of Teixeira, and averaged over the "
    "perpendicular q component of a Kratky slit camera (slit smearing).",
    {0: ("R: sphere radius", "nm", "[0, ∞)"), 1: ("Δq⊥: half length of the slit in q", "nm⁻¹", "[0, ∞)"),
     2: ("η: contrast", "nm⁻²", "[0, ∞)"), 3: ("R₀: radius of the building blocks of the fractal", "nm", "[0, ∞)"),
     4: ("ξ: correlation length of the fractal (0: no fractal term)", "nm", "[0, ∞)"),
     5: ("D: fractal dimension", "–", "(1, ∞)"), 6: ("scale: amplitude of the fractal term", "–", "ℝ")},
    r"""
$$
I_0(q) = \Big(\eta\frac{4\pi}{3}R^3\Phi(qR)\Big)^2\big[1 + P_{16}(q)\big],\qquad
P_{16} = {\rm scale}\,\frac{D\,\Gamma(D-1)\sin\big((D-1)\arctan q\xi\big)}{(qR_0)^D\,(1 + 1/(q\xi)^2)^{(D-1)/2}},
$$

and $I(q) = \frac{1}{\Delta q_\perp}\int_0^{\Delta q_\perp}I_0\big(\sqrt{q^2 + q_\perp^2}\big)\,\mathrm dq_\perp$
($\Delta q_\perp = 0$: no smearing).
""",
    Plot(kind="ff", q=(1e-2, 3.0), vary=(1, [0.0, 0.3])),
    history=["2026-11-18: Δq⊥ = 0 gave 0/0 in C (now the unsmeared limit)."],
    refs=[TEIXEIRA88], kw=["form factor", "sphere", "slit smearing", "fractal"],
    see=["ff_sphere", "sq_mass_fractal__exp__x_a__cut_off_"]))

SHEETS.append(mk(
    "ff_juelichcoreshell", "Jülich core-shell micelle",
    "Block-copolymer micelle model of the Jülich group: compact core, an inner shell and a star-like or parabolic "
    "corona with smooth interfaces, parametrised by molecular weights, mass densities and scattering lengths; result "
    "in absolute units (cm⁻¹).",
    {0: ("C: concentration", "g/cm³", "[0, ∞)"), 1: ("M_core: molar mass of the core block", "g/mol", "(0, ∞)"),
     2: ("M_brush: molar mass of the corona block", "g/mol", "(0, ∞)"),
     3: ("ρ_core: mass density of the core block", "g/cm³", "(0, ∞)"),
     4: ("ρ_brush: mass density of the corona block", "g/cm³", "(0, ∞)"),
     5: ("b_core: SLD of the core block", "cm⁻²", "ℝ"), 6: ("b_brush: SLD of the corona block", "cm⁻²", "ℝ"),
     7: ("N_agg: aggregation number", "–", "(0, ∞)"), 8: ("d₁⁺: thickness parameter of the inner shell", "Å", "[0, ∞)"),
     9: ("part23: fraction of corona material in shell 2", "–", "[0, ∞)"),
     10: ("d₂⁺: thickness parameter of shell 2", "Å", "[0, ∞)"), 11: ("d₃⁺: thickness parameter of the corona", "Å", "[0, ∞)"),
     12: ("σ₁: width of the core interface", "Å", "[0, ∞)"), 13: ("σ₂: width of interface 2", "Å", "[0, ∞)"),
     14: ("σ₃: width of the outer interface", "Å", "[0, ∞)"),
     15: ("part*: fraction of the star-like part", "–", "[0, ∞)"),
     16: ("γ: exponent of the star-like profile r^(−γ)", "–", "ℝ"),
     17: ("l_parabol: parabolic profile switch / length", "–", ""),
     18: ("f_brush: solvent fraction in the corona", "–", "[0, 1]"), 19: ("f_core: solvent fraction in the core", "–", "[0, 1]"),
     20: ("ρ_solv: SLD of the solvent", "cm⁻²", "ℝ")},
    r"""
The core volume follows from $N_{\rm agg}M_{\rm core}/(\rho_{\rm core}N_A)$ (with solvent fraction $f_{\rm core}$),
the corona volume from $N_{\rm agg}M_{\rm brush}/(\rho_{\rm brush}N_A)$. The radial profile consists of the core,
an inner shell, and a corona with a star-like $r^{-\gamma}$ or a parabolic profile, each interface smeared by a
Gaussian of width σ; the scattering amplitude is the Fourier transform of the contrast profile and the intensity
$I(q) = n\,A(q)^2$ with the number density from C, in cm⁻¹ (lengths in Å).
""",
    Plot(kind="ff", q=(1e-3, 0.5), unit="Å", vary=(7, [20.0, 200.0])),
    notes=["The parameter descriptions follow the C code; the plugin header gives only the names. The model is "
           "rarely used and documented here for completeness."],
    refs=[BERGSTROM99], kw=["form factor", "micelle", "block copolymer", "absolute units"],
    see=["ff_sphere_chains_rw_", "ff_coreshellmicrogel"]))

_PEGP = {0: ("R: vesicle radius (median)", "Å", "(0, ∞)"), 1: ("σ_R: width of the log-normal of R", "–", "[0, ∞)"),
         2: ("T: bilayer thickness (median)", "Å", "(0, ∞)"), 3: ("σ_T: width of the log-normal of T", "–", "[0, ∞)"),
         4: ("unused (Laplace version: σ_i, width of the inner interface)", "–", ""),
         5: ("unused (Laplace version: σ_o, width of the outer interface)", "–", ""),
         6: ("R_g: radius of gyration of a PEG chain", "Å", "(0, ∞)"),
         7: ("f_PEG,i: PEG lipids per lipid in the inner leaflet", "–", "[0, 1]"),
         8: ("f_PEG,o: PEG lipids per lipid in the outer leaflet", "–", "[0, 1]"),
         9: ("V_PEG: volume of a PEG chain", "Å³", "[0, ∞)"), 10: ("η_PEG: SLD of PEG", "cm⁻²", "ℝ"),
         11: ("V_head: volume of a head group", "Å³", "(0, ∞)"), 12: ("η_head: SLD of the heads", "cm⁻²", "ℝ"),
         13: ("V_tail: volume of the tails of one lipid", "Å³", "(0, ∞)"), 14: ("η_tail: SLD of the tails", "cm⁻²", "ℝ"),
         15: ("η_sol: SLD of the solvent", "cm⁻²", "ℝ")}
SHEETS.append(mk(
    "ff_vesicle_peg_piecew_const", "PEGylated vesicle",
    "Unilamellar lipid vesicle (inner heads, tails, outer heads) with PEG chains (Gaussian coils) grafted on both "
    "leaflets, log-normal radius and thickness; piecewise-constant SLD profile, or exponentially smeared interfaces "
    "in the Laplace version.",
    _PEGP,
    r"""
The tail layer of thickness T has the volume $V_t$; the number of lipids per leaflet is
$n = V_t/(2V_{\rm tail})$ and the head shells are as thick as needed to hold $nV_{\rm head}$. The amplitude is the
sum of the shell amplitudes (inner heads, tails, outer heads) with their contrasts, plus the PEG chains of both
leaflets ($n_iN = f_{PEG,i}n$, $n_oN = f_{PEG,o}n$) as random-walk brushes (Pedersen brush terms: self term with the
Debye function, chain–chain and chain–bilayer interference with $\psi = (1-e^{-q^2R_g^2})/(q^2R_g^2)$ and
$\mathrm{sinc}(q(R \pm T/2 \pm R_g))$). The intensity is averaged over the log-normal R (weight ∝ R⁴) and T.

* `ff_vesicle_peg_piecew_const_thin_approx` and `ff_vesicle_peg_gaussian_thin_approx` are copies of the
  piecewise-constant version in C (same result).
* `ff_vesicle_peg_laplace`: the three shells have exponentially smeared interfaces (widths σ_i, σ_o = p[4], p[5]);
  volumes and amplitudes are closed forms (Maple), the head thicknesses are found by a root search. The averages
  over R and T use 48-point Gauss–Hermite quadrature in ln R and ln T (C and port).
""",
    Plot(kind="ff", q=(1e-3, 0.5), unit="Å", vary=(8, [0.0, 0.2])),
    variants={"ff_vesicle_peg_piecew_const_thin_approx": "PEGylated vesicle (thin approximation; same as piecewise constant)",
              "ff_vesicle_peg_gaussian_thin_approx": "PEGylated vesicle (Gaussian thin approximation; same as piecewise constant)",
              "ff_vesicle_peg_laplace": "PEGylated vesicle with exponentially smeared interfaces"},
    notes=["The names _thin_approx and _gaussian_thin_approx promise approximations that the C code does not "
           "implement (they are copies of the piecewise-constant function).",
           "ff_vesicle_peg_laplace requires V_tail > 0."],
    history=[("2026-12-23 (ff_vesicle_peg_laplace, C): the log-normal averages use Gauss–Hermite quadrature (were "
              "integrals over the truncated ranges of find_LogNorm_int_range); V_tail = 0 is refused (the root search "
              "of the head thickness looped forever).")],
    refs=[PEDERSEN], kw=["form factor", "vesicle", "PEG", "liposome", "brush"],
    see=["ff_bilayered_vesicle", "ff_ellsh_sd_bilayergauss"]))

# ------------------------------------------------------------------------------------------- helix
_TR = r"""
All helices have pitch P and height H; the infinite-helix factor π/(qH) is replaced by the finite thin-rod factor
$H^2\big[2\,\mathrm{Si}(qH)/(qH) - \mathrm{sinc}^2(qH/2)\big]$. The layer-line sums run over
$n < qP/(2\pi)$ with $Q_n^2 = q^2 - (2\pi n/P)^2$ and $\varepsilon_0 = 1$, $\varepsilon_{n>0} = 2$.
"""
SHEETS.append(mk(
    "ff_round_helix", "Helices: two round strands, beads, fan blades",
    "Randomly oriented helical particles (Pringle & Schmidt): two helical strands with circular cross sections "
    "(round_helix), beads on a helix (beads_helix) and two wound blades (fan_helix); e.g. helical polymers, "
    "fibres and protein assemblies.",
    {0: ("r₁: radius of strand 1", "nm", "[0, ∞)"), 1: ("δ₁: helix radius of strand 1", "nm", "[0, ∞)"),
     2: ("r₂: radius of strand 2", "nm", "[0, ∞)"), 3: ("δ₂: helix radius of strand 2", "nm", "[0, ∞)"),
     4: ("α: phase shift of strand 2", "deg", "ℝ"), 5: ("P: pitch", "nm", "(0, ∞)"), 6: ("H: height", "nm", "(0, ∞)"),
     7: ("η₁: contrast of strand 1", "nm⁻²", "ℝ"), 8: ("η₂: contrast of strand 2", "nm⁻²", "ℝ"),
     9: ("η_solv", "nm⁻²", "ℝ")},
    r"""
**Round helix:**

$$
I \propto \sum_n\varepsilon_n\big|\beta_1J_n(\delta_1Q_n)\Lambda(r_1Q_n) + \beta_2J_n(\delta_2Q_n)\Lambda(r_2Q_n)e^{in\alpha}\big|^2
$$

($\beta_i = \pi r_i^2(\eta_i - \eta_{\rm solv})$ per length, $\Lambda(x) = 2J_1(x)/x$), times the thin-rod factor.

**Beads helix** (`ff_beads_helix`: R, D, n, –, –, P, H, η_b, –, η_solv): n beads of radius R per pitch on a helix
of diameter D: $\big(\frac nPV\Delta\eta\Phi(qR)\big)^2\sum_j\varepsilon_jJ_j^2\big(\frac{qD}{2}\sqrt{1-a_j^2}\big)$,
$a_j = 2\pi j/(qP)$.

**Fan helix** (`ff_fan_helix`: R, a, ω, φ, –, P, H, η_h, –, η_solv): two blades (annular sectors from aR to R of
opening ω, separated by φ) wound with pitch P; the radial Bessel integrals $\int_{aR}^R rJ_n(\kappa_nr)\,\mathrm dr$
by Gauss–Legendre.
""" + _TR,
    Plot(kind="ff", q=(1e-2, 5.0), vary=(5, [3.0, 10.0])),
    variants={"ff_beads_helix": "Beads on a helix", "ff_fan_helix": "Fan helix (two wound blades)"},
    history=["2026-11-24: beads_helix and fan_helix carried an extra factor H²; round_helix dropped the n = 0 term at "
             "q = 0, fan_helix returned 0 and beads_helix NaN there (C fixed)."],
    refs=[PS71], kw=["form factor", "helix", "fibre"],
    extra_plots=[("cmp", "Round, beads and fan helix with their default parameters.",
                  curves([("ff_round_helix", "round helix", None), ("ff_beads_helix", "beads helix", None),
                          ("ff_fan_helix", "fan helix", None)],
                         np.logspace(-2, np.log10(5.0), 250), _Q, r"$I(q)$"), (5.2, 3.2))],
    see=["ff_superhelices_straight", "ff_supertoroid_helix_opo"]))

SHEETS.append(mk(
    "ff_superhelices_straight", "Thin helical line and coiled superhelix",
    "Form factor of an infinitely thin helical line (straight helix of radius R₁, pitch P and height H), and of a "
    "thin helix wound around a larger helix (coiled superhelix), from the Debye integral over the contour.",
    {0: ("R₁: helix radius", "nm", "[0, ∞)"), **{i: ("unused", "–", "") for i in range(1, 5)},
     5: ("P: pitch", "nm", "(0, ∞)"), 6: ("H: height", "nm", "(0, ∞)"),
     **{i: ("unused", "–", "") for i in range(7, 10)}},
    r"""
**Straight** (`ff_superhelices_straight`): with the contour length L and the distance Ψ(w) of two points a contour
length w apart,

$$
I(q) = \int_0^L 2(L-w)\,\frac{\sin q\Psi(w)}{q\Psi(w)}\,\mathrm dw,\qquad I(0) = L^2 .
$$

**Coiled** (`ff_superhelices_coiled`: R₁, R₂, –, N, –, P, turns): a thin helix of radius R₁ with N turns per turn of
the big helix (radius R₂, pitch P), for `turns` turns of the big helix:
$I = \iint|\mathbf r'(\gamma_1)||\mathbf r'(\gamma_2)|\,\mathrm{sinc}(q|\mathbf r(\gamma_1) - \mathbf r(\gamma_2)|)\,
\mathrm d\gamma_1\mathrm d\gamma_2$ with the explicit positions in the Frenet frame of the big helix.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(0, [0.5, 4.0])),
    variants={"ff_superhelices_coiled": "Coiled superhelix (thin helix around a helix)"},
    history=["2026-11-24: superhelices_coiled used the pitch angle atan(R₂/(2πP)) instead of atan(2πR₂/P) and "
             "sin(γ₁ − γ₂) instead of sin(N(γ₁ − γ₂)) (C fixed)."],
    refs=[PS71], kw=["form factor", "helix", "thin objects"], see=["ff_round_helix", "ff_rod"]))
