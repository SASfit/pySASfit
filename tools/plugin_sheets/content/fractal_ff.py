"""Sheets of the form factors of the plugins fractal_obj (13) and fractal_series (3).
Port: pysasfit.studio.ports.fractals."""

import numpy as np

from ..model import Plot, Ref
from .common import curves, mk

TEIXEIRA88 = Ref("Teixeira, J. (1988). Small-angle scattering by fractal systems. J. Appl. Cryst. 21, 781–785.",
                 doi="10.1107/S0021889888000263")
FB67 = Ref("Fisher, M. E. & Burford, R. J. (1967). Theory of critical-point scattering and correlations. I. The "
           "Ising model. Phys. Rev. 156, 583–622.", doi="10.1103/PhysRev.156.583")
LIN90 = Ref("Lin, M. Y., Klein, R., Lindsay, H. M., Weitz, D. A., Ball, R. C. & Meakin, P. (1990). The structure "
            "of fractal colloidal aggregates of finite extent. J. Colloid Interface Sci. 137, 263–280.",
            doi="10.1016/0021-9797(90)90061-R")
SORENSEN01 = Ref("Sorensen, C. M. (2001). Light scattering by fractal aggregates: a review. Aerosol Sci. Technol. "
                 "35, 648–687.", doi="10.1080/02786820117868")

SHEETS = []
_Q = r"$q$ [nm$^{-1}$]"
_FR = {0: ("R_g: radius of gyration of the aggregate", "nm", "(0, ∞)"),
       1: ("D: fractal dimension", "–", "(1, 3]"), 2: ("I₀: forward intensity", "–", "ℝ")}

_CMP = curves([(n, lab, lambda p: [10.0, 2.0, 1.0]) for n, lab in
               (("ff_massfractexp", "exponential cut-off"), ("ff_massfractgauss", "Gaussian cut-off"),
                ("ff_fisher_burford", "Fisher–Burford"), ("ff_dlcaggregation", "DLCA"),
                ("ff_rlcaggregation", "RLCA"), ("ff_aggregate__overlapsph_cut_off_", "overlapping spheres"))],
              np.logspace(-2, np.log10(10.0), 300), _Q, r"$I(q)$")

SHEETS.append(mk(
    "ff_massfractexp", "Mass-fractal aggregates with a cut-off function",
    "Form factors of mass-fractal aggregates with fractal dimension D and radius of gyration R_g, for several "
    "cut-off functions of the pair correlation (exponential, Gaussian, overlapping spheres, exp(−x^α)) and the "
    "Fisher–Burford, DLCA and RLCA approximants; the power law q^(−D) is reached for q R_g ≫ 1.",
    _FR,
    r"""
All functions have $I(0) = I_0$ and the Guinier radius $R_g$.

| function | I(q)/I₀ |
|---|---|
| `ff_massfractexp` | $\dfrac{\sin\big((D-1)\arctan q\xi\big)}{(D-1)\,q\xi\,(1+q^2\xi^2)^{(D-1)/2}}$, $\xi^2 = \dfrac{2R_g^2}{D(D+1)}$ (exponential cut-off, Teixeira) |
| `ff_massfractgauss` | ${}_1F_1\big(\tfrac D2; \tfrac32; -\tfrac{q^2R_g^2}{D}\big)$ (Gaussian cut-off) |
| `ff_fisher_burford` | $\big(1 + \frac{2}{3D}q^2R_g^2\big)^{-D/2}$ |
| `ff_dlcaggregation` | $\big(\sum_iC_i(qR_g)^{2i}\big)^{-D/8}$, $C = 1, \frac{8}{3D}, 2.5, -1.52, 1.02$ (DLCA) |
| `ff_rlcaggregation` | the same with $C = 1, \frac{8}{3D}, 3.13, -2.58, 0.95$ (RLCA) |
| `ff_aggregate__overlapsph_cut_off_` | $\int_0^{2\xi}V(x)\,x^{D-1}\frac{\sin qx}{qx}\mathrm dx$ normalised, $V$ the overlap volume of two spheres, $\xi^2 = \frac{(D+2)(D+5)}{2D(D+1)}R_g^2$ |
| `ff_aggregate__exp__x_a__cut_off_` | $\dfrac{\int_0^\infty Dx^{D-1}e^{-(x/\xi)^\alpha}\frac{\sin qx}{qx}\mathrm dx}{\xi^D\,\Gamma(D/\alpha)\,D/\alpha}$ (parameters ξ, D, I₀, α) |
""",
    Plot(kind="ff", q=(1e-2, 10.0), vary=(1, [1.5, 2.5])),
    variants={"ff_massfractgauss": "Mass fractal with Gaussian cut-off",
              "ff_fisher_burford": "Fisher–Burford mass fractal",
              "ff_dlcaggregation": "DLCA aggregate", "ff_rlcaggregation": "RLCA aggregate",
              "ff_aggregate__overlapsph_cut_off_": "Aggregate with overlapping-sphere cut-off",
              "ff_aggregate__exp__x_a__cut_off_": "Aggregate with exp(−(x/ξ)^α) cut-off"},
    notes=[("The two aggregate functions are integrated at all q (Gauss–Jacobi panel at 0, Gauss–Legendre panels "
            "resolving sin qx beyond), in C and in the port.")],
    history=["2026-11-18: massfractgauss overflowed for large q R_g (Kummer transformation now) (C fixed).",
             ("2026-12-23: the two aggregate functions extrapolated the power law (qξ)^−D beyond qξ = 100 (exp^α) and "
              "50 (overlapping spheres) in C, which lost the cut-off corrections; C now integrates at all q like the "
              "port (agreement 10⁻¹¹) and no longer writes q and ξ into the caller's parameters.")],
    refs=[TEIXEIRA88, FB67, LIN90, SORENSEN01], kw=["form factor", "fractal", "aggregate"],
    extra_plots=[("cmp", "The six (R_g, D, I₀) cut-off functions for R_g = 10 nm, D = 2.", _CMP, (5.2, 3.4))],
    see=["ff_beaucage_exppowlaw", "ff_fractal_series1"]))

SHEETS.append(mk(
    "ff_two_attached_spheres", "Two attached spheres",
    "Two touching spheres of radii R₁ and R₂ and different contrasts (e.g. Janus or dumbbell particles, "
    "heterodimers), randomly oriented; the _w_distr version has log-normal distributions of both radii.",
    {0: ("R₁: radius of sphere 1 (median)", "nm", "[0, ∞)"), 1: ("unused (w_distr: σ₁)", "–", "[0, ∞)"),
     2: ("R₂: radius of sphere 2 (median)", "nm", "[0, ∞)"), 3: ("unused (w_distr: σ₂)", "–", "[0, ∞)"),
     4: ("η₀: SLD of the solvent", "nm⁻²", "ℝ"), 5: ("η₁: SLD of sphere 1", "nm⁻²", "ℝ"),
     6: ("η₂: SLD of sphere 2", "nm⁻²", "ℝ")},
    r"""
With $f_i = (\eta_i - \eta_0)\frac{4\pi}{3}R_i^3\Phi(qR_i)$:

$$
I(q) = f_1^2 + f_2^2 + 2f_1f_2\,\frac{\sin q(R_1+R_2)}{q(R_1+R_2)} .
$$

`ff_two_attached_spheres_w_distr` averages over independent log-normal distributions of R₁ and R₂ (medians R₁, R₂,
widths σ₁, σ₂).

**Dumbbell of core-shell spheres** (`ff_dumbbellshell`: R, ΔR, L, η_c, η_sh): two equal core-shell spheres at the
centre distance $R_{12} = 2(R + \Delta R) + L$: $I = 2A^2\big(1 + \mathrm{sinc}(qR_{12})\big)$.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [1.0, 5.0])),
    variants={"ff_two_attached_spheres_w_distr": "Two attached spheres with log-normal radii",
              "ff_dumbbellshell": "Dumbbell of two core-shell spheres"},
    history=["2026-11-18: two_attached_spheres_v used 4/.3 instead of 4/3; the w_distr version used the median of R1 "
             "for both distributions (C fixed)."],
    refs=[], kw=["form factor", "dimer", "Janus", "sphere"], see=["ff_doubleshellchain", "ff_sphere"]))

SHEETS.append(mk(
    "ff_doubleshellchain", "Linear chain or tetrahedral cluster of double-shell spheres",
    "Clusters of n equal double-shell spheres (core plus two shells, the outer one possibly solvated): a linear "
    "chain (doubleshellchain) or up to five spheres in two face-sharing tetrahedra (tetrahedrondoubleshell).",
    {0: ("R_c: core radius", "nm", "[0, ∞)"), 1: ("ΔR₁: thickness of shell 1", "nm", "[0, ∞)"),
     2: ("ΔR₂: thickness of shell 2", "nm", "[0, ∞)"), 3: ("L: gap between neighbouring spheres", "nm", "ℝ"),
     4: ("η_c", "nm⁻²", "ℝ"), 5: ("η₁", "nm⁻²", "ℝ"), 6: ("η₂", "nm⁻²", "ℝ"), 7: ("η_sol", "nm⁻²", "ℝ"),
     8: ("x_sol,sh2: solvent fraction in shell 2", "–", "[0, 1]"),
     9: ("n: number of spheres (chain: non-integer n interpolates; tetrahedron: 1–5)", "–", "[1, ∞)")},
    r"""
With the double-shell amplitude A(q) and the centre distance $R_{12} = 2(R_c + \Delta R_1 + \Delta R_2) + L$:

$$
I(q) = A^2\sum_{i,j}\frac{\sin(qr_{ij})}{qr_{ij}},
$$

$r_{ij} = |i-j|R_{12}$ for the chain (non-integer n: $(1-w)S(\lfloor n\rfloor) + wS(\lfloor n\rfloor + 1)$), and the
distances of the cluster for the tetrahedral version (sphere 5 on the face opposite sphere 4, so that the pair 4–5
is $\sqrt{8/3}R_{12}$ apart).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(9, [1.0, 6.0])),
    variants={"ff_tetrahedrondoubleshell": "Tetrahedral cluster of double-shell spheres"},
    history=["2026-11-18: doubleshellchain summed only the last row of the pair matrix for non-integer n; the "
             "tetrahedron used √(6/3) R12 for the pair 4–5, which is not realisable in 3D (C fixed)."],
    refs=[], kw=["form factor", "cluster", "chain", "core-shell"],
    see=["ff_two_attached_spheres", "sq_cluster__linear_chain_"]))

SHEETS.append(mk(
    "ff_stackdiscs", "Stack of discs",
    "Randomly oriented stack of n coated discs (core thickness t, layers h on both faces, radius R) with mean "
    "spacing D and Gaussian stacking disorder σ; e.g. clay tactoids or stacked bilayer discs.",
    {0: ("R: disc radius", "nm", "[0, ∞)"), 1: ("t: core thickness", "nm", "[0, ∞)"),
     2: ("h: thickness of the layer on each face", "nm", "[0, ∞)"), 3: ("n: number of discs", "–", "[1, ∞)"),
     4: ("η_c: contrast of the core", "nm⁻²", "ℝ"), 5: ("η_l: contrast of the layers", "nm⁻²", "ℝ"),
     6: ("σ: standard deviation of the spacing (≠ 0)", "nm", "(0, ∞)"), 7: ("D: mean spacing", "nm", "[0, ∞)")},
    r"""
For the angle θ between q and the stack axis ($c = \cos\theta$):

$$
A = \eta_l\big(V_tF_t - V_cF_c\big) + \eta_cV_cF_c,\quad F_t = \mathrm{sinc}\big(q(\tfrac t2 + h)c\big)\Lambda(qR\sin\theta),\
F_c = \mathrm{sinc}\big(\tfrac{qt}{2}c\big)\Lambda(qR\sin\theta),
$$

$V_t = \pi R^2(t+2h)$, $V_c = \pi R^2t$, and the 1D paracrystal factor of the stack

$$
S_n = 1 + \frac2n\sum_{k=1}^{n-1}(n-k)\cos(kDqc)\,e^{-k(qc\sigma)^2/2},
$$

$$
I(q) = \int_0^1A^2\,S_n\,\mathrm dc ,\qquad I(0) = nA(0)^2
$$

(non-integer n interpolates), i.e. the intensity of one stack of n discs; $S_n(0) = n$.

**Relation to SasView.** sasmodels' `stacked_disks` is the same model per disc, i.e. n times this intensity for the
same contrasts, and it multiplies its `sigma_d` by the spacing (its σ is relative to D despite the Å unit): with
`sigma_d` = σ/D the two agree to $10^{-10}$.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(3, [1.0, 10.0])),
    refs=[], kw=["form factor", "stack", "disc", "lamellar"],
    see=["ff_disc_sd_homoxs", "sq_paracrystal_1d_random"]))

SHEETS.append(mk(
    "ff_fractal_series1", "Polydisperse Lorentzian (fractal series) form factor",
    "Scattering of a population of scatterers with Lorentzian-squared (exponential-correlation) form factors whose "
    "sizes follow one, two or three power-law size distributions, giving surface- or mass-fractal-like power laws "
    "between the cut-offs.",
    {0: ("N: amplitude", "–", "ℝ"), 1: ("R_g,min: lower size cut-off", "nm", "(0, ∞)"),
     2: ("fd₁: exponent of the size distribution x^(−1−fd)", "–", "ℝ"), 3: ("R_g,max: upper size cut-off", "nm", "(0, ∞)")},
    r"""
$$
I(q) = \int_{x_{\min}}^{x_{\max}}SD(x)\,\frac{x^6}{(1+q^2x^2)^2}\,\mathrm dx,
$$

with the power-law size distribution $SD \propto x^{-1-fd}$ of {ref}`sd_fractal_series1` (one piece), or two
(`ff_fractal_series2`: x_min, fd₁, x₁₂, fd₂, x_max) or three (`ff_fractal_series3`) pieces that are continuous at the
break points, with total amplitude N. The integral is computed directly (the C code uses closed forms for
fd = 1…8, series and ₂F₁).
""",
    Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [1.5, 2.5])),
    variants={"ff_fractal_series2": "Fractal series form factor, two power-law pieces",
              "ff_fractal_series3": "Fractal series form factor, three power-law pieces"},
    refs=[], kw=["form factor", "fractal", "polydisperse"], see=["sd_fractal_series1", "ff_massfractexp"]))
