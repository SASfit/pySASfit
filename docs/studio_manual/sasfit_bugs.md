(sasfit_bugs)=
# Bugs found in the SASfit plugins

This page lists the errors found in the C code of SASfit (plugins and `libsasfit`) while the functions were ported to
Python and while the {doc}`reference sheets <functions/index>` were written (November–December 2026). An error is
listed here when the C function gave a **wrong result**, for example a wrong formula, parameter or normalisation, a
missing factor, a crash or an undefined value, or when it changed data it does not own. Losses of precision,
cancellation, missing series and integration problems of otherwise correct formulas are listed in
{doc}`sasfit_numerics`.

All errors listed below are fixed in the SASfit sources (`SASfitGit/src`) unless the entry says otherwise. The fixes only
take effect after the plugins (and, where noted, `libsasfit`) have been **rebuilt**. Results computed with an older
SASfit build can differ by the amounts given. The Python ports (`pysasfit.studio.ports`) compute the corrected result. Some
of them can reproduce the old behaviour with `c_compat=True` (see {doc}`python_ports`).

## Patches

The fixes are collected in patch files in `SASfitGit/src/patches_*`, which apply in this order:

| patch | date | content |
|---|---|---|
| rings_gGc, shear_rept_netw, shearflow1_I0 | 2026-11-17 | rings, deformed polymers, networks, reptating chain, shear flow |
| batch 1 – 3, pearls, ribbon (5) | 2026-11-18 | spheres, chains, stars, non-particulate, pearls, micelles, fractals, ribbon, `libsasfit` sphere/Gauss kernels |
| 6, 7 | 2026-11-23 | fuzzysphere, gen_exp_sphere, stochastic models; worms, micelles with worm chains |
| 8 – 11 | 2026-11-24 | thin objects, cylinders, ellipsoidal shells, triaxial ellipsoids, branched polymers, helices, fuzzy cylinders, distributions, peaks |
| 15a – 15n | 2026-11-24 … 12-10 | the remaining plugins (peaks, size distributions, liquids, lattices, oriented objects, magnetic, micelles, profiles) |
| 15o | 2026-12-10 | `sasfit_ff.c` kernel selector, copolymer micelle, local planar micelles |
| 15p, 15q | 2026-12-11/12 | templates filled; Boolean models at q = 0 |
| 15r | 2026-12-12 | `_v` statistics of all size distributions |
| 15s | 2026-12-12 | polymer_confined |
| 15t – 15w | 2026-12-12/13 | hard spheres, square wells, sticky hard spheres |
| 15x | 2026-12-13 | RMSA, one and two Yukawa |
| 15y | 2026-12-13 | fractal structure factors |
| 15z, 15z2 | 2026-12-13 | multi-lamellar structure factors; ordered systems (headers only) |
| 15z3 – 15z7 | 2026-12-13 | polymer chains, stars, rings, worm-like chains, PS3 with excluded volume |
| 15z8 – 15z10 | 2026-12-18 | branched polymers, confined chains, Hammouda branched, deformed polymers, networks, reptating chain |
| 15z11 | 2026-12-19 | shear flow (shearflow, shearflow_polymers_lin), randomly oriented stretched gGc |
| 15z12 | 2026-12-19 | shearflow_lin_g2 normalised; R_g convention of the ring shear-flow functions in the headers |
| (edited in place, no patch) | 2026-12-23 | two Yukawa root search; fixes of the Python ports carried over to C (generalized distributions `_ampl_`, guwelop, vesicle_peg_laplace, Frielinghaus th36 in double precision incl. `libsasfit`; precision items in {doc}`sasfit_numerics`); `libsasfit` DISC+Chains(RW)_Lc/_nagg factor 2; thin spheroidal shells (`libsasfit`, thin_objects, EllULV of local_planar_micelles) as the thin limit of `ff_ellipsoidal_shell_0`; `libsasfit` ELL+Chains(RW) surface and _Nagg 4/3; one and two Yukawa: K clamped at ±10⁻⁴, root selection for small K (`2Y_utility.c`, `2Y_OneYukawa.c`, `2Y_TwoYukawa.c`, the three wrappers) |
| (edited in place, no patch) | 2026-12-24 | paracryst_hex_cyl: factor 2 in the cylinder amplitude (`sasfit_ff_paracryst_hex_cyl_perp.c`); ribbon: `peaks_ribbon_w_sd` renamed to `ff_ribbon_w_sd` |

## Errors that affect many functions

- **Scratch values in the caller's parameters (thread safety).** Many plugins stored intermediate values (q, ψ, α,
  β, a counter, …) in `param->p[MAXPAR-k]` of the parameter block they were given. This is not safe: with a parameter
  block shared between threads, or with nested calls, the values are overwritten. In two cases the stored values also
  changed fitted parameters: two Yukawa swapped K₁ and K₂ and wrote φ back to `p`, and GH overwrote R and η.
  - Fixed by working on a local copy (`sasfit_init_param` + `memcpy`) in: hard sphere GH, two Yukawa, fractal structure
    factors (exp^α and overlap-sphere cut-offs, nn, DLCA, RLCA, random flight), multi-lamellar `_sd`, rings
    BMB/BZ, broken worm star, worm-like chains (all six wrappers), f-functional polycondensate, Dolgushev–Krutyeva,
    deformed polymers, deformed networks, the reptating chain and (2026-12-23) the `libsasfit` ELL+Chains(RW), _Rc
    and _Nagg (they wrote R_core … q into p[10..15] of the caller).
  - The thin_objects worm functions themselves still use scratch slots. Their callers now pass a copy.
- **Stale ψ checks.** The WE networks, the reptating chain and the deformed rings checked `psi < 0` on the scratch value
  before it was set, that is on the ψ of the previous call, and they rejected θ₀ < 0. Now any angle is accepted (only
  ψ − θ₀ matters).
- **Uninitialised sub-parameter blocks.** The errors of inner functions were lost, or random scratch values were
  used. Affected: the deformed rings, porodcylinder_v2, Pcs:BilayerGauss, generalized_form_factor (σ ≠ 0) and the rod
  parameters of the lattice code.
- **Errors of sub-functions not passed on.** clusteryukawa, oneyukawa_on_fractal and extended_cluster returned S = 0
  without an error message. The error is now passed on.
- **Integer division.** `8/3/M_PI` style expressions gave wrong constants: Gaussian chain `_v` used ρ = 2/√π instead
  of 8/(3√π), so V was 2.37× too large; ellipsoidal micelles `_nagg` used 4/3 = 1; two_attached_spheres used `4/.3`;
  opo_utils had a 1/3 = 0.
- **`abs()` of a double.** This truncates to an integer. It was found in the sheared-object orientation distributions
  (θ truncated to 0 or 1), the stochastic models (|asin g| < 1 gave γ = 0) and the Boucher profiles of pcs_fuzzy_cyl.
- **Thread-unsafe globals and caches.** The ORPA cache, the RFA warm start, the two-Yukawa coefficients and splines,
  and the opo/ordered-systems data were global. They are now `SASFIT_THREAD_LOCAL` or passed through the call.

## Spheres, shells, vesicles

- **ff_multilamellar_vesicle `_v`** returned a radius instead of a volume.
- **ff_kratkysphere:** Δq⊥ = 0 gave 0/0.
- **rnd_multilamellar_vesicle (libsasfit template):** t_sol was used as the shell thickness in the radii, the
  displacement index was wrong and the size average was truncated at ±2σ. It is now in the plugin, with an exact
  displacement average.
- **sphere_smooth_interface+R^-a_Nagg:** rho_solv was used as σ, and the smoothing factor was applied after F_c had
  been computed. It now has its own σ parameter.
- **vesicle_peg:** `=` instead of `==` in a condition.
- **vesicle_peg_laplace (2026-12-23):** V_tail = 0 was accepted and made the head-thickness root search loop forever
  (start value 0/0 = NaN). V_tail ≤ 0 is now refused (C and port).
- **bilayered_vesicle, rnd_multilamellar_vesicle(_2), spheroid_w_dbl_sz_distr:** these were templates that returned
  0 or 1. They are implemented now.

## Fuzzy spheres and profiles

- **LinShell2:** the macro `R1 RTOT-DR` was not parenthesised. `_v` returned 0 (now the outer volume).
- **gen_gauss_sphere:** the fallback after a GSL error read an uninitialised value and kept only the Gaussian term.
- **pcs_fuzzy_cyl:**
  - boucher_cyl_f did not set q;
  - the σ index of profile_fuzzy_cyl was wrong, Δη was not parenthesised (η_sol dropped) and was applied twice, and r
    was clobbered;
  - the SLD indices of profile_linsh_cyl were p[3..6] instead of p[5..8];
  - linsh_cyl_v was 0;
  - the dist index of rc_exp_sh_cyl_v was shifted.
- **metalog/t_r_y profile form factors:**
  - the metalog transforms multiplied by m(y) instead of 1/m;
  - N·(1 − CDF) was mixed up with N − CDF;
  - RSCALE was missing;
  - the fgld plateau volume was wrong;
  - w_l_e PcsCyl was still a template.

## Cylinders, discs, ellipsoids

- **ff_cylinder_f** did not set q, so it returned the amplitude of a previous q.
- **ellcylshell1/2 (ε ≠ 1):** the orientation average weighted A² with sin α/(4π) although `sasfit_orient_avg` is
  already uniform in cos α. The result was about 1/(4π) too small and discontinuous at ε = 1.
- **cylshell2_v, ellcylshell2_v** forgot the caps (now L + 2t). In **flatcylinder**, `_f` and `_v` were swapped.
- **torus:** the core integral started at R − a < 0 for a > R.
- **ellipsoidal_shell:**
  - _re and _re_t scaled the polar instead of the equatorial radius;
  - _re_v had wrong coefficients, _2t_v returned 0, _0_v returned the core volume;
  - spheroid_V put R_e into the polar axis, so the volume was not V.
- **triax_ellip_shell:** the base function and `_f` read a third cubature coordinate for σ = 0 and integrated ν
  without the log-normal weight. The `_v` functions used a stale ν, ignored `dist`, and `_t_v` had the wrong formula.
- **Thin objects:**
  - ff_pcs_ellcylsh: the α integral was not divided by π/2 for ε ≠ 1, so it was π/2 too large;
  - worm_ps1/ps2/ps3_sd_ellcylsh passed their own parameter vector to Pcs, so lb was used as σ_t of the thickness
    distribution;
  - the Kholodenko variant read the contrasts one slot too early;
  - ff_disc_sd_homoxs used R0/2 as the radius;
  - pcs_bilayergauss_f was a stub, and the ellsh `_v` returned 0.
- **local_cyl_micelle (18 functions, from libsasfit):**
  - ROD+R^-a self term normalisation;
  - ROD+Exp read the solvent fraction from p6 in the plain variant, and Nagg = n_agg·H instead of n_agg·S;
  - rods gave NaN at q = 0, and very_long_cyl_w_gauss_chains returned 1.
- **local_planar_micelles:** all 12 functions were stubs; they are implemented now.
- **Thin spheroidal shells (fixed 2026-12-23):** `libsasfit` EllSh+SD+homoXS and EllSh+SD+homoXS(S), and the
  thin_objects functions `ff_ellsh_sd_homoxs`, `ff_ellsh_sd_bilayergauss` and `sq_p__q___thin_ellipsoidal_shell`.
  - The amplitude was S j0(q r(α)), the thin limit of a shell whose thickness grows with the radius (homothetic).
    For ε ≠ 1 it differed from `ff_ellipsoidal_shell_0` with a thin shell by up to a factor 2 near the minima.
  - S was not the surface of the spheroid (ε/e instead of ε²/e, ae/tan instead of ae/sin), also in the R₀(S) of the
    (S) variants.
  - Now the amplitude per thickness is the limit t → 0 of the shell between (R, R, εR) and (R+t, R+t, εR+t) of
    `ff_ellipsoidal_shell_0`: F = V′Φ(x) + 3V(r′/r)(j₀(x) − Φ(x)), with V = 4π/3·εR³, V′ = 4π/3·R²(1 + 2ε),
    Φ(x) = 3(sin x − x cos x)/x³, x = qR(sin²α + ε²cos²α)^{1/2} and r r′ = R²(ε cos²α + sin²α). A series is used for
    x < 0.1. The ellsh `_v` is the same V′R²t.
  - For a sphere the result is unchanged.
  - The `libsasfit` (S) variant returned 0 for σ_S = 0, because it read R from an unset parameter slot.
  - C and port agree to 10⁻¹⁵ for σ = 0. The thin limit agrees with `ff_ellipsoidal_shell_0` to O(t/R).
  - The cheaper choice was taken: the exact amplitude of a thin layer of uniform thickness (a surface integral for
    each orientation) would be 50–360× slower. The new amplitude is within 3 % of it for 0.5 ≤ ε ≤ 1.25 and within
    about 10 % (ε = 0.3, 2) to 16 % (ε = 3) near the first minimum; the old one was up to a factor 2 off.
  - The P′ of the three EllULV+Chain(RW) functions of local_planar_micelles uses the same amplitude, normalised to 1 at
    q = 0 (was [sin u/u]², the homothetic form).
- **libsasfit DISC+Chains(RW)_Lc and _nagg (fixed 2026-12-23):** all three DISC functions put the chains on both
  faces, N = 2·S·n_agg (n_agg per face), so the core of thickness L_core holds 2·n_agg core blocks per face area:
  L_core(1 − x) = 2·n_agg·V_core, as in the plain variant and the local_planar_micelles plugin. _Lc and _nagg used
  n_agg·V_core = L_core(1 − x). _Lc had twice the chains and twice the core amplitude, so I(0) was 4× too large.
  _nagg had a core half as thick with all the material in it, so I(0) was right and the shape wrong for qL_core ≳ 1
  (up to 30 % at 0.05–0.5 nm⁻¹). Checked with pySEBpolymers (SolidCylinder with Gaussian chains on both faces,
  d = 0): after the fix all three agree with the scattering equations, I(0) exactly
  (`tests/studio/test_disc_chains_seb.py`).
- **Paracrystalline hexagonal cylinders, ff_paracryst_hex_cyl_perp/_rnd (fixed 2026-12-24 in C and port):** the
  cylinder amplitude was πR²J₁(qR)/(qR) (`sasfit_jinc` = J₁(x)/x), half the cross-section amplitude
  2π∫₀^R ρJ₀(qρ)dρ = πR²·2J₁(qR)/(qR), so the intensity was 4 times too small. Found by the cross-checks
  (2026-12-23): without lattice order (Z = 1) the function was ¼ of ff_pcs_homogeneouscyl with unit contrast; now
  they agree to rounding. The SASfit manual gave the same half amplitude (corrected, see below). C and port agree
  to 10⁻¹¹.

## Oriented primitive objects, lattices, anisotropic

- **opo:**
  - ellipsoid random `_f`;
  - parallelepiped b/c;
  - superegg axis;
  - superellipsoid random `_f`;
  - spheroid sz formula.
- **Hexahedra, icosahedra:** these were templates; they are implemented now.
- **ordered_particle_systems:** the Pearson azimuthal normalisation in ops_utils.c and the uninitialised rod parameters.
- **sheared_objects (2026-11-17):**
  - θ ∈ [0, π/2], φ ∈ [0, π] is a quarter of the sphere, but only one function multiplied by 4, and the cylinder amplitude
    had an extra factor 2;
  - Hayter–Penfold missed the half with γ₋, and the spheroid version never set γ;
  - pOnsager used cos(x) instead of cos(θ) for κ > 10;
  - the Heaviside θ range was wrong for |κ| > 2/π;
  - the Boltzmann φ limits were never set;
  - pLegendre wrote into Pl[7];
  - sheared_cylinders__legendre_ did not compile and was not exported.

## Polymers

- **Gaussian chains:** gauss/2/3 `_f` used (1 − e^{+u})/u; `_v` integer division (see above). The `_f` of
  generalized_gaussian_coil_3 returned 0. gauspoly accepted Mn = 0 and Mw < Mn (NaN).
- **Stars:**
  - dozierstar with ν = 1 lost the factor exp(−q²R_g²/3);
  - dozierstar2 returned I₀ at q = 0, but the limit is I₀(f − 1 + Γ(1 + μ))/f;
  - gauss_exvol_star overwrote its parameter p[3];
  - divisions by zero were possible at f = 2/3 (benoit), f = 0 (polydisperse) and ν = 0 (dozier2).
- **Rings:**
  - the daisy ring had I₀ twice (I₀³ scaling);
  - the twisted ring used exp(−u(j − 1)/2) instead of exp(−u²(j − 1)/2), u = qR_g (Burchard, Michel & Trappe 1996, eq. 30).
- **Worm-like chains (PS method 3 with excluded volume, L > 4l_b):** R_g² = α²·R_g0² was used instead of α²·Ll_b/6
  (Pedersen & Schurtenberger 1996; Chen et al. 2006). This made up to 22 % difference at L = 5l_b.
- **Branched polymers:**
  - the comb 0/0 fallbacks returned NaN or 2I₀/x²;
  - the ideal dendrimer read past its table at g = 9, and the table skipped the dendrimer with 45 segments, so g = 4 … 9
    were really 5 … 10 shells;
  - f-functional polycondensate types 0 and 1 used ⟨S²⟩ = σ²/(2(1 − α(f − 1))) instead of the z-average of the
    cascade theory, and type 1 lacked the self term of the units;
  - f-functional polycondensate types 2 and 3 were not multiplied by I₀.
- **Hammouda's branched polymer (documented, not changed):** the parameter R_g is R_gB of Hammouda's eq. 23. The true
  radius of gyration is R_g·√(c(c + 1)/2).
- **Confined chains (Dolgushev–Krutyeva):**
  - the integral covered half of the symmetric square without the factor 2 (I(0) = I₀/2);
  - the transverse distance had the coefficient 1 instead of 2 at cosh a (A < 0, I(q) grew with q);
  - a = √(2N/3)·l/d instead of √(8/3)·Nl/d;
  - the discrete eigenvectors were cos(pπn/N) instead of cos(pπ(n − ½)/N).
- **Pearl necklaces:**
  - the Ψ series coefficient was 1/240 instead of 1/280;
  - the `fabs(qb<1e-6)` typo;
  - _ext used rods of length l + 2R in the rod–rod terms (35 % off; rewritten);
  - the normalisation changed to I(0) = (m β_r + N β_s)²;
  - linear_pearls was normalised by N·V (SasView convention; now SASfit's (Δη N V)²).
- **tetrahedrondoubleshell:** the fifth sphere was at √(6/3)·R₁₂ (not realisable in 3D); now √(8/3)·R₁₂.
- **two_attached_spheres:** `4/.3`, and the R2_MU mix-up; `_f`/`_v` of the size-distribution variant used the median of
  R₁ for both radii.
- **doubleshellchain:** only the last row was summed for non-integer n.
- **Shear flow (2026-11-17):**
  - polymer_under_shearflow divided the sector mean by 2Δ (result halved) and averaged over θ₀ ± Δθ₀/4 instead of
    ± Δθ₀/2 (also ring_under_shearflow);
  - ring_under_shearflow2 did not divide by the sector width;
  - polymer_under_shearflow1 read ψ from p[7] instead of p[2];
  - the *1 functions had no I₀, and ring1 had the weight (1 − x) instead of 2(1 − x);
  - all nine shear-flow functions wrote q, ψ, the Euler angles and the slopes into p[MAXPAR−1 …] of the caller (not reentrant; local copy since 2026-12-19);
  - ring_under_shearflow2 accepted f > 1/2, where its piecewise path t(x) is not defined (now rejected);
  - polymer_under_shearflow did not check ν > 0, shearflow_lin* did not check |f_p| ≤ 1.
  - shearflow_lin_g2: the Legendre weight 1 + 5/2 P2 P₂ + 9/2 P4 P₄ is normalised for sin ψ dψ but was averaged with dψ/π, so I(0) = I₀(1 + 5P2/8 + 81P4/128); since 2026-12-19 (15z12) it is divided by this mean;
  - ring_under_shearflow1 takes R_g of the linear chain (the ring has R_g/√2), the other two ring functions the ring's R_g: now stated in the brief help and the parameter descriptions.
- **def_rnd_oriented_gGc:** the parameters of the inner generalized-Gaussian-coil call were not initialised (its error flag was undefined), q was stored in p[MAXPAR−1] of the caller, ν = 0 was accepted.
- **Reptating chain:** I₀ was never applied.
- **libsasfit sasfit_ff.c:** "ROD+R^-a_nagg" used the kernel selector of the plain variant (ROD_RMA instead of
  ROD_RMA_NAGG). The copolymer micelle with r^−α corona had not been compiled since the move to the plugin. Its corona
  capacity missed R_c^α, and F_sh was normalised with the wrong α (F_sh(0) ≠ 1).

## Micelles

- **spherical_ellipsoidal_micelles:**
  - the spheroid surface used ε instead of ε² (oblate) and ae/tan instead of ae/sin (prolate);
  - the same two errors were in the `libsasfit` functions ELL+Chains(RW) (`sasfit_ff/ellip_rwbrush`), whose _Nagg variant
    (also used by CopolymerMicelleEll) computed R_core with 4/3 = 1 as well. Fixed on 2026-12-23: the old functions were up
    to 70 % (ELL+Chains(RW)) and 140 % (_Nagg) off; now they equal the plugin to 10⁻¹⁰
    (`tests/studio/test_ellip_rwbrush_libsasfit.py`). _Rc was not affected. They also keep their intermediate values in
    a local copy of the parameters now (see "Scratch values" above);
  - the SAW R_core/n_agg variant used V/(1 − xsolv) instead of V(1 − xsolv);
  - sphere+R^-a with n_agg = 0 returned Φ² without volume and contrast;
  - xsolv_core ≥ 1 was not checked (V infinite).
- **ferrofluid (32 functions):**
  - R_core was used inconsistently (now core without shell; R_tot = R_core + t_shell is the grafting surface);
  - the rw brush amplitude now starts at the grafting surface;
  - the PEP flag overwrote p[15];
  - the cube amplitude used a stale Q, and `_v` a stale radius.
- **Langevin:** the zero-width case and a stale phase.

## Structure factors

- **Hard spheres GH (Grundke–Henderson):**
  - the shell term of the compressibility condition for m had the wrong sign, copied from HG eq. 18 as printed, so m was
    negative (S(0) = 0.146 instead of 0.212 at η = 0.2, S < 0 at η = 0.4);
  - m used σ₀² instead of σ², and the prefactor used η₀ instead of η.
- **López de Haro–Robles:** a digit slip in the η² coefficient (0.428476 instead of 0.428376).
- **Zepeda-López square well:** the prefactor of the Verlet–Weis hard-sphere term is now 6φ_VW/π (Joachim's decision;
  S(0) changes by 1 %). φ = 0 gave NaN.
- **Square well:** a 1/3 integer division.
- **RMSA (Hayter–Penfold):**
  - the coupling constant γ lacked the factor e^{κσ}, so the contact potential was e^{−κσ} too small (S(0) 0.51 instead
    of 0.14 at the defaults);
  - the typo w56 = m5·l6 − l5·m6 caused a 3 % jump at κσ = 15.
- **Two Yukawa:**
  - K₁/K₂ were swapped inside the caller's parameters, so every second call failed;
  - φ was written back to p;
  - the clipping changed the sign of K;
  - the potential function lacked the factor 1/x;
  - the g(r) grid was wrong;
  - **fixed 2026-12-23 in C and port (found by the comparison with SasView's two_yukawa):** for many parameter sets the
    reduced degree-22 polynomial (`2Y_TwoYukawa.c`, `TY_ReduceNonlinearSystem`, `TY_SolveEquations`) had no real root at
    the physical solution, even in 80-digit arithmetic, and the code returned an unphysical root. For φ = 0.1, K₁ = 2,
    λ₁ = 0.3, K₂ → 0, S(0) is 8.08 instead of 4.54 (the one-Yukawa value); for φ = 0.2, K₁ = 1, λ₁ = 1/3, K₂ = −0.5,
    λ₂ = 1, S(qσ = 0.192) is 0.101 instead of 0.147. The numerical OZ/MSA solution (`pysasfit.oz`) confirms the
    values of sasmodels' two_yukawa (Liu, Chen & Chen's algorithm).
    **Cause:** one coefficient of the reduction, `TY_A22`, read `- 2*phi*TY_qc112*TY_qc122*(Z1 + Z2)*pow(Z1,2)`
    instead of `- 12*phi*...`; a digit was lost when the Mathematica result was transcribed. A least-squares fit of
    (d₁d₂)²·`TY_NonlinearEquation_1` on random (d₁, d₂) reproduces every other A and B coefficient and the corrected
    `TY_A22`.
    **Second cause:** the filter g(Zᵢ) > 0 (Liu et al.) rejected the physical root when a repulsive short-ranged term
    has g(Zᵢ) ≈ 0, which came out as −10⁻¹⁰ to −3·10⁻⁵; then no solution was returned.
    **Fix (C and port):**
    - the corrected coefficient;
    - all real roots with a > 0 are candidates (imaginary part relative to |x|);
    - every root is polished by Newton iteration on the two nonlinear equations (the polynomial coefficients span up
      to 40 decades, so the roots alone are good to about 10⁻⁶);
    - g(r) inside the core selects among the candidates, as before.

    The compiled C code agrees with OZ/MSA in 122 of the 124 sets (the other two lie next to the spinodal, where the OZ
    grid limits), and with the port to 6·10⁻⁹. The port still adds Liu's solution as a candidate if sasmodels is
    installed, but no longer needs it.
    Jscatter's `sf.twoYukawa` is a Python version of the same NCNR code (Liu's Matlab, Henning's C) and gives the
    identical wrong values (S(0) = 8.32 and S(0.192) = 0.0993 for the two cases above). In 200 random parameter sets,
    124 with a physical OZ/MSA solution, the old code and Jscatter were wrong in 15 and found no root in 7.
  - **fixed 2026-12-23 in C and port, one and two Yukawa:**
    - the clamp |K| ≥ 10⁻³ is now |K| ≥ 10⁻⁴ (as in sasmodels; `sasfit_sq_one_yukawa.c`, `sasfit_sq_two_yukawa.c`
      incl. g(r), `sasfit_sq_two_yukawa_potential.c`). Two Yukawa with K₂ → 0 differed from one Yukawa by up to 1 %
      (median 9·10⁻⁴ in 115 random sets), now by up to 0.1 % (median 9·10⁻⁵); the deviation is proportional to the
      clamp.
    - **root selection for small K.** Of the real roots, the one with the smallest Σ|g(r)| inside the core was taken.
      The truncated transform leaves a noise of its own in this sum (the same for every candidate near the
      hard-sphere solution), and for small K a spurious root with a large d (one Yukawa: d ≈ 10³…10⁴; two Yukawa:
      d₁ ≈ 10²…10⁶), whose g(r) differs from the physical one by less than this noise, often had the smaller sum.
      Then S(q) − S_HS(q) was more than 100 times too large: φ = 0.3, λ = 0.1, K = 10⁻⁴ gave S(q) 4.5·10⁻³ off the
      numerical OZ/MSA solution instead of < 10⁻⁶ (at K = 10⁻³ the right root was taken). The physical root
      is the branch that ends in the hard-sphere solution, d → 0 for K → 0 (checked against OZ/MSA by Picard iteration
      on 2¹⁵ points).
      **Fix:** the noise level is measured with the hard-sphere (Percus–Yevick) S(q) through the same transform
      (`TY_SqHardSpherePY`), and candidates within 1.5 times this level are decided by the smallest |d|
      (|d₁| + |d₂|) (`TY_SelectRoot` in `2Y_utility.c`). In 298 random one-Yukawa sets the root changed in 61, all
      but one with |K| ≤ 10⁻³ (the other K = 0.27), and none of them agrees worse with OZ/MSA (beyond its accuracy of
      about 10⁻⁶); of
      180 sets with |K| up to 6 and several candidates, the 8 ambiguous ones had the smaller criterion at the smaller
      |d| anyway. In random two-Yukawa sets the changed roots agree better with OZ/MSA, or equally well within its
      accuracy. C and port agree to 10⁻¹¹ (two Yukawa: except where no physical solution exists and the port also tries
      Liu's root).
- **Multi-lamellar structure factors:**
  - the `_sum` weights were not normalised (S scaled by 0.96 for |N| ≥ 5 and up to 8 for |N| → 1);
  - the `_sd` integral was not divided by the weight of the truncated Gaussian;
  - modified Caillé rejected N < 0.
- **Mass fractals:** the exp cut-off and nn/DLCA/RLCA returned NaN at q = 0 (now Γ(D + 1)(ξ/r₀)^D and N). The
  exp^α cut-off with α = 0 was accepted. extended_cluster gave NaN for ξ = 0.
- **Robertus sticky hard spheres:** the cache ignored nclass.
- **Hard-sphere RFA family:** results of order 10¹⁶ at small q and NaN at q = 0 (see {doc}`sasfit_numerics`).

## Size distributions and peaks

- **Peaks:**
  - the beta/Kumaraswamy area was divided twice by the range;
  - Birnbaum–Saunders had the wrong sign;
  - the background index was wrong for Giddings, the pulse variants and Student t;
  - the Voigt area lacked a factor π and the Pearson VII area a factor ½;
  - the log-logistic mode and the logit mode search were wrong.
- **q-distributions:**
  - q-exponential: the wrong denominator, and ln_q with q instead of q′;
  - q-Gaussian: a wrong cut and denominator;
  - q-Weibull: the amplitude was not the peak height.
- **κ-distributions:** the κ = 0 branch of the gamma area lacked /σ; the logistic amplitude was normalised at the gamma
  mode; the parameter checks were wrong.
- **metalog:** QUANTILE_DENS returned q instead of 1/q, so PROBABILITY was q².
- **t_r_y:**
  - egu_w_l computed median, skewness and kurtosis from fgld;
  - n_l_c used a wrong exponential and its CDF was not multiplied by N; the CDF of w_l_e was not multiplied by N;
  - the `_f` of n_u_gl lacked N;
  - u_e_gl was not 0 for x < 0;
  - E-L{LL}: the paper prints a pdf that is not the derivative of its own CDF; the corrected form is implemented.
- **Size-distribution `_v` (patch 15r):** 13 of 43 distributions returned Q(y)/N for every selector, and 18 returned
  0. All 43 now return the 11 statistics.
- **std_beta:** PROBABILITY/CUMULATIVE did not include N.
- **generalized_distributions, the five amplitude versions (2026-12-23):** `ff_exponentiated_generalized_pareto__ampl_`,
  `ff_generalized_extreme_value__ampl_`, `ff_generalized_hyperbolic__ampl_`, `ff_generalized_inverse_gaussian__ampl_`
  and `ff_generalized_normal__ampl_` were stubs that returned 0. They now return the area version normalised to the
  height A at the mode (closed-form mode; generalized hyperbolic: numerical maximum), as the Python ports. C and port
  agree to 4·10⁻¹⁴. EGP and GEV refuse ξ < −1 (the density is unbounded at the end point).
- **guwelop form factors and profile (2026-12-23):** since 2026-11-24 `sasfit_sd_p_guwelop_f` returns N F(x), like
  the other size distributions. The metalog and t_r_y profiles were adapted on 2026-11-28, the four guwelop form
  factors were not: `ff_guwelop_sphere`, `_cyl_Pcs`, `_planar_Pcs` and `_profile` computed N (1 − N F) instead of
  N (1 − F). For N ≠ 1 the results were wrong (for N = 2 the profile became negative). Now they use F of N = 1.
- **Skew normal, EMG (patch 17, 2026-12-19):** normalised on x ≥ 0 by 1 − F(0), but the density continued to x < 0; now 0 for x < 0.
- **sd_gb (patch 17):** the parameters b_l, b_u and α were never used by the C code. The McDonald–Xu GB(a, b, c, p, q) is complete with five parameters (support from a, b, c), so they were removed: the parameters are now N, a, b, c', p, q. Saved SASfit projects with sd_gb need their parameters re-entered.

## Stochastic and non-particulate models

- **Stochastic models:**
  - the one-cut model subtracted φ²;
  - the two-cut kernel and the intersection formula were wrong;
  - the Boolean model used e^{K−1} instead of e^K − 1;
  - dead leaves leaked its workspace;
  - the Boolean intersection model was a stub;
  - σ = 0 gave 0/0 everywhere in ThetaK.
- **GGP law:** NaN when R_g2²/(3 − s₂) ≤ R_g1²/(3 − s₁); now a domain error.
- **spinodal2** printed a message on every call.

## Hankel transforms, SESANS and multiple scattering (`libsasfit`)

Found on 2026-12-26 and **not yet corrected in the SASfit sources**. The corrections are prepared and were tested with the compiled C code
(three C files and the manual).

- **SESANS at small spin-echo lengths** (`Gztransform` in `sasfit.c`): G(δ) − G(0) is the difference of two integrals, and the one
  for δ = 0 is calculated with the tolerance `aniso` (10⁻⁵). For δ much smaller than the structure the difference is only about (δ/size)² of
  G(0), so little is left of it. Spheres with a diameter ± 10 % and OOURA_DEO: error 4·10⁻⁴ at δ/size = 10⁻², 70 % at 10⁻³; with QWE
  6 % at 10⁻³, with most of the other strategies more than 100 %. For smooth curves (exponential correlation function) G(0) is much better
  than its tolerance, and OOURA_DEO, GSL_QAWF, QWE and CHAVE are right.
  - Correction: one integral of I(Q)[J₀(Qδ) − 1]Q for δ below about 1/6 of the size, and always with a limited Q range. For these δ
    the error is then below 10⁻⁴ down to δ/size = 10⁻³ with every strategy (2 % at 10⁻⁴).
- **QWE** returns infinity if I(Q) has vanished beyond the first zeros of the Bessel function (e.g. a Gaussian I(Q) at small δ).
- **CHAVE** does not free its partial sums, about 0.4 kB for every call. In MSAS, a transform inside a transform, this adds up quickly.
- **GSL_QAWF:** the error limit 10·`nriq` is an absolute one, so the result depends on the units. For structures of 1 µm with
  I(0) = 1 it is wrong by 1–3 %. Correction: relative to the first part of the integral.
- **OOURA_DEO, GSL_QAWF:** the variable `nv`, which gives the point where the integral is split, is used before it is set.
- **Transforms of order 1** (SASfit itself uses order 0 only): QWE and CHAVE always calculate order 0, GUPTASARMA_97_FAST uses
  the weights of J₀, and three coefficients of the zeros of J₁ are wrong (`Zeroj` in `sasfit_qwe.c`).
- **P/P0 at δ = 0** is 0 instead of 1.
- **Integration strategy LOBATTO:** a `break` is missing, so it returns the result of TANHSINH_1.

## Other

- **Frielinghaus multilamellar vesicle (th36):** the 31-term closed form failed for small shell shifts, with negative
  intensities and spikes of up to 10¹³. It was replaced by an O(n) recursion of eq. 11 (Frielinghaus 2007).
- **th36 in single precision (fixed 2026-12-23, `libsasfit`):** q, ln Γ and the result were rounded to `float`, so the
  intensity was accurate only to ~10⁻⁶ … 5·10⁻⁵. Now double throughout; the prototype of `sasfit_th36` takes q as
  `doublereal *` (stub table entry 82: `sasfit_common.decls`, `sasfit_common_stubs.h`, `sasfit_utils_f2c.h`, the
  plugin and the old `sasfit_ff_MLVesicleFrielinghaus.c` changed together; `libsasfit` and the plugins must be
  rebuilt together). C and port agree to 10⁻¹³.
- **Ribbon with size distributions (renamed 2026-12-24):** `peaks_ribbon_w_sd` is a form factor, but its prefix
  filed it among the peaks (pySASstudio menu and sheet index: "Peaks: (filed in a group of another menu)"; the
  header already put it in the group `ff_plugins_polyhedra` with `ff_ribbon_mono` and the parallelepipeds). It is now
  `ff_ribbon_w_sd` (C file `sasfit_ff_ribbon_w_sd.c`, `interface.c`, `CMakeLists.txt`, `sasfit_ribbon.h`; the error
  header is `sasfit_error_ff.h`), and so is the Python port. `pysasfit.studio.functions.RENAMED` maps the old name to
  the new one, so projects with the old name still load (with a SASfit library built before the renaming the old
  name is used).

## Not fixed, decisions open

- STEM analysis: the meaning of the function is unclear.
- Network tube models: Heinrich & Straube (1987) allow −1 ≤ ν ≤ 1; the code rejects ν ≤ 0 (WE) and ν < 0 (HSH).
- DLCA/RLCA: the fitted parameter functions give g(r) < 0 for N < 4 (DLCA) or N < 3 (RLCA). Should N have a lower
  bound?
- The one_yukawa 7th parameter.
- ROD+R^-a (rod__r__a, _rc, _nagg; libsasfit and plugin): the self term of the corona, sin(ν atan x)/(ν x (1+x²)^{ν/2}) with ν = 2(1 − α), is a Gamma-distribution average of sinc(qtu) and exists only for α < 3/2; at α = 3/2 it is 1 for all q, above it grows with q. Reject α ≥ 3/2, or use another self term?
- peak_voigt_area / peak_voigt_amplitude: σ is the Gaussian FWHM in the area version but the Gaussian standard deviation in the amplitude version (factor 2√(2 ln 2) = 2.355). Unify (which meaning?) or rename the parameter in one of them?
- sq_p__q___worm_ps3_PRISM1: the direct correlation function c(q) = j0(q R_c) exp(−q²σ²) uses σ = exp(R_c/2 − 2), which grows exponentially with R_c (σ ≈ 10¹⁰ nm for the default R_c = 50 nm). Then c(q) ≈ 0 for every q > 0 and the interaction has no effect. This form is not in Pedersen & Schurtenberger 2004 (J. Polym. Sci. B 42, 3081; rod-like c(q) with parametrised R_g, or hard-sphere c(q)). Which σ was intended (e.g. σ = R_c/2)?
- ell+chains(RW): the chains start at the equivalent-sphere radius r_e(μ) of each orientation, an approximation. Compared with the exact scattering equation (pySEBpolymers, chain ends uniform on the spheroid surface, d = 0) the deviation is about 1 % at qR < 1 and up to 10–15 % near the first minimum (ε = 0.5 and 2).
- ff_msas_spheres, ff_msas_polydisp_spheres, ff_msas_gdab, ff_msas_ggc: the multiple-scattering exponent is τ g(z)/k₀² with τ = Σ_t t and k₀ = 2π/λ, i.e. not dimensionless; the textbook form (Schelten & Schmatz 1980) is exp(τ [G(z)/G(0) − 1]). With the default Σ_t = 0.01, t = 1, λ = 0.6 nm the exponent is ≈ 1e-4, so the result is single scattering. Is the division by k₀² intended (Σ_t in units of k₀²), or should the exponent be τ g(z)?
- ff_triax_ellip_shell_sq_baba_ahmed_1: r_ref = c·α is passed to sq_baba_ahmed_syl, which multiplies it by α again (r_eff = c α², η_eff = φ c³ α⁶/(abc)); variant 2 scales once. Is the double scaling intended?
- ff_generalized_form_factor: the parameter γ (p[4]) is not used by the C code. Remove it, or should it enter as q^(−γ) like in the lesser generalized form factors?
- ff_vesicle_peg_piecew_const_thin_approx and ff_vesicle_peg_gaussian_thin_approx are copies of ff_vesicle_peg_piecew_const (no approximation implemented). Implement, or remove from the menu?
- ff_paracryst_hex_cyl_perp/_rnd (version ≤ 0): below q₀ = 7.061e-5 a² − 0.007413 a + 0.2465 the lattice factor is evaluated at q₀ (empirical cut, unit-dependent). Keep as default?

## Errors in the SASfit manual

Found while comparing the manual (`doc/manual`) with the code, or while correcting the code. **All entries below are
corrected in the manual since 2026-12-23** (14 files in `SASfitGit/doc/manual`, history entry in `SASfit_history.tex`).
Where a fix changed a formula, the manual now gives the corrected formula and says what was used before.

- **Benoit star:** R_G is the radius of gyration of the whole star, not of one arm.
- **Star of rigid rods:** P_sb contains j₀²(qL/2), not j₀(qL/2).
- **Star with semi-flexible arms:** the formula for R_G does not reproduce its own limits. The exact expression is
  R_G² = R²_g,arm/f + (f − 1)/(fL)·(l_b³/4)(X²/2 − X + 1 − e^{−X}), X = 2L/l_b.
- **Star with excluded volume:** P_ib uses 2^ν R_G, not 2^{2ν} R_G.
- **Polydisperse star:** ⟨R_g²⟩_z is that of the star, not of an arm.
- **Rings:**
  - Dawson's function is exp(−X²)∫exp(t²), not exp(+X²)∫exp(t²);
  - R²_g,1r = b²N/12, not its square root;
  - the twisted and daisy rings lack the `dummy` parameter in the parameter lists.
- **Grundke–Henderson:** the sign of the shell integral (see above).
- **Two-Yukawa potential:** the condition reads r ≤ σ where r > σ is meant.
- **HSH network with retraction:** γ is in the wrong exponential (the code is right).
- **Multi-lamellar size distributions:** the weights are normalised.
- **Mass fractal with nearest neighbours:** z_A contains ∫r^{D−1}e^{−r/ξ}dr = ξ^D Γ(D, 2R/ξ), not ∫e^{−r/ξ}dr.
- **Combs:** λ is the fraction of segments in the backbone, not a density of side chains.
- **Sphere (sasfit.bib):** `Rayleigh1914` is "On the Theory of Long Waves and Bores" (Proc. R. Soc. A 90, 324); the
  form factor of the sphere is Rayleigh (1910), Proc. R. Soc. Lond. A 84, 25–46, doi:10.1098/rspa.1910.0054 (new key
  `Rayleigh1910`).
- **sasfit.bib:** `Olivero1977` has the title "Emical fits to the Voigt line width"; it is "Empirical fits …".
- **Thin ellipsoidal shell (P'(Q), EllSh+SD+\*):** the amplitude S j₀(qr(α)) and the spheroid surface (ε instead of
  ε², tan instead of sin) are replaced by the thin limit of the ellipsoidal shell (fix of 2026-12-23); the shape factor
  is normalised to V'² instead of S².
- **Ellipsoidal micelles (ELL+Chains(RW)):** spheroid surface with ε² and ae/sin; the plugin spherical_ellipsoidal_micelles
  and the core-library functions `sasfit_ff/ellip_rwbrush` are both fixed (the latter on 2026-12-23, including the
  4/3 = 1 of _Nagg, which the manual now mentions).
- **Rod micelles with r^−α corona:** the self term of the plugin local_cyl_micelle is normalised to 1 at q = 0; the core
  library version keeps Γ(μ)/(qt)… (both described).
- **Sphere with r^−α corona:** F_brush had 2πr² in the integrand but 4π in C_norm (F_brush(0) = ½).
- **Cross-section of the elliptical cylindrical shell (Pcs):** the φ average lacked 2/π.
- **Worm-like chains PS3 with excluded volume:** R_G² = α² L l_B/6 for L > 4l_B; Kholodenko large-q asymptote.
- **Shear flow:** sector and ψ averages are means (1/Δφ, 1/2π); Legendre weights normalised by their mean; the closed
  form of the two-stage form factor P_lin,2 did not equal its integral; the semi-empirical MSD of
  polymer_under_shearflow1 had a wrong sign and an extra q²; I₀ and the ring variant are described.
- **Partly aligned spheroids:** s = (R_p² cos²γ + R_e² sin²γ)^{1/2} (squares missing).
- **Long elliptical cylindrical shell:** the rod shape factor contains sinc²(qL/2).
- **Spheroid with Gamma distribution:** prefactor 8π²ν² (π² missing).
- **Clipped random fields, two-cut model:** ρ needs Θ(S + α)Θ(α − S); C'₁₁ has the difference of the two exponentials;
  γ of the intersection model given.
- **RNDMultiLamellarVesicle:** F_i used t_sol as the shell thickness; displacement average and parameter Dt_sol of the
  plugin described.
- **Peaks:** Kumaraswamy x + x_min → x − x_min; Pearson VII FWHM form 4(2^{1/m} − 1), not 4√(2^{1/m} − 1); the
  log-logistic amplitude version is normalised by its value at the mode.
- **Yukawa potentials:** a missing line break in the RMSA definitions.
- **sasfit.bib:** `Hammouda1992` added (cited by the dendrimer section).
- **Paracrystalline hexagonal cylinders** (`SASfit_pluginsFF_cylindrical_obj.tex`): the cross-section amplitude
  F_cs = ∫η(ρ)ρJ₀(Qρ)dρ = πR²J₁(QR)/(QR) was wrong on both sides. The integral is R²J₁(QR)/(QR), and the code used
  πR²J₁(QR)/(QR), half the cross-section amplitude 2π∫ρJ₀dρ = πR²·2J₁(QR)/(QR). Also the Hankel form of P_cs lacked
  the factor 2π, "=" and dρ, and the ψ average ran to ∞ instead of 2π. The manual now gives
  F_cs = 2π∫₀^R ρJ₀(Qρ)dρ = πR²·2J₁(QR)/(QR), which the code uses since 2026-12-24, and says what was used before.
