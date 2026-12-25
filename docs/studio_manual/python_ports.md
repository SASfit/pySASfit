# Python ports of SASfit plugins

`pysasfit.studio.ports` holds vectorised numpy versions of SASfit C plugin functions. They take the same
parameter vector as the C function, evaluate all q at once and, for ψ-dependent (anisotropic) functions, also a
grid of directions ψ of Q on the detector:

```python
import numpy as np
from pysasfit.studio import ports

spec = ports.get("ff_deformed_ring_polymer__bz_")
p = np.zeros(50); p[:6] = [30.0, 8.0, 0.55, 2.0, 20.0, 75.0]   # Rg_ll, Rg_perp, nu, I0, theta_0 (deg), psi (deg)
q = np.logspace(-2, 0.5, 200)
I = spec(q, p)                                             # psi from p[5]
psi = np.linspace(0, np.pi, 32, endpoint=False)
I2d = spec(q[None, :], p, psi=psi[:, None])                # (32, 200): psi in radians, broadcast against q
```

The C plugins remain the default and the reference. `ports.enable()` (or `ports.enable(["ff_..."])`) makes
`studio.function(name)` and the explorer use the ports instead; `ports.disable()` switches back.


## Using the ports

Every port is registered under its own name `ff_py_<name without ff_>` next to the C function, in the collection
"py plugin ports"; the model explorer shows them in the form-factor menu tree **py plugin ports** (a copy of the
SASfit plugin tree). From a script:

```python
from pysasfit.studio import function
f_py = function("ff_py_sheared_cylinders__maier_saupe_")   # Python port
f_c = function("ff_sheared_cylinders__maier_saupe_")       # C plugin
```

`ports.enable()` instead replaces the C plugins under their original names (scripts, comparisons).

## Comparison with the C plugins

```
python -m pysasfit.studio.ports.check                       # all ports
python -m pysasfit.studio.ports.check ff_ringpolymerBZ --sets 50 --report ports_report.md
```

or, from the repository root without installing and with a chosen SASfit folder:

```
python tools/port_check.py --lib-dir C:/Users/me/SASstudio --sets 30 --report ports_report.md
python tools/port_check.py --list
python tools/port_check.py --aniso 1e-9          # tighter SASfit precision for this run
```

Freshly built plugins can be taken directly from the SASfit source tree, without copying the DLLs:
`python tools/port_check.py --plugin-dir /c/Users/<you>/switchdrive/SASfitGit/src/plugins` (session only), or once
for all pySASfit sessions `pysasfit-studio plugin-build-dir /c/Users/<you>/switchdrive/SASfitGit/src/plugins`
(saved; `--clear` forgets it). Every `<dir>/<plugin>/lib/libsasfit_<plugin>.dll` then replaces the installed plugin of
the same name and `<dir>/<plugin>/include/sasfit_<plugin>.h` the bundled header; libsasfit itself still comes from
the SASfit installation.

SASfit plugins integrate with `sasfit_integrate`, whose relative tolerance is SASfit's eps *aniso* (studio default
1e-5), not eps *nriq*. For such functions `tools/port_check.py` compares at max(port tolerance, 2·eps aniso), so a
deviation of ~1e-6 with eps aniso = 1e-5 is SASfit's requested precision, not an error.

For every port, random parameter sets within `PortSpec.sample` are evaluated with the port and with the C
plugin of the SASfit library (`SASfitFunction(name, language="c")`) on q = 10⁻³ … 10 nm⁻¹ (with Rg = 1 … 100 nm:
q Rg = 10⁻³ … 10³). The report gives the largest relative deviation, the times of both implementations, a check
that the vectorised ψ argument equals the ψ parameter, and the number of points where the C function returned 0
but the port did not (a failed integration in C). The C side uses your SASfit integration settings
(Settings → Integration…), so integration-based functions are compared at SASfit's own precision.

The test suite (`tests/studio/test_ports.py`) compiles the unchanged C sources of the ported functions
(`tests/studio/port_reference/sasfit_src`) with small shim headers and GSL, with a reference-quality
`sasfit_integrate`, and checks the ports against them, against closed forms (Debye function, Dawson integral of the
Gaussian ring) and against the large-q asymptotics.

## Ported functions

| function | C source | accuracy | notes |
|---|---|---|---|
| ff_deformed_generalized_gaussian_chain | deformed_polymers | exact (~1e-15) | SASfit builds before 2026-11-17 use Guinier exp(-β/3) for √β < 0.1 (error up to ~4e-6) |
| ff_deformed_ring_polymer__bmb_ | deformed_polymers + polymer_rings | ~1e-14 | tanh-sinh quadrature, scaled to the end-point layer |
| ff_deformed_ring_polymer__bz_ | deformed_polymers + polymer_rings | ~1e-14 | as above |
| ff_ringpolymerBMB | polymer_rings | ~1e-14 | isotropic; = pySEB FloryLoop (1e-11). C fixed 2026-12-13: scratch values in the caller's p[MAXPAR-4..-1] (now a local copy) |
| ff_ringpolymerBZ | polymer_rings | ~1e-14 | isotropic; C fixed 2026-12-13 as BMB |
| ff_we/hsh__deformed_polym__netw_ | deformed_polymer_network | ~1e-12 | tube models, split at the end-point layer |
| ff_we/hsh__deformed_ringpolym__netw_ | deformed_polymer_network | ~1e-12 | rings, symmetric half interval; 2026-12-18 C: q, ψ in a local parameter copy (were written into the caller's p[MAXPAR-2..-1]); same for the deformed_polymers ψ and the reptating chain |
| ff_reptating_chain | reptating_chain | ~1e-14 | C fixed 2026-11-17 (I0, D(x)); 2026-12-18 C and port add the tail of the H series (n > 99; at t = 0 the truncation gave up to 2 % at q Rg = 60, now I = D(β) exactly) |
| ff_polymer/ring_under_shearflow | shearflow | ~1e-15 | sector average with 32 Gauss-Legendre nodes |
| ff_polymer/ring_under_shearflow1 | shearflow | ~1e-15 | |
| ff_polymer/ring_under_shearflow2 | shearflow | ~1e-11 | two-stage form factor in closed form (polymer), kinks as segment edges (ring) |
| ff_shearflow_lin, _g1, _g2 | shearflow_polymers_lin | ~1e-15 | two-stage form factor in closed form; detector angle is varphi (p[11]) |
| ff_sheared_cylinders__{maier_saupe, gauss, boltzmann, onsager, heavyside, hayterpenfold, legendre}_ | sheared_objects | not compared | see below |
| ff_sheared_spheroids__{maier_saupe, gauss, boltzmann, onsager, heavyside, hayterpenfold}_ | sheared_objects | not compared | see below |
| ff_sphere, ff_spherical_shell_i/ii/iii, ff_hollow_sphere, ff_multilamellar_vesicle | sphericalshells | ~1e-11 | stable Φ(x) = 3(sin x - x cos x)/x³; C fixed 2026-11-18 (digits lost for 1e-4 < q R < 0.01, mlv `_v` returned a radius) |
| ff_sphere_with_3_shells | sphere_with_3_shells | ~1e-11 | |
| ff_boucher_sphere, _sphere2, _profiles, _profiles2 | boucherprofile | ~1e-13 | 0F1 via J_{b-1} |
| ff_kratkysphere | kratky_sphere | ~1e-7 | Gauss-Legendre over q⊥; Δq⊥ = 0 gives the unsmeared limit (C fixed 2026-11-18, was 0/0) |
| ff_gauss, _gauss2, _gauss3, ff_gauspoly | polymer_chains | ~1e-10 | C fixed 2026-11-18 (digits lost for small q Rg; ``_f`` was (1-e^{+u})/u); 2026-12-13: ``_v`` used 8/3/√π with integer division (V 2.37× too large, now the hydrodynamic sphere R_h = 3√π R_g/8), gauspoly rejects Mn = 0 and Mw < Mn |
| ff_generalized_gaussian_coil, _2, _3 | polymer_chains | ~1e-10 | exact (series of u^-a γ(a,u)); C fixed 2026-11-18 (was Guinier for q Rg < 0.1; c_compat); 2026-12-13: _3 ``_f`` was 0 |
| ff_benoitstar, ff_broken_rods_star, ff_dozierstar, _dozierstar2, ff_gauss_exvol_star, ff_polydispersestar | polymer_stars | ~1e-10 | C fixed 2026-12-13: dozierstar2 returned I0 at q = 0 (limit I0 (f-1+Γ(1+μ))/f); f = 2/3 (benoit), f = 0 (polydisperse), ν = 0 (dozier2) rejected. Benoit, rod and ν = ½ excluded-volume stars agree with pySEBpolymers to 1e-11 (tests/studio/test_polymer_seb_crosscheck.py) |
| ff_blob__beaucage_, __dendrimer_, __star_ | blob | ~1e-15 | |
| ff_fract_branched_polym | hammouda_branched | ~1e-10 | C fixed 2026-11-18 (lost all digits for small q Rg: Γ - Γ_inc cancellation); parameter Rg is Hammouda's R_gB, true R_g = Rg √(c(c+1)/2) (documented 2026-12-18) |
| ff_polymer_confined | polymer_confined | ~1e-9 | Zorn (2014) ₂F₂; C fixed 2026-12-12 (GSL ₁F₁ failed for large q R0) |
| ff_dolgushev_krutyeva_polymer | polymer_confined | ~4e-8 | C fixed 2026-12-12 (cosh coefficient, a) and 2026-12-18 (integration in t = ν − μ, local parameter copy); port panels graded in t and μ |
| ff_polynom, ff_cv2, ff_cv | polynom, cv | exact | |
| ff_generalized_form_factor, ff_lesser_generalized_form_factor, _2 | generalized_formfactor | ~1e-12 (sigma_a = 0) | gFF with sigma_a ≠ 0: C fixed 2026-11-18 (was uninitialised); log-normal average by Gauss-Hermite (C the same since 2026-12-23; before the 99.9 % range, ~3e-4) |
| ff_beaucage_exppowlaw, _2, ff_broad_peak, ff_debye_anderson_brumberger, ff_g_dab, ff_def_g_dab, ff_extended_guinier_law, ff_generalized_guinier_porod_law, ff_ornstein_zernike, ff_spinodal, ff_spinodal2, ff_teubner_strey | non_particulate | ~1e-13 | closed forms; def_g_dab: 96-point Gauss-Legendre over cos θ. C fixed 2026-11-18 (Beaucage laws NaN at q = 0, spinodal2 printed every call, GGP law NaN for Rg2²/(3-s2) <= Rg1²/(3-s1), now a domain error) |
| ff_linear_pearls | linear_pearls | ~1e-13 | uses sasfit_sphere_fc (core, fixed 2026-11-18: series up to qR = 0.1). Normalisation changed 2026-11-18 (C and Python): I(0) = (Δη N V)², the SASfit convention (was divided by N V, the SASview convention) |
| ff_pearl_necklace, _ext, _mod | pearl_necklace | ~1e-15 | finite geometric sums (integer Np) or binomial series in 1-γ (_mod, real Np); I(0) = (m β_r + Np β_s)² with m rods (SASfit convention; C and Python were normalised to P(0) = 1 until 2026-11-18). C fixed 2026-11-18 (0/0 at q = 0, cancellation for small q(l+2R), Psi series coefficient 1/240 → 1/280). _ext rewritten 2026-11-18 (C and Python): g freely jointed rods of length l between neighbouring pearls, the end rods radial to their pearls (bonds R+l, l, …, l+R); g = 1 now equals pearl_necklace exactly (the old formula used rods of length l+2R in the rod-rod terms, 35 % off at q(l+2R) ≈ 50); checked against the exact Rg² and a Monte Carlo Debye sum |
| ff_fisher_burford, ff_massfractexp, ff_massfractgauss, ff_dlcaggregation, ff_rlcaggregation | fractal_obj | ~1e-13 | massfractgauss via Kummer 1F1(D/2; 3/2; -x) (C fixed 2026-11-18: overflow / asymptotic branch off by 4e-4) |
| ff_aggregate__exp__x_a__cut_off_, ff_aggregate__overlapsph_cut_off_ | fractal_obj | ~1e-12 | oscillatory integrals with Gauss-Jacobi/Legendre panels (graded at 0 for non-integer α), all q; C does the same since 2026-12-23 (extrapolated a power law beyond q ξ = 100 / 50 before) |
| ff_dumbbellshell, ff_two_attached_spheres, ff_doubleshellchain, ff_tetrahedrondoubleshell, ff_stackdiscs | fractal_obj | ~1e-10 | C fixed 2026-11-18: two_attached_spheres_v used 4/.3; doubleshellchain summed only the last row for non-integer n. tetrahedrondoubleshell: the 5th sphere sits at √(8/3) R12 from the 4th (two face-sharing tetrahedra; C fixed 2026-11-18, the old √(6/3) distances are not realisable in 3D) |
| ff_two_attached_spheres_w_distr | fractal_obj | ~1e-5 (C cuts the log-normals at 99.9 %) | 2D log-normal average by Gauss-Legendre in ln R1, ln R2; C fixed: _f/_v used the median of R1 for both radii |
| ff_fractal_series1, 2, 3 | fractal_series | ~1e-15 | ∫ SD(x) x⁶/(1+q²x²)² dx computed directly; C fixed 2026-11-18 (closed forms with a three-term series for q xmax < 0.32: errors up to 7e-3) |
| ff_power_law, ff_profile__power_law | powerlaw | ~1e-11 (mpmath) | sphere with the profile Δη(1-(r/R)^α): Gauss-Jacobi for ∫ t^(α+2) sinc; C uses sasfit_pfq (not in the reference library) |
| ff_guwelop_sphere, _cyl_Pcs, _planar_Pcs, _profile | guwelop | ~1e-11 (mpmath) | Fourier integrals of N(1-F_GUWELOP(x)) with panels at quantiles of F; compared with C for q λ < 15 (beyond, I/I(0) < 1e-13 and rounding dominates); C uses the same panels and N(1 - F) since 2026-12-23 (gave N(1 - N F) from 2026-11-24 on) |
| ff_ribbon_mono, ff_ribbon_w_sd | ribbon | ~1e-14 (mpmath), C ~1e-12 | thin rod × ribbon cross section (A << B): F(x) = 1F2(1/2;3/2,2;-x²) = [J1(2x)+2Σ_{k≥1}J_{2k+1}(2x)]/x by Miller recurrence; Schulz average of the width as 2∫₀¹K(w)Re[k(k+1)θ²(1-iqθw)^-(k+2)]dw (≤ (k+2)/4 oscillations for any q). C rewritten 2026-11-18 (was sasfit_pfq plus the asymptotes 2/(qB) for qB/2 > 3, errors up to 2.3 %, and 2B/q); _v of ribbon_mono now returns ABC |
| ff_fuzzysphere, ff_linshell, ff_linshell2, ff_expshell, ff_coreshellmicrogel (+ radial profiles) | fuzzysphere | ~1e-11 (mpmath) | core φ(qR) stable; linear shells closed form with χ(x) = ∫₀¹t³sinc(xt)dt (series below x = 1), exponential and parabolic zones by Gauss-Legendre (panels ≤ 2 rad, split at the kinks). C fixed 2026-11-23: the closed forms divided by q³…q⁵ (LinShell: 100 % errors at q R = 1e-3, fuzzysphere 1e-5 at q R = 1e-6), LinShell2 macro R1 = RTOT-DR unparenthesised (q*R1 = q*RTOT - DR), LinShell(2)_v returned 0; now same series/quadrature for small q |
| ff_gen__exp__sphere, ff_gen__gauss__sphere (+ profiles) | gen_exp_sphere | ~1e-14 (mpmath) | generalised exponential / Gaussian profiles r^α e^(-…): (θ/u) sinc form, Kummer 1F1(β/2; 3/2; -x). C fixed 2026-11-23: the gen_gauss fallback (GSL error) read an uninitialised value and kept only the Gaussian term; now the full asymptotic expansion |
| ff_clipped_random_waves_1…5, _twocut_1…5, _twocut_intersection_1…5 | stochastic_models | ~1e-9 (scipy QAWO); C ~1e-3 (intdeo) | level-cut Gaussian fields: γ = X(g)/(φ(1-φ)), X = 1/2π∫₀^asin g e^(-α²/(1+sin θ)) (one cut), 1/π∫[e^(-α²/(1+s)) - e^(-α²/(1-s))] (two cuts), 2φX_s + X_s² (intersection), γ(0) = 1; θ rule graded towards ±π/2. C fixed 2026-11-23: one cut subtracted φ² (γ(∞) ≠ 0), two cuts used the sum with 1/2π, intersection C11²/2π - φ², integer abs() on asin g (γ = 0 for \|asin g\| < 1), gy4 not normalised at r = 0 |
| ff_boolean_union_model, ff_dead_leaves_model | stochastic_models | ~1e-10; C ~1e-4 (intdeo) | log-normal spheres, ThetaK closed form checked against the covariogram average. C fixed 2026-11-23: Boolean γ used e^(K-1) instead of e^K - 1; dead leaves leaked its workspace. ff_boolean_intersection_model is a stub in C (returns 0), not ported |
| ff_sphere_chains_rw_, __rc, __nagg | spherical_ellipsoidal_micelles | ~1e-14 | Pedersen sphere + Gaussian chains |
| ff_ell_chains_rw_, __rc, __nagg | spherical_ellipsoidal_micelles | ~1e-13 | spheroid + Gaussian chains, Gauss-Legendre over cos α. C fixed 2026-11-18 (spheroid surface: oblate ε → ε², prolate ae/tan → ae/sin; _nagg: R_core with 4/3 = 1) |
| ff_worms_ps1_, ff_worms_ps2_, ff_worms_ps3_ | polymer_semi_flexible + thin_objects | ~1e-11 vs C | Pedersen–Schurtenberger methods 1–3 (with / without excluded volume); method 3 continuous in value and slope at q0. C fixed 2026-11-23: fRg2 cancelled for L << b (series), IDebye was 1 - u/3 below u = 0.01 (8e-6), Sharp–Bloomfield term 7/(15u)(1 - e^-u) cancelled (expm1), dS/dq at q0 with the absolute step 1e-8 (now 1e-3 q0). 2026-12-13: local copy of the parameters in the wrappers; Monte Carlo accuracy 1.2–4.1 % (ps1), 1.5–3.2 % (ps2), 1.7–2.5 % (ps3) for L/lb = 1…20; ps3 with EV and L > 4b: Rg² = α²Lb/6 since 2026-12-13 (PS 1996 / Chen 2006 eq. A.2; was α²Rg0², the Rg of method 1 in PS 2004), now within 2 % of sasmodels (ε = 0.170 vs 0.176) |
| ff_kholodenko_worm | polymer_semi_flexible + thin_objects | ~1e-13 vs C, 1e-9 vs scipy | contour integral by Gauss-Legendre (geometric panels, or 1.5 rad panels in the oscillating regime q lb > 3). C fixed 2026-12-13: beyond 10π/lb (10π/L) π/(L√(q²−9/lb²)) − 2/(qL)² instead of π/(qL) (2 % → 2e-4); = pySEB WormLikeChain to 4e-4 |
| ff_freely_joined_chain_of_rods | polymer_semi_flexible + thin_objects | ~1e-14 vs C, 1e-12 vs direct sum | C fixed 2026-11-23: (1-γ)⁻¹ - n⁻¹(1-γⁿ)(1-γ)⁻² cancelled for small qb (100 % at qb = 1e-5; the series branch below 1e-6 gave S(0) = 1 - 2/(3n)); γⁿ NaN for γ = j0(qb) < 0 and non-integer n (now \|γ\|ⁿ cos πn) |
| ff_sphere_chains_saw_, __rc, __nagg | spherical_ellipsoidal_micelles | ~1e-13 | Pedersen model 39 with self-avoiding worm chains. C fixed 2026-11-23: R_core/n_agg variant used the core volume V/(1 - xsolv) instead of V(1 - xsolv); _nagg: xsolv_core >= 1 checked |
| ff_sphere_r__a, _rc, _nagg | spherical_ellipsoidal_micelles | ~1e-13 | r^-α corona (Gauss-Legendre, Gauss-Jacobi from r = 0), chains: worm (exvol 0, 1) or generalized Gaussian coil (exvol 2: L = Rg, b = ν). C fixed 2026-11-23: n_agg = 0 returned Φ² without volume and contrast; _nagg: xsolv_core >= 1 checked. Not ported: sphere_2nd+R^-a_Rc, sphere_smooth_interface+R^-a_Nagg (stubs returning 0) |
| ff_koyama_worm | polymer_semi_flexible + thin_objects | ~1e-12 vs C, 1e-10 vs scipy | Koyama (1973): pair distribution from <R²> and <R⁴> of the worm-like chain, contour integral by Gauss-Legendre on panels of the phase and the Gaussian exponent; <R⁴> by series below x = 1 (the closed form cancels; C uses its series only below 1e-4, ~1e-9 at L << lb), rod and Gaussian limits checked. 9.7–13.6 % below Monte Carlo around q lb ≈ 4 for L/lb ≥ 5 (model). C fixed 2026-12-13: the integral was evaluated 2–3 times per call |
| ff_pcs_ellcylsh | thin_objects | ~1e-13 (σ = 0) vs C, 1e-9 vs scipy | elliptical core-shell cross-section, log-normal R and t, average over the orientation α of the ellipse. C fixed 2026-11-24: for ε ≠ 1 the α integral was not divided by π/2 (π/2 too large, discontinuous at ε = 1) |
| ff_rod_sd_ellcylsh | thin_objects | ~1e-13 (σ = 0) | Pcs:ellCylSh · P'(q) of a thin rod with log-normal length |
| ff_worm_ps1_sd_ellcylsh, ff_worm_ps2_sd_ellcylsh, ff_worm_ps3_sd_ellcylsh, ff_worm_kholodenko_sd_ellcylsh | thin_objects | ~1e-11 (σ = 0) | Pcs:ellCylSh · L² S(q) of the worm. C fixed 2026-11-24: the parameter vector was passed to Pcs unchanged, so methods 1–3 used lb as σ_t of the thickness distribution and the Kholodenko variant read the contrasts one place too early. Method 3 without excluded volume (header: dummy), as in C |
| ff_pcs_homogeneouscyl, ff_pcs_homogeneousplate, ff_pcs_twoinfinitelythinlayers, ff_pcs_bilayergauss, ff_pcs_layeredcentrosymmetricxs, ff_pcs_plate_chains_rw_ | thin_objects | ~1e-14 (σ = 0) vs C, 1e-10 vs scipy | cross-section form factors with log-normal widths. C fixed 2026-11-24: Pcs:BilayerGauss used an uninitialised parameter structure for its log-normal |
| ff_disc_sd_homoxs, ff_disc_sd_bilayergauss | thin_objects | ~1e-14 (σ = 0) vs C, 1e-13 vs mpmath | P'(q) of a thin disc times a plate or bilayer cross-section. C fixed 2026-11-24: P'(q) of the thin disc was NaN at q = 0 and cancelled for small qR (series); ff_disc_sd_homoxs used half of R0 as the radius |
| ff_cylinder, ff_disc, ff_rod | cylinders | ~1e-14 vs C, 1e-11 vs scipy / 1e-13 vs mpmath | randomly oriented cylinder (orientation integral by Gauss-Legendre on phase panels), infinitely thin disc and rod. C fixed 2026-11-24: ff_cylinder_f did not set q (amplitude of a previous q); the disc and its amplitude lost digits for 1e-6 < qR < 1e-2 (series only below 1e-6, 1 - cos instead of 2 sin²) |
| ff_longcylinder, ff_flatcylinder, ff_porodcylinder, ff_porodcylinder_v2 | cylinders | ~1e-12 vs C, 1e-10 vs mpmath | Porod's approximations for long and flat cylinders (Struve functions), blended by 2R/L; the flat approximation holds for qL ≲ 1 and becomes negative beyond. C fixed 2026-11-24: both closed forms cancelled for small q (long: 2e-4 at qL = 1e-4; series below q·max(L, 2R) = 0.3, 8/σ²(3J₂ + J₀ - 1) by its series), flatcylinder _f and _v swapped, porodcylinder_v2 used an uninitialised parameter structure |
| ff_longcylshell | cylinders | ~1e-13 vs C | Pcs of a circular core-shell cross-section · P'(q) of a thin rod |
| ff_ellcylshell1, ff_ellcylshell2, ff_cylshell1, ff_cylshell2 | cylinders | ~1e-14 vs C, 1e-9 vs scipy | core-shell cylinder with elliptical (circular) cross-section, shell around the mantle (1) or also on the caps (2). C fixed 2026-11-24: for ε ≠ 1 the orientation average weighted A² with sin α/(4π) although sasfit_orient_avg is already uniform in cos α (result ~1/(4π) too small, discontinuous at ε = 1); the volumes of the type-2 shells lacked the caps (L or L + t instead of L + 2t) |
| ff_torus | cylinders | ~1e-15 vs C | ring torus with shell and height ratio ν (tube integral in r = R + a sin β). C fixed 2026-11-24: the core integral started at R - a < 0 for a > R |
| ff_ellipsoidal_shell_0, _0t, _rp, _rp_t, _re, _re_t, _2, _2t | ellipsoidal_shell | ~1e-14 (σ = 0) vs C, 1e-9 vs scipy | core-shell spheroids with solvent fractions, log-normal scale of t, R_p, R_e or combinations. C fixed 2026-11-24: _re and _re_t scaled the polar instead of the equatorial radius; _re_v, _2t_v (0) and _0_v (core only) volumes |
| ff_spheroid_R, ff_spheroid_V, ff_spheroid_nu | ellipsoidal_shell | ~1e-14 vs C | homogeneous spheroid given by (R_p, R_e), (V, R_e) or (ν = R_p/R_e, R_e). C fixed 2026-11-24: spheroid_V put R_e into the polar axis (volume ≠ V, I(0) ≠ (Δη V)²) |
| ff_triax_ellip_shell, _t, _1, _1t, _2, _2t, _3, _3t | triax_ellip_shell | ~1e-11 (σ = 0) vs C, 1e-9 vs scipy nquad | triaxial core-shell ellipsoid, log-normal scale of t and/or a, b, c (suffix: number of scaled axes, t: also the shell); φ, μ by Gauss-Legendre on 6 rad phase panels, ν in ln ν (σ > 0: C ~5e-5, truncated range). C fixed 2026-11-24: the base function and its _f read a third cubature coordinate for σ = 0 and integrated ν without the log-normal weight; the _v functions used the ν of the last cubature point, ignored the distributed parameter (_t_v wrong); Φ(u) = 3(sin u - u cos u)/u³ cancelled at small u (adaptive cubature stalled at q = 1e-3) |
| ff_triax_ellip_shell_syl | triax_ellip_shell | ~1e-14 vs C | swollen shell: polymer volume v·V_core in the shell, macroscopic n P(q) with n = φ/((1 + v) V_c); rule w >= 0 |
| ff_ellsh_sd_homoxs, ff_ellsh_sd_bilayergauss, ff_cylsh_sd_homoxs, ff_cylsh_sd_bilayergauss | thin_objects | ~1e-14 (σ = 0) vs C, 1e-9 vs scipy | P'(q) of thin ellipsoidal shells (log-normal R0, axial ratio ε) and closed hollow cylinders (log-normal R, H) times a plate or bilayer cross-section; _f and _v of the ellipsoidal shells. C fixed 2026-11-24: ff_pcs_bilayergauss_f was a stub (0), the ellsh _v returned 0 (now the mean shell volume). C and port changed 2026-12-23: the ellipsoidal-shell amplitude is the thin limit of ff_ellipsoidal_shell_0 (was S j0(q r(α)) with a wrong S) |
| ff_comb_hetero, ff_comb_random, ff_comb_regular | hyperbranched_polymer | ~1e-15 vs C, regular comb 1e-14 vs pySEBpolymers | Gaussian combs written with g(z) = (e^-z - 1 + z)/z², h(z) = (1 - e^-z)/z (no cancelling terms). C fixed 2026-11-24: the O(x⁴) numerators were differences of O(x²) terms (all digits lost at small q Rg) and the 0/0 fallbacks returned NaN or 2 I0/x² (K = 0) |
| ff_ideal_dendrimer | hyperbranched_polymer | ~1e-15 vs C, 1e-12 vs explicit pair sum (mpmath), 1e-14 vs pySEBpolymers | 0–10 branching shells, n = 3(2^g − 1) segments, I = [2n g(v) + h(v)² Σ_d N_d e^{−dv}]/n² with closed-form pair counts N_d (= path counts of Jura & Bishop 2023); fractional g interpolates linearly. C fixed 2026-11-24 (cancellation, rounding of g) and 2026-12-18: the tabulated closed forms skipped the 45-segment dendrimer, g = 4 … 9 were the dendrimers with 5 … 10 shells |
| ff_fract_hyperbranched_polym, ff_f_funct_homo_polym | hyperbranched_polymer | ~1e-15 vs C (type 2: 3e-13), 1e-12 vs scipy and the cascade series | fractal hyperbranched polymer P_DB/P_lin (Burchard 2004); f-functional polycondensate (type 0 Zimm form, 1 cascade theory, 2, 3 excluded-volume integrals). C fixed 2026-11-24: types 2 and 3 were not multiplied by I0; 2026-12-18: types 0 and 1 follow Kajiwara, Burchard & Gordon 1970 / Burchard 1983 (wrong ⟨S²⟩_z and missing self term before), types 2, 3 integrate on a local copy of the parameters |
| ff_round_helix, ff_beads_helix, ff_fan_helix | helix | ~1e-14 vs C | layer-line sums (all n < qP/2π; C stops when two terms change the sum by < 1e-12 or after 200) times thinrod_helix(q, H) = H²(2 Si(qH)/qH - sinc²(qH/2)); fan blades' Bessel integrals by Gauss-Legendre. C fixed 2026-11-24: beads_helix and fan_helix had an extra factor H² (I(0) = (Δη V H)²), round_helix lost the n = 0 term at q = 0, fan_helix returned 0 and beads_helix NaN at q = 0 |
| ff_superhelices_straight, ff_superhelices_coiled | helix | ~1e-14 vs C | thin helical line: ∫ 2(L - w) sinc(qΨ(w)) dw; coiled superhelix: Debye double integral on a Gauss-Legendre grid from the explicit positions (Numba when installed), I(0) = L². C fixed 2026-11-24 (coiled): pitch angle atan(R2/(2πP)) instead of atan(2πR2/P) and sin(γ1 - γ2) where the distance needs sin(N(γ1 - γ2)) (1–20 % off) |
| ff_boucher_cyl, ff_boucher2_cyl, ff_fuzzy_cyl, ff_linsh_cyl, ff_rc_exp_sh_cyl (+ radial profiles) | pcs_fuzzy_cyl | ~1e-13 (σ_R = 0) vs C, 1e-9 vs scipy | cross sections Pcs of cylinders with radial profiles (Boucher 0F1, Gaussian-smeared disc, linear shell, exponential shell with Fermi cut-off); profiles and amplitudes checked as Hankel pairs. C fixed 2026-11-24: boucher_cyl_f did not set q; the Boucher profiles used integer abs(r); profile_fuzzy_cyl read σ from p[2], dropped η_sol (unparenthesised Δη), multiplied by Δη twice and clobbered r (now the exact disc ⊗ Gaussian convolution); profile_linsh_cyl read the SLDs from p[3..6] (header p[5..8]); linsh_cyl_v was 0; rc_exp_sh_cyl_v shifted the distributed index; rc_exp_sh_cyl_f integrated over the SLD step at Rc (1e-5) |

**Batch 2 (2026-11-18), not ported:** local_cyl_micelle and local_planar_micelles are stubs in the C sources (all
functions return 0). The sphere+R^-a and sphere+chains(SAW) functions of spherical_ellipsoidal_micelles call the
worm form factor sasfit_sq_p__q___worm_ps3_ (Pedersen-Schurtenberger); ported in batch 5 (2026-11-23). The core
functions sasfit_sphere_fc and sasfit_gauss_fc (sasfit_common/sasfit_utils.c) now use their series up to
qR = 0.1 and (qRg)² = 0.5 (before 1e-4: up to ~1e-8 relative error from cancellation); rebuild of the SASfit core
needed.

**Batch 6 (2026-11-24):** all functions with a log-normal size distribution agree with the C code only to
~1e-4 (up to 1e-3 at large q): SASfit's find_LogNorm_int_range ends the integral 3.7 σ above the peak of
x^(2 dim) LN(x) (sasfit_common, not changed), the ports integrate over ±8 σ (generalized_formfactor, capped_cylinder
and vesicle_peg_laplace use Gauss-Hermite in C as well since 2026-12-23). Not ported yet in thin_objects:
ff_ellsh_sd_homoxs, ff_ellsh_sd_bilayergauss, ff_cylsh_sd_homoxs, ff_cylsh_sd_bilayergauss (P'(q) of thin
ellipsoidal shells and closed hollow cylinders) and the P'(q) structure-factor-slot functions (worm_ps3 PRISM/RPA,
thin spherical shell, gGC). The four shell functions are ported in batch 8.

**Batch 7 (2026-11-24):** plugins cylinders and ellipsoidal_shell. Not ported: ff_alignedcylshell (oriented,
ψ-dependent). The ellipsoidal shells with σ > 0 agree with C to ~1e-6 (C's truncated log-normal range); the
spheroids and ellipsoidal_shell_0 do not depend on their p[4] (dummy).

**Batch 8 (2026-11-24):** plugins triax_ellip_shell, hyperbranched_polymer, helix, pcs_fuzzy_cyl and the
remaining thin_objects shells (fuzzysphere was already complete). Not ported: ff_carved_triax_ellip_shell (undocumented work in
progress) and ff_triax_ellip_shell_sq_baba_ahmed_1/2 (need the Baba-Ahmed structure factor of another plugin). Functions with a log-normal
distribution (triax σ > 0, pcs_fuzzy_cyl σ_R > 0) agree with C to ~1e-4 (C's truncated range) and with scipy to
~1e-9. The volumes of pcs_fuzzy_cyl are cross-section areas (Pcs), those of the thin superhelices contour lengths.

**Batch 9 (2026-11-24), distributions and peaks** (`ports/distributions.py`, 39 functions): plugins
peak_trapezoidal (8 trapezoids + 2 smoothed), q_distribution (q-exponential, q-Gaussian, q-Weibull, area and
amplitude), kappa_generalized_distribution (κ-generalized gamma and logistic), generalized_distributions (GEV,
generalized hyperbolic, generalized inverse Gaussian, generalized normal, exponentiated generalized Pareto),
metalog (sd_metalog_clipped/_log_clipped/_logit) and t_r_y (sd_fgld_, sd_egu_w_l, sd_w_l_e_, sd_n_l_c_,
sd_n_u_gl__, sd_u_e_gl__). Every port has a complete `_v` (all selectors 0–10, see below); statistics the C code
lacks come from closed forms, scipy.stats (genextreme, genhyperbolic, geninvgauss, genpareto, beta/t for the
q-Gaussian) or quadrature/root finding. All agree with the fixed C code to ≤ 2e-14 (intensity) and ≤ 1e-12 (`_v`).
The five generalized `_ampl_` functions were stubs in C until 2026-12-23 (now implemented as in the ports). Not ported: sd_e_l_ll_, sd_g_c_e__,
sd_ll_l_gl__, sd_p_w_gl__ (C stubs) and the t_r_y/metalog form-factor wrappers.

**Batch 3 (2026-11-18), not ported yet:** fuzzysphere, stochastic_models, gen_exp_sphere
(large tabulated data), the structure factors of fractal_obj (sq_*), the worm form factors of thin_objects
(sasfit_sq_p__q___worm_ps3_, needed for the sphere+R^-a / SAW micelles).

Deviations of the C code before 2026-11-17, all fixed in the SASfit sources on 2026-11-17 (plugins
deformed_polymer_network, reptating_chain, shearflow, shearflow_polymers_lin; rebuild needed). The ports compute
the corrected result; `intensity(..., c_compat=True)` reproduces the old C behaviour for comparisons with an old
SASfit build: `tools/port_check.py --old-sasfit` (or `check.compare(..., old_sasfit=True)`) uses it.

* **polymer_under_shearflow:** the sector average is divided by 2Δ instead of Δ (result halved), Δθ0 = 0 divides by
  0, and the averaged sector is θ0 ± Δθ0/4 instead of ± Δθ0/2 (also **ring_under_shearflow**).
* **ring_under_shearflow2:** for Δθ0 > 0 the sector integral is not divided by its width, Δθ0 = 0 divides by 0.
* **polymer_under_shearflow1:** ψ is read from p[7]; the parameter list has ψ at p[2].
* **reptating_chain:** I0 is never applied.
* **shearflow_lin_g1:** Δφ = 0 gives 0/0.
* **two-stage formula** (polymer_under_shearflow2, shearflow_lin*): 2(e^{-bf}/c + (1-e^{-bf})(1/b-1/b²) + ...) loses
  digits for small q (relative error ~1e-5 at q Rg ≈ 0.005) and is 0/0 at q = 0; the port uses the closed form of
  2∫(1-x)e^{-g(x)}dx with stable (1-e^{-z})/z terms. Likewise D(x) = 2(x-1+e^{-x})/x² in the reptating chain.
* **WE networks, reptating chain:** a ψ < 0 check on a scratch value before it is set (removed); the reptating chain
  now uses the series of D(x) for |x| < 0.2 and returns I0·D(α) for λ = 1.
* **polymer/ring_under_shearflow1:** no I0 (p[1] was a dummy parameter, now I0); ring_under_shearflow1 had the
  weight (1-x) instead of 2(1-x), so P(0) = 1/2 (now P(0) = 1).

**Sheared objects** (`ports/sheared.py`): core-shell cylinders and spheroids with an orientation distribution
p(θ, φ) and a log-normal size distribution. I(q, ψ) = <∫ p |A(q, γ)|² dΩ>_ν with ∫ p dΩ = 1, so I(0) = (Δη V)².
Checked against independent references (isotropic average for κ = 0, full-sphere double integrals, the aligned
limit, the log-normal average) and against the corrected C sources (~1e-13 for σ = 0;
`tests/studio/test_sheared_ports.py`). For σ > 0 the C function cuts the ν integral at the 99.9 % point of the
ν⁶-weighted log-normal (deviations ~1e-5), so the comparison samples σ = 0.

*Methods and speed (2026-11-18).*

* **Legendre method** (default): A²(q, γ) is expanded in Legendre polynomials of cos γ,
  a_l(q) = ∫ A² P_l dt, and I(q, ψ) = Σ_l (l+½) a_l(q) g_l(ψ) with g_l(ψ) = ∫ p(û) P_l(û·q̂) dΩ. For the axially
  symmetric distributions g_l = p_l P_l(cos ψ) (addition theorem) with the moments p_l of p(θ); for Hayter-Penfold
  from the Fourier series of p in φ (even m) and normalised associated Legendre functions (cost ~ l·m·n_θ;
  the θ, φ quadrature only above l = `HP_LMAX`). Per q only a 1D
  integral over cos γ is needed (l up to ~1.2 q D + 40), and every ψ costs a Legendre sum: a 64 × 36 map takes
  0.01 s (σ = 0) instead of ~1 s. Agrees with the quadrature method to ~1e-12.
* **Size average**: A(q, γ; ν) = ν³ A(qν, γ; 1), so I(q) = Σ_k w_k ν_k⁶ I₁(q ν_k). The ν nodes (composite
  Gauss-Legendre in ν) resolve the oscillations of I₁(q ν) in ν, ~3 per period π/(q D). **Correction:** the
  24-node Gauss-Hermite rule used until 2026-11-18 did not; for σ > 0 the ports were off by 4e-4 at q D ≈ 13 and
  up to tens of percent at q D ~ 100 (the comparison with C only sampled σ = 0).
* **Schulz-Zimm** (`size_dist="schulz"`, ports `ff_sheared_{cylinders,spheroids}__<kind>__schulz_`, Python only):
  mean 1, relative standard deviation σ < 1. For spheroids the size average of A² is analytic (series and closed
  forms of the sphere block, `pysasfit.scatter.blocks`, Wagener & Förster 2023), for cylinders by ν nodes.
* **Quadrature method** (`method="quadrature"`, as the C plugin): θ, φ double integral; with Numba as a compiled
  kernel in parallel over the q points (`ports/_sheared_numba.py`, J₁ from Cephes as in SciPy). Choose with
  `sheared_intensity(..., method=..., backend=...)`, `sheared.METHOD` / `PYSASFIT_SHEARED_METHOD`,
  `sheared.BACKEND` / `PYSASFIT_SHEARED_BACKEND`.

Errors of the C plugin, **fixed in the SASfit sources on 2026-11-17** (plugin sheared_objects; rebuild needed —
older builds give wrong results):

* `abs()` of a double in pMaierSaupe, pGauss, pOnsager, pHeavysidePi and pLegendre truncated θ to the integer 0 or 1
  → `fabs()`.
* θ ∈ [0, π/2], φ ∈ [0, π] is a quarter of the sphere; only the cylinder Boltzmann function multiplied by 4, and the
  cylinder amplitude had an extra factor 2 (`2*gsl_sf_bessel_j0`) → factor 4 everywhere, no factor 2.
* Hayter-Penfold missed the half with γ₋ → `cubature_param.gam2 = gamHPminus` is added in the integrand, factor 2;
  the spheroid version never set `cparam.gam` → set.
* pOnsager used cos(x) instead of cos(θ) for κ > 10 → fixed. The Heaviside θ range was wrong for |κ| > 2/π (band:
  [1/|κ|, π/2] instead of [π/2-1/|κ|, π/2]) → fixed.
* Boltzmann cylinder: the φ limits were never set (strategy switch) → same sasfit_cubature call as the others.
* pLegendre wrote 8 values into Pl[7] (unused) → removed; sheared_cylinders__legendre_ did not compile (`ierr`) and
  was not exported → fixed, added to interface.c, CMakeLists.txt and the header (parameters P2, P4, P6).

Observations on the C code made while porting, and the fixes made in the SASfit sources on 2026-11-17
(`src/plugins/polymer_rings/sasfit_ff_ringpolymerB{MB,Z}.c`, `src/plugins/deformed_polymers/*.c`; they take
effect after rebuilding the SASfit plugins):

* **Rings (BMB, BZ):** the kernels exp(-μ (x(1-x))^a) are concentrated in a layer of width μ^{-1/a} at the end
  points for large q Rg. Adaptive integration over [0, 1] misses it. SASfit (default settings) gave wrong values
  from q Rg ≈ 350 on and 0 beyond. Plain GSL QAGS failed from q Rg ≈ 30, CQUAD was off by ~1e-3 at q Rg ≈ 45.
  *Fix:* the exponent is symmetric under x → 1-x, so P = 2 ∫_0^{1/2} exp(-μ s(x)) dx, and the upper limit is cut
  where μ s(x) > 45. Now plain QAGS gives 1e-9 up to q Rg = 10³, and the C functions are 3–10× faster.
* **Deformed generalized Gaussian chain:** the Guinier approximation exp(-β/3) for √β < 0.1 (error up to ~4e-6)
  and the cancellation just above it were replaced by the exact series for u < 1. C and port now agree to 1e-14.
* **Deformed rings:**
  - the `psi < 0` check read the scratch value p[MAXPAR-1] before it was set; it and the `theta_0 < 0` check were
    removed (any angle is allowed);
  - the parameter structure passed to the ring function is now initialised with `sasfit_init_param`, and its
    errors are passed on.

## Statistics of distributions and peaks (`_v`)

All size distributions give every selector in C as well since 2026-12-12; the full description (conventions,
closed forms, accuracy, C changes) is the page {ref}`statistics_v` of the function reference.

For size distributions and peaks the third argument of `_v(u, p, dist)` selects a statistic
(`enum sasfit_dist`, sasfit_common.h); pySASstudio calls it as `SASfitFunction.volume(u, dist=...)`, the ports as
`spec.volume(u, p, dist)` (constants in `ports.distributions`). For form factors it remains the volume index.

| dist | name | argument u | port result |
|---|---|---|---|
| 0 | TYPE | – | 1: defined by its quantile function, 3: by its density |
| 1 | QUANTILE | y ∈ (0, 1) | Q(y) |
| 2 | QUANTILE_DENS | y | q(y) = dQ/dy = 1/p(Q(y)) |
| 3 | PROBABILITY | x | N·p(x) (size distributions), p(x) (peaks) |
| 4 | CUMULATIVE | x | N·F(x), F(x) |
| 5 | MODE | – | position of the maximum of p (end point if p diverges there) |
| 6 | MEAN | – | E[X] (inf/nan if it does not exist) |
| 7 | VARIANCE | – | Var[X] (inf/nan if it does not exist) |
| 8 | MEDIAN | – | Q(1/2) |
| 9 | SKEWNESS | – | Bowley: (Q(¾) + Q(¼) − 2Q(½)) / (Q(¾) − Q(¼)) |
| 10 | EXCESS_KURTOSIS | – | Moors ratio (Q(⅞) − Q(⅝) + Q(⅜) − Q(⅛)) / (Q(¾) − Q(¼)), as in C (1.2331 for a normal distribution; not an excess) |

Statistics refer to the normalised shape: without amplitude A, background, the x^−α weighting of the metalog
intensity and the clipping to [bl, bu]. Checked in `tests/studio/test_batch9_ports.py` against C, quadrature
(∫p = 1, F, mean, variance), Q(F(x)) = x, q·p = 1, the maximum of p and scipy.stats closed forms.

C fixes (batch 9, `patches_2026-11-24/11_batch9_distributions_peaks.patch`): q-exponential/-Gaussian/-Weibull
normalisations (area at SHIFT, ln_q with q′ = 1/(2−q), no cut at z < 0, q-Weibull peak height), κ-exponential in
the asinh form (cancellation in the tails), κ-gamma κ = 0 branch missing 1/σ, κ-logistic amplitude normalised at
its own mode, metalog QUANTILE_DENS = 1/q (gave q, so PROBABILITY was q²), t_r_y: egu_w_l statistics from its own
quantile (called fgld), n_l_c exp(−t²/2) and N in the CDF, w_l_e N in the CDF, n_u_gl N in `_f`, u_e_gl zero for
x < 0; parameter tables of sd_fgld_, sd_n_u_gl__, sd_u_e_gl__ and the generalized `_ampl_` headers.

## Parameter domains and default values

Every port has a description of its parameters, ``spec.params`` (:mod:`pysasfit.studio.ports.params`): for each
parameter its domain (lower/upper bound, open or closed), a default value and a kind (length, sld, intensity,
angle, exponent, count, fraction, dimensionless, dummy; lengths in the unit reciprocal to q, the numbers chosen
for q in nm⁻¹). It comes from

1. ``ports/param_table.py``, generated by ``python tools/gen_port_params.py``: the names of the plugin headers and
   the bounds parsed from the ``SASFIT_CHECK_COND*`` domain checks of the C sources (a check of one parameter
   against a number becomes a bound, other checks become rules), kinds guessed from the names. Ports without a C
   source (the polyhedra, for example) take their domains from their own description; the tool prints how many
   there are, ``--list-missing`` names them;
2. default values by kind;
3. ``ports/param_defaults.py``: hand-written defaults and corrections (per parameter name and per port).

Derived from it:

* ``spec.check(p)`` / ``spec.validate(p)``: the domain check with the C messages (``R(-3) < 0``); the Python
  functions call it once per evaluation, so an invalid value gives the same error as the C plugin;
* ``spec.defaults()``: the default vector; the explorer starts new contributions with it (``ff_py_*``);
* ``spec.suggest(q, I)``: values suggested for measured data: all lengths scaled together so that the largest
  is 2/q_mid (q_mid: geometric mean of the q range), then I0 (or the contrasts) matched to the data at low q.
  The explorer button *Suggest from data* does the same for any function (also C plugins: kinds guessed from the
  names) and sets the scale (or the amplitude N of the size distribution).

``python tools/write_header_defaults.py <SASfitGit/src/plugins>`` writes the defaults and domains into the
parameter tables of the plugin headers: every row gets, after the description, a cell with the default value and
one with the domain (syntax agreed 2026-11-24)::

     *       <td>\b R_c</td>
     *       <td>core radius containing solvent</td>
     *       <td>(default=10)</td>
     *       <td>[0;+inf)</td>

The domain uses `;`, `+inf` / `-inf`, square brackets for closed and round brackets for open bounds; a bound
may also be the name of another parameter (`[0;R_c]`). A row without description keeps an empty description
cell, so the order is name, description, default, domain. Values already in the header that differ from the
port are kept (set by hand; the tool reports them so that the port can follow, `--force` overwrites). The
pySASfit header parser reads the cells in any order after the name; the older paragraph
`\par Default values and domains:` is obsolete, removed from all headers and only read as a fallback.

**Systematic check (2026-11-24).** The defaults and domains are written for every ported plugin function (267 functions in
44 plugin headers; the Python-only variants `ff_sheared_*__schulz_` and the libsasfit core functions have no
plugin header). Every port is checked at its defaults: each default lies inside its domain and satisfies the
rules between parameters, and the function is finite, not identically zero and (form factors) not negative on
q = 1e-3 … 10. Reading the written headers back with the pySASfit parser gives exactly the defaults and domains
of the ports. `write_header_defaults.py` writes only the parameters listed in the header table (trailing unused
parameters of a port are left out; other count differences are reported, not written) and 12 significant
digits for the bounds. Domain policy: lengths, radii, widths ≥ 0 (or > 0 where the function divides by them);
scattering length densities, contrasts and excess scattering lengths are **not** restricted – the template
checks `eta < 0` / `beta_r < 0` of SASfit's plugin skeleton were removed from rod, flat/Porod cylinders,
Kratky sphere, Teubner–Strey, the three pearl necklaces and the multilamellar vesicle (C and ports). Header
fixes found on the way: missing `</table>` (sphere+R^-a ×3), malformed `/td>` (two thin_objects tables), an
unterminated comment block and `</tr></tr>` (boucher_cyl), and the unused 8th parameter of the modified
pearl necklace (was documented as g). Defaults set by hand in `sasfit_sphericalshells.h` (sphere, hollow sphere, spherical shells i–iii, multilamellar vesicle) were taken over by the ports, except ν of spherical shell ii (inner radius νR, the C code requires 0 ≤ ν < 1: default 0.8, domain [0;1)). Each new port batch runs the tool for its plugins.

## Magnetic ports (2026-11-23)

`ff_magnetic_shell_psi` and `ff_superparamagnetic_ff_psi` (libsasfit core) are ported with an additional
`PortSpec.terms(q, p, psi)` that returns the magnetic basis terms (NN, NM, MH, MSF, CH). The channel of a data set
is then a setting of the data set, not a separate function ({doc}`polarisation`). Without a setting the ports give
the SASfit result with their `pol` parameter; the comparison with the C functions runs as for every port.
C fix: `ff_magnetic_shell_cross` wrote ψ = π/2 into the caller's ψ parameter and read it as degrees
(sin²ψ = 7.5e-4 instead of 1); it now uses ψ = 90°.

## Speed of the slowest ports (2026-12-22)

Times for 100 q points with the default parameters (2 CPU cores, Numba installed):

| port | before | now | change |
|---|---|---|---|
| `ff_langevin`, `ff_langevin_*`, `ff_tisane*` | 10–18 s | 0.04–0.1 s | composite Gauss–Legendre (20 points) between the jumps of the adiabatic sign instead of scipy `quad` per piece; panels ≤ 0.25 rad of the field phase, divided by the steepness of the Langevin function (1 + μ/kT (B₀ + B₁)); deviation from a 30× refined rule ≤ 2·10⁻⁶ |
| `ff_msas_gdab` | 148 s | 0.2 s | the r range ended at \|G/G₀\| < 10⁻¹⁷, below the rounding floor of G/G₀ (1.1·10⁻¹⁶), so it always ran to the cap 10⁴ ξ; now 10⁻¹⁵ (omitted tail < 10⁻¹⁵) |
| `ff_msas_polydisp_spheres` | 24 s | 1.9 s | G(z) of all radii as one matrix (was a loop over z) |
| all `ff_msas_*` | — | — | Hankel transform: q values grouped in octaves, f(r) evaluated once per group (was once per q), transforms as matrix products; equal to the per-q rule to 10⁻¹⁰ |
| `ff_carved_triax_ellip_shell` | 26 s | 2.4 s | Numba: j_l(q r) of all orders by Miller's downward recurrence (was `spherical_jn` per order), Legendre recurrence, parallel over orientations |
| `ff_spheroid_w_dbl_sz_distr` | 13 s | 6 s | Numba: the triple sum over both semi axes and the orientation fused, parallel |

The compiled kernels (`ports/_ports_numba.py`) use the same nodes and weights as the NumPy code (identical to
rounding, tested); without Numba the NumPy code runs. Evaluating the nodes of the size integral in threads gives
no gain (the Python ports hold the interpreter lock), so the size integral stays serial.

### Oriented primitive objects (2026-12-23)

The superellipsoid / superquadric, supershape, rational supershape and super-toroid helix spend their time in one
operation: a sum over 10⁴–10⁶ quadrature nodes for every vector Q, for the detector maps and, several thousand Q
per q point, for the orientation averages of the `*_opo_random` functions. Their function sheets took 15 min to
4 h. The sums now run as compiled kernels:

| amplitude (per Q vector, 2 CPU cores) | NumPy | Numba | how |
|---|---|---|---|
| superellipsoid, superquadric | 0.53 ms | 0.13 ms | cos(Q_x x) once per node row, sinc skipped for Q_z = 0 |
| supershape, rational supershape | 3–27 ms | 0.8–5 ms | the nodes separate in θ and φ: Q·x = a_θ c_φ + Q_z s_φ |
| super-toroid helix | 18–650 ms | 3–51 ms | e^{iA} once per θ row, J₁ and J₂ from one sin/cos pair |

All kernels run in parallel over Q (all cores) and build no (Q × nodes) temporary arrays. Function sheets of
these five models on 2 cores: 77–171 s each (before, on the NumPy code: 940 s to 3.9 h).

**GPU** (`ports/_ports_gpu.py`): the same sums as CuPy kernels, one GPU block per Q vector, its threads take
every 128th node and add their partial sums in shared memory (a fixed tree, so the result does not depend on
timing). Double precision; the kernels are compiled on first use and compared with NumPy (self-test). Used
according to the setting *Shared numerics → Calculation on the GPU* (`numerics.gpu.backend`, default: the GPU
from 64³ node terms on, when one is usable). CuPy runs on NVIDIA (CUDA) and on AMD GPUs (ROCm, Linux); the
kernel text uses only what NVRTC and hipRTC both accept. Double precision is fast on data-centre GPUs (A100, H100,
MI series), 1/32 to 1/64 of single precision on consumer cards (GeForce, Radeon). Large sums are split into
launches below the Windows display-driver watchdog. A GPU failure (e.g. out of memory) switches these kernels to
the CPU for the rest of the session, with a warning. `python -m pysasfit.core.gpu` reports whether the kernels
compiled and passed the self-test; `python -m pysasfit.studio.ports._ports_gpu` times the five slow functions on
the GPU and on the CPU of the computer and prints the deviation between them. With a GPU that is slow in double
precision (laptop and consumer cards) the CPU can be faster on a many-core computer: then set *Calculation on the
GPU* to "CPU".

Without a GPU the tests (`tests/studio/test_opo_accel.py`) compile the kernel text as C and compare it with
NumPy (to 1e-13), and check the dispatch, the CPU fallback and the launch splitting; with a usable GPU they also
compare the GPU with NumPy for the seven test cases. Order of preference: GPU (setting), Numba, NumPy; all agree
to rounding (≤ 2·10⁻¹⁵ of the largest amplitude).

## Models of Jscatter (2026-12-23)

Jscatter (R. Biehl, <https://jscatter.de>) has form factors that neither SASfit nor its ports have. 21 of them are
implemented in Python from the literature, in `ports/jscatter_polymers.py` and `ports/jscatter_shapes.py`. They are
*Python-only*: there is no C plugin, `spec.origin == "Jscatter"` and `spec.c_reference` is False. pySASstudio offers
them as `ff_py_js_<model>` in their own form-factor menu, **Jscatter models**. Every model has a reference sheet
(`tools/plugin_sheets/content/jscatter_models.py`, pages in `functions/jscatter/`).

| menu | functions |
|---|---|
| Polymers | `ff_js_linear_chain_orz`, `ff_js_star_orz`, `ff_js_ring_orz` (Gaussian bead chains with freely-rotating-chain statistics, as in the optimized Rouse–Zimm model), `ff_js_alternating_copolymer`, `ff_js_polymer_cor_length`, `ff_js_weak_polyelectrolyte` |
| Micelles | `ff_js_core_shell_gaussian_corona`, `ff_js_flowerlike_micelle` |
| Multi-shell bodies | `ff_js_multishell_sphere`, `_ellipsoid`, `_cylinder` (optional Kaya–Souza caps), `_disc`, `_bicelle` (superellipse rim), `ff_js_multilayer` |
| Decorated and inhomogeneous | `ff_js_drop_decorated_core_shell`, `ff_js_raft_decorated_core_shell`, `ff_js_inhomogeneous_sphere`, `ff_js_inhomogeneous_cylinder`, `ff_js_ellipsoid_filled_cylinder` |
| Bead models | `ff_js_ideal_helix`, `ff_js_polygon_beads` |

Jscatter builds the decorated and inhomogeneous particles from grid points or random clouds. The ports instead
average analytically over independent random positions of the drops, rafts or ellipsoids, so they have no
Monte-Carlo noise and are fast enough to fit. Lists of shells have a fixed maximum length (6 for the sphere, 4
otherwise, 3 for the decorated particles), selected by the first parameter.

`tests/studio/test_jscatter_models.py` checks limiting cases, the relations to SASfit functions (e.g.
`ff_js_core_shell_gaussian_corona` is `ff_sphere_chains_rw_`, and the capped cylinder is `ff_capped_cylinder` for
every h), and analytic forward scattering and volumes. If Jscatter is installed, it also compares with Jscatter 1.9.
The comparisons found the following differences in Jscatter; the ports follow the literature:

- `linearChainORZ`, `multiArmStarORZ`, `ringORZ` omit the 1/6 in exp(-q²⟨r²⟩/6): their curves are the ports' at q√6.
- `multiArmStarORZ` uses positive inter-arm bond correlations, so its two-arm star is not the linear chain.
- `sphereCoreShellGaussianCorona` uses the chain volume N_agg·V_mon instead of N_mon·V_mon.
- `multiShellCylinder` with caps and h ≠ 0 uses the cylinder radius instead of the cap radius in the cap integrand.
- `multiShellBicelle` integrates the rim with 17 fixed Gauss points (0.3–2 % for several rim layers).
- `multilayer` with thickness fluctuations shifts the central layer off-centre.
- `dropDecoratedCoreShell` and `raftDecoratedCoreShell` give each hcp grid point the volume of a whole hcp cell,
  which holds two points, so the decoration excess is doubled.
- `ellipsoidFilledCylinder` uses J₀ instead of sin(x)/x for the cylinder length factor.
- `idealHelix` is normalised at the first q of the call; `polygonPoints` repeats the first bead.

## Writing a port

A port module defines functions `f(q, p, psi=None)` and a list `SPECS` of dictionaries with the fields of
`PortSpec` (name, intensity, parameters, psi_index, sample ranges, tolerance, C source, notes); it is registered
in `ports._load()`. Quadratures should be vectorised over q (e.g. `ports.quadrature.tanh_sinh_01`).
