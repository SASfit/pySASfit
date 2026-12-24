(sasfit_numerics)=
# Numerical improvements of the SASfit plugins

This page collects the changes to SASfit's C code (plugins and `libsasfit`) in which the formula was right but its
evaluation was not accurate, stable or fast enough. Errors in the formulas themselves are listed in {doc}`sasfit_bugs`.
The changes were made in November–December 2026, while the functions were ported to Python and checked against
independent references (mpmath, scipy, closed forms, the scattering equation formalism of pySEBpolymers). The
patches are listed on {doc}`sasfit_bugs`. A rebuild of the plugins (and of `libsasfit` where noted) is needed.

The accuracies quoted are relative deviations from the exact value.

## Recurring patterns

**Cancellation at small q.** Closed forms such as (sin x − x cos x)/x³, 2(e^{−u} − 1 + u)/u², Γ(a) − Γ(a, u) or
expressions divided by q³ … q⁶ lose all digits when q → 0. They were often protected only by a switch to a Guinier or
Taylor form far too close to 0 (u < 10⁻⁶), so that the region in between had large errors. The remedies are:

- a power series (or Padé form) up to a threshold where the closed form is accurate again, typically u ~ 0.1 … 1;
- `expm1`, `log1p` and forms like 2 sin²(x/2) instead of 1 − cos x;
- functions written in terms of positive quantities, e.g. g(z) = (e^{−z} − 1 + z)/z² and h(z) = (1 − e^{−z})/z for
  Gaussian chains, or u^{−a}γ(a, u) by its series instead of Γ − Γ_inc.

**Guinier switches.** Several functions replaced the exact form by exp(−q²R_g²/3) below a threshold. This leaves an
error of order (qR_g)⁴ and a jump at the switch. It was replaced by the exact series.

**End-point layers in integrals.** At large q many integrands are concentrated in a thin layer: near x = 0 for the
pair-distance integrals of chains and rings, at the diagonal ν = μ for double integrals, near y = 1 for the
reptating chain. Adaptive integration over the whole interval misses the layer and returns 0 or wrong values. The
remedies are a cut where the exponent exceeds ~45, a split at the layer, a substitution that stretches it, or graded
panels.

**Truncated series and asymptotic branches.** Series cut after too few terms, or a crude asymptote used too early,
were replaced by convergent series with a tail estimate or by uniformly accurate forms.

## libsasfit core

- **sasfit_sphere_fc:** the Padé form is used up to qR = 0.1 (was 10⁻⁴). Up to 10⁻⁸ relative error in between.
- **sasfit_gauss_fc:** the series is used up to (qR_g)² = 0.5.
- **`sasfit_invert_func_v` (2026-12-23, `sasfit_fixed_point_acc.c`):** the cumulative distribution of the
  quantile-defined distributions (metalog, metalog log/logit, fgld, egu_w_l, n_l_c, w_l_e; 21 plugin functions) is
  found by inverting Q(y) on y ∈ [0, 1]. The Brent iteration stopped at the relative width eps_anisotropic (GUI default
  10⁻⁵), so F had absolute errors up to ~10⁻⁵. For the profiles N (1 − F) this is the whole tail. The profile levelled
  off at ~7·10⁻⁶ N instead of decaying, and up to b_u it added a shell. Against mpmath: I(0) was 0.4 % too large
  (b_u = 8 median radii), and I(q) was off by 10⁻⁵ … 3·10⁻³. The bracket (Brent, bisection, false position) now
  stops at full double precision (4ε relative, 4ε·(b_u − b_l) absolute). The error drops to 10⁻¹⁴ … 3·10⁻¹³, and the
  inversion takes ~40 % longer. Extended precision (long double) is not needed. It would also change nothing with
  MSVC or on ARM64, where long double is double. The derivative-based choices (Newton, secant, Steffenson; a finite
  difference derivative on a logit scale) stay at 10⁻⁴ … 10⁻³ for these distributions with either tolerance:
  use Brent–Dekker (the default) for them. The Python ports invert Q by bisection in logit y to full precision.
- **Log-normal integration range:** `find_LogNorm_int_range` ends the size average 3.7σ above the peak
  of x^{2·dim}·LN(x). Functions with a built-in log-normal that use it agree with exact integration only to
  ~10⁻⁴ (up to 10⁻³ at large q). Replaced on 2026-12-23 by 48-point Gauss–Hermite quadrature in ln x (as in the
  ports) in: generalized_form_factor, lesser_generalized_form_factor(2), capped_cylinder (with Gauss–Legendre in the
  orientation and the cap; it took minutes per q with sasfit_cubature, now ~0.1 s) and vesicle_peg_laplace. The
  function itself is unchanged and still used elsewhere.

## Spheres, shells, profiles

- **Sphere family (sphericalshells):** digits were lost for 10⁻⁴ < qR < 0.01. Now a stable Φ(x).
- **fuzzysphere:** (sin u − u cos u)/u³ is replaced by a stable form (it was 10⁻⁵ off at qR = 10⁻⁶).
- **LinShell, LinShell2:** the closed forms divided by q³ and q⁴ and were 100 % wrong at qR ≈ 10⁻³. They are now
  written with the sphere amplitude and χ(x) = ∫₀¹ t³ sinc(xt) dt (series below x = 1).
- **ExpShell, coreshellmicrogel:** a quadrature branch for small q(R + dR).
- **gen_gauss_sphere:** a complete asymptotic expansion of ₁F₁ (power term plus cos(πα/2)·exponential term).
- **triax_ellip_shell (11 files):** Φ(u) cancelled at small u, and the cubature hung at q = 10⁻³. Now a stable phi.
- **pcs_fuzzy_cyl:** rc_exp_sh_cyl_f is split at the SLD step at R_c; it was up to 10⁻⁵ off.
- **Lindley profiles:** tail cancellation.

## Cylinders, discs, thin objects

- **ff_disc:** the series was used only below qR = 10⁻⁶; it is now used up to 0.25 (11 terms). The amplitude
  2(1 − cos u)/u² is now sinc²(u/2).
- **longcylinder, flatcylinder:** the closed forms cancelled at small q (2·10⁻⁴ at qL = 10⁻⁴). Now a seven-term series
  below q·max(L, 2R) = 0.3, and ω(σ) by its series for σ < 1.
- **Thin disc P′(q):** NaN at q = 0 and cancellation for small qR; now a series below u = 0.1.
- **Ribbon:**
  - F(x) = ₁F₂(½; 3/2, 2; −x²) was computed with `sasfit_pfq` and replaced by the asymptote 2/(qB) above qB/2 = 3. The
    errors were up to 2.3 % (0.15 % at qB/2 = 30).
  - F is now computed as [J₁(2x) + 2Σ J_{2k+1}(2x)]/x with Miller's recurrence (10⁻¹⁴).
  - The Schulz average of the width is a single integral with at most (k + 2)/4 oscillations for any q.
- **Koyama worm (not changed):** the ⟨R⁴⟩ series is used only below 10⁻⁴ (~10⁻⁹).

## Worm-like chains

- **fRg2:** the R_g of the worm lost all digits for L ≪ l_b; now a series below n = 1.
- **IDebye:** was 1 − u/3 below u = 0.01 (8·10⁻⁶ error); now a series to 0.05 plus `expm1`.
- **Sharp–Bloomfield term:** 7/(15u)(1 − e^{−u}) cancelled; now a stable `SB_term`.
- **PS3:** dS/dq at q₀ is now computed with the step 10⁻³q₀. The absolute step 10⁻⁸ gave 10⁻⁸ relative error in the
  large-q coefficients.
- **PS2:** 1 − exp → −expm1.
- **Kholodenko worm:** beyond q = 10π/l_b the asymptote π/(qL) was up to 2 % off. It is now
  π/(L√(q² − 9/l_b²)) − 2/(qL)², which is 2·10⁻⁴ at the switch; it agrees with pySEB WormLikeChain to 4·10⁻⁴. The
  contour integral now runs to 3L/l (to 50 only when ql/3 > 1).
- **Freely jointed chain of rods:**
  - (1 − γ)⁻¹ − n⁻¹(1 − γⁿ)(1 − γ)⁻² cancelled completely at qb = 10⁻⁵;
  - the series below 10⁻⁶ gave S(0) = 1 − 2/(3n);
  - γⁿ was NaN for γ < 0 and non-integer n (now |γ|ⁿ cos πn).
- **Koyama wrapper:** the Koyama integral was evaluated two or three times per call; now once.

## Polymer chains, stars, rings, branched polymers

- **Gaussian chains (gauss, gauss2, gauss3, gauspoly, benoitstar):** digits were lost for small q because the series
  was used only for u < 10⁻⁶. gauspoly now uses the Taylor series for x(1 + U) < ¼ and log1p otherwise.
- **Generalized Gaussian coil (3 functions) and the deformed chain:** the Guinier switch for qR_g < 0.1 (3·10⁻⁶ error)
  is replaced by the exact series of u^{−a}γ(a, u).
- **fract_branched_polym (Hammouda):** Γ − Γ_inc lost all digits at small qR_g. Now series.
- **Combs (Casassa–Berry):** the O(x⁴) numerators were differences of O(x²) terms, so all digits were lost at small
  qR_g. They are now written with g(z) and h(z) (no cancelling terms).
- **Ideal dendrimer:** cancellation of 2·10⁻⁴ and rounding of g. The tables of closed forms are replaced by the general
  pair-count formula I = [2n g(v) + h(v)² Σ_d N_d e^{−dv}]/n², in which all terms are positive.
- **Rings BMB and BZ (also in the deformed rings):** the kernels are concentrated in a layer of width μ^{−1/a} at the end
  points.
  - With default settings SASfit gave wrong values from qR_g ≈ 350 on and 0 beyond. Plain QAGS failed from qR_g ≈ 30.
  - Now P = 2∫₀^X with X where μs(x) = 45: 10⁻⁹ up to qR_g = 10³, and 3–10× faster.
- **Confined Gaussian chain (Zorn):** GSL ₁F₁(D/2 − 2; −½; −z) failed for z ≳ 40 (I = −∞ for D ≥ 4 at qR₀ ≳ 100). It is
  replaced by the asymptotic series (10⁻⁹ against mpmath).
- **Dolgushev–Krutyeva:**
  - The cosh ratio is now computed as a power series for a ≤ 1 and in exponential form for a > 1 (it overflowed or
    cancelled).
  - The double integral is taken in t = ν − μ with t = x⁴, which resolves the layer t ≲ 6/(q²Nl²) and removes the kink
    of the half-square formulation.
  - Port and C agree to 4·10⁻⁸; the free chain equals the Debye function up to qR₀ = 10³.
- **Pearl necklaces:** the closed forms were 0/0 at q = 0 and cancelled for small qA. They are replaced by finite
  geometric sums (integer N_p), a binomial series (real N_p) and Gauss–Legendre for LambdaExt at qL < 2. The Ψ series is
  now used to 0.05.
- **Shear flow (two-stage formula):** 2(e^{−bf}/c + (1 − e^{−bf})(1/b − 1/b²) + …) lost digits for small q (10⁻⁵ at
  qR_g ≈ 0.005) and was 0/0 at q = 0. Now a stable closed form with (1 − e^{−z})/z terms.
- **Reptating chain:**
  - D(x) = 2(x − 1 + e^{−x})/x² is now a series for |x| < 0.2.
  - The series H(x, t/τ) decays only like n⁻⁴ at t = 0, and the old early stop at 10⁻¹⁰ made S(t = 0) deviate from D(β)
    by up to 2 % at qR_g = 60. Now n ≤ 99 plus the exact tail H(x, 0) = 12/x² − 24 tanh(x/2)/x³; S(t = 0) = D(β) to
    10⁻¹⁴.
  - The y integral is split at the layer of width 1/β.
- **Deformed networks (WE, HSH, and their ring variants):** ln K is written without the cancellation of
  −as + aτ(1 − e^{−s/τ}), as −aτ(u + expm1(−u)) (port; C since 2026-12-23, agreement 10⁻¹⁵).

## Fractals and aggregates

- **massfractgauss:** the Kummer function ₁F₁(D/2; 3/2; −x) overflowed, and the asymptotic branch was 4·10⁻⁴ off.
- **fractal_series 1–3:** closed forms with a three-term series for q·x_max < 0.32 had errors up to 7·10⁻³. The
  integral ∫ SD(x) x⁶/(1 + q²x²)² dx is now evaluated directly.
- **Mass fractal structure factors:** q = 0 is handled by limits (see {doc}`sasfit_bugs`).
- **aggregate exp^α / overlap-sphere cut-offs, and the mass-fractal structure factors with the same cut-offs
  (2026-12-23):** C extrapolated the power law (qξ)^−D beyond qξ = 100 / 50, which drops the cut-off corrections
  ~(qξ)^−α (up to 2 % in S − 1). C and port now integrate at all q with Gauss–Jacobi (weight x^{D−1}) on the first
  panel and Gauss–Legendre panels resolving sin(qx) beyond (`sasfit_fractal_oscillatory` in `sasfit_fractal_utils.c`);
  where both integrate, the panels agree with QUADPACK to 3·10⁻¹⁰, and C agrees with the port to 10⁻¹¹.

## Structure factors of liquids

- **Percus–Yevick:** the closed form cancels as 1/A⁵ and was used down to 2qR = 10⁻⁶. The result was wrong for
  10⁻⁶ < 2qR < 0.05 (0.67 instead of 0.209 at 2qR = 3·10⁻³). Now kernels with Taylor series for A < 1; this also
  repairs hard_shell and GH.
- **GH:** the shell integral is computed by 10-point Gauss–Legendre.
- **RFA family (CS, MV, (4,3), LHR) and two_piecewise_constant:** results were of order 10¹⁶ at small q and NaN at
  q = 0. Now a Cauchy integral on a circle of radius 0.5 (64 points).
- **Sticky hard spheres:** the small-k series was wrong (S(0) = 0.714 instead of 0.296). The kernels are now used for
  all q.
- **sticky2, Sharma square well, thin square well:** the closed forms cancelled as 1/k⁶; now the shared kernels
  sw_kf1/2/3/5.
- **RMSA:** the asymptotic branch at κσ = 15 is continuous after the w56 fix.
- **One and two Yukawa:** the moments ∫₀¹rⁿ sin(kr)/(kr) dr (n = 2, 3, 5) of the direct correlation function were
  closed forms that cancel as 1/k⁴ and 1/k⁶; only k = qσ = 0 was treated separately. The n = 5 term was wrong by 10⁻⁵
  at k = 0.03, 0.2 % at k = 0.01 and 100 % below k ≈ 3·10⁻³ (it is a few per cent of S there). Since 2026-12-23 the
  ports and the C code use the series for k < 0.5; in C this is `TY_sinc_moments` in `2Y_utility.c`.
- **Two Yukawa, roots (C and port, 2026-12-23):** the coefficients of the degree-22 polynomial span up to 40 decades,
  so its roots are good to about 10⁻⁶. Each root is now polished by Newton iteration on the two nonlinear equations in
  (d₁, d₂), with a, b, c₁, c₂ from the linear system; C and port then agree to 10⁻⁹ instead of 10⁻⁴.
- **One and two Yukawa, root selection (C and port, 2026-12-23):** the criterion Σ|g(r)| inside the core comes from a
  transform of S(q) truncated at qσ ≈ 1000 and carries a noise of its own (Gibbs ringing at the contact
  discontinuity, Σ|g| ≈ 0.17 … 0.55 for the one-Yukawa grid, the same for all candidates near the hard-sphere
  solution). For small K a spurious root could undercut it; the level is now measured with the Percus–Yevick S(q) and
  candidates within 1.5 times it are decided by the smallest |d| (see {doc}`sasfit_bugs`).

## Lattices and multilayers

- **ordered_particle_systems:** paracrystal cancellation. The azimuthal normalisation K is computed by series in C
  (Lorentzian ≤ 10⁻¹⁰, Pearson ≤ 5·10⁻⁶ from the exact closed form used in the ports). Since 2026-12-23 C computes K
  of the Lorentzian and Pearson VII peaks by 64-point Gauss–Legendre quadrature (peak ψ ≤ 1/√a in tan θ, tail in
  ln ψ): ≤ 4·10⁻¹³ from the closed form for 10⁻¹⁰ ≤ a ≤ 10¹⁰, 1 ≤ b ≤ 100.
- **Multi-lamellar `_sd`:** the Gaussian average is now integrated exactly per interval between integers (S is linear
  there).
- **Frielinghaus multilamellar vesicle:** an O(n) recursion of eq. 11 with a qa → 0 limit, and the small-x series of K
  (Rshift = 0 was 0/0).

## Size distributions and peaks

- **κ-exponential (kappa plugin):** an asinh form instead of the old form, which cancelled in the tails (1.6·10⁻³).
- **EMG peak:** the flank cancellation is avoided with the log-erfc form.
- **`_v` statistics (header `sasfit_sd_stats.h`, patch 15r):**
  - moments are computed by quantile integrals on (0, ½) and (½, 1) at relative accuracy 10⁻¹¹, or with closed forms
    where known;
  - mode and median by Brent's methods;
  - C and Python agree to ~10⁻⁹.
- **guwelop sphere / cylinder / planar (2026-12-23):** the Fourier integrals of the profile N (1 − F) use
  Gauss–Legendre panels between quantiles of F, graded towards 0, cut at the quantile 1 − 10⁻¹⁴ (port; now also C,
  which used sasfit_integrate up to 1 − nriq and lost relative accuracy for qλ > 15: 10⁻⁸ … 10⁻⁴). Beyond qλ ≈ 15,
  I/I(0) < 10⁻¹³ and both are limited by rounding in the cancelling oscillatory integral.
- **Generalized form factor (σ_a ≠ 0):** the log-normal average is computed by Gauss–Hermite (port; C since 2026-12-23,
  before the 99.9 % range, ~3·10⁻⁴). C and port agree to 10⁻¹³.

## Stochastic models

- **One-cut, two-cut and intersection kernels:**
  - the two-cut kernel is written as a difference with `expm1`, which avoids cancellation;
  - negative asin g is integrated with ordered limits.
- **ThetaK:** 1 + erf(x) is replaced by erfc(−x) (3·10⁻⁸ in I(0)). σ = 0 now uses the closed sphere covariogram.
- **Forward scattering:** the Ooura transform `sasfit_intdeo` divides by q. A new `sasfit_stoch_forward()` computes I(0)
  with CQUAD on panels (10⁻¹² against mpmath).
- **Remaining:** `intdeo` is inaccurate for narrow or monodisperse radii, about 5·10⁻⁶ at σ = 0.

## Performance

- **Rings BMB/BZ:** 3–10× faster in C after the end-point cut. The Python ports are 15–40× faster than the old C.
- **Sheared objects (Python):** a Legendre expansion of A²(q, γ) with the addition theorem makes a 64 × 36 map take
  0.01 s instead of ~1 s. The size average uses composite Gauss–Legendre in ν, which resolves the oscillations of
  I(qν). The 24-node Gauss–Hermite rule used before was off by 4·10⁻⁴ at qD ≈ 13 and by tens of percent at qD ~ 100.
- **Multilamellar vesicle th36:** O(n) instead of the double sum.
