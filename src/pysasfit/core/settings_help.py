# -*- coding: utf-8 -*-
"""Explanations of every preference (shown in the Preferences dialog and in
docs/preferences.md). One entry per key of settings_schema; each says what the
value controls, what raising or lowering it does, and when to change it.
A test checks that every registered setting has an entry here."""

HELP = {
    # =================================================================== SLD profile
    # --- alpha path
    "sldprofile.opt.log_alpha_hi":
        "Start of the α path, as ln α − ln α₀ with α₀ = tr(B)/tr(A) at the starting profile (B: data "
        "Hessian, A: Hessian of the regulariser). The path runs from strong smoothing (this end) to weak "
        "smoothing. Raise it if the evidence curve (ln evidence vs ln α) is still rising at its left end.",
    "sldprofile.opt.log_alpha_lo":
        "End of the α path, relative to ln α₀. The path normally stops earlier, once the evidence has "
        "dropped by the stop criterion. Lower it only if the evidence curve is still rising at its right end "
        "when the path ends.",
    "sldprofile.opt.alpha_step":
        "Step in ln α along the path. Each step is one regularised fit, warm-started from the previous "
        "one. It is also the integration step of the marginalisation over α (posterior of r_max, error "
        "bands). Smaller steps: smoother evidence curve, more fits.",
    "sldprofile.opt.stop_drop":
        "The α path stops once ln evidence has fallen this far below its running maximum (and the data "
        "are fitted, see the next entry). 25 means a factor e^25 below the best α -- such solutions carry "
        "no weight in the averages. Larger values only cost time.",
    "sldprofile.opt.stop_chi2":
        "The early stop is allowed only when χ² < factor × M (M = number of points), i.e. once the data "
        "are actually fitted. Prevents stopping on the falling side of a first, spurious evidence maximum.",
    "sldprofile.opt.retry_chi2":
        "Guard against a wrong branch: while χ² > factor × M, the fit at the current α is repeated from "
        "the other starting profiles (homogeneous, truncated step, flat coefficients) and the better one is "
        "kept. Lower it if fits with a too large r_max get stuck.",
    "sldprofile.opt.retry_every":
        "How often the restart check above is made: every n-th α step. 1 = at every step (slowest, safest).",
    "sldprofile.opt.alpha_xatol":
        "After the path, ln α is refined between the two neighbours of the best path point by a bounded "
        "one-dimensional maximisation of the evidence; this is its precision in ln α.",
    # --- minimiser
    "sldprofile.opt.max_iter":
        "Maximum Levenberg–Marquardt iterations per regularised fit (fixed α and r_max). Fits are "
        "warm-started along the α path, so they normally converge in a few iterations.",
    "sldprofile.opt.tol":
        "Convergence test of each regularised fit: stop when the objective αS + χ²/2 decreases by less than "
        "tol × max(|objective|, 1) in one iteration.",
    "sldprofile.opt.lm_lambda0":
        "Initial Levenberg–Marquardt damping λ (relative to the scaled Hessian). It is reduced ÷3 after a "
        "successful step and increased ×4 after a rejected one, so the start value matters little.",
    "sldprofile.opt.ridge":
        "Small multiple of the identity (× tr(A)/N) added to the smoothness matrix A. With a free outer end "
        "A is singular (a constant has zero curvature); the ridge makes it invertible. It enters log det A "
        "and therefore the evidence -- keep it small.",
    "sldprofile.opt.truncated_min":
        "Starting profiles: besides the homogeneous one, homogeneous steps ρ = c for r < R are tried with R "
        "on the shell grid, from this fraction of N shells up to N. They rescue fits with a too large r_max.",
    # --- result
    "sldprofile.fit.n_draws":
        "Number of random draws from the posterior covariance per kept solution, used for the error bands "
        "of ρ(r), the radial mass, Rg and the background. More draws: smoother bands, more time.",
    "sldprofile.fit.seed":
        "Seed of the random draws above. A fixed seed makes repeated runs give identical error bands.",
    "sldprofile.opt.keep_weight":
        "Solutions whose evidence weight is below this fraction of the best one are dropped from the "
        "averages (they contribute nothing and only cost time).",
    "sldprofile.opt.n_out":
        "Number of cells of the r grid on which ρ(r), the radial mass and their errors are reported "
        "(display and _rho.dat). Does not change the fit.",
    "sldprofile.opt.r_out_factor":
        "The output r grid extends to factor × the largest r_max among the kept solutions, so the outer "
        "edge of the profile is visible.",
    "sldprofile.fit.max_extend":
        "If the evidence maximum lies at the upper end of the r_max scan, the scan is extended upwards; "
        "this is how often. Needed for coil-like profiles that reach far beyond the Guinier estimate.",
    "sldprofile.opt.guinier_qrg":
        "Upper limit q·Rg of the Guinier fit that gives the start value of r_max (sphere √(5/3) Rg, "
        "cylinder √2 R_c, lamella √3 R_t). 1.3 is the usual validity limit for compact particles.",
    "sldprofile.opt.extend_fraction":
        "Number of r_max points added per upward extension of the scan, as a fraction of the coarse "
        "points (at least 3).",
    "sldprofile.opt.fine_sd":
        "After the coarse r_max scan a fine scan is made around the maximum; its half width is "
        "max(fine_sd × posterior s.d., fine_steps × coarse step). This is the first term.",
    "sldprofile.opt.fine_steps":
        "Second term of the fine-scan half width (see above), in coarse grid steps; it keeps the fine scan "
        "from collapsing when the coarse posterior is very narrow.",
    "sldprofile.opt.fine_support":
        "The fine r_max scan is limited to the coarse r_max whose posterior exceeds this fraction of the "
        "maximum, plus one coarse step on each side (no limit on a side where the weight reaches the end of "
        "the coarse grid). Without it, a broad coarse posterior sends the fine scan to r_max values that "
        "cannot fit the data and only cost time (star example, N = 80: 58 s → 8 s). 0 switches the limit off.",
    "sldprofile.opt.warm_start":
        "Warm start of the r_max scan: the first α of each path starts from the first-α solution (profile and "
        "background) of the nearest r_max already done, instead of the cold start profiles; the cold starts are "
        "still tried when χ² stays above the retry limit. Same results on the example data, 0–15 % faster "
        "(sometimes slightly slower), so off by default.",
    "sldprofile.opt.abandon_plateau":
        "An α path also ends when the data are not fitted (χ² above the stop value) but χ² has changed by "
        "less than this fraction over the last three α steps while ln evidence has already dropped by the stop "
        "value below its maximum on the path. Such an r_max cannot fit the data; its evidence maximum is "
        "already on the path, and the remaining small-α fits are the slowest of the scan. 0 = never.",
    "sldprofile.opt.abandon_margin":
        "At an r_max whose best ln evidence is this far below the best of the r_max already done, no restarts "
        "from the other starting profiles are tried (they only help near the evidence maximum). 0 = always.",
    "sldprofile.opt.n_workers":
        "Number of processes for the r_max scan (0 or 1: serial). The r_max nearest to the centre is done "
        "first, the others in parallel. Only worthwhile with several free cores and slow fits (large N): "
        "process start-up, copying the fitter and the loss of the running best evidence cost time; on a "
        "2-core test machine the parallel scan was slower than the serial one. Falls back to serial when the "
        "fit cannot be copied to other processes (e.g. a max-ent prior or background given as a lambda).",
    # --- grids and scans
    "sldprofile.adaptive.smoothing":
        "Adaptive grid: the first pass uses the best uniform-grid solution with α raised by this many "
        "e-folds, so the grid follows the real structure of the profile and not its noise.",
    "sldprofile.adaptive.max_ratio":
        "Adaptive grid: the finest shell is at most this many times thinner than the coarsest one. Limits "
        "how strongly the grid concentrates at steep parts of the profile.",
    "sldprofile.adaptive.min_width":
        "Adaptive grid: smallest allowed shell width in r units. 0 = automatic, min(π/q_max, r_max/N): "
        "structure finer than π/q_max is not determined by the data.",
    "sldprofile.gui.p_scan_step":
        "Step of the exponent scan ('Scan p'), which compares representations r^p·ρ(r) for p = 0 … d−0.2 by "
        "their evidence (4/3 is always included for spheres).",
    "sldprofile.gui.prior_floor":
        "Max-ent with the 'previous result' prior: the prior is the last profile, clipped below at this "
        "fraction of its maximum (max-ent needs a strictly positive prior).",
    "sldprofile.gui.hollow_level":
        "Max-ent with the 'hollow shell' prior: prior level inside r_in, relative to 1 in the shell.",
    # --- two-step
    "sldprofile.ift.log_alpha_lo":
        "Two-step method, step 1 (IFT): lower end of the α grid, ln α relative to ln(tr B / tr C) "
        "(B: data Hessian, C: smoothness matrix). The evidence maximum is searched on this grid, then "
        "refined.",
    "sldprofile.ift.log_alpha_hi":
        'Two-step method, step 1 (IFT): upper end of the α grid, ln α relative to ln(tr B / tr C). This end '
        'is the strongly smoothed side. Raise it if the IFT evidence still rises at the upper end of the grid'
        ' (very noisy or very few data).',
    "sldprofile.ift.n_alpha":
        'Two-step method, step 1 (IFT): number of points of the α grid between the lower and upper end. The '
        'grid only brackets the evidence maximum, which is then refined, so more points rarely change the '
        'result; use more if the evidence curve has several maxima.',
    "sldprofile.ift.alpha_xatol":
        'Two-step method, step 1 (IFT): the evidence maximum found on the α grid is refined by a bounded 1-D '
        'search until ln α is known to this precision. The default is far below the width of the evidence '
        'peak; there is no reason to change it.',
    "sldprofile.ift.bg_below":
        "IFT with 'fit' background: the flat background is chosen by maximum evidence within "
        "[I_min − below·s, I_min + above·s], s = max(|I_min|, median σ). This is 'below'.",
    "sldprofile.ift.bg_above":
        "Two-step method, IFT with 'fit' background: the flat background is chosen by maximum evidence within"
        " [I_min − below·s, I_min + above·s], s = max(|I_min|, median σ). This is 'above', in units of s. "
        'Increase it if the chosen background sits at the upper end of the interval.',
    "sldprofile.ift.bg_xatol":
        "Two-step method, IFT with 'fit' background: precision of the evidence search for the flat "
        'background, in units of s = max(|I_min|, median σ). Far below the statistical uncertainty of the '
        'background; no reason to change.',
    "sldprofile.twostep.penalty":
        "Smoothness prior of the IFT. Hansen (2000) eq. 19: curvature, Σ[p_j − (p_{j−1}+p_{j+1})/2]² with "
        "p(0) = p(D_max) = 0. 'As printed': the matrix given in the text of that paper, which is a "
        "first-difference penalty. The normalised evidence prefers eq. 19 on our test data.",
    "sldprofile.twostep.n_sub":
        "Deconvolution (step 2): each shell is split into this many thin sub-shells to build the matrices "
        "V(r) of p(r) = ρᵀV(r)ρ. 6 reproduces the direct I(q) to ~1e-4.",
    # --- quadrature
    "sldprofile.geo.n_gl":
        "For a custom exponent p (r^p·ρ represented, p ≠ 0, d−1) the shell amplitudes are integrated "
        "numerically: Gauss–Jacobi in the first shell (weight r^(d−1−p)), Gauss–Legendre in the others, "
        "with this many nodes each.",
    "sldprofile.geo.pddf_n_sub":
        "Sub-shells per shell for the p(r) shown as overlay and written to _pr.dat (not used in the fit).",
    "sldprofile.geo.pddf_raster":
        "Cylinders: the p(r) of the cross-section is computed by a 2-D FFT autocorrelation on a square "
        "raster of this size (display and _pr.dat only).",
    # --- resolution
    "sldprofile.res.n_sigma":
        "Pinhole resolution: the model is evaluated up to n·σ_q beyond the first and the last data point, and "
        "the kernel is truncated there. 3 covers 99.7 % of a Gaussian.",
    "sldprofile.res.oversample":
        "Pinhole resolution. The q grid on which the model is evaluated before smearing follows the width of the "
        "resolution and the size of the particles. This is the smallest number of its nodes per data point; there is "
        "normally no need to raise it.",
    "sldprofile.res.slit_nodes":
        'Slit smearing: number of Gauss–Hermite nodes on the positive half of the slit profile. The default '
        'integrates a Gaussian slit to better than 1e-6; increase it only for very long slits combined with '
        'sharp features in the model.',
    # =================================================================== Size distribution / p(r)
    "inversion.opt.evidence_lambda_scale":
        "Centre of the λ grid of the Bayesian-evidence solvers. 'trace': tr(B)/tr(2LᵀL), the scale at which "
        "data and prior curvature are equal -- independent of how the r grid is sampled. 'median': "
        "median singular value of the kernel, squared; the rule before 2026-10-11. With many r points most "
        "singular values are at the noise floor (~1e-15) and the 'median' grid lies far below the evidence "
        "maximum, giving an unregularised p(r).",
    "inversion.opt.evidence_decades_below":
        "λ grid: decades below the centre (trace rule). The evidence maximum of a well-determined p(r) "
        "usually lies a few decades below.",
    "inversion.opt.evidence_decades_above":
        'Bayesian evidence λ selection (trace rule): the λ grid extends this many decades above the centre '
        'tr(B)/tr(2LᵀL). Above the centre the solution is over-smoothed, so a few decades suffice; increase '
        'it if the selected λ lies at the upper grid end.',
    "inversion.opt.evidence_points":
        'Bayesian evidence λ selection (trace rule): number of λ grid points over the whole range (below + '
        'above). The maximum is refined after the grid search, so the default is ample; more points cost time'
        ' linearly.',
    "inversion.opt.evidence_refine":
        "Refine λ between the two neighbours of the best grid point by a bounded 1-D maximisation of the "
        "evidence (otherwise the grid point itself is used).",
    "inversion.opt.max_lambda_reduction":
        "With 'χ²ᵣ = 1' ticked, λ is adjusted from the evidence value to reach the target. It may be raised "
        "freely but lowered at most by this factor: reaching χ²ᵣ = 1 only by (almost) removing the "
        "regularisation means the target is wrong for the data.",
    "inversion.opt.noise_scale_lo":
        "Error bars 'overall scale estimated': σ_i = s·ΔI_i with s chosen by maximum evidence within "
        "[lower, upper]. Lower limit.",
    "inversion.opt.noise_scale_hi":
        "Error bars 'overall scale estimated': σ_i = s·ΔI_i with s chosen by maximum evidence within [lower, "
        'upper]. This is the upper limit of s. Raise it if s ends at this limit (the given errors are much '
        'too small).',
    "inversion.gui.target_chi2":
        "Target of the 'χ²ᵣ = 1' option of the Bayesian-evidence solver (discrepancy principle).",
    "inversion.opt.em_max_iterations":
        "EM + smoothing and signed-kernel EM: maximum iterations for one trial smoothing value h (each is "
        "Biggs–Andrews accelerated).",
    "inversion.opt.em_tol":
        'EM and EM + MaxEnt: one solve stops when the relative change of the distribution between iterations '
        'falls below this value. Smaller values give a converged result at more iterations; larger values '
        'speed up the h or λ search at the price of a slightly less converged distribution.',
    "inversion.opt.em_h_start":
        "EM + smoothing: the smoothing parameter h (0 … 1) is searched by the discrepancy principle, "
        "starting here and decreasing.",
    "inversion.opt.em_h_floor":
        "EM + smoothing: smallest h tried. Below it the fit is treated as unable to reach χ²ᵣ = 1 and the "
        "fallback (L-curve or least smoothing) is used.",
    "inversion.opt.em_general_h_floor":
        'Signed-kernel EM: smallest smoothing value h tried. Below it the fit is treated as unable to reach '
        'χ²ᵣ = 1 and the fallback (L-curve or least smoothing) is used. Lower it only if the data are very '
        'precise and the fallback is triggered too early.',
    "inversion.opt.lcurve_points":
        'L-curve fallback of the EM methods (used when χ²ᵣ = 1 cannot be reached): number of smoothing values'
        ' h sampled to locate the corner of the L-curve. More points locate the corner more precisely but '
        'cost one EM solve each.',
    "inversion.opt.lcurve_reduction":
        "L-curve: factor between successive h values (h, h/f, h/f², …). With 25 points and 1.2 the curve "
        "spans about two decades.",
    "inversion.opt.maxent_lambda_min":
        "EM + MaxEnt: smallest entropy weight λ of the grid; the λ giving χ²ᵣ closest to 1 is chosen.",
    "inversion.opt.maxent_lambda_max":
        'EM + MaxEnt: largest entropy weight λ of the λ grid; the λ giving χ²ᵣ closest to 1 is chosen. Raise '
        'it if the chosen λ lies at this end (the data are fitted with χ²ᵣ < 1 even at the strongest entropy '
        'weight).',
    "inversion.opt.maxent_points":
        'EM + MaxEnt: number of λ values on the geometric grid between smallest and largest λ. Each point is '
        'one complete MaxEnt solve; more points select λ more finely but cost proportionally more time.',
    "inversion.opt.maxent_max_iterations":
        'EM + MaxEnt: maximum iterations of one solve at fixed λ. If solves end at this limit (see the log) '
        'the selected λ may be off; increase it, or relax the EM / MaxEnt tolerance.',
    "inversion.opt.maxent_sigma2":
        "EM + MaxEnt, adaptive prior: the prior is the current solution smoothed with a Gaussian of this "
        "variance (in grid points²).",
    "inversion.opt.signed_maxent_lambda_start":
        "Signed-kernel EM with MaxEnt: start of the bidirectional discrepancy search of the entropy weight.",
    "inversion.opt.signed_maxent_lambda_floor":
        'Signed-kernel EM with MaxEnt: smallest entropy weight the bidirectional discrepancy search may '
        'reach. If the search ends here, even almost no entropy cannot fit the data to χ²ᵣ = 1 (errors too '
        'small or model inadequate).',
    "inversion.opt.signed_maxent_lambda_ceil":
        'Signed-kernel EM with MaxEnt: largest entropy weight the bidirectional discrepancy search may reach.'
        ' If the search ends here, the data are over-fitted even at the strongest entropy weight (errors '
        'probably too large).',
    "inversion.opt.hansen_maxent_target_chi2":
        "Hansen's MaxEnt: λ² is chosen by the discrepancy principle so that the reduced χ² equals this "
        'target. 1 trusts the error bars; values > 1 give smoother distributions when the errors are known to'
        ' be underestimated.',
    "inversion.opt.hansen_maxent_start":
        "Hansen's MaxEnt: start value of the search for λ². The search first brackets the discrepancy root by"
        ' multiplying or dividing by the step factor, then refines it, so the start affects speed, not the '
        'result.',
    "inversion.opt.hansen_maxent_factor":
        "Hansen's MaxEnt: factor between successive λ² values while bracketing the discrepancy root. Larger "
        'factors bracket faster; smaller ones are safer when χ²ᵣ(λ²) is not monotonic.',
    "inversion.opt.lbfgs_ftol":
        "Hansen's MaxEnt is minimised with bound-constrained L-BFGS-B: relative function tolerance.",
    "inversion.opt.lbfgs_gtol":
        "Hansen's MaxEnt is minimised with bound-constrained L-BFGS-B: the minimisation stops when the "
        'largest projected-gradient component is below this value. Smaller values give a better-converged '
        'distribution at more iterations.',
    "inversion.opt.lbfgs_maxcor":
        "Hansen's MaxEnt, L-BFGS-B: number of stored correction pairs, i.e. the memory of the Hessian "
        'estimate. More pairs usually mean fewer iterations for many bins, at a small extra cost per '
        'iteration.',
    "inversion.opt.em_x0":
        "EM and MaxEnt start from a flat vector at this level. EM converges to the same fixed point from any "
        "positive start; the level matters for the iteration count only.",
    "inversion.opt.maxent_prior_floor":
        'EM + MaxEnt with constant prior: the prior level is max(mean(I)/n, floor), n = number of bins. The '
        'floor only matters for data with very small or negative mean intensity, where it keeps the entropy '
        'defined.',
    "inversion.opt.root_xtol":
        "Discrepancy-principle searches (EM h, MaxEnt λ) end with a Brent root search, stopping when "
        "|x − x*| ≤ xtol + rtol·|x*|. The absolute 1e-6 is the historical value; for parameters far below "
        "1e-6 it resolves the root only loosely -- set xtol = 0 and rtol = 1e-6.",
    "inversion.opt.root_rtol":
        'Discrepancy-principle searches (EM h, MaxEnt λ) end with a Brent root search, stopping when |x − x*|'
        " ≤ xtol + rtol·|x*|. This is rtol; the default is the machine-precision limit of Brent's method. Set"
        ' rtol = 1e-6 together with xtol = 0 for parameters far below 1e-6.',
    "inversion.opt.background_maxfev":
        'Maximum function evaluations of the least-squares fit of the background backgr + c·q^(−α) (scipy '
        'curve_fit). Increase it if the background fit reports that it did not converge.',
    "inversion.opt.gcv_decades_below":
        "Tikhonov / general Tikhonov with GCV: the λ grid runs from s_min·10^(−below) to s_max·10^(above) "
        "(s: singular values of the weighted kernel).",
    "inversion.opt.gcv_decades_above":
        'Tikhonov / general Tikhonov with GCV: the λ grid runs from s_min·10^(−below) to s_max·10^(above) (s:'
        " singular values of the weighted kernel). This is 'above'; raise it if GCV selects the largest λ.",
    "inversion.opt.gcv_points":
        'Tikhonov / general Tikhonov with GCV: number of λ values on the grid between its lower and upper '
        'end. GCV is evaluated cheaply from the SVD, so more points cost little.',
    "inversion.opt.tsvd_k_max":
        'Truncated SVD: largest truncation rank k tried by GCV (capped by the number of bins and data). Raise'
        ' it if GCV selects this largest k, i.e. the data support more singular components.',
    "inversion.res.n_sigma":
        "Resolution from the 4th column σ_Q: the kernel is evaluated on an extended q grid ± n·σ_Q beyond "
        "the data and the smearing kernel is truncated there.",
    "inversion.res.oversample":
        "Resolution from the 4th column σ_Q. The q grid on which the kernel is evaluated before smearing follows the "
        "width of the resolution and the size of the particles. This is the smallest number of its nodes per data "
        "point; there is normally no need to raise it.",
    "inversion.res.fwhm":
        "Tick if the 4th column of your files is the full width at half maximum instead of σ_Q "
        "(FWHM = 2.3548 σ).",
    "inversion.gui.fine_grid_factor":
        "The kernel is integrated on a fine grid (p linear or cubic between the r points) when the r "
        "spacing exceeds factor × π/q_max, the period of the fastest kernel oscillation; otherwise it is "
        "evaluated at the points.",
    "inversion.gui.r_points_factor":
        "After loading, the number of r points is suggested as factor × the Shannon number "
        "(q_max − q_min)·r_max/π. 1 = the number of independent parameters the data contain.",
    "inversion.gui.poly_degree":
        "Error model 'local cubic fits': degree of the polynomial in ln I vs ln q fitted through each point "
        "and its neighbours.",
    "inversion.gui.poly_half_width":
        "Error model 'local cubic fits': number of neighbours on each side of a point used in the polynomial "
        'fit of ln I vs ln q. The scatter about the fit gives the error estimate; wider windows give smoother'
        ' but possibly biased estimates where I(q) bends sharply.',
    "inversion.gui.bootstrap_seed":
        "Seed of the Monte-Carlo (bootstrap) error estimate. −1 = different every run; a fixed value makes "
        "the error bands reproducible.",
    "inversion.gui.bootstrap_workers":
        "Worker processes for the Monte-Carlo re-solves. 1 = serial (default), 0 = automatic (number of CPU "
        "cores, at most 8), n = n processes. Each worker runs single-threaded BLAS; the replicates are the "
        "same for any setting. Worker processes start in a few seconds, so this pays off for slow solvers "
        "(EM, MaxEnt) and many replicates.",

    # =================================================================== Ornstein-Zernike
    "oz.solvers.max_iterations":
        "Default iteration limit of the accelerated OZ solvers (Anderson, MDIIS, KINSOL, Biggs–Andrews), "
        "used wherever a tab does not set its own limit.",
    "oz.solvers.picard_early_stop":
        "Ends a Picard / Mann iteration that cannot give a solution instead of running to the iteration "
        "limit: (1) every 50 steps after 200 the pair correlation g = 1 + Γ + c of the current iterate is "
        "checked; g below the limit at two checks means the closure has no physical solution here (e.g. PY or "
        "MSA for strongly charged Yukawa systems); (2) when the residual decay over the last 200 steps would "
        "need more than 3x the remaining iterations. Converged runs are not affected; the reason is reported "
        "with the not-converged warning.",
    "oz.solvers.picard_gmin":
        "Limit of the physicality check of the Picard / Mann iteration: an iterate with g(r) below this value "
        "at two consecutive checks stops the run.",
    "oz.solvers.max_iterations_picard":
        "Iteration limit N of the Picard / Mann solver for a = 1 (plain Picard), used wherever a tab does "
        "not set its own limit, in particular always in the OZ solver tab. With damping a < 1 the solver "
        "runs up to ceil(N/a) iterations, because each damped step covers only a fraction a of the way "
        "(5000 at a = 0.2 gives 25000). Picard converges linearly and slowly near the spinodal, hence the "
        "higher limit than for the accelerated solvers. Example: hard spheres PY at φ = 0.53 need about "
        "4200/a iterations (a ≤ 0.6), so N ≈ 4500 or more is needed there; the factory value 5000 (raised "
        "from 3000) covers this, also for the damped Picard / Mann verifier.",
    "oz.solvers.convergence":
        "Convergence criterion of the fixed-point solvers: relative change of Γ(r) between iterations.",
    "oz.solvers.kinsol_maa":
        "SUNDIALS KIN_FP: depth of the Anderson acceleration (number of previous iterates combined). "
        "SASfit's C solver uses 5.",
    "oz.solvers.biggs_maa":
        "Biggs–Andrews vector extrapolation: order |n|; the sign selects the step-size formula.",
    "oz.solvers.mdiis_history":
        'MDIIS: number of previous residuals used in the DIIS extrapolation. Longer histories accelerate more'
        ' but can become ill-conditioned; reduce it if MDIIS oscillates, increase it for slow convergence of '
        'dense states.',
    "oz.solve.verify_tolerance":
        "OZ solver tab, 'verify': the result is cross-checked by an independent solver from a cold start; "
        "they must agree on S(q) to this relative accuracy, otherwise multiple roots are reported.",
    "oz.solve.transform_type":
        "Discrete sine transform of the Hankel transform. Type 4 (DST-IV) puts the grid at half-integer "
        "points and is second order for one component; type 1 is first order but works for mixtures. "
        "auto = 4 for one component, 1 for mixtures. Force one for comparisons.",
    "oz.solve.residual_tolerance":
        "After every OZ solve the closure's fixed-point map T is applied once more to the returned solution "
        "x, and the result counts as converged only if ||T(x) - x|| / ||x|| is at most this value -- whatever "
        "the solver itself reported. This catches solvers that claim success on a non-solution (e.g. KIN_FP "
        "returning NaN for polydisperse hard-core Yukawa under HNC, or a stopping test fooled by a stalled "
        "iteration). Converged solves give 1e-16 to 1e-11, so 1e-6 rejects only real failures. Lower it for "
        "stricter checking; raise it only if well-converged results are being rejected. A failed check marks "
        "the run [NOT CONVERGED].",
    "oz.solve.verify_mann_alpha":
        "Damping a of Picard / Mann when it serves as the second verifier (after Biggs–Andrews). "
        "Undamped Picard diverges above φ ≈ 0.42 for hard spheres, which is also where Biggs–Andrews stops "
        "converging, so dense states had no verifier at all. Damped, Picard / Mann converges there (hard "
        "spheres PY, φ = 0.53: a ≤ 0.6). Its iteration limit is the Picard limit / a, so a smaller a costs "
        "time. Must satisfy 0 < a ≤ 1. The verifier is skipped when the primary solver is Picard / Mann "
        "itself (same algorithm family).",
    "oz.solve.mann_alpha":
        "Value that the 'damping a' field of the OZ solver tab shows at start. The Picard / Mann solver "
        "iterates x <- (1 - a) x + a T(x): a = 1 is plain Picard, a < 1 is Mann's damped iteration, "
        "slower (roughly 1/a times more iterations) but convergent where undamped Picard oscillates or "
        "diverges, e.g. dense hard spheres above φ ≈ 0.42 or strongly attractive states. Must satisfy "
        "0 < a ≤ 1. Typical values 0.2 to 0.8; at a fixed state there is an upper bound above which the "
        "iteration oscillates (hard spheres PY at φ = 0.53: a ≤ 0.6). The iteration limit is the Picard "
        "limit divided by a. Ignored by all other solvers.",
    "oz.consistency.scan_steps":
        "'Find consistent parameter' (RY, HMSA, MHNC, BPGG, CJVM, BB): number of scan points of the "
        "closure parameter before the root of the compressibility mismatch is refined.",
    "oz.consistency.tolerance":
        "'Find consistent parameter' (RY, HMSA, MHNC, BPGG, CJVM, BB): tolerance of the root refinement of "
        'the compressibility mismatch in the closure parameter. Smaller values pin the parameter more '
        'precisely at more OZ solves.',
    "oz.generic.grid_exponent":
        "Polydisperse tab: radial grid N = 2^k − 1 points (type 1) or 2^k (type 4). Start value of the "
        "tab's Numerical settings; a session file overrides it.",
    "oz.generic.points_per_sigma":
        "Polydisperse tab: grid points per mean diameter. With the grid size it fixes the radial range "
        "(N / points per σ diameters) and so the lowest q.",
    "oz.generic.max_iterations":
        'Polydisperse tab: iteration limit of each OZ solve (including the solves during a fit and the α '
        'search). Raise it for dense or strongly attractive states that converge slowly.',
    "oz.generic.transform_type":
        'Polydisperse tab: transform type of the OZ solver. 1 is required for most mixtures (the components '
        'are transformed as a matrix); 4 is a single-component variant and is only valid for one component.',
    "oz.generic.fit_max_nfev":
        "Polydisperse tab, Fit: maximum model evaluations of least_squares (each start of the multi-start "
        "fit gets this budget). Every evaluation is a full OZ solve.",
    "oz.generic.n_starts":
        "Polydisperse tab, 'least_squares (n starts)': number of local fits from scattered start points, to "
        "find out whether the minimum is unique.",
    "oz.generic.diff_step":
        "Polydisperse tab, Fit: relative finite-difference step of the Jacobian. Too small and the OZ "
        "solver's own convergence noise dominates the derivative.",
    "oz.generic.alpha_lo":
        "Polydisperse tab, 'find consistent α': lower end of the bracket of the closure parameter.",
    "oz.generic.alpha_hi":
        "Polydisperse tab, 'find consistent α': upper end of the bracket of the closure parameter. If the "
        'search ends at this end the closure cannot reach thermodynamic consistency inside the bracket.',
    "oz.generic.alpha_tol":
        "Polydisperse tab, 'find consistent α': tolerance of the root search of the compressibility mismatch "
        'in α. Smaller values cost more OZ solves.',
    "oz.generic.alpha_accept":
        "α is reported as consistent when |compressibility mismatch| < value × χ⁻¹ (relative test; χ⁻¹ is "
        "of order 10 for a dense fluid). Otherwise the closest bracket end is used and flagged.",
    "oz.generic.res_n_sigma":
        'Polydisperse tab, resolution from σ_Q: the smearing kernel is evaluated on an extended Q grid ± '
        'n·σ_Q beyond the data and truncated there. 3 covers 99.7 % of a Gaussian; raise it for very wide '
        'resolution near steep features.',
    "oz.generic.res_oversample":
        "Polydisperse tab, resolution from σ_Q. The q grid on which the model is evaluated before smearing follows "
        "the width of the resolution and the size of the particles. This is the smallest number of its nodes per data"
        " point; there is normally no need to raise it.",
    "oz.ry.alpha_lo":
        "RY Polydisperse Yukawa tab: lower end of the bracket of the Rogers–Young mixing parameter α "
        "searched for thermodynamic consistency.",
    "oz.ry.alpha_hi":
        'RY Polydisperse Yukawa tab: upper end of the bracket of the Rogers–Young mixing parameter α searched'
        ' for thermodynamic consistency. If the search ends here, consistency is not reached in the bracket.',
    "oz.ry.alpha_tol":
        'RY Polydisperse Yukawa tab: tolerance of the root search for the consistent α. Smaller values cost '
        'more OZ solves.',
    "oz.ry.alpha_accept":
        "α is reported as consistent when the absolute pressure-route mismatch is below this value.",
    "oz.ry.nsig":
        "RY tab: the size classes of a log-normal distribution span ± n standard deviations (in ln R). "
        "Schulz-Zimm/Gamma and Beta use their exact Gauss rules and ignore it.",
    "oz.mixture.accept_residual":
        "Mixture validation tab: a numerical OZ solve is rejected when max|G(Γ) − Γ| exceeds this value.",

    # =================================================================== Shared numerics
    "numerics.gpu.backend":
        "Where the large grid calculations of pyDENSSmulti (the iteration: FFTs, shell averages, the per-voxel "
        "least squares, shrink-wrap) and of SASmorph (Gaussian random fields, voxel intensities and correlation "
        "functions) run, and the node sums of the slow oriented primitive objects of pySASstudio (superellipsoid, "
        "superquadric, supershape, rational supershape, super-toroid helix: their 2D patterns and the orientation "
        "averages of the *_opo_random functions). 'GPU if usable' (the default): on the GPU from 64^3 grid "
        "points or node terms on, when CuPy finds a GPU (NVIDIA with CUDA, AMD with ROCm on Linux) and passes a "
        "self-test (FFT, Gaussian filter, labelling against numpy/scipy; the OPO kernels are also compiled and "
        "compared with numpy); otherwise and for small calculations on the CPU (numba on all cores, else numpy). "
        "'GPU (CuPy) whenever usable' also for small ones. Double precision everywhere (fast on data-centre GPUs, "
        "1/32 to 1/64 of single precision on consumer cards); results agree with the CPU to rounding. A GPU "
        "failure (e.g. out of memory) in the OPO kernels switches them to the CPU for the session, with a warning. "
        "The environment variable PYSASFIT_NO_GPU=1 switches the GPU off. pyCADsas has its own setting "
        "(pyCADsas, Calculation).",
    "numerics.deflation.p":
        "Deflation (Farrell, Birkisson & Funke 2015): after an unphysical root r is found, the solver's "
        "step is multiplied by η = Π(1/‖x − r‖^p + α), which repels it from r. p sets how sharply.",
    "numerics.deflation.shift":
        "Shift α of the deflation factor. It keeps η finite far from the known roots, so the solver cannot "
        "'converge' by running away. Results are sensitive to it (the paper sweeps it); at our LJ test "
        "state 0.1 finds a second root, 1 does not.",
    "numerics.deflation.cap":
        "Upper bound of η. Without it the deflated residual overflows close to a known root.",
    "numerics.msa.tol":
        "Analytic MSA of polydisperse hard-core Yukawa: convergence tolerance of the self-consistent "
        "amplitude iteration.",
    "numerics.msa.maxiter":
        'Analytic MSA of polydisperse hard-core Yukawa: maximum iterations of the self-consistent amplitude '
        'iteration. If it ends at this limit the MSA is reported as not converged; raise it for strong '
        'coupling.',
    "numerics.msa.fsolve_xtol":
        'Analytic MSA: tolerance of the inner nonlinear solve (scipy fsolve) in each amplitude iteration. '
        'Keep it at or below the outer tolerance, otherwise the outer iteration cannot converge.',
    "numerics.msa.gamma_span":
        "Γ route of the MSA: the roots of the Γ equation are bracketed on a grid over ± span × z (z: inverse "
        "screening length), geometric in |Γ| so that roots many decades below z are found.",
    "numerics.msa.gamma_decades":
        'Γ route of the MSA: number of decades of |Γ| below span × z covered by the root-bracketing grid. '
        'More decades find roots at very weak screening; the grid size is decades × points per decade.',
    "numerics.msa.gamma_per_decade":
        'Γ route of the MSA: grid points per decade of |Γ| for bracketing the roots. Increase it if two close'
        ' roots are missed (they then lie in one grid interval).',
    "numerics.msa.gamma_xtol":
        'Γ route of the MSA: tolerance of the Brent refinement of each bracketed Γ root. The default is near '
        'machine precision; no reason to change.',
    "numerics.rmsa.lam_max":
        "Rescaled MSA (Hansen–Hayter): the common rescaling factor λ ≥ 1 that makes all contact values "
        "g_ij(σ_ij) ≥ 0 is searched up to this value.",
    "numerics.rmsa.nscan":
        'Rescaled MSA: number of λ values between 1 and the largest λ scanned for the smallest λ that makes '
        'all contact values non-negative, before that λ is refined. More points avoid missing a narrow λ '
        'window.',
    "numerics.rmsa.tol":
        'Rescaled MSA: tolerance of the refinement of the rescaling factor λ. The default is near machine '
        'precision; no reason to change.',
    "numerics.nlopt.max_nfev":
        "Constrained fits with NLopt (e.g. 'shell inside the smallest core'): maximum evaluations.",
    "numerics.nlopt.ftol":
        'Constrained fits with NLopt: the fit stops when the relative change of χ² falls below this value. '
        'Larger values stop earlier; if the fit stops before reaching the minimum, raise the maximum '
        'evaluations instead.',
    "numerics.bumps.steps":
        "bumps optimisers: number of generations. 0 = derived from 'samples' (steps = samples / population).",
    "numerics.bumps.pop":
        'bumps optimisers (DE, DREAM, …): population size as a multiple of the number of fitted parameters. '
        'Larger populations explore the parameter space better and need more evaluations per generation.',
    "numerics.bumps.burn":
        'bumps DREAM: burn-in generations discarded before the posterior is sampled. Increase it if the '
        'parameter traces still drift at the start of the sampling.',
    "numerics.bumps.samples":
        "bumps: number of samples drawn; when 'steps' is 0 it sets the number of generations (samples / "
        'population). For DREAM more samples give smoother posterior histograms and uncertainties.',
    "numerics.background.constant_level":
        "Start value of a fitted constant background: level × median of the highest-q points. The "
        "background fit is local, so the start decides between background and particle signal when "
        "both could explain the high-q intensity.",
    "numerics.background.constant_tail":
        'Start value of a fitted constant background: fraction of the points, from the highest q, whose '
        'median is multiplied by the level (at least 3 points). Larger fractions are more robust to noise but'
        ' include more particle signal.',
    "numerics.background.powerlaw_level":
        "Start value of a power law A·q^(−n): A = level × I(q_min)·q_min^n, i.e. the power law starts at "
        "this fraction of the intensity at the lowest q.",
    "numerics.background.oz_level":
        "Start value of an Ornstein–Zernike term I_L/(1 + q²ξ²): I_L = level × max I; ξ starts at "
        "1/median q unless given.",
    # =================================================================== SANS reduction (pySASred)
    "sasred.beamcentre.radius_px":
        "Radius of the disc around the current estimate whose counts enter the centre of gravity of the "
        "direct-beam run. The disc is re-centred until the shift is below the tolerance. Larger than the "
        "beam spot (about 2-3 FWHM), smaller than the distance to other bright features.",
    "sasred.beamcentre.tol_px":
        "The iteration of the masked centre of gravity stops when the disc moves by less than this. The "
        "statistical uncertainty of the centre is usually far smaller (0.004 px on the Vifor runs).",
    "sasred.beamcentre.max_iter":
        "Largest number of re-centring steps of the beam-centre search; reached only if the beam spot is "
        "at the edge of the disc or of the detector.",
    "sasred.mask.beamstop_radius_px":
        "First guess of the beamstop shadow: a new detector image starts with the standard border plus a "
        "square of this half width (or a disc of this radius, see the shape) around the beam centre, as "
        "beamstop pixels of the mask. It is only a start: adjust it with the mask tools or replace it by "
        "Suggest. Until the mask is edited, the guess follows the beam centre and the size.",
    "sasred.mask.beamstop_shape":
        "Shape of the first-guess beamstop: square (the SANS-I beamstops are square) or disc.",
    "sasred.resolution.dlam_default":
        "Relative wavelength spread (FWHM) used for the resolution Qdev when the raw file gives none: on "
        "SANS-I dλ/λ comes from the selector tilt and its calibration table, else from the header "
        "(monochromator/wavelength_spread); only when both are missing is this value used, and the notes say "
        "so. 0 switches the resolution off for such runs.",
    "sasred.resolution.source_aperture_x_mm":
        "When a geometry has no direct-beam run, the beam divergence is estimated from the collimation: the "
        "source aperture (on SANS-I the neutron-guide cross-section, 50 × 50 mm²) at the collimation length "
        "coll before the sample aperture, detector SD behind it: σ_spot² = (a₁ SD/coll)²/12 + "
        "(a₂ (coll+SD)/coll)²/12 per axis. These preferences override the instrument file.",
    "sasred.resolution.source_aperture_y_mm":
        "Vertical size of the source aperture (neutron-guide cross-section, 50 mm on SANS-I) for the "
        "divergence estimate from the collimation when a geometry has no direct-beam run.",
    "sasred.resolution.sample_aperture_y_mm":
        "Vertical size of the sample aperture (typically 14 mm on SANS-I) for the divergence estimate from "
        "the collimation when a geometry has no direct-beam run.",
    "sasred.resolution.sample_aperture_x_mm":
        "Sample aperture used for the divergence estimate (typical SANS-I value 8 × 14 mm², x × y); the "
        "aperture actually used is not recorded in the raw file.",
    "sasred.qbins.n":
        "Start value of the number of q bins of the radial / sector average. Empty bins are dropped, so "
        "the curve can have fewer points.",
    "sasred.qbins.spacing":
        "Start value of the q-bin spacing: logarithmic (constant Δq/q, the usual choice for SANS) or "
        "linear (constant Δq, e.g. for peaks at large q).",
    "sasred.normalise_by":
        "Start value of the normalisation: monitor 1 (its Poisson error is propagated as a systematic "
        "scale shared by all points) or counting time (no monitor error).",
    "sasred.units":
        "Units of wavelength and q on the panels, in the plots and in the saved files (NXcanSAS Q units "
        "attribute, ASCII header). The reduction itself works in Å and 1/Å, so results do not depend on "
        "this choice. Also switchable on the Reduction panel.",
    "sasred.detector.scale":
        "Start value of the colour scale of the detector image: linear; log(1+I) (zero counts stay "
        "finite); symlog (linear below 1 count, logarithmic above); asinh (smooth version of symlog).",
    "sasred.mask.border_px":
        "The standard mask: this many outer rows and columns on every side of the detector (bit "
        "'border'). It is the mask of a new detector image and the base of Suggest and Reset.",
    "sasred.mask.drop":
        "Beamstop suggestion: the shadow is the connected region below drop x rim level that reaches the "
        "beam centre; the rim level is the 90th percentile of the median-filtered counts within the search "
        "radius. Lower it if the suggestion covers too much, raise it for a beamstop that transmits.",
    "sasred.mask.search_radius_px":
        "Beamstop suggestion: radius around the beam centre in which the rim level is determined; it "
        "should include the bright scattering around the beamstop.",
    "sasred.mask.suggest_shape":
        "Beamstop suggestion: rectangle masks the whole bounding rectangle of the shadow found in the "
        "data (square beamstops, no ragged edge); shadow masks only the pixels below the threshold.",
    "sasred.table.autofill":
        "When a raw-data folder is opened, the reduction table is filled automatically: one tab per geometry (detector distance, wavelength, collimation), the runs grouped by sample, the roles taken from the sample names and, with 'check repeated runs', the repeated runs compared and outliers switched off. Geometries with few runs or without water / empty cell are marked with '?' (measured for tests?) and can be removed with the × of their tab. Off: the table stays as it is until 'Fill from runs'.",
    "sasred.detector.distance_offset_mm":
        "Effective sample-detector distance (to the detection layer) = recorded distance + this offset, used for q and the solid angle; the recorded distance stays in the run table, the grouping and the selection. Factory value 53 mm: water measured at 8 m and 2 m with the same collimation (Vifor, Sept. 2026) was 4 % apart per steradian, which a common offset of +53 mm explains (the mean conversion depth in the 3He is only about 0.75 cm at 6 Å, so most of it is where the distance is measured). To be measured again, by hand or with water at several distances and the same collimation (pysasfit.sasred.core.water.fit_distance_offset). Once the instrument configuration writes the corrected distance, limit the offset with the date below or set it to 0. The offset is noted in every reduction; its uncertainty is not propagated.",
    "sasred.llb.central_dz_mm":
        "SANS-LLB: offset of the detection layer of the central detector from the recorded distance (central_detector/distance), used for q and the solid angle. The SANS-I offset (Detector distance) does not apply to SANS-LLB.",
    "sasred.llb.left.dx_mm":
        "SANS-LLB left wide-angle panel: correction of the pixel positions written by NICOS (left_data/posx, posy; the same nominal geometry as GRASP's SINQ_SANS_LLB.ini). Pixel position = (posx + dx, posy + dy) at the distance left_detector/distance + dz; the beam position in that frame comes from the beam centre on the central detector. posx runs across the 16 tubes (away from the beam), posy along the tubes. Determine dx, dy, dz with a standard that puts rings on the panels (AgBe in the 4 m setting: 2.15, 3.23, 4.30 1/nm). Maren's data 2026-08 suggest that along the tubes the beam lies near posy ≈ +84 mm (dy ≈ -85 mm), to confirm.",
    "sasred.llb.left.dy_mm": "SANS-LLB left panel: offset along posy (along the tubes) [mm]; see dx.",
    "sasred.llb.left.dz_mm": "SANS-LLB left panel: offset of the detection plane along the beam from left_detector/distance [mm]; see dx.",
    "sasred.llb.bottom.dx_mm":
        "SANS-LLB bottom wide-angle panel: offset along posx (along the tubes) [mm]; pixel position = (posx + dx, posy + dy) at bottom_detector/distance + dz. See the left panel.",
    "sasred.llb.bottom.dy_mm": "SANS-LLB bottom panel: offset along posy (across the tubes, away from the beam) [mm].",
    "sasred.llb.bottom.dz_mm": "SANS-LLB bottom panel: offset of the detection plane along the beam [mm].",
    "sasred.llb.end_px":
        "SANS-LLB wide-angle panels: pixels masked at both ends of every tube (the position response of the tubes falls off there); tubes without counts are masked as well.",
    "sasred.detector.distance_offset_before":
        "Date (YYYY-MM-DD) from which the files already contain the corrected distance: the offset above is applied only to runs started before it. Empty: the offset is applied to all runs.",
    "sasred.transmission.beamstop_out_mm":
        "Transmission runs are measured with the beam stop moved out of the direct beam, in y (on SANS-I "
        "typically bsy = -200 mm or lower) or in x, or taken out of the detection area. A run whose beam "
        "stop is farther than this distance from the beam centre (on the detector) counts as a transmission "
        "run, whatever the attenuator: usually an attenuator is needed against saturation, but with "
        "very long wavelengths and collimations the direct beam can be measured without one. The beam "
        "stop motors are tied to detector pixels by its shadow in the scattering runs, the beam centre "
        "comes from the direct-beam runs, per detector distance and wavelength (gravity may need a "
        "realignment at long distances and wavelengths). Runs where the position and the image disagree are marked with "
        "'?' in the run table.",
    "sasred.transmission.deadtime_warn":
        "The direct beam concentrates the count rate: above this non-paralysable dead-time factor "
        "(1 / (1 - rate τ), τ = 0.66 µs on SANS-I) a transmission run is reported as close to "
        "saturation and a (stronger) attenuator is recommended. The factor is corrected in any case.",
    "sasred.mask.display":
        "How the masked pixels are drawn on the detector image: in the mask colours (with the opacity "
        "below), on their own grey scale with its own colour bar (to see what is behind the mask), or "
        "hidden (only the outline). The colour scale of the image always uses the unmasked pixels only.",
    "sasred.mask.grow_px":
        "Beamstop suggestion: the shadow is grown by this many pixels to cover the penumbra at its edge, "
        "where the counts are already up but not yet trustworthy.",
    "sasred.mask.opacity":
        "Opacity of the mask colours over the detector image. The black-and-white outline of the masked "
        "area is always drawn, so the mask stays visible at low opacity.",
    "sasred.efficiency.archive":
        "HDF5 file in which the detector-efficiency maps are archived, one entry per map named after "
        "the date of its water measurement, to follow the detector over time. Empty: "
        "efficiency_archive.h5 next to the pySASfit preferences file.",
    "sasred.mask.hot":
        "Suggest also isolated hot pixels: more than 5 x the median of their 5 x 5 neighbourhood and 10 "
        "Poisson standard deviations above it. Next to the beamstop they usually mean beam leaking past "
        "its edge.",
    # =================================================================== pySCAtter
    "scatter.calc.auto_1d":
        "Start value of the 'I(q) follows' box of pySCAtter: the 1D curve (and the model at the loaded data) is "
        "recalculated 0.35 s after every parameter change. The 2D pattern follows only when '2D follows' is "
        "ticked, because oriented anisometric particles take seconds.",
    "scatter.calc.hklmax_limit":
        "Upper limit of the parameter 'hkl max' (page Calculation of the Model panel): all reflections with "
        "|h|, |k|, |l| ≤ hkl max enter the lattice factor. 9 is the limit of SasScatter2. A larger value is "
        "needed when the highest reflection has to lie beyond q max for a large cell: hkl max ≥ q max·a/(2π). "
        "The number of reflections grows as (2·hkl max + 1)³, so the calculation time and the memory grow "
        "quickly, above all for the fibre pattern and the Gamma and anisotropic Gaussian peaks. A value above "
        "the limit in a parameter file is reduced to the limit.",
    "scatter.fit.max_nfev":
        "Largest number of model evaluations of a pySCAtter fit (Trust Region Reflective least squares; each "
        "fitted parameter costs one evaluation per iteration for the Jacobian).",
    "scatter.fit.every_px":
        "2D fits use every n-th pixel in both directions: n² times fewer model evaluations. 1 uses all "
        "pixels; the χ² and the errors refer to the pixels used.",
    # =================================================================== pySEBpolymers
    "seb.auto":
        "The I(q) panel of pySEBpolymers is recalculated 0.15 s after every change of a parameter, the model or "
        "the q grid. Off: only with Calculate, Build or after a fit (for very large structures).",
    "seb.n_mu":
        "Number of Gauss-Legendre points in cos(alpha) for the orientational average of the oriented sub-units "
        "(SolidCylinder, Spheroid, ThinDisk rim). 128 is accurate to about 1e-10 up to qL of a few hundred; "
        "long cylinders at large q need more. The other sub-units have closed forms.",
    "seb.fit.max_nfev":
        "Largest number of model evaluations of a pySEBpolymers fit (Trust Region Reflective least squares; "
        "each fitted parameter costs one evaluation per iteration for the Jacobian).",
    # =================================================================== pyATsas
    "atsas.dir":
        "Folder of the ATSAS installation (the one with bin/ and atsas.lic), e.g. C:\\Program Files\\ATSAS-4.1.4 "
        "or ~/ATSAS-4.1.4. Empty: pyATsas looks for it itself -- environment variables PYATSAS_DIR and ATSAS (on "
        "Windows also the ATSAS value the installer writes to the registry), autorg on the PATH, then the newest "
        "ATSAS-x.y.z folder in the usual places (Program Files, the home folder, /opt, /Applications). Set it to use "
        "another of several installed versions.",
    "atsas.workdir":
        "Every ATSAS run of the pyATsas panel gets its own sub-folder here (date, time, program, curve), with the "
        "input file and everything the program writes (.out, .fit, bead models, logs), so results can be opened "
        "later in PRIMUS or a molecular viewer. Empty: atsas_runs next to the pySASfit preferences file.",
    "atsas.timeout":
        "A program run that takes longer is stopped and reported as failed. DAMMIF in slow mode and large "
        "CRYSOL fits may need more than the factory value.",
    "atsas.dammif.nruns":
        "Start value of the number of independent DAMMIF runs. Several runs (10 or more) are needed to judge "
        "the uniqueness of a bead model (DAMAVER / DAMCLUST); they run in parallel on all but one core.",
    # =================================================================== pyDENsity
    "density.python":
        "Python interpreter in which DENSS is installed (pip install denss). Empty: the Python running pySASfit, "
        "then python / python3 on the PATH, then the interpreter of a 'denss' script on the PATH. Set it when DENSS "
        "lives in another environment (e.g. a python.org Python next to the MSYS2 one).",
    "density.workdir":
        "Every DENSS run of the pyDENsity panel gets its own sub-folder here (date, time, kind, curve) with the "
        "input file and everything DENSS writes (maps .mrc, fits, log; denss-all: the aligned maps, the average "
        "and the FSC curve), so maps can be opened later in ChimeraX or PyMOL. Empty: denss_runs next to the "
        "pySASfit preferences file.",
    "density.timeout":
        "A single DENSS map that takes longer is stopped and reported as failed; denss-all gets four times this "
        "limit. SLOW mode with fine grids can take more than an hour per map.",
    "density.cores":
        "Start value of the number of maps that denss-all computes in parallel (its -j option). Each map needs one "
        "core and its own memory (grids of 64³ and more need several hundred MB).",
    # =================================================================== pyDENSSmulti
    "densitymulti.workdir":
        "Every run of the pyDENSSmulti panel gets its own sub-folder here (date, time, scheme, number of contrasts) "
        "with the maps (one MRC file per component, per contrast, the support; the SLD map of the averaging scheme), "
        "the fits of every curve and a summary (multi_summary.json); several maps: the average and every single map "
        "in map_xx. File → Open a result folder reads them back. Empty: denssmulti_runs next to the pySASfit "
        "preferences file.",
    "densitymulti.threads":
        "Start value of the number of maps computed at the same time when several maps are averaged. Each map "
        "needs its own memory (a 64³ grid with four contrasts: about 100 MB).",
    # =================================================================== pySASscout
    "scout.store":
        'Folder of the results store of pySASscout. Every fitted candidate and every search is written there '
        '(one small file per fit, grouped by curve), and fits found there are reused: repeating a search, '
        'continuing one that was stopped, or adding models only fits what is new. The folder has relative '
        'paths only, so it can be copied or moved (also to a network drive or a cluster) and then named here; '
        'two stores are merged by copying one into the other. Empty: scout_store next to the pySASfit '
        'preferences file.',
    "scout.reuse":
        'Take a candidate from the results store instead of fitting it again when the curve, the candidate, '
        'the fit options (starts, seed, background, error scale, q resolution) and the SASfit build are the '
        'same. Off: every candidate is fitted again and the stored fit is replaced. Start value of the check '
        'box on the pySASscout panel.',
    "scout.keep_runs":
        'Number of searches kept per curve in the results store (the newest ones; the fits themselves are '
        'kept independently of this). A stored search is the complete ranking with all curves, a few 10 kB.',
    "scout.res.fwhm":
        'Tick if the 4th column of your files is the full width at half maximum instead of σ_q '
        '(FWHM = 2.3548 σ). It also applies to a constant σ_q/q entered on the panel.',
    # =================================================================== pyCADsas
    "cad.step.reader":
        "How pyCADsas reaches OpenCASCADE to read and tessellate STEP files. automatic: the first that works of "
        "the module OCP in this Python (pip package cadquery-ocp or conda-forge package ocp), the step2stl "
        "converter built against the installed OpenCASCADE, FreeCAD's console program FreeCADCmd, and another "
        "Python that has OCP (e.g. a conda environment with ocp / cadquery). Choose one to use only that one. "
        "Settings -> STEP readers... in the pyCADsas window shows which are found.",
    "cad.step.freecad":
        "Path of FreeCAD's console program (FreeCADCmd.exe in the bin folder of a FreeCAD installation, e.g. "
        "C:\\Program Files\\FreeCAD 1.0\\bin\\FreeCADCmd.exe, or /ucrt64/bin/FreeCADCmd.exe of the MSYS2 "
        "package). FreeCAD runs in its own Python, so its Python version does not matter. Empty: the environment "
        "variable PYCADSAS_FREECAD, the PATH, the usual installation folders and conda environments.",
    "cad.step.converter":
        "Path of the step2stl converter (a small C++ program, pysasfit/cad/cpp/step2stl.cpp, built with "
        "sh build_step2stl.sh in the MSYS2 UCRT64 shell against mingw-w64-ucrt-x86_64-opencascade). The DLL "
        "folder of this Python is put on its PATH, so it also runs from a Windows shortcut. Empty: the "
        "environment variable PYCADSAS_STEP_CONVERTER, step2stl(.exe) next to pysasfit/cad, or on the PATH.",
    "cad.step.python":
        "Path of another Python executable that has the module OCP (python.exe of a conda environment after "
        "conda install -c conda-forge ocp, or of a python.org Python after pip install cadquery-ocp). It runs "
        "step_to_stl.py and hands back an STL file; a conda environment needs no activation, its DLL folders are "
        "put on the PATH. Empty: the environment variable PYCADSAS_STEP_PYTHON, then the conda environments under "
        "the home folder that contain OCP.",
    "cad.step.timeout":
        "Longest time one STEP conversion by an external program (converter, FreeCAD, other Python) may take "
        "before it is stopped. Large assemblies with fine tessellation can take minutes.",
    "cad.compute.backend":
        "Where the form factor of the polyhedra is evaluated for I(q) and the 2D pattern. CPU: numba on all "
        "cores (numpy without numba). GPU (CuPy): one GPU thread per q vector, the same algorithm and expansions; "
        "needs an NVIDIA GPU, its driver and CuPy (pixi run -e gpu, or conda install -c conda-forge cupy, which "
        "brings the CUDA runtime). 'GPU if usable' (the default) uses the GPU for calculations with many q vectors "
        "and the CPU otherwise; whether a GPU is usable is checked once, on first use, by compiling the kernel and "
        "comparing a test body with numpy, and a GPU calculation that fails switches to the CPU for the rest of "
        "the session with a warning. 'GPU' insists on it (an error if it cannot be used). The status line "
        "after a calculation names the device and the time. 'python -m pysasfit.cad.gpu' compares the backends "
        "on this computer for a test body.",
    "cad.compute.precision":
        "Precision of the edge sums on the GPU. double: identical to the CPU to rounding. single: sin, cos and "
        "the products of the edge terms in float32, accumulated in double, phases relative to the face centre; "
        "at small q r_max the sums stay in double. Deviations about 1e-6 of the maximum intensity. Worth it on "
        "GeForce / RTX cards, which compute double precision 32 to 64 times slower than single; data-centre "
        "GPUs (A100, H100) are fast in double.",
    # =================================================================== pySLDcalculator
    "sld.xray.attenuation":
        "What the X-ray attenuation coefficient μ of pySLDcalculator contains; it gives the mass attenuation "
        "μ/ρ, the attenuation length 1/μ and the transmission of the sample thickness. 'photoabsorption + "
        "Compton + Rayleigh scattering': the narrow-beam attenuation of NIST XCOM, with the incoherent and "
        "coherent scattering of free atoms from the Elam tables of xraydb (within 0.1 % of XCOM); without "
        "xraydb only the photoabsorption is available. 'photoabsorption only': μ = 4πβ/λ from f″ of the chosen "
        "table, as before 2026-12-24. The difference matters for light materials at high energies: water at "
        "17.5 keV (Mo Kα) attenuates 35 % more than by photoabsorption alone, polystyrene 83 % more (at 8 keV, "
        "Cu Kα: 5 % and 9 %). δ and β "
        "(the refractive index) are not affected; μ photoabsorption, Compton and Rayleigh are also listed "
        "separately in the table.",
    "sld.bio.volumes":
        "Residue table of protein, DNA and RNA sequences added afterwards, or of a material turned into a "
        "sequence in the editor (each sequence keeps its own choice, shown and changeable in the editor). "
        "'MULCh' (factory value since 2026-12-24): the conventions of MULCh (Whitten et al. 2008): volumes of "
        "Tsai et al. (1999) and, for nucleotides, Voss & Gerstein (2005), neutral His and Cys with its S-H, "
        "chain ends of 19.46 Å³, nucleic acids without the 5′-phosphate; lysozyme gets v̄ = 0.723 cm³/g, "
        "closer to measured values (about 0.70 – 0.72). 'NIST / periodictable': the residues of "
        "periodictable.fasta, as in the NIST calculator and SasView, with the crystal volumes of Jacrot "
        "(1976); lysozyme gets v̄ = 0.758 cm³/g; the table used before 2026-12-24, and still by the sequences "
        "of sessions saved before. For quantitative work give the volume from a measured v̄ instead.",
    # =================================================================== appearance
    "appearance.panel_title.mode":
        "Title bars of the docked panels coloured like window title bars under Windows. 'active panel in "
        "the colour, others pale': the panel last clicked has the full colour and white text, the others a "
        "light tint of it. Takes effect when the preferences are saved.",
    "appearance.panel_title.colour":
        "Colour of the panel title bars: #rrggbb (e.g. #0078d7 Windows 10/11 blue, #2b579a Word blue, "
        "#1e3a5f dark blue) or a colour name (steelblue). The text turns white on dark colours, dark on "
        "light ones. An invalid value falls back to #0078d7.",
    # =================================================================== pyPOREsas
    "pore.scale_error":
        "Relative error of the absolute intensity scale (calibration, sample thickness) that a new pyPOREsas window "
        "starts with. It changes all invariants together and is usually the largest part of the error of the open "
        "porosity; near a porosity of 0.5 its effect grows strongly. 0.05 means 5 %.",
    "pore.porod_start":
        "The Porod law K/q^4 (and the flat background, if it is fitted) is determined from the points above this "
        "fraction of the largest q of each curve, unless a start is typed on the Analysis panel. Lower values use "
        "more points but may include the oscillations of the structure peak.",
    "pore.ms_warning":
        "pyPOREsas warns when the mean number of scattering events per neutron, estimated from the curve, the "
        "wavelength and the sample thickness, exceeds this value. 0.1 means that roughly every tenth neutron is "
        "scattered; the invariant is then distorted by multiple scattering.",
    "pore.voxels":
        "Edge length in voxels of the 3D pore structure that a new pyPOREsas window starts with. 128 takes well under "
        "a second; 256 needs about 1 GB of memory and several seconds.",
    "pore.fine_voxels":
        "For the panel Pore analysis the voxels of the 3D model are divided as long as the box has no more voxels per"
        " edge than this, because the throats between the pores are only a few voxels wide. 256 takes about a minute "
        "and 3.5 GB of memory; time and memory grow with the third power. The choice \"voxels of the 3D model\" on "
        "the panel is the fast one.",
    "pore.hg_gamma":
        "Surface tension of mercury in the equation of Washburn, d = -4 gamma cos(theta)/p. It only converts the "
        "diameters of the simulated curve into pressures. Usual values are 0.48 and 0.485 N/m.",
    "pore.hg_angle":
        "Contact angle of mercury in the equation of Washburn. Usual assumptions are 130 and 140 degrees: take the "
        "value with which your measured curve was evaluated. It only converts the diameters of the simulated curve "
        "into pressures.",
    # =================================================================== pyTOOLbox
    "toolbox.viewer.max_points":
        "Largest number of elements the HDF5 viewer reads for a plot or matrix view. Larger slices are "
        "read with a stride (every n-th element along each shown dimension); the axis labels say so.",
    "toolbox.lister.max_elements":
        "Datasets with at most this many elements count as metadata and are offered as entries of the "
        "metadata lister; larger ones (images, histograms) are not.",
    "toolbox.lister.float_digits":
        "Floating-point values in the metadata listing are rounded to this many digits after the "
        "decimal point (as shown, copied and exported).",
    # =================================================================== pySASfit window
    "launcher.sidebar.selected":
        "Background of the entry of the tool in front in the side bar (light system theme), as #RRGGBB; the "
        "button next to the field opens the colour chooser. The tool names are written in the colours of "
        "the logos (grey py and ending, the core in the tool's colour), so the background has to be light: "
        "the factory value, a pale yellow, keeps every name at a contrast of at least 3 : 1 (the grey parts "
        "4.5 : 1), within a few per cent of what white gives. Pale green (#EAF7EA) and pale orange are "
        "slightly lower (orange pyTOOLbox about 2.9 : 1); medium and saturated colours such as the blue "
        "selection colour of Windows make the names unreadable. Applied when the preferences are saved.",
    "launcher.sidebar.selected_dark":
        "The same for a dark system theme, where the names use the lighter colour set: the background has to "
        "be dark. With the factory value every name has a contrast of at least 4.5 : 1. Applied when the "
        "preferences are saved.",
}
