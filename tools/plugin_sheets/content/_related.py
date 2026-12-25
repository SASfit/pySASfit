"""Cross-checked relations between model functions, listed under "See also" on the sheets (2026-12-23).

Every relation below was checked numerically; the regression tests are ``tests/studio/test_model_crosschecks.py``
(SASfit functions among each other, SasView/sasmodels, SasView marketplace, pySCAtter) and
``tests/studio/test_polymer_seb_crosscheck.py`` (pySEBpolymers). Where two implementations differ, the size and the
reason of the difference are stated.

``LINKS``: ``(a, b, sentence)`` between two SASfit functions; the sentence (MyST, ``{a}``/``{b}`` become links) is
shown on the sheets of both. ``ELSEWHERE``: ``function -> [(package, model, remark)]``, the same model in another
package, shown on the sheet of the function. Variants are attached to the sheet that documents them.
"""

from __future__ import annotations

# ------------------------------------------------------------------------------------------- SASfit <-> SASfit
LINKS = [
    # spheres, shells, ellipsoids
    ("ff_fuzzysphere", "ff_sphere", "{a} with σ = 0 is {b}."),
    ("ff_spherical_shell_ii", "ff_spherical_shell_iii", "{a} and {b} are the same shell in two parametrisations."),
    ("ff_spheroid_nu", "ff_spheroid_R", "{a} and {b} are the same spheroid in two parametrisations."),
    ("ff_spheroid_V", "ff_spheroid_R", "{a} and {b} are the same spheroid in two parametrisations."),
    ("ff_spheroid_R", "ff_sphere", "{a} with $R_p = R_e$ is {b}."),
    ("ff_spheroid_w__sz_distr", "ff_spheroid_nu",
     ("{a} is {b} averaged over a Schulz–Zimm (gamma) distribution of $R_e$ with shape k and scale $R_e/(k-1)$ "
     "(closed form against the numerical average: $3\\cdot10^{-9}$).")),
    ("ff_triax_ellip_shell", "ff_spheroid_R", "{a} with a = b and t = 0 is {b}."),
    ("ff_ellipsoidal_shell_0", "ff_triax_ellip_shell", "{a} is {b} with a = b = $R_e$ (constant shell thickness)."),
    ("ff_ellipsoid_opo_random", "ff_triax_ellip_shell", "{a} (random orientation) is {b} with t = 0."),
    ("ff_ellipsoid_opo_random", "ff_sphere", "{a} with μ = ν = 1 is {b}."),
    ("ff_superellipsoid_opo_random", "ff_ellipsoid_opo_random", "{a} with ε₁ = ε₂ = 1 is {b}."),
    ("ff_superquadrics_opo_random", "ff_superellipsoid_opo_random",
     "{a} is {b} with p = ε₂, q = ε₁."),
    ("ff_superegg_opo_random", "ff_sphere", "{a} with ε = 1 and μ = ν = 1 is {b}."),
    # cylinders
    ("ff_cylshell1", "ff_cylinder", "{a} with t = 0 is {b}."),
    ("ff_cylinder_opo_random", "ff_cylinder", "{a} is {b} with R = a, L = 2νa."),
    ("ff_longcylinder", "ff_cylinder",
     ("{a} is Porod's approximation of {b} for L ≫ R: better than $1.3\\cdot10^{-4}$ for qR < 3 at L/R = 20; "
     "up to 8 % (L/R = 20), 0.8 % (50), 0.1 % (100) in the minima up to qR = 30.")),
    # boxes and polyhedra (OPO = SASfit oriented primitive objects, ba = BornAgain form factors)
    ("ff_parallelepiped_opo_random", "ff_parallelepiped_abc", "{a} is {b} with the half edges a, μa, νa."),
    ("ff_ba_box", "ff_parallelepiped_abc", "{a} and {b} are the same box."),
    ("ff_hexahedra__opo_random_", "ff_ba_plat_cube", "{a} is the cube {b} with edge a."),
    ("ff_octahedra__opo_random_", "ff_ba_plat_octahedron", "{a} is the regular octahedron {b} with edge a."),
    ("ff_ba_octahedron", "ff_ba_plat_octahedron", "{a} and {b} are the same octahedron."),
    ("ff_icosahedra__opo_random_", "ff_ba_plat_icosahedron", "{a} is the regular icosahedron {b} with edge a."),
    ("ff_ba_icosahedron", "ff_ba_plat_icosahedron", "{a} and {b} are the same icosahedron."),
    ("ff_ba_dodecahedron", "ff_ba_plat_dodecahedron", "{a} and {b} are the same dodecahedron."),
    ("ff_tetrahedra__opo_random_", "ff_ba_plat_tetrahedron",
     "{a} with a = E/2, tilt = atan(2√2), $H/R = 2\\sqrt2/\\sqrt3$ is the regular tetrahedron {b} of edge E."),
    ("ff_ba_tetrahedron", "ff_ba_plat_tetrahedron", "{a} and {b} are the same tetrahedron."),
    ("ff_pyramid4_opo_random", "ff_ba_pyramid4", "{a} with a = B/2, $H/R = 2H/B$ is {b} (base B, height H)."),
    ("ff_ba_prism_hexagonal", "ff_ba_prism6", "{a} and {b} are the same hexagonal prism."),
    ("ff_ba_prism3", "ff_ba_prism_triangular", "{a} and {b} are the same triangular prism."),
    # polymers
    ("ff_gauspoly", "ff_gauss", "{a} with $M_w = M_n$ is {b}."),
    ("ff_generalized_gaussian_coil", "ff_gauss", "{a} with ν = 1/2 is {b}."),
    ("ff_benoitstar", "ff_gauss", "{a} with f = 1 or 2 is {b} with the same $R_g$."),
    ("ff_gauss_exvol_star", "ff_benoitstar",
     "{a} with ν = 1/2 is {b}; the arm radius of gyration of {a} is $R_g\\sqrt{f/(3f-2)}$ of the star."),
    ("ff_beaucage_exppowlaw", "ff_beaucage_exppowlaw_2",
     "{a} without substructure and k = 1 is one level of {b}."),
    # micelles
    ("ff_sphere_chains_rw__nagg", "ff_sphere_chains_rw_", "{a} is {b} with $N = 4\\pi R^2 n_{\\rm agg}$."),
    ("ff_sphere_chains_rw__rc", "ff_sphere_chains_rw_", "{a} and {b} are the same micelle in two parametrisations."),
    ("ff_ell_chains_rw_", "ff_sphere_chains_rw_", "{a} with ε = 1 is {b}."),
    ("ff_cyl_chains_rw__nagg", "ff_cyl_chains_rw_", "{a} and {b} are the same micelle in two parametrisations."),
    ("ff_cyl_chains_rw__rc", "ff_cyl_chains_rw_", "{a} and {b} are the same micelle in two parametrisations."),
    ("ff_rod_chains_rw_", "ff_cyl_chains_rw_",
     ("{a} is the long-rod factorisation of {b} (chains on the mantle only): within 1 % for H/R ≥ 80 where the "
     "corona dominates the contrast, but up to a factor 2 too low in the minima of the cross section.")),
    # structure factors
    ("sq_sticky_hard_sphere", "sq_hard_sphere__py_", "{a} tends to {b} for τ → ∞."),
    ("sq_sticky_hard_sphere_2", "sq_sticky_hard_sphere", "{a} with Δ = 0 is {b}."),
    ("sq_square_well_potential", "sq_hard_sphere__py_",
     ("{a} with depth 0 is not exactly {b}: the Sharma–Sharma approximation is 1.6 % off in S(0) "
     "(same in sasmodels' squarewell).")),
    ("sq_RMSA", "sq_hard_sphere__py_", "{a} for zero charge is {b} (the MSA of hard spheres is PY)."),
    ("sq_two_yukawa", "sq_one_yukawa",
     ("{a} with $K_2 \\to 0$ is {b}: up to $10^{-3}$ at $|K_2| = 10^{-4}$, the smallest value the code accepts "
      "(since 2026-12-23; before $10^{-3}$, with up to 1 %).")),
    ("sq_one_yukawa", "sq_hard_sphere__py_",
     "{a} with K → 0 is {b}: up to 5·10⁻⁴ (median 7·10⁻⁵) at |K| = 10⁻⁴, the smallest value the code accepts."),
    ("sq_hard_sphere_hard_shell_py", "sq_hard_sphere__py_", "{a} with ΔR = 0 is {b}."),
]

# paracrystals and lamellar stacks, P'(q) of thin objects vs form factors, spheres with radial profiles (2026-12-23;
# checked in tests/studio/test_model_crosschecks.py)
LINKS += [
    # lamellar stacks and 1D paracrystals
    ("sq_paracrystalline", "sq_perfect_ordered", "{a} with Δ = 0 is {b}."),
    ("sq_thermaldisorder", "sq_perfect_ordered", "{a} with Δ = 0 is {b}."),
    ("sq_modifiedcaille", "sq_perfect_ordered", "{a} with η = 0 is {b}."),
    ("sq_paracrystalline", "sq_paracrystal_1d_aligned",
     ("For integer N and ν = 0, {a} is N × {b} with D = d, σ = Δ and the stack axis along Q (θ = ψ = 0) "
      "(agreement $10^{-13}$). Non-integer N is interpolated differently: {a} interpolates $S_N$, {b} $S_N/N$.")),
    ("sq_perfect_ordered", "sq_paracrystal_orig_1d_aligned",
     "For integer N and ν = 0, {a} is N × {b} with D = d, σ = 0 and θ = ψ = 0."),
    ("sq_clusteryukawa", "sq_one_yukawa",
     "{a} is {b} (R, K, λ, φ, molarity) times the 1D paracrystal `sq_paracrystal_1d_random` (D, σ = Δ, N = n)."),
    ("sq_clusteryukawa", "sq_paracrystal_1d_random",
     "{a} is `sq_one_yukawa` times {b} with σ = Δ and N = n."),
    ("ff_paracryst_hex_cyl_perp", "ff_pcs_homogeneouscyl",
     ("{a} with ΔR = 0 and no lattice order (Δa/a ≫ 1, lattice factor Z = 1) is {b} with η_core − η_sol = 1 "
      "(before 2026-12-24 it was {b}/4: the code used the amplitude $\\pi R^2 J_1(qR)/(qR)$).")),
    # P'(q) of thin objects, cross sections and form factors
    ("sq_p__q___thin_ellipsoidal_shell", "sq_p__q___thin_spherical_shell",
     "{a} with ε = 1 is {b}, also with the log-normal distribution of R."),
    ("sq_p__q___thin_ellipsoidal_shell", "ff_ellipsoidal_shell_0",
     ("{a} is the limit t → 0 of {b}/t² with $R_e = R$, $R_p = \\varepsilon R$, η_core = η_solv and η_shell − η_solv = 1; the "
      "difference decreases ∝ t ($8\\cdot10^{-6}$ at $t = 2\\cdot10^{-6}R$).")),
    ("sq_p__q___thin_spherical_shell", "ff_hollow_sphere",
     "{a} is the limit ΔR → 0 of {b}/(η ΔR)² (inner radius R); the difference decreases ∝ ΔR."),
    ("sq_p__q___thin_disc", "ff_disc", "{a} with σ = 0 is {b} with η = 1."),
    ("sq_p__q___rod", "ff_rod", "{a} with σ = 0 is {b} with η = 1."),
    ("ff_disc_sd_homoxs", "sq_p__q___thin_disc",
     ("{a} is {b} (R₀, σ_R₀) times the plate cross section `ff_pcs_homogeneousplate` (t, σ_t, contrast), as coded "
      "(decoupling approximation).")),
    ("ff_ellsh_sd_homoxs", "sq_p__q___thin_ellipsoidal_shell",
     "{a} is {b} (R₀, ε, σ_R₀) times the plate cross section `ff_pcs_homogeneousplate` (t, σ_t, contrast)."),
    ("ff_cylsh_sd_homoxs", "sq_p__q___thin_hollow_cylinder",
     "{a} is {b} (R, H and their widths) times the plate cross section `ff_pcs_homogeneousplate` (t, σ_t, contrast)."),
    ("ff_pcs_ellcylsh", "ff_pcs_homogeneouscyl", "{a} with ε = 1 and t₀ = 0 (or η_shell = η_solv) is {b}."),
    ("ff_rod_sd_ellcylsh", "sq_p__q___rod", "{a} is {b} (L₀, σ_L₀) times the cross section `ff_pcs_ellcylsh`."),
    ("ff_worm_ps3_sd_ellcylsh", "sq_p__q___worm_ps3_",
     "{a} is {b} without excluded volume (exvol = 0) times the cross section `ff_pcs_ellcylsh`."),
    ("ff_worm_kholodenko_sd_ellcylsh", "sq_p__q___kholodenko_worm",
     "{a} is {b} times the cross section `ff_pcs_ellcylsh`."),
    ("sq_p__q___worm_ps1_", "ff_worms_ps1_", "{a} is L² × {b}/I₀ (same $l_b$, L and exvol)."),
    ("sq_p__q___worm_ps2_", "ff_worms_ps2_", "{a} is L² × {b}/I₀ (same $l_b$, L)."),
    ("sq_p__q___worm_ps3_", "ff_worms_ps3_", "{a} is L² × {b}/I₀ (same $l_b$, L and exvol)."),
    ("sq_p__q___kholodenko_worm", "ff_kholodenko_worm", "{a} is L² × {b}/I₀ (same $l_b$, L)."),
    # spheres with radial profiles and shells
    ("ff_boucher_sphere", "ff_sphere", "{a} with α = 4 is {b} (also `ff_boucher_sphere2`)."),
    ("ff_expshell", "ff_linshell", "{a} with α = 0 is {b}."),
    ("ff_linshell", "ff_sphere_with_3_shells",
     ("{a} with $x_{in} = x_{out} = x$ is {b} with one shell: $t_1 = \\Delta R$, $t_2 = t_3 = 0$, "
      "$\\eta_{sh1} = (1-x)\\eta_{sh} + x\\eta_{solv}$; the same holds for `ff_expshell` with any α.")),
    ("ff_coreshellmicrogel", "ff_sphere_with_3_shells",
     ("{a} with $\\sigma_{core} = \\sigma_{sh,in} = \\sigma_{out} = 0$ is {b} with $R_{core} = W_{core}$, $t_1 = D$ "
      "($\\eta_{sh1} = \\eta_{sol}$), $t_2 = W_{sh}$ ($\\eta_{sh2} = \\eta_{shell}$), $t_3 = 0$.")),
    ("ff_bilayered_vesicle", "ff_sphere_with_3_shells",
     "{a} is {b} with core and solvent η_sol and the shells head, tail, head ($t_h$, $t_t$, $t_h$)."),
    ("ff_multilamellar_vesicle", "ff_sphere_with_3_shells",
     "{a} with n = 1 is {b} with a solvent core and one shell ($t_1 = t_{sh}$)."),
    ("ff_spherical_shell_iii", "ff_sphere_with_3_shells",
     "{a} is {b} with one shell: $R_{core} = R$, $t_1 = \\Delta R$, η_core = η₁, η_sh1 = η₂, η_sol = 0."),
    ("ff_hollow_sphere", "ff_spherical_shell_iii", "{a} is {b} with η₁ = 0 and η₂ = η (inner radius R)."),
    ("ff_sphere_with_3_shells", "ff_sphere",
     "{a} with equal scattering length densities of core and shells is {b} with $R = R_{core} + t_1 + t_2 + t_3$."),
    ("ff_gen__gauss__sphere", "ff_extended_guinier_law",
     "{a} with α = 0 is {b} with a = 0, $R_a = R_g$ and $I_0 = (4\\pi R_g^3 \\Delta \\eta)^2$."),
]

# Jscatter models (Python only, 2026-12-23): checked in tests/studio/test_jscatter_models.py
LINKS += [
    ("ff_js_multishell_sphere", "ff_sphere", "{a} with n = 1 is {b}."),
    ("ff_js_multishell_ellipsoid", "ff_ellipsoidal_shell_0",
     "{a} with n = 2, tp1 = $R_p$, te1 = $R_e$, tp2 = te2 = t is {b} (agreement $10^{-14}$)."),
    ("ff_js_multishell_cylinder", "ff_cylinder", "{a} with n = 1 and flat ends is {b}."),
    ("ff_js_multishell_cylinder", "ff_capped_cylinder",
     "{a} with n = 1 and caps is {b} with $\\sigma_r = \\sigma_L = 0$, for every h (agreement $10^{-12}$)."),
    ("ff_js_multishell_cylinder", "ff_cylshell1", "{a} with n = 2 and flat ends is {b} with ε = 1."),
    ("ff_js_multishell_disc", "ff_cylinder", "{a} with n = 1 is {b} with R = r1 and L = 2 t1."),
    ("ff_js_core_shell_gaussian_corona", "ff_sphere_chains_rw_",
     ("{a} with $R_s = R_c$, ν = 1/2 and mode 0 is {b} with $n_{agg} = N_{agg}/(4\\pi R_c^2)$, "
      "$V_{brush} = N_{mon}V_{mon}$ (agreement $10^{-15}$).")),
    ("ff_js_flowerlike_micelle", "ff_ringpolymerCasassa",
     "{a} with ν = 1/2, $\\eta_{sphere} = \\eta_{solv}$ and one loop is {b} with $R_g^2 = N_{mon}a^2/12$."),
    ("ff_js_polymer_cor_length", "ff_ornstein_zernike", "{a} with m = 2 is {b}."),
    ("ff_js_linear_chain_orz", "ff_gauss",
     "{a} with g = 0 tends to {b} with $R_g^2 = Nl^2/6$: below $10^{-5}$ for ql < 0.2 at N = 500."),
    ("ff_js_ring_orz", "ff_ringpolymerCasassa",
     "{a} tends to {b} with $R_g^2 = Nl^2/12$: below $10^{-5}$ for ql < 0.2 at N = 500."),
    ("ff_js_star_orz", "ff_benoitstar",
     "{a} with g = 0 tends to {b} with $R_g^2 = nl^2(3f-2)/(6f)$: 0.25 % (n = 400) for ql < 0.2."),
    ("ff_js_star_orz", "ff_js_linear_chain_orz", "{a} with f = 2 is {b} with N = 2n + 1 for every g (agreement $10^{-15}$)."),
    ("ff_js_ideal_helix", "ff_beads_helix",
     "A long {a} (L = H, b = $\\eta V_{bead}$) and {b} agree to 1 % below the first layer line, q < 2π/P."),
]

# --------------------------------------------------------------------------------------------- other packages
_SAME = "same model"
SV = "SasView"
MP = "SasView marketplace"
SC = "pySCAtter"
SEB = "pySEBpolymers"
JS = "Jscatter"
MX = "mixscatter"
OZ = "pyOZsolver"
CAD = "pyCADsas"

ELSEWHERE = {
    # spheres, shells, ellipsoids
    "ff_sphere": [(SV, "sphere", _SAME), (SC, "Sphere", _SAME)],
    "ff_spherical_shell_i": [(SV, "core_shell_sphere", _SAME)],
    "ff_spherical_shell_iii": [(SV, "core_shell_sphere", _SAME), (SC, "CoreShellSphere", _SAME)],
    "ff_hollow_sphere": [(SV, "vesicle", _SAME)],
    "ff_sphere_with_3_shells": [(SV, "core_multi_shell", "same (n = 3)"), (SC, "CoreShellSphere", "same (4 layers)")],
    "ff_bilayered_vesicle": [(SV, "core_multi_shell", "same with n = 3, core = solvent, shells head/tail/head")],
    "ff_fuzzysphere": [(SV, "fuzzy_sphere", _SAME)],
    "ff_multilamellar_vesicle": [(SV, "multilayer_vesicle", _SAME)],
    "ff_coreshellmicrogel": [(MP, "sasfit_coreshellmicrogel", _SAME)],
    "ff_spheroid_R": [(SV, "ellipsoid", _SAME)],
    "ff_spheroid_nu": [(SC, "Ellipsoid", "same (R = R_e, ν)")],
    "ff_spheroid_w__sz_distr": [(SC, "Ellipsoid(R, ν, σ), weighting 'volume'",
                                 "same with z = (1 − σ²)/σ², k = z + 1, $R_e = zR/(z+1)$")],
    "ff_triax_ellip_shell": [(SV, "triaxial_ellipsoid", "same with t = 0"),
                             (SC, "TriaxialEllipsoid", "same with t = 0 (a = R, b = bR, c = cR)")],
    "ff_ellipsoidal_shell_0": [(SV, "core_shell_ellipsoid", "same (constant shell thickness)")],
    "ff_superellipsoid_opo_random": [
        (SV, "superball", ("ε₁ = ε₂ = 1/p, a = L/2; sasmodels' fixed orientation quadrature is 2–7·10⁻³ off at "
                          "qL ≈ 20 (also for p = 1, the sphere)")),
        (SC, "Superball", ("ε₁ = ε₂ = 2/p (pySCAtter's p = 2 is the sphere); the default tables are 4·10⁻³ off in "
                          "the minima at qR ≈ 14")),
        (SC, "SuperEllipsoid", "k = 2/ε₁, ε₂ = 1, α = 0"),
        (SC, "LensDumbbell", "α = 0, k = 2/ε₁, ε₂ = 1"),
    ],
    # cylinders, boxes, polyhedra
    "ff_cylinder": [(SV, "cylinder", _SAME), (MP, "long_cylinder", "same (501-point quadrature)"),
                    (SC, "Cylinder", "same (L = 2νR)")],
    "ff_cylshell2": [(SV, "core_shell_cylinder", "same; sasmodels' quadrature is 10⁻⁴ off at high q")],
    "ff_ellcylshell1": [(SV, "elliptical_cylinder", "same with t = 0")],
    "ff_capped_cylinder": [(SV, "capped_cylinder", "same for lens caps (h < 0), agreement 6·10⁻⁵")],
    "ff_parallelepiped_abc": [(SV, "parallelepiped", _SAME), (SC, "Parallelepiped", "same (edges 2R, 2bR, 2cR)")],
    # (the BornAgain polyhedra ff_ba_* have no sheets; their SasView counterparts are listed at the OPO functions)
    "ff_hexahedra__opo_random_": [(SV, "rectangular_prism", "same for the cube of edge a")],
    "ff_octahedra__opo_random_": [(SV, "truncated_octahedron", "same with no truncation, a = √2 radius_a"),
                                  (MP, "octahedron_truncated", "same with t = 1")],
    "ff_tetrahedra__opo_random_": [(SV, "tetrahedron", ("regular tetrahedron, edge = √(8/3) × circumradius; "
                                                       "sasmodels' quadrature is 2·10⁻⁴ off at high q"))],
    "ff_stackdiscs": [(SV, "stacked_disks", ("n × this intensity; sasmodels' `sigma_d` is relative to the spacing: "
                                            "`sigma_d` = σ/D"))],
    "ff_pearl_necklace": [(SV, "pearl_necklace", ("β_r = (π/4) t² l Δη (`thick_string` t is a diameter); sasmodels' "
                                                 "approximation of Si(x) limits the agreement to 0.7 %"))],
    # polymers
    "ff_gauss": [(SV, "mono_gauss_coil", _SAME), (SEB, "GaussianPolymer", _SAME)],
    "ff_gauspoly": [(SV, "poly_gauss_coil", _SAME)],
    "ff_generalized_gaussian_coil": [(SV, "polymer_excl_volume", _SAME), (SEB, "FloryPolymer", _SAME)],
    "ff_benoitstar": [(SV, "star_polymer", _SAME), (MP, "star_polymer_v2", "same (its `rg` is $R_g$, not $R_g^2$)"),
                      (SEB, "star of GaussianPolymer arms", _SAME)],
    "ff_gauss_exvol_star": [(MP, "star_excl_vol", "same with $R_g = bn^\\nu/\\sqrt{(2\\nu+1)(2\\nu+2)}$"),
                            (SEB, "star of FloryPolymer arms", "same for ν = 1/2, 3–10 % apart for ν = 0.588")],
    "ff_broken_rods_star": [(SEB, "star of ThinRod arms", _SAME)],
    "ff_ringpolymerCasassa": [(SEB, "GaussianLoop", _SAME)],
    "ff_ringpolymerBMB": [(SEB, "FloryLoop", _SAME)],
    "ff_daisylikering": [(SEB, "star of GaussianLoop", _SAME)],
    "ff_kholodenko_worm": [(SEB, "worm-like chain", "within 10⁻³")],
    "ff_worms_ps3_": [(SV, "flexible_cylinder", ("same chain with excluded volume for a thin cylinder; ≤ 1 % apart "
                                                "(exponent ε = 0.170 here, 0.176 in sasmodels)"))],
    "ff_linear_pearls": [(SV, "linear_pearls", _SAME)],
    # micelles
    "ff_sphere_chains_rw_": [(SV, "polymer_micelle", "same (x_solv = 0)"), (MP, "spherical_micelle", _SAME),
                             (SEB, "SolidSphere with Gaussian chains on its surface", "same for d = 0")],
    "ff_cyl_chains_rw_": [(MP, "cylindrical_micelle", _SAME),
                          (SEB, "SolidCylinder with Gaussian chains on its whole surface", "same for d = 0")],
    "ff_rod_chains_rw_": [(SEB, "SolidCylinder with Gaussian chains on its mantle",
                           "1 % (corona dominated) to a factor 2 in the minima (core dominated), d = 0")],
    "ff_disc_chain_rw_": [(SEB, "SolidCylinder (disc) with Gaussian chains on both faces",
                           "local planar approximation: ≤ 1.5 % for q < 0.5 nm⁻¹ (D = 120 nm), d = 0")],
    "ff_sphulv_chain_rw_": [(SEB, "SolidSphericalShell with Gaussian chains on both surfaces",
                             "local planar approximation: 2–6 % between the minima, more in them, d = 0")],
    # shape independent
    "ff_teubner_strey": [(SV, "teubner_strey", "same up to the scale")],
    "ff_dab_1d": [(SV, "dab", "same with H = 3/2")],
    "ff_ornstein_zernike": [(SV, "lorentz", _SAME)],
    "ff_broad_peak": [(SV, "broad_peak", "same (peak part)"), (MP, "sasfit_broad_peak", _SAME)],
    "ff_beaucage_exppowlaw_2": [(SV, "unified_power_Rg", "same (one level, k = 1)")],
    "ff_spinodal": [(SV, "spinodal", "same up to the scale")],
    "ff_generalized_guinier_porod_law": [(SV, "guinier_porod", "same with one Guinier regime"),
                                         (MP, "general_guinier_porod", _SAME)],
    "ff_massfractexp": [(SV, "mass_fractal", "same for point-like building blocks")],
    "sq_mass_fractal__exp_cut_off_": [(SV, "fractal", "S(q) × sphere form factor is sasmodels' fractal")],
    "peak_gaussian_amplitude": [(SV, "gaussian_peak", "same (width = σ)")],
    "peak_lorentzian_amplitude": [(SV, "peak_lorentz", "same (width = HWHM)")],
    # structure factors
    "sq_hard_sphere__py_": [(SV, "hardsphere", _SAME)],
    "sq_sticky_hard_sphere_2": [(SV, "stickyhardsphere", "same with Δ = 2Rε/(1 − ε)")],
    "sq_square_well_potential": [(SV, "squarewell", _SAME)],
    "sq_RMSA": [(SV, "hayter_msa", ("same within 10⁻⁵ where its root search works; it uses the original Hayter–Penfold "
                                   "search (estimate + Newton), which in 8 of 300 random sets found no root and in one "
                                   "took a wrong one (φ = 0.39, γ = 2.0, k = 2.43: S(0) = 0.15 instead of 0.041)")),
                (JS, "sf.RMSA", ("same algorithm (all four roots, the physical one by g(r < σ) = 0), within 10⁻⁶ for "
                                "qσ ≥ 0.05; its S(q) loses precision below qσ ≈ 3·10⁻³; `rescale='useHP'` is the "
                                "original Hayter–Penfold search; for κσ > 15 Jscatter 1.9 still has the w56 typo that "
                                "SASfit removed in 2026-12 (1.2 % off at κσ = 16.9; this function equals the "
                                "one-Yukawa MSA there to 5·10⁻⁵)"))],
    "sq_two_yukawa": [(SV, "two_yukawa", "same with K = −k (K > 0 is repulsive there), within 10⁻⁷"),
                      (JS, "sf.twoYukawa", ("Python version of the NCNR code that 2Y_TwoYukawa.c also comes from: the same "
                                           "results where that code finds the physical root, and the same wrong roots "
                                           "where it does not (22 of 124 random sets; SASfit fixed the cause, a wrong "
                                           "coefficient TY_A22, on 2026-12-23: with −12φ instead of −2φ in its A22 "
                                           "Jscatter equals this function to 10⁻¹⁰); scl = λ = 1/Z in units of σ for "
                                           "any R (its docstring says nm)")),
                      (OZ, "HardSphereDoubleYukawa, MSA closure",
                       "the numerical MSA solution agrees within 2·10⁻⁴ (grid), also where Jscatter is 2.5·10⁻³ off")],
}

# the Jscatter models: the same model in Jscatter 1.9, with the differences found in the regression tests
_JSS = "same model"
ELSEWHERE.update({
    "ff_js_linear_chain_orz": [(JS, "ff.linearChainORZ", "Jscatter omits the 1/6 in the Gaussian: its I(q) is this one at q√6")],
    "ff_js_star_orz": [(JS, "ff.multiArmStarORZ", "1/6 omitted (q√6) and positive inter-arm bond correlations: same for g = 0 only")],
    "ff_js_ring_orz": [(JS, "ff.ringORZ", "1/6 omitted: its I(q) is this one at q√6")],
    "ff_js_alternating_copolymer": [(JS, "ff.alternatingCoPolymer", _JSS)],
    "ff_js_polymer_cor_length": [(JS, "ff.polymerCorLength", _JSS)],
    "ff_js_weak_polyelectrolyte": [(JS, "sf.weakPolyelectrolyte", _JSS)],
    "ff_js_core_shell_gaussian_corona": [(JS, "ff.sphereCoreShellGaussianCorona", "mode 1; Jscatter's chain volume is N_agg V_mon (typo)")],
    "ff_js_flowerlike_micelle": [(JS, "ff.flowerlikeMicelle",
                                  ("mode 1, same for ν = 1/2; for ν ≠ 1/2 Jscatter takes its ringPolymer (Hammouda's "
                                   "⟨r²(s)⟩ ∝ s^(2ν)(1 − s^(2ν)), not symmetric in s ↔ 1 − s, and its R_g), this "
                                   "function the symmetric [s(1 − s)]^(2ν): 21 % apart at ν = 0.6; with Jscatter's "
                                   "ring the two formulas agree to 10⁻¹⁵"))],
    "ff_js_multishell_sphere": [(JS, "ff.multiShellSphere", _JSS)],
    "ff_js_multishell_ellipsoid": [(JS, "ff.multiShellEllipsoid", _JSS)],
    "ff_js_multishell_cylinder": [(JS, "ff.multiShellCylinder", "same for flat ends and h = 0; wrong cap radius for h ≠ 0")],
    "ff_js_multishell_disc": [(JS, "ff.multiShellDisc", _JSS)],
    "ff_js_multishell_bicelle": [(JS, "ff.multiShellBicelle", "same with dR = 0 up to its 17-point rim quadrature (0.3–2 %)")],
    "ff_js_multilayer": [(JS, "ff.multilayer", "same for ds = 0; with ds > 0 Jscatter shifts the central layer")],
    "ff_js_drop_decorated_core_shell": [(JS, "ff.dropDecoratedCoreShell", "grid model with doubled drop excess (hcp cell volume)")],
    "ff_js_raft_decorated_core_shell": [(JS, "ff.raftDecoratedCoreShell", "grid model with doubled raft excess (hcp cell volume)")],
    "ff_js_inhomogeneous_sphere": [(JS, "ff.inhomogeneousSphere", "lattice of drops instead of independent positions")],
    "ff_js_inhomogeneous_cylinder": [(JS, "ff.inhomogeneousCylinder", "averaged grid configurations")],
    "ff_js_ellipsoid_filled_cylinder": [(JS, "ff.ellipsoidFilledCylinder", "different approximation (single orientation, numerical convolution)")],
    "ff_js_ideal_helix": [(JS, "ff.idealHelix", "point beads, normalised at the first q")],
    "ff_js_polygon_beads": [(JS, "ff.polygon", "Jscatter adds the first bead twice")],
})


def _add(name, *items):
    ELSEWHERE.setdefault(name, []).extend(items)


# cross-tool check of 2026-12-24 (tests/studio/test_tool_crosschecks.py, docs/studio_manual/tool_crosschecks.md):
# mixscatter, Jscatter's own functions, pyOZsolver and pyCADsas against the SASfit functions
_add("sq_hard_sphere__py_",
     (MX, "PercusYevick", "same (10⁻⁶)"),
     (JS, "sf.PercusYevick", "same; Jscatter loses digits at small q (10⁻⁴ at qσ ≈ 0.2, more below qσ ≈ 3·10⁻³)"),
     (OZ, "HardSphere, Percus-Yevick closure", "the numerical solution agrees within 5·10⁻⁴ (grid)"))
_add("sq_hard_sphere__gh_",
     (MX, "VerletWeis", ("the PY part only: PY at φ(1 − φ/16) with R(1 − φ/16)^(1/3), without the Henderson–Grundke "
                         "tail of this function (5 % apart at φ = 0.45)")))
_add("sq_one_d_hard_spheres_aligned", (JS, "sf.PercusYevick1D", "same (q along the line, θ = 0)"))
_add("sq__d_hard_disks__rosenfeld_aligned", (JS, "sf.PercusYevick2D", "same (q in the plane, θ = 0)"))
_add("sq_sticky_hard_sphere",
     (JS, "sf.adhesiveHardSphere", "the limit of zero well width δ (difference ∝ δ, 10⁻⁵ at δ = 10⁻⁴)"))
_add("sq_sticky_hard_sphere_2",
     (JS, "sf.stickyHardSphere", ("not the same: 20–50 % apart. Jscatter 1.9 uses η = φ(1 − ε)³ instead of φ/(1 − ε)³ "
                                  "and a λ that is not the root of Menon's quadratic (its formula, re-coded, "
                                  "reproduces it to 10⁻¹⁶); this function equals sasmodels' stickyhardsphere")))
_add("sq_mass_fractal__exp_cut_off_", (JS, "sf.fractal", "same (the R_g formula in its docstring lacks the square)"))
_add("ff_ornstein_zernike", (JS, "ff.ornsteinZernike, sf.criticalSystem", _SAME))
_add("sq_one_yukawa",
     (JS, "sf.RMSA with rescale='no'", "same with γ = −K exp(1/λ) and the screening length 2Rλ (10⁻⁸)"),
     (OZ, "Yukawa, MSA closure", ("the numerical MSA solution agrees within 3·10⁻⁵ (repulsive) and 5·10⁻⁴ "
                                  "(attractive); the attractive state K = 1, λ = 0.5, φ = 0.2 needs MDIIS, Picard or "
                                  "Biggs–Andrews: 'scipy Anderson' does not converge")))
_add("ff_sphere", (JS, "ff.sphere", _SAME), (CAD, "icosphere mesh", "10⁻⁶ with 5120 triangles (mesh error ∝ h²)"))
_add("ff_sphere_with_3_shells", (MX, "ParticleBuilder with ConstantProfile layers", _SAME),
     (JS, "ff.multiShellSphere", _SAME))
_add("ff_linshell",
     (MX, "ConstantProfile core and LinearProfile shell", "same (contrasts relative to the solvent)"),
     (SV, "onion", ("same shape for a small exponent (A = 10⁻⁵: 7·10⁻⁵); onion's A = 0 is a constant shell "
                    "(ρ_in), not the linear limit")))
_add("ff_hollow_sphere", (MX, "EmptyProfile core and ConstantProfile shell", _SAME))
_add("ff_spheroid_R", (JS, "ff.ellipsoid", _SAME))
_add("ff_triax_ellip_shell", (JS, "ff.triaxialEllipsoid", "same with t = 0"))
_add("ff_cylinder", (JS, "ff.cylinder", "same up to its orientation quadrature (3·10⁻⁵ with nalpha = 200)"))
_add("ff_parallelepiped_abc", (JS, "ff.cuboid", _SAME), (CAD, "box mesh", "same (10⁻¹³)"))
_add("ff_fuzzysphere", (JS, "ff.sphereFuzzySurface", _SAME))
_add("ff_fuzzy_cyl",
     (JS, "ff.fuzzyCylinder", ("damps the amplitude with exp(−σ²q²), twice the exponent of this function and of its "
                               "own sphereFuzzySurface: the same interface is σ/√2 there")))
_add("ff_superellipsoid_opo_random",
     (JS, "ff.superball", ("converges with nGrid to sasmodels' superball (7·10⁻³ at nGrid = 48); the default "
                           "nGrid = 12 is up to 320 % off at qR ≈ 15")))
_add("ff_gauss", (JS, "ff.gaussianChain", _SAME))
_add("ff_generalized_gaussian_coil", (JS, "ff.gaussianChain with ν", _SAME))
_add("ff_ringpolymerCasassa", (JS, "ff.ringPolymer", _SAME))
_add("ff_ringpolymerBMB",
     (JS, "ff.ringPolymer with ν", ("same for ν = 1/2 only: Jscatter follows Hammouda (2016), ⟨r²(s)⟩ ∝ "
                                    "s^(2ν) (1 − s^(2ν)), which is not symmetric in s ↔ 1 − s; 20 % apart at ν = 0.6")))
_add("ff_kholodenko_worm", (JS, "ff.wormlikeChain", "same with N = L and a = l_b/2 (persistence length), 3·10⁻⁴"))
_add("ff_linear_pearls",
     (JS, "ff.linearPearls", ("same with cr = 0, smooth = 0 and a fine orientation grid (relError ≈ 1500); its "
                              "default smooth = 7 averages I(q) over 7 neighbouring points")))
_add("ff_teubner_strey", (JS, "ff.teubnerStrey", _SAME))
_add("ff_debye_anderson_brumberger", (JS, "ff.DAB", "same up to the scale"))
_add("ff_beaucage_exppowlaw",
     (JS, "ff.beaucage", "same with Gs = Bs = 0, Rsub = 0 and B from Hammouda's relation to G, R_g and P"))
_add("ff_extended_guinier_law", (JS, "ff.genGuinier", "same (α = a)"))
_add("ff_generalized_guinier_porod_law", (JS, "ff.guinierPorod", "same with one Guinier regime"))
_add("sq_modifiedcaille",
     (JS, "sf.diffuseLamellarStack, kind='caille'", "same for dN = 0 (with dN > 0 Jscatter averages over a Poisson "
                                                    "distribution of N)"))
_add("sq_thermaldisorder", (JS, "sf.diffuseLamellarStack, kind='diffuse'", "same with Δ = dc·d, dN = 0"))
_add("sq_paracrystalline",
     (JS, "sf.diffuseLamellarStack, kind='para'", ("not the same: Jscatter damps the k-th neighbour with "
                                                   "exp(−k²q²Δ²/2) (correlated spacings), the paracrystal of the 2nd "
                                                   "kind has exp(−kq²Δ²/2)")))


def _owner(sheets):
    own = {n: n for n in sheets}
    for n, s in sheets.items():
        for v in s.variants:
            own.setdefault(v, n)
    return own


def apply(sheets):
    """Add the relations to ``Sheet.relations`` / ``Sheet.counterparts`` and the related functions to
    ``Sheet.see_also``."""
    own = _owner(sheets)
    for a, b, text in LINKS:
        for x, y in ((a, b), (b, a)):
            s = sheets.get(own.get(x, ""))
            if s is None:
                continue
            if (a, b, text) not in s.relations:
                s.relations.append((a, b, text))
            if own.get(y) != s.name and y not in s.see_also:
                s.see_also.append(y)
    for name, items in ELSEWHERE.items():
        s = sheets.get(own.get(name, ""))
        if s is None:
            continue
        for pkg, model, remark in items:
            entry = (name, pkg, model, remark)
            if entry not in s.counterparts:
                s.counterparts.append(entry)
    return sheets
