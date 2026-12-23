"""Sketches for sheets that had none (2026-12-23): figures of the SASfit manual and generated drawings.

:func:`apply` is called by :func:`plugin_sheets.content.all_sheets` after all content modules are loaded; it fills
``Sheet.sketch`` (only where a sheet has no sketch of its own) and appends ``Sheet.images``. One place for all of
them, so the content modules stay as they are.

``IMAGES``: figures copied from the SASfit manual (SASfitGit/doc/images, doc/manual; PDF converted to PNG) into
``tools/plugin_sheets/images/``, ``[(relative path, caption, width)]``.

``SKETCHES``: generated drawings ``callable(fig, p)`` (:mod:`..sketches`), for the default parameters of the sheet.
"""

from __future__ import annotations

from functools import partial

from .. import sketches as sk

# ------------------------------------------------------------------------------------------------ manual figures
_THIN_DISC = ("anisotropic/ThinDisc.png", "Thin disc.", "380px")
_THIN_ROD = ("anisotropic/ThinRod.png", "Thin rod.", "380px")
_SPHERE_THIN = ("anisotropic/Sphere_thin.png", "Thin spherical shell (cut open).", "300px")
_ELL_HOLLOW = ("anisotropic/Ellipsoid_hollow.png", "Thin spheroidal shell (cut open).", "380px")
_CYL_HOLLOW = ("anisotropic/ThinHollowCylinder.png", "Thin closed cylindrical shell of radius R and height H.",
               "300px")
_ELLCYL_XS = ("cylindrical_obj/ellCylShell_shape.png",
              "Cross section: elliptical core with semi-axes R and εR (contrast η_c), shell of thickness t (η_sh).",
              "360px")
_CYLSHELL = ("cylindrical_obj/CylShell.png",
             ("Left: shell on the mantle only (cylshell1, ellcylshell1); right: shell also on the end caps "
             "(cylshell2, ellcylshell2)."), "380px")
_CYLSHELL2D = ("cylindrical_obj/cylshell2D.png",
               ("Core-shell cylinder in section: core radius R, shell thickness t, length L; left the shell on the "
               "mantle only, right also on the end caps."), "420px")
_WORM_XS = ("anisotropic/SketchdiffXSWorm.png",
            ("Locally cylindrical objects: the cross-section factor P_cs(q) combined with the form factor of a rod "
            "or a worm-like chain (here with an elliptical core-shell cross section)."), "420px")
_SPHEROIDS = [("Ellipsoid/OblateSpheroid.png", "Oblate spheroid (polar radius smaller than the equatorial one).",
               "260px"),
              ("Ellipsoid/ProlateSpheroid.png", "Prolate spheroid (polar radius larger than the equatorial one).",
               "200px")]
_ELL_SHELL = ("Ellipsoid/ellipsoidalShell.png",
              ("Core-shell spheroid in section: core semi-axes R_p (polar) and R_e (equatorial), shell thickness t; "
              "rotation about the polar axis."), "360px")
_TRIAX = [("Ellipsoid/A4ellipd.png", "Triaxial ellipsoid with semi-axes a, b, c.", "320px"),
          ("Ellipsoid/triaxEll.png", "Core-shell triaxial ellipsoid: core (red) and shell (blue).", "360px")]
_SHEAR = [("manual/shear_cuette_SANS_geometry.png",
           ("Couette shear cell: flow direction x (ψ = 0), shear gradient y along the beam, cylinder axis at the "
           "angles θ, φ."), "420px"),
          ("manual/sheared_cylinders_n_phi0.png", ("Rods aligned in the flow of a Couette cell and the anisotropic "
           "pattern on the detector."), "560px")]
_ALIGNED = ("cylindrical_obj/partly_aligned_cylinders.png",
            "Orientation of the cylinder axis n (polar angle θ, azimuth φ) and of q on the detector (ψ).", "440px")
_FERRO = ("ferrofluid/ferrfluidparticle.png",
          ("Ferrofluid particle: magnetic core (radius R_core) and shell (t_shell) with grafted chains; arrows: "
          "magnetic moments."), "320px")
_MLV = ("spheres/multilamellar_vesicle.png",
        "Multilamellar vesicle: core radius R_c, n shells of thickness t_sh separated by solvent layers t_sol.",
        "360px")
_GUINIER = ("manual/generalizedGuinier.png",
            "Guinier laws of a compact object, a rod (R = √2 R_c) and a sheet (t = √12 R_t).", "520px")

IMAGES = {
    # cylinders
    "ff_disc": [("manual/thin_disc.png", ("Disc of radius R; ff_disc is the limit of zero thickness t (the "
                 "thickness enters only through the contrast per area η)."), "300px")],
    "ff_rod": [("manual/thin_rod.png", "Rod of length L; ff_rod is the limit R → 0.", "300px")],
    "ff_longcylinder": [("cylindrical_obj/long_cylinder.png", "Long cylinder (L ≫ R).", "300px"),
                        ("cylindrical_obj/flat_cylinder.png", "Flat cylinder (L ≪ R).", "300px")],
    "ff_ellcylshell1": [_ELLCYL_XS, _CYLSHELL],
    "ff_longcylshell": [_CYLSHELL2D],
    "ff_alignedcylshell": [_CYLSHELL2D, _ALIGNED],
    "ff_torus": [("manual/torus.png", "Torus.", "300px"),
                 ("manual/torus_sh_xsect.png", ("Cross section: core with semi-axes a and νa, shell Δa, distance R "
                  "of the tube centre from the axis."), "380px")],
    "ff_capped_cylinder": [("cylindrical_obj/capped_cylinder.png",
                            ("Cylinder of radius r and length L with spherical caps of radius R = √(h² + r²) whose "
                            "centres lie at h beyond the ends: h > 0 (left), h < 0 (lens-shaped caps, middle), "
                            "L = 0 (right)."), "440px")],
    "ff_paracryst_hex_cyl_perp": [("cylindrical_obj/HEXcyl.png", ("Cylinders (here core-shell) packed in a "
                                   "hexagonal lattice; the function gives the scattering for q perpendicular to "
                                   "the axes."), "320px")],
    "ff_parallelepiped_abc": [("anisotropic/rectangularparallelepiped.png",
                               "Rectangular parallelepiped with the edges A, B and C.", "340px")],
    "ff_ribbon_mono": [("anisotropic/ribbon.png", "Ribbon with C ≫ B ≫ A.", "440px"),
                       ("anisotropic/ribbonXS.png", ("Cross sections of thickness A and width B: rounded edges "
                        "(left) and rectangular (right)."), "440px")],
    "ff_round_helix": [("cylindrical_obj/roundhelices1.png", ("Cross section: two round strands (radii R₁, R₂, "
                        "contrasts η₁, η₂) at the distances δ₁, δ₂ from the helix axis, at the angle α."),
                        "300px"),
                       ("cylindrical_obj/round_helices3D.png", "Double helix of pitch P and height H.", "240px")],
    "ff_superhelices_straight": [("cylindrical_obj/straightSuperhelix.png",
                                  "Thin helical line of radius R₁ and pitch P = 2πa.", "300px")],
    "ff_rodlike_micelle_plusprism": [_ELLCYL_XS],
    # ellipsoids
    "ff_spheroid_R": _SPHEROIDS,
    "ff_spheroid_w__sz_distr": _SPHEROIDS,
    "ff_ellipsoidal_shell_0": [_ELL_SHELL],
    "ff_akaganeite_ellsh": [_ELL_SHELL],
    "ff_triax_ellip_shell": _TRIAX,
    "ff_triax_ellip_shell_syl": _TRIAX,
    "ff_carved_triax_ellip_shell": [("Ellipsoid/carved_triaxial_ellipsoid_1.png",
                                     "Carved core-shell triaxial ellipsoids (two examples).", "420px")],
    # spheres, vesicles
    "ff_spherical_shell_iii": [("manual/shell1_3.png", "Spherical shells i, ii and iii.", "520px")],
    "ff_multilamellar_vesicle": [_MLV],
    "ff_mlv_frielinghaus": [_MLV],
    "ff_rnd_multilamellar_vesicle": [("spheres/random_multilamellar_vesicle.png",
                                      "Multilamellar vesicle with randomly displaced shells.", "360px")],
    "ff_bilayered_vesicle": [("spheres/BiLayeredVesicle.png", ("Bilayered vesicle: core radius R_c, head layers "
                              "t_h and tail layer t_t with the scattering length density profile."), "360px")],
    "ff_vesicle_peg_piecew_const": [("vesicles/vesiclePEGpiecewconst.png", ("PEGylated vesicle: bilayer (heads, "
                                     "tails) with grafted PEG chains and the piecewise constant profile."), "360px"),
                                    ("vesicles/pegylated_liposome.png", ("PEG chains on the outer leaflet only "
                                     "(I) or on both (II)."), "420px")],
    "ff_linshell": [("spheres/linshell.png", ("Core with a shell in which the scattering length density changes "
                     "linearly, and the profile."), "340px")],
    "ff_linsh_cyl": [("anisotropic/LinShellCylSketchProfile.png", "Cross section with a linear shell profile.",
                      "340px")],
    "ff_CoPolymerMicelleSphericalProfile": [("manual/R_ma.png", ("Volume fraction profile: compact core "
                                             "(R_core) and a corona decaying as r^(−α) up to R_core + t."),
                                             "340px")],
    "ff_doubleshellchain": [("cluster/l_doubleshell.png", ("Two double-shell spheres (core R_c, shells ΔR₁, ΔR₂) "
                             "with the gap L; the chain or tetrahedral cluster consists of n of them."), "440px")],
    "ff_ff_chain_rw_psi": [_FERRO],
    "ff_ff_chain_saw_psi": [_FERRO],
    "ff_ff_chain_parabolic_psi": [_FERRO],
    # local planar and cylindrical cross sections, thin objects
    "ff_pcs_homogeneousplate": [("anisotropic/Pcs_homogeneousXS_txt.png", "Homogeneous layer of thickness t.",
                                 "380px"),
                                ("anisotropic/planar2thin_txt.png", "Two infinitely thin layers at the distance t.",
                                 "380px")],
    "ff_pcs_plate_chains_rw_": [("anisotropic/Plate_Chains_RW.png", ("Layer with Gaussian chains grafted to both "
                                 "faces."), "420px")],
    "ff_pcs_homogeneouscyl": [_WORM_XS],
    "ff_pcs_ellcylsh": [_ELLCYL_XS, _WORM_XS],
    "ff_disc_sd_homoxs": [("anisotropic/localplanar.png", ("Locally planar objects: disc and closed cylindrical "
                           "shell."), "420px")],
    "ff_cylsh_sd_homoxs": [("anisotropic/localplanar.png", ("Locally planar objects: disc and closed cylindrical "
                            "shell."), "420px"), _CYL_HOLLOW],
    "ff_ellsh_sd_homoxs": [_ELL_HOLLOW],
    "sq_p__q___rod": [_THIN_ROD],
    "sq_p__q___thin_disc": [_THIN_DISC],
    "sq_p__q___thin_spherical_shell": [_SPHERE_THIN],
    "sq_p__q___thin_ellipsoidal_shell": [_ELL_HOLLOW],
    "sq_p__q___thin_hollow_cylinder": [_CYL_HOLLOW],
    # oriented primitive objects
    "ff_ellipsoid_opo": [("manual/ELLIPSE.png", ("Ellipsoid with the semi-axes a, b, c along the unit vectors e_a, "
                          "e_b, e_c."), "340px")],
    "ff_parallelepiped_opo": [("manual/PAREPIP.png", ("Parallelepiped with the half edges a, b, c along e_a, e_b, "
                               "e_c."), "340px")],
    "ff_hexahedra__opo_": [("manual/PAREPIP.png", ("Parallelepiped (cube for μ = ν = 1) with its edges along e_a, "
                            "e_b, e_c."), "340px")],
    "ff_octahedra__opo_": [("oriented_primitive_opbjects/octahedron.png", "Octahedron.", "300px")],
    "ff_rhombic_dodecahedra__opo_": [("oriented_primitive_opbjects/Rhombic_dodecahedron_4color.png",
                                      "Rhombic dodecahedron.", "260px")],
    "ff_cone_opo": [("oriented_primitive_opbjects/cone.png", ("Truncated cone: height H, base radius R, tilt angle "
                     "α of the mantle."), "520px")],
    "ff_cone6_opo": [("oriented_primitive_opbjects/cone6.png", "Hexagonal frustum: height H, base 2R, tilt α.",
                      "520px")],
    "ff_pyramid4_opo": [("oriented_primitive_opbjects/pyramid4.png", "Square frustum: height H, base 2R, tilt α.",
                         "520px")],
    "ff_tetrahedra__opo_": [("oriented_primitive_opbjects/tetrahedron.png", ("Triangular frustum: height H, base "
                             "2R, tilt α."), "520px")],
    "ff_superegg_opo": [("supershapes/SuperEgg1.png", "Superegg, ε = 1 (ellipsoid).", "240px"),
                        ("supershapes/SuperEggPietHein.png", "Piet Hein's superegg.", "240px")],
    "ff_superellipsoid_opo": [("supershapes/superquadric111_01_01.png", ("Superellipsoid with small exponents "
                               "(cube-like)."), "240px"),
                              ("supershapes/superquadric321_1_4.png", ("Superellipsoid with a : b : c = 3 : 2 : 1 and "
                               "a large second exponent."), "300px")],
    "ff_superquadrics_opo": [("supershapes/superquadric111_01_01.png", ("Superquadric with small exponents "
                              "(cube-like)."), "240px"),
                             ("supershapes/superquadric321_1_4.png", ("Superquadric with a : b : c = 3 : 2 : 1 and a "
                              "large second exponent."), "300px")],
    "ff_supershape_opo": [("supershapes/SuperShape3D3_0_1_6_6_1_1__4_0_2_2_2_1_1.png", "Supershape, m₁ = 3.",
                           "300px"),
                          ("supershapes/SuperShape3D7p3_0_5_5_5_5_1__4_0_5_5_5_6_2.png", "Supershape, m₁ = 7.3.",
                           "300px")],
    "ff_rationalsupershape_opo": [("supershapes/SuperShape3D3_0_1_6_6_1_1__4_0_2_2_2_1_1.png",
                                   "A supershape (power form) for comparison.", "300px")],
    "ff_supertoroid_helix_opo": [("supershapes/twisted_helix_super_shapes_1a.png", "Twisted supertoroid helix.",
                                  "300px"),
                                 ("supershapes/toroid_super_shapes_3a.png", "Supertoroid.", "260px")],
    # sheared and oriented ensembles
    "ff_sheared_cylinders__maier_saupe_": _SHEAR,
    "ff_sheared_spheroids__maier_saupe_": _SHEAR,
    "ff_azimuthal_sheared_cylinders_maier_saupe": _SHEAR,
    "ff_longstructures__kratky_ms_deg_": [_ALIGNED],
    "ff_maiersaupe__deg_": [_ALIGNED],
    # non-particulate
    "ff_boolean_union_model": [("nonparticular/boolean_union_3D.png", ("Boolean model: overlapping spheres at "
                                "increasing volume fraction."), "520px")],
    "ff_spinodal": [("manual/spinodal2.png", "Spinodal decomposition and nucleation of a homogeneous mixture.",
                     "480px")],
    "ff_beaucage_exppowlaw": [("cluster/fractaldimension.png", ("Power laws of smooth and rough surfaces and of mass "
                               "fractals: the exponents P and P_s of the structural levels."), "440px")],
    "ff_langevin": [_FERRO],
    "ff_tisane": [_FERRO],
    "ff_extended_guinier_law": [_GUINIER],
    "ff_generalized_guinier_porod_law": [_GUINIER],
}


# ------------------------------------------------------------------------------------------ generated drawings
def _intensity(name):
    def f(q, p):
        from pysasfit.studio import ports

        return ports.get(name).intensity(q, p)

    return f


def _grf(name, *, length, label, clip=True, phi=None, layered=False, dim3=True, box=10.0, note=""):
    def draw(fig, p):
        I = _intensity(name)
        return sk.random_structure(fig, p, intensity=lambda q: I(q, p), length=length(p), length_label=label,
                                   clip=clip, phi=phi(p) if phi else 0.5, layered=layered, dim3=dim3, box=box,
                                   note=note)  # fmt: skip

    return draw


def _profile_cut(kind):
    """Drawing from the sheet's own SLD profile (set in :func:`apply`, which knows the sheet)."""
    return ("profile", kind)


def _sphere(fig, p):
    return sk.sphere(fig, p)


def _ensemble(fig, p):
    lo, hi = float(p[1]), float(p[2])
    lo = lo if lo > 0 else 0.15 * hi
    return sk.ensemble(fig, [lo + (hi - lo) * f for f in (0.1, 0.25, 0.4, 0.55, 0.75, 1.0)], label="R",
                       note="radii distributed between b_l and b_u")  # fmt: skip


SKETCHES = {
    "ff_two_attached_spheres": lambda fig, p: sk.two_spheres(fig, p, r1=p[0], r2=p[2]),
    "ff_sphere_with_3_shells": lambda fig, p: sk.multi_shell(
        fig, p, radii=[p[0], p[0] + p[1], p[0] + p[1] + p[2], p[0] + p[1] + p[2] + p[3]],
        labels=["R_core", "t_sh1", "t_sh2", "t_sh3"], texts=[r"$\eta_{core}$", r"$\eta_{sh1}$", r"$\eta_{sh2}$",
                                                            r"$\eta_{sh3}$"]),
    "ff_stackdiscs": lambda fig, p: sk.disc_stack(fig, p, R=p[0], t=p[1], h=p[2], n=p[3], D=p[7]),
    "ff_massfractexp": lambda fig, p: sk.aggregate(fig, p, r0=lambda p: p[0] / 7.0, xi=lambda p: p[0],
                                                   df=lambda p: p[1], labels=("r₀", "R_g"),
                                                   note=f"D = {p[1]:g}; the monomer size r₀ is only for the picture"),
    "ff_pearl_necklace": lambda fig, p: sk.pearls(fig, p, R=p[0], sep=p[3], n=p[6], string=True, labels=("R", "l")),
    "ff_linear_pearls": lambda fig, p: sk.pearls(fig, p, R=p[0], sep=p[1], n=p[2], labels=("R", "edge_sep"),
                                                 note=f"{int(p[2])} pearls, edge separation {p[1]:g}"),
    "sq_cluster__linear_chain_": lambda fig, p: sk.pearls(fig, p, R=0.45 * p[0], sep=1.1 * p[0], n=p[1],
                                                          labels=("", ""), centre_label="L = 2·(L/2)",
                                                          note="equidistant chain (or tetrahedral cluster)"),
    "ff_miesphere": _sphere,
    "ff_gz_sphere": _sphere,
    "ff_msas_spheres": _sphere,
    "ff_kratkysphere": _sphere,
    "ff_metalog_sphere": _ensemble,
    "ff_fgld_sphere": _ensemble,
    "ff_magnetic_shell_psi": lambda fig, p: sk.magnetic_core_shell(fig, p, R=p[0], dR=p[1], aligned=True),
    "ff_superparamagnetic_ff_psi": lambda fig, p: sk.magnetic_core_shell(fig, p, R=p[0], dR=p[1], aligned=False),
    "ff_RYPolydisperseYukawa": partial(sk.hs_liquid, r_index=0, phi_index=2),
    "ff_RobertusSHS_CoreShell": lambda fig, p: sk.halo_liquid(
        fig, p, core=lambda p: p[0], phi=lambda p: p[2], halos=lambda p: [(1.06 * p[0], "sticky")],
        labels=lambda p: [(p[0], "R")], note=f"sticky hard spheres, φ = {p[2]:g}"),
    "sq_RFA1": lambda fig, p: sk.halo_liquid(
        fig, p, core=lambda p: p[0], phi=lambda p: p[3],
        halos=lambda p: [(p[1] * p[0], "shoulder" if p[2] > 0 else "well")],
        labels=lambda p: [(p[0], "R"), (p[1] * p[0], "λR")], note=f"η = {p[3]:g}, ε/kT = {p[2]:g}"),
    "sq_baba_ahmed_1": partial(sk.hs_liquid, r_index=0, phi_index=3),
    "sq__d_hard_disks__rosenfeld_random": partial(sk.hs_liquid, r_index=0, phi_index=1),
    "sq__d_hard_disks__guo_random": partial(sk.hs_liquid, r_index=0, phi_index=1),
    "sq_one_d_hard_spheres_random_orient": lambda fig, p: sk.beads_1d(fig, p, R=p[0], eta=p[1]),
    "sq_paracrystal_1d_random": lambda fig, p: sk.beads_1d(fig, p, D=p[0], sigma=p[1], n=p[2]),
    "sq_s_pp_pickering": lambda fig, p: sk.pickering(fig, p, Ro=p[0], Rp=p[1], n=p[3]),
    "sq_p__q___worm_ps3_": partial(sk.worm_chain, lb_index=0, l_index=1),
    "sq_p__q___worm_ps3_PRISM1": partial(sk.worm_chain, lb_index=0, l_index=1),
    "sq_gGC": lambda fig, p: sk.polymer_coil(fig, p, swollen=p[1] > 0.55, note=f"ν = {p[1]:g}"),
    "sq_p_ra": lambda fig, p: sk.polymer_hyperbranched(fig, p, f=max(3, min(round(p[1]), 6))),
    "ff_icosahedra__opo_": None,  # set below (needs the vertices of the port)
    "ff_juelichcoreshell": lambda fig, p: sk.micelle_brush(fig, p, r=1.0, rg=0.35, d=0.0,
                                                           note="core and corona of chains (schematic)"),
    "ff_blob__beaucage_": lambda fig, p: sk.polymer_star(fig, p, f=8, note="star-like blob (schematic)"),
    # non-particulate structures: realisations with the model spectrum
    "ff_teubner_strey": _grf("ff_teubner_strey", length=lambda p: p[2], label="d"),
    "ff_g_dab": _grf("ff_g_dab", length=lambda p: p[0], label="ξ"),
    "ff_dab_epsilon": _grf("ff_dab_epsilon", length=lambda p: p[0], label="ξ"),
    "ff_dab_2d": _grf("ff_dab_2d", length=lambda p: p[0], label="ξ", dim3=False,
                      note="2D structure (cross section of a rod)"),
    "ff_dab_1d": _grf("ff_dab_1d", length=lambda p: p[0], label="ξ", layered=True,
                      note="1D structure (layers across a sheet)"),
    "ff_ornstein_zernike": _grf("ff_ornstein_zernike", length=lambda p: p[1], label="ξ", clip=False),
    "ff_broad_peak": _grf("ff_broad_peak", length=lambda p: p[1] if p[1] > 0 else 6.283 / p[2], label="ξ",
                          clip=False),
    "ff_clipped_random_waves_1": _grf("ff_clipped_random_waves_1", length=lambda p: p[2], label="d",
                                      phi=lambda p: p[1]),
    # radial profiles: cut coloured by η(r)
    "ff_boucher_cyl": _profile_cut("cylinder"),
    "ff_boucher2_cyl": _profile_cut("cylinder"),
    "ff_fuzzy_cyl": _profile_cut("cylinder"),
    "ff_linsh_cyl": _profile_cut("cylinder"),
    "ff_rc_exp_sh_cyl": _profile_cut("cylinder"),
    "ff_bottlebrush_emp": _profile_cut("cylinder"),
    "ff_bottlebrush_sim": _profile_cut("cylinder"),
    "ff_boucher_planar": _profile_cut("planar"),
    "ff_fuzzysphere": _profile_cut("sphere"),
    "ff_linshell": _profile_cut("sphere"),
    "ff_expshell": _profile_cut("sphere"),
    "ff_coreshellmicrogel": _profile_cut("sphere"),
    "ff_boucher_sphere": _profile_cut("sphere"),
    "ff_gen__exp__sphere": _profile_cut("sphere"),
    "ff_guwelop_sphere": _profile_cut("sphere"),
    "ff_metalog_clipped_profile_sphere": _profile_cut("sphere"),
    "ff_fgld_profile_sphere": _profile_cut("sphere"),
}


def _icosahedron(fig, p):
    from pysasfit.studio.ports.opo import _ICO_F, _ICO_V

    return sk.polyhedron3d(fig, p, V=_ICO_V, F=_ICO_F - 1 if _ICO_F.min() == 1 else _ICO_F)


SKETCHES["ff_icosahedra__opo_"] = _icosahedron


def apply(sheets):
    """Fill the missing sketches and append the manual figures (dict name -> Sheet, changed in place)."""
    for name, s in sheets.items():
        if name in IMAGES:
            have = {e[0] for e in s.images}
            s.images = list(s.images) + [e for e in IMAGES[name] if e[0] not in have]
        d = SKETCHES.get(name)
        if d is None or s.sketch is not None:
            continue
        if isinstance(d, tuple) and d[0] == "profile":
            if s.profile is None:
                continue
            s.sketch = partial(sk.profile_cross_section, profile=s.profile, kind=d[1])
        else:
            s.sketch = d
    return sheets
