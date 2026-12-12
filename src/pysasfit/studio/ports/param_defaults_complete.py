"""Defaults and domains of the ports added on 2026-12-11 (the last C templates of the plugins filled in):
local_cyl_micelle, sphericalshells vesicles, icosahedra/hexahedra opo, sphere_smooth_interface+R^-a_Nagg, Boolean
intersection model, spheroid with two gamma distributions, carved triaxial ellipsoidal shell and the four t_r_y
distributions G-C{E}, LL-L{GL}, P-W{GL}, E-L{LL}."""

INF = float("inf")


def _d(default, lower=-INF, upper=INF, kind=None, doc="", **kw):
    out = {"default": default, "lower": lower, "upper": upper}
    if kind:
        out["kind"] = kind
    if doc:
        out["doc"] = doc
    out.update(kw)
    return out


def _pos(default, kind="dimensionless", doc=""):
    return _d(default, 0.0, kind=kind, doc=doc, lower_open=True)


def _nn(default, kind="dimensionless", doc=""):
    return _d(default, 0.0, kind=kind, doc=doc)


OVERRIDES = {}
RULES = {}

# ---- local_cyl_micelle
_LCM = {
    "R_core": _nn(5.0, "length", "core radius"),
    "n_agg": _pos(0.02, doc="chains per core surface"),
    "Nagg": _pos(100.0, "count", "aggregation number"),
    "V_core": _pos(300.0, "volume", "volume of a core block"),
    "V_brush": _nn(800.0, "volume", "volume of a chain"),
    "eta_core": _d(1.5), "eta_brush": _d(0.8), "eta_solv": _d(0.1),
    "xsolv_core": _d(0.0, 0.0, 1.0, "dimensionless", "solvent fraction of the core", upper_open=True),
    "Rg": _nn(3.0, "length", "radius of gyration of a chain"),
    "d": _nn(1.0, doc="chains start at R + d Rg"),
    "H": _pos(100.0, "length", "length"),
    "l": _pos(30.0, "length", "Kuhn length of the worm"),
    "L": _pos(1000.0, "length", "contour length of the worm"),
    "alpha": _d(1.0, kind="exponent", doc="exponent of the corona profile (r^-alpha) / decay parameter"),
    "t": _nn(10.0, "length", "corona thickness"),
    "sigma": _nn(2.0, "length", "width of the Gaussian tail"),
    "ro": _nn(0.3, doc="corona density at Rc+t relative to Rc"),
}
for _b in ("cyl_chains_rw_", "worm_chains_rw_", "rod_chains_rw_", "rod__r__a", "rod_gauss", "rod_exp"):
    for _s in ("", "_rc", "_nagg"):
        OVERRIDES["ff_" + _b + _s] = dict(_LCM)
for _s in ("", "_rc", "_nagg"):
    OVERRIDES["ff_rod_exp" + _s]["alpha"] = _d(1.0, kind="dimensionless", doc="decay parameter of the profile")
    OVERRIDES["ff_rod__r__a" + _s]["alpha"] = _nn(1.0, "exponent", "corona density ∝ r^-alpha")

# ---- vesicles
OVERRIDES["ff_bilayered_vesicle"] = {"R_c": _nn(50.0, "length", "core radius"), "t_h": _nn(1.0, "length", "head layer"),
                                     "t_t": _nn(3.0, "length", "inner part"), "eta_sol": _d(6.0), "eta_h": _d(2.0),
                                     "eta_t": _d(0.0)}  # fmt: skip
OVERRIDES["ff_rnd_multilamellar_vesicle"] = {
    "R_c": _nn(50.0, "length", "core radius"), "t_sh": _nn(4.0, "length", "shell thickness"),
    "t_sol": _nn(6.0, "length", "solvent layer"), "Dt_sol": _d(0.5, -1.0, 1.0, "dimensionless", "displacement / t_sol"),
    "eta_sh": _d(1.0), "eta_sol": _d(0.0), "n": _d(5.0, 1.0, 1000.0, "count", "number of shells"),
    "sigma_Rc": _nn(0.0, "length", "width of the R_c distribution"),
    "sigma_tsol": _nn(0.0, "length", "width of the t_sol distribution")}  # fmt: skip
OVERRIDES["ff_rnd_multilamellar_vesicle_2"] = {
    "t_sh": _nn(4.0, "length", "shell thickness"), "sigma_tsh": _nn(0.0, "length", "width of t_sh"),
    "R_c": _pos(50.0, "length", "median core radius"), "sigma_Rc": _nn(0.0, doc="lognormal width of R_c"),
    "n": _d(5.0, 1.0, 100.0, "count", "median number of shells"), "sigma_n": _nn(0.0, doc="lognormal width of n"),
    "t_sol": _nn(6.0, "length", "solvent layer"), "sigma_tsol": _nn(0.0, "length", "width of t_sol"),
    "Dt_sol": _d(0.5, kind="dimensionless", doc="displacement / solvent layer"), "Delta_eta": _d(1.0)}  # fmt: skip

# ---- sphere_smooth_interface+R^-a_Nagg (the other parameters as sphere+R^-a_Nagg)
OVERRIDES["ff_sphere_smooth_interface_r__a_nagg"] = {
    "N_agg": _nn(50.0, "count", "aggregation number"), "V_core": _pos(400.0, "volume", "volume of a core block"),
    "V_brush": _nn(400.0, "volume", "volume of a chain"), "eta_core": _d(6.0), "eta_brush": _d(1.0),
    "eta_solv": _d(0.0), "alpha": _nn(2.0, "exponent", "corona density ∝ r^-alpha"), "t": _nn(5.0, "length"),
    "L/Rg": _pos(40.0, "length", "contour length / Rg"), "b/nu": _nn(4.0, doc="Kuhn length / nu"),
    "xsolv_core": _d(0.0, 0.0, 1.0, "dimensionless", upper_open=True),
    "exvol": _nn(0.0, doc="0 worm, 1 worm with excluded volume, 2 generalized Gaussian coil"),
    "sigma": _nn(1.0, "length", "width of the smooth interface")}  # fmt: skip

# ---- Boolean intersection
OVERRIDES["ff_boolean_intersection_model"] = {"Scale": _nn(1.0), "phi_0": _d(0.5, 0.0, 1.0, "dimensionless",
                                              "pore fraction", lower_open=True, upper_open=True),
                                              "mu": _pos(10.0, "length", "median sphere radius"),
                                              "sigma": _nn(0.2, doc="lognormal width")}  # fmt: skip

# ---- spheroid with two gamma distributions
OVERRIDES["ff_spheroid_w_dbl_sz_distr"] = {"R_polar": _pos(20.0, "length", "mode of the polar semi axis"),
                                           "k_polar": _d(20.0, 1.0, kind="dimensionless", lower_open=True),
                                           "R_equatorial": _pos(10.0, "length", "mode of the equatorial semi axis"),
                                           "k_equatorial": _d(20.0, 1.0, kind="dimensionless", lower_open=True),
                                           "Delta_eta": _d(1.0)}  # fmt: skip

# ---- carved triaxial ellipsoidal shell
OVERRIDES["ff_carved_triax_ellip_shell"] = {"a": _pos(10.0, "length"), "b": _pos(8.0, "length"), "c": _pos(6.0, "length"),
                                            "r0": _d(0.5, 0.0, 1.0, "dimensionless", upper_open=True),
                                            "alpha": _d(1.0, 0.0, 1.5707963267948966, "dimensionless",
                                                        "half width of the belt in rad", lower_open=True),
                                            "dummy": _d(0.0), "eta_sh": _d(1.0), "eta_sol": _d(0.0)}  # fmt: skip

# ---- t_r_y distributions
_TR = {"N": _d(1.0, kind="dimensionless", doc="number density"),
       "bl": _d(0.0, kind="length", doc="lower clipping bound"), "bu": _d(100.0, kind="length", doc="upper clipping bound"),
       "dummy": _d(0.0)}  # fmt: skip
OVERRIDES["sd_g_c_e__"] = {**_TR, "theta": _pos(2.0, doc="Cauchy scale"), "alpha": _pos(2.0, doc="gamma shape"),
                           "beta": _pos(0.7, doc="gamma scale")}
OVERRIDES["sd_ll_l_gl__"] = {**_TR, "mu": _d(10.0, kind="length", doc="logistic location"),
                             "sigma": _pos(2.0, "length", "logistic scale"), "c": _pos(1.0), "w": _pos(1.0)}
OVERRIDES["sd_p_w_gl__"] = {"N": _TR["N"], "s": _pos(1.0, doc="Pareto shape"), "beta": _pos(1.0),
                            "c": _pos(2.0, doc="Weibull shape"), "gamma": _pos(10.0, "length", "Weibull scale")}
OVERRIDES["sd_e_l_ll_"] = {"N": _TR["N"], "dummy": _d(0.0), "theta": _pos(0.5, doc="Lindley theta"),
                           "alpha": _pos(1.0), "beta": _pos(1.0)}
