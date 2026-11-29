"""Defaults and domains of the batch-10 / aniso ports (merged into param_defaults.py, 2026-11-25).

Azimuthal functions: argument ψ (deg or rad). Long structures: kappa of the orientation distribution (any sign).
"""

from .params import Rule

INF = float("inf")
_POS = {"lower": 0.0}
_POS_OPEN = {"lower": 0.0, "lower_open": True}
_FREE = {"lower": -INF}

OVERRIDES = {}
RULES = {}

for _u, _d in (("deg", 0.0), ("rad", 0.0)):
    OVERRIDES[f"ff_a_bsin2_csin4__{_u}_"] = {"A": {"default": 1.0, **_FREE}, "B": {"default": 1.0, **_FREE},
                                            "C": {"default": 0.0, **_FREE}, "Delta": {"default": _d, **_FREE}}
    OVERRIDES[f"ff_maiersaupe__{_u}_"] = {"I0": {"default": 0.0, **_FREE}, "A": {"default": 1.0, **_FREE},
                                         "kappa": {"default": 2.0, **_FREE}, "delta": {"default": _d, **_FREE}}
    OVERRIDES[f"ff_affine_shrinkage_{_u}"] = {"I0": {"default": 0.0, **_FREE}, "A": {"default": 1.0, **_FREE},
                                             "lambda": {"default": 2.0, **_POS_OPEN},
                                             "delta": {"default": _d, **_FREE}}
    OVERRIDES[f"ff_elliptically_averaged_{_u}_"] = {"A": {"default": 1.0, **_POS_OPEN},
                                                   "B": {"default": 0.5, **_POS_OPEN},
                                                   "C": {"default": 0.0, **_FREE},
                                                   "N": {"default": 2.0, **_FREE},
                                                   "Delta": {"default": _d, **_FREE}}
    for _k in ("kratky", "ln"):
        for _o in ("ms", "onsager"):
            OVERRIDES[f"ff_longstructures__{_k}_{_o}_{_u}_"] = {
                "I0": {"default": 0.0, **_FREE}, "A": {"default": 1.0, **_FREE},
                "kappa": {"default": 2.0, **_FREE}, "Delta": {"default": _d, **_FREE}}
    # the generated rules "A == 0", "B == 0", "lambda == 0" are covered by the open lower bounds; N == 0 stays

for _shape in ("cylinders", "spheroid"):
    for _k in ("maier_saupe", "heavyside", "boltzmann", "gauss", "hayterpenfold", "onsager"):
        _a, _c = ("R", "L") if _shape == "cylinders" else ("R_equatorial", "R_polar")
        OVERRIDES[f"ff_azimuthal_sheared_{_shape}_{_k}"] = {
            _a: {"default": 10.0, **_POS}, "t": {"default": 2.0, **_POS}, _c: {"default": 100.0 if _shape == "cylinders" else 30.0, **_POS},
            "eta_core": {"default": 1.0, **_FREE}, "eta_shell": {"default": 2.0, **_FREE},
            "eta_solv": {"default": 0.0, **_FREE}, "Q": {"default": 0.05, **_POS},
            "sigma": {"default": 0.0, **_POS}, "kappa": {"default": 2.0 if _k != "hayterpenfold" else 5.0, **(_POS_OPEN if _k == "hayterpenfold" else _FREE)},
        }  # fmt: skip

OVERRIDES["ff_tiltsans1"] = {"tilt0": {"default": 0.0, **_FREE}, "Delta_tilt": {"default": 0.0, **_FREE},
                             "d001": {"default": 58.38, **_POS_OPEN}, "TOForAgBeh": {"default": 1.0, **_FREE}}
OVERRIDES["ff_def_rnd_oriented_gGc"] = {"Rg_p": {"default": 20.0, **_POS}, "Rg_e": {"default": 10.0, **_POS},
                                        "nu": {"default": 0.5, **_POS}, "I0": {"default": 1.0, **_POS}}
OVERRIDES["ff_dab_1d"] = {"xi": {"default": 10.0, **_POS}, "H": {"default": 0.5}, "eta": {"default": 1.0, **_FREE}}
OVERRIDES["ff_dab_2d"] = {"xi": {"default": 10.0, **_POS}, "H": {"default": 0.5}, "eta": {"default": 1.0, **_FREE}}
OVERRIDES["ff_dab_epsilon"] = {"xi": {"default": 10.0, **_POS}, "epsilon": {"default": 1.0, **_POS_OPEN},
                               "eta": {"default": 1.0, **_FREE}}
for _n in ("ff_hankel_gdab_", "ff_hankel2_gdab"):
    OVERRIDES[_n] = {"a": {"default": 10.0, **_POS_OPEN}, "H": {"default": 0.5, **_POS},
                     "eta": {"default": 1.0, **_FREE}}
OVERRIDES["ff_akaganeite_ellsh"] = {
    "R_polar": {"default": 3.0, **_POS}, "R_equatorial": {"default": 1.0, **_POS}, "t": {"default": 5.0, **_POS},
    "r": {"default": 10.0, **_POS}, "etacore_H": {"default": 3.0e10, **_FREE}, "etacore_D": {"default": 3.5e10, **_FREE},
    "etash_H": {"default": 1.0e10, **_FREE}, "etash_D": {"default": 4.0e10, **_FREE},
    "D2O": {"default": 100.0, "lower": 0.0, "upper": 100.0}, "xc_c": {"default": 1.0, **_POS},
    "xc_sh": {"default": 0.0, **_POS}, "xc_solv": {"default": 0.0, **_POS}, "xsh_solv": {"default": 0.3, **_POS},
}  # fmt: skip
RULES["ff_akaganeite_ellsh"] = [Rule(lambda p: abs(p[9]) + abs(p[10]) > 0, "xc_c + xc_sh > 0")]
