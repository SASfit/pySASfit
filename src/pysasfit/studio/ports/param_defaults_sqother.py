"""Defaults and domains of the sqother ports (batch 10, 2026-11-27); C domain checks are in param_table.py."""

from .params import INF

_POS = {"lower": 0.0, "lower_open": True}
_NN = {"lower": 0.0}

OVERRIDES = {}
_NU = {"default": 0.0, **_NN}
for _nm, _p3 in (("perfect_ordered", ("dummy", {"default": 0.0, **_NN})),
                 ("thermaldisorder", ("Delta", {"default": 2.0, **_NN})),
                 ("paracrystalline", ("Delta", {"default": 2.0, **_NN})),
                 ("modifiedcaille", ("eta", {"default": 0.1, **_NN}))):  # fmt: skip
    for _sfx in ("", "_sum", "_sd"):
        OVERRIDES["sq_" + _nm + _sfx] = {"N": {"default": 10.0}, "d": {"default": 50.0, **_NN}, _p3[0]: dict(_p3[1]),
                                         "Nu": dict(_NU)}  # fmt: skip
_PC = {"D": {"default": 50.0, **_NN}, "sigma": {"default": 5.0, **_NN}, "N": {"default": 10.0, "lower": 1.0}}
for _n in ("sq_paracrystal_1d_aligned", "sq_paracrystal_1d_random", "sq_paracrystal_orig_1d_aligned",
           "sq_paracrystal_orig_1d_random"):  # fmt: skip
    OVERRIDES[_n] = {k: dict(v) for k, v in _PC.items()}
for _n in ("sq__d_hard_disks__rosenfeld_aligned", "sq__d_hard_disks__rosenfeld_random"):
    OVERRIDES[_n] = {"R": {"default": 10.0, **_NN}, "eta": {"default": 0.3, "lower": 0.0, "lower_open": True,
                                                            "upper": 1.0, "upper_open": True}}  # fmt: skip
for _n in ("sq__d_hard_disks__guo_aligned", "sq__d_hard_disks__guo_random", "sq_one_d_hard_spheres_aligned",
           "sq_one_d_hard_spheres_random_orient"):  # fmt: skip
    OVERRIDES[_n] = {"R": {"default": 10.0, **_NN}, "eta": {"default": 0.3, "lower": 0.0, "upper": 1.0, "upper_open": True}}
_FR = {"r0": {"default": 5.0, **_POS}, "xi": {"default": 100.0, **_POS}, "D": {"default": 2.0, "lower": 1.0, "lower_open": True}}
for _n in ("sq_mass_fractal__exp__x_a__cut_off_", "sq_mass_fractal__overapsph_cut_off_", "sq_mass_fractal__gaussian_cut_off_",
           "sq_mass_fractal__exp_cut_off_"):  # fmt: skip
    OVERRIDES[_n] = {k: dict(v) for k, v in _FR.items()}
for _n in ("sq_mass_fractal__exp__x_a__cut_off_", "sq_mass_fractal__overapsph_cut_off_"):
    OVERRIDES[_n]["D"]["upper"] = 3.0
OVERRIDES["sq_mass_fractal__exp__x_a__cut_off_"]["alpha"] = {"default": 2.0, **_POS}
for _n, _pp in (("sq_p__q___thin_disc", ("R", "sigma")), ("sq_p__q___thin_spherical_shell", ("R", "sigma")),
                ("sq_p__q___rod", ("L", "sigma")), ("sq_p__q___thin_ellipsoidal_shell", ("R", "sigma_R"))):  # fmt: skip
    OVERRIDES[_n] = {_pp[0]: {"default": 50.0, **_NN}, _pp[1]: {"default": 0.0, **_NN}}
OVERRIDES["sq_p__q___thin_ellipsoidal_shell"]["epsilon"] = {"default": 0.5, **_POS}
OVERRIDES["sq_p__q___thin_hollow_cylinder"] = {"R": {"default": 20.0, **_NN}, "H": {"default": 100.0, **_NN},
                                               "sigma_R": {"default": 0.0, **_NN}, "sigma_H": {"default": 0.0, **_NN}}
_WM = {"lb": {"default": 20.0, **_POS}, "L": {"default": 1000.0, **_POS}, "exvol": {"default": 1.0, "lower": 0.0, "upper": 1.0}}
for _n, _ps in (("sq_p__q___worm_ps1_", ("lb", "L", "exvol")), ("sq_p__q___worm_ps2_", ("lb", "L")),
                ("sq_p__q___worm_ps3_", ("lb", "L", "exvol")), ("sq_p__q___kholodenko_worm", ("lb", "L")),
                ("sq_freely_joined_chain_of_rods", ("lb", "L")), ("sq_koyama_worms", ("lb", "L"))):  # fmt: skip
    OVERRIDES[_n] = {k: dict(_WM[k]) for k in _ps}
for _n, _r in (("sq_p__q___worm_ps3_RPA", "dummy"), ("sq_p__q___worm_ps3_PRISM1", "Rc"),
               ("sq_p__q___worm_ps3_PRISM2", "Lc"), ("sq_p__q___worm_ps3_PRISM3", "Rc")):  # fmt: skip
    OVERRIDES[_n] = {k: dict(v) for k, v in _WM.items()}
    OVERRIDES[_n].update({"beta": {"default": 1.0}, "CLD": {"default": 0.0, **_NN}})
    OVERRIDES[_n][_r] = {"default": 0.0} if _r == "dummy" else {"default": 50.0, **_NN}
OVERRIDES["sq_gGC"] = {"Rg": {"default": 50.0, **_POS}, "nu": {"default": 0.5, **_POS}}
OVERRIDES["sq_random_flight"] = {"D": {"default": 50.0}, "n": {"default": 10.0}}
OVERRIDES["sq_pc_random_flight"] = {"D": {"default": 50.0}, "n": {"default": 10.0}, "Delta": {"default": 5.0, **_POS}}
OVERRIDES["sq_cluster__tetrahedron_"] = {"L_2": {"default": 10.0, **_POS}, "n": {"default": 4.0}}
OVERRIDES["sq_cluster__linear_chain_"] = {"L_2": {"default": 10.0}, "n": {"default": 5.0, "lower": 1.0}}
_T = {"lower": 0.0, "lower_open": True, "upper": 1.0}
OVERRIDES["sq_solid_angle_correction"] = {"lambda": {"default": 0.6}, "T0": {"default": 0.8, **_T}}
OVERRIDES["sq_flat_panel_correction"] = {"lambda": {"default": 0.6},
                                         "T0sample": {"default": 0.8, **_T, "upper_open": True},
                                         "T0flat": {"default": 0.5, **_T, "upper_open": True},
                                         "D_sample": {"default": 1.0, **_NN}, "D_flat": {"default": 1.0, **_NN}}
OVERRIDES["sq_scaling"] = {"l": {"default": 1.0}, "alpha": {"default": 0.0}}
OVERRIDES["sq_p_ra"] = {"b": {"default": 10.0}, "f": {"default": 3.0}, "nw": {"default": 10.0}}
OVERRIDES["sq_simple_sq_power_law"] = {"A": {"default": 0.001}, "alpha": {"default": 2.0}}
_MF = {"R": {"default": 5.0, **_NN}, "z1": {"default": 3.0, **_NN}, "xi": {"default": 100.0, **_POS},
       "D": {"default": 2.0, "lower": 1.0, "lower_open": True}, "N": {"default": 100.0, **_POS}}
OVERRIDES["sq_mass_fractal_incl__nn_pertubation"] = {k: dict(v) for k, v in _MF.items()}
for _n in ("sq_rlca_incl_nn_pertubation", "sq_dlca_incl_nn_pertubation"):
    OVERRIDES[_n] = {"R": {"default": 5.0, **_NN}, "N": {"default": 100.0, "lower": 1.0}}
OVERRIDES["sq_oneyukawa_on_fractal_incl_nn"] = {
    "Rcluster": {"default": 50.0, **_NN}, "K": {"default": -1.0}, "lambda": {"default": 0.5, **_POS},  # as sq_one_yukawa
    "phi": {"default": 0.1, **_NN}, "molarity": {"default": 0.0}, **{k: dict(v) for k, v in _MF.items()}}

RULES = {}
assert INF > 0
