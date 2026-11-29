"""Defaults and domains of the batch-10 micelles ports (ports/micelles_b10.py), 2026-11-27.

Lengths >= 0 (> 0 where the function divides by them), scattering length densities unrestricted. Defaults are
typical values for which every function is valid (checked by tests/studio/test_batch10_micelles_ports.py).
"""

# ruff: noqa
from .params import Rule

INF = float("inf")
_POS = {"lower": 0.0, "lower_open": True}
_NN = {"lower": 0.0, "lower_open": False}
_SLD = {"lower": -INF, "lower_open": False, "upper": INF}
_FR = {"lower": 0.0, "upper": 1.0, "lower_open": False, "upper_open": False}

_RING = {"Rg,1r": {"default": 10.0, **_NN}, "m": {"default": 3.0, "lower": 1.0, "lower_open": False},
         "I0": {"default": 1.0, **_NN}}
_BBE = {"eta": {"default": 1.0, **_SLD}, "Rc": {"default": 10.0, **_POS}, "k": {"default": 1.0, **_POS},
        "Rs": {"default": 40.0, **_POS}, "sigma_s": {"default": 5.0, **_POS}}
_BBS = {"sigma_eta": {"default": 1.0, **_NN}, "r1": {"default": 10.0, **_POS}, "x1": {"default": 2.0, **_NN},
        "r2": {"default": 40.0, **_POS}, "x2": {"default": 2.0, **_POS}}
_VP = {"R": {"default": 500.0, **_NN}, "sigma_R": {"default": 0.1, **_NN}, "T": {"default": 40.0, **_NN},
       "sigma_T": {"default": 0.0, **_NN}, "Rg": {"default": 15.0, **_NN}, "f_PEG_i": {"default": 0.05, **_FR},
       "f_PEG_o": {"default": 0.05, **_FR}, "V_PEG": {"default": 3000.0, **_NN}, "eta_PEG": {"default": 6e10, **_SLD},
       "V_head": {"default": 320.0, **_NN}, "eta_head": {"default": 1.5e11, **_SLD},
       "V_tail": {"default": 900.0, **_POS}, "eta_tail": {"default": -3e9, **_SLD},
       "eta_sol": {"default": 6.3e10, **_SLD}}
_JC = {"C": {"default": 1.0}, "Mcore": {"default": 10000.0, **_NN}, "Mbrush": {"default": 10000.0, **_NN},
       "rho_core": {"default": 1.05, **_POS}, "rho_brush": {"default": 1.1, **_POS},
       "b_core": {"default": 1e10, **_SLD}, "b_brush": {"default": 0.6e10, **_SLD}, "Nagg": {"default": 50.0, **_NN},
       "d1_plus": {"default": 2.0, **_NN}, "part23": {"default": 1.0, **_NN}, "d2_plus": {"default": 5.0, **_NN},
       "d3_plus": {"default": 10.0, **_NN}, "sigma1": {"default": 2.0, **_NN}, "sigma2": {"default": 2.0, **_NN},
       "sigma3": {"default": 5.0, **_NN}, "partstar": {"default": 10.0, **_NN},
       "gamma": {"default": 1.333, "lower": 0.0, "lower_open": False}, "lparabol": {"default": 0.0, **_NN},
       "f_brush": {"default": 0.0}, "f_core": {"default": 0.0}, "rhosolv": {"default": 6.3e10, **_SLD}}

OVERRIDES = {
    "ff_ringpolymerCasassa": {"Rg": {"default": 10.0, **_NN}, "I0": {"default": 1.0, **_NN}},
    "ff_mmemberedtwistedring": dict(_RING),
    "ff_daisylikering": dict(_RING),
    "ff_polymer_confined": {"R0": {"default": 10.0, **_NN}, "D": {"default": 2.5, **_NN}, "I0": {"default": 1.0, **_NN}},
    "ff_dolgushev_krutyeva_polymer": {"R0": {"default": 1.0}, "d": {"default": 40.0, **_POS},
                                      "l": {"default": 4.0, **_NN}, "Nl": {"default": 100.0, **_POS},
                                      "I0": {"default": 1.0, "lower": -INF}},
    "ff_bottlebrush_emp": dict(_BBE),
    "ff_bottlebrush_profile_emp": dict(_BBE),
    "ff_bottlebrush_sim": dict(_BBS),
    "ff_bottlebrush_profile_sim": dict(_BBS),
    "ff_boucher_planar": {"t": {"default": 20.0, **_NN}, "sigma_t": {"default": 0.0, **_NN},
                          "alpha": {"default": 2.5, **_POS}, "Deta": {"default": 1.0, **_SLD}},
    "ff_profile_boucher_planar": {"T": {"default": 20.0, **_NN}, "alpha": {"default": 2.5, **_POS},
                                  "Deta": {"default": 1.0, **_SLD}},
    "ff_sphere_2nd_r__a_rc": {"R_core": {"default": 5.0, **_NN}, "V_tot": {"default": 800.0, **_POS},
                              "V_brush": {"default": 400.0, **_SLD}, "eta_core": {"default": 6.0, **_SLD},
                              "eta_brush": {"default": 1.0, **_SLD}, "eta_solv": {"default": 0.0, **_SLD},
                              "alpha": {"default": 2.0, **_NN}, "t": {"default": 5.0, **_NN},
                              "L/Rg": {"default": 40.0, **_POS}, "b/nu": {"default": 4.0, **_NN},
                              "xsolv_core": {"default": 0.0, "lower": 0.0, "upper": 1.0, "upper_open": True},
                              "exvol": {"default": 0.0, **_NN}},
    "ff_broken_worms_star": {"I0": {"default": 1.0, **_NN}, "L": {"default": 100.0, **_POS},
                             "lb": {"default": 20.0, **_POS}, "f": {"default": 6.0, "lower": 1.0, "lower_open": False}},
    "ff_juelichcoreshell": dict(_JC),
    "ff_rodlike_micelle_plusprism": {"R": {"default": 20.0, **_NN}, "epsilon": {"default": 1.0, **_POS},
                                     "L": {"default": 200.0, **_NN}, "t": {"default": 10.0, **_NN},
                                     "eta_core": {"default": 0.0, **_SLD}, "eta_sh": {"default": 1.5, **_SLD},
                                     "eta_sol": {"default": 6.0, **_SLD}, "phi": {"default": 0.01, **_NN},
                                     "d_eff/B3": {"default": 2.0}, "how": {"default": 13.0}},
    "ff_vesicle_peg_piecew_const": dict(_VP),
    "ff_vesicle_peg_piecew_const_thin_approx": dict(_VP),
    "ff_vesicle_peg_gaussian_thin_approx": dict(_VP),
}

RULES = {
    "ff_sphere_2nd_r__a_rc": [Rule(lambda p: p[1] - abs(p[2]) > 0, "V_tot > |V_brush| required")],
    "ff_rodlike_micelle_plusprism": [Rule(lambda p: int(abs(p[9]) % 10 + 0.5) in (1, 2, 3, 4, 5),
                                          "how modulo 10 must be 1..5")],
}
