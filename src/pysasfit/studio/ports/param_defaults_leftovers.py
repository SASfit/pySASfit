"""Defaults and domains of the batch-10 leftover ports (2026-11-28)."""

# ruff: noqa
from .params import INF

RULES = {}

_RS = {"R": {"default": 30.0, "lower": 0.0, "lower_open": True}, "sigma_rel": {"default": 0.1, "lower": 0.0},
       "phi": {"default": 0.2, "lower": 0.0, "lower_open": True, "upper": 1.0, "upper_open": True},
       "tau": {"default": 1.0, "lower": 0.0, "lower_open": True},
       "nclass": {"default": 15.0, "lower": 3.0, "upper": 300.0, "kind": "count"}}
OVERRIDES = {
    "ff_RobertusSHS_CoreShell": {**_RS, "dist": {"default": 2.0, "lower": 1.0, "upper": 5.0, "kind": "count"},
                                 "t_shell": {"default": 3.0, "lower": 0.0}, "rho_core": {"default": 3e-6},
                                 "rho_shell": {"default": 1e-6}, "rho_solv": {"default": 0.0},
                                 "Rmean2": {"default": 60.0, "lower": 0.0, "lower_open": True},
                                 "sigma_rel2": {"default": 0.1, "lower": 0.0},
                                 "w1": {"default": 0.5, "lower": 0.0, "upper": 1.0}},
    "ff_RobertusSHS_Fuzzy": {**_RS, "dist": {"default": 2.0, "lower": 1.0, "upper": 5.0, "kind": "count"},
                             "sigma_fuzzy": {"default": 2.0, "lower": 0.0}, "rho_particle": {"default": 3e-6},
                             "rho_solv": {"default": 0.0},
                             "Rmean2": {"default": 60.0, "lower": 0.0, "lower_open": True},
                             "sigma_rel2": {"default": 0.1, "lower": 0.0},
                             "w1": {"default": 0.5, "lower": 0.0, "upper": 1.0}},
    "ff_RobertusSHS_GenericDemo": {**_RS, "drho": {"default": 1e-6}},
    "ff_RYPolydisperseYukawa": {"sigma": {"default": 100.0, "lower": 0.0, "lower_open": True},
                                "s_rel": {"default": 0.1, "lower": 0.0, "upper": 1.0, "upper_open": True},
                                "phi": {"default": 0.05, "lower": 0.0, "lower_open": True, "upper": 1.0, "upper_open": True},
                                "Z": {"default": 30.0}, "L_B": {"default": 0.71, "lower": 0.0, "lower_open": True},
                                "alpha": {"default": 1.0, "lower": 0.0, "lower_open": True},
                                "nclass": {"default": 3.0, "lower": 1.0, "upper": 12.0, "kind": "count"},
                                "chargeExp": {"default": 1.0}},
    "ff_vesicle_peg_laplace": {"R": {"default": 300.0, "lower": 0.0}, "sigma_R": {"default": 0.0, "lower": 0.0},
                               "T": {"default": 4.0, "lower": 0.0}, "sigma_T": {"default": 0.0, "lower": 0.0},
                               "sigma_i": {"default": 0.3, "lower": 0.0, "lower_open": True},
                               "sigma_o": {"default": 0.4, "lower": 0.0, "lower_open": True},
                               "Rg": {"default": 2.0, "lower": 0.0}, "f_PEG_i": {"default": 0.05, "lower": 0.0, "upper": 1.0},
                               "f_PEG_o": {"default": 0.05, "lower": 0.0, "upper": 1.0},
                               "V_PEG": {"default": 3.0, "lower": 0.0}, "eta_PEG": {"default": 0.6e-6},
                               "V_head": {"default": 0.32, "lower": 0.0, "lower_open": True}, "eta_head": {"default": 4e-6},
                               "V_tail": {"default": 0.8, "lower": 0.0, "lower_open": True}, "eta_tail": {"default": -0.3e-6},
                               "eta_sol": {"default": 6.3e-6}},
    "sq_two_piecewise_constant": {"RHS": {"default": 10.0, "lower": 0.0, "lower_open": True},
                                  "eta": {"default": 0.2, "lower": 0.0, "lower_open": True, "upper": 1.0},
                                  "delta1": {"default": 2.0, "lower": 0.0, "lower_open": True},
                                  "E1/kBT": {"default": 0.5}, "delta2": {"default": 2.0, "lower": 0.0, "lower_open": True},
                                  "E2/kBT": {"default": -0.3}},
}
