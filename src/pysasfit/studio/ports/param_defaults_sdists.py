"""Defaults, domains and rules of the batch-10 sdists ports (2026-11-24); merged into param_defaults.py.

Lengths >= 0, scale parameters > 0, location parameters unrestricted, shape exponents as the densities require.
"""

from __future__ import annotations

from .params import Rule

INF = float("inf")

_N = {"default": 1.0, "lower": 0.0}
_POS = {"lower": 0.0, "lower_open": True}
_FREE = {"lower": -INF, "upper": INF}
_LU = {"l": {"default": 0.0, "lower": 0.0}, "u": {"default": 100.0, "lower": 0.0}}

OVERRIDES = {
    "sd_johnson_sn": {"N": _N, **_LU, "xi": {"default": 20.0, **_FREE}, "lambda": {"default": 5.0, **_POS},
                      "dummy": {"default": 1.0}, "gamma": {"default": 0.0, **_FREE}},
    "sd_johnson_sb": {"N": _N, 1: {"default": 0.0}, 2: {"default": 0.0}, "xi": {"default": 5.0, "lower": 0.0},
                      "lambda": {"default": 30.0, **_POS}, "delta": {"default": 1.5, **_POS},
                      "gamma": {"default": 0.5, **_FREE}},
    "sd_johnson_su": {"N": _N, **_LU, "xi": {"default": 20.0, "lower": 0.0}, "lambda": {"default": 5.0, **_POS},
                      "delta": {"default": 1.5, **_POS}, "gamma": {"default": -0.5, **_FREE}},
    "sd_johnson_sl": {"N": _N, **_LU, "xi": {"default": 5.0, **_FREE}, "lambda": {"default": 10.0, **_POS},
                      "delta": {"default": 0.4, **_POS}, "gamma": {"default": 0.0, **_FREE}},
}
for _b in "nlc":
    OVERRIDES[f"sd_g_{_b}_pdf"] = {"N": _N, **_LU, "xi": {"default": 20.0, **_FREE}, "lambda": {"default": 5.0, **_POS},
                                   "delta": {"default": 0.5, **_POS}, "gamma": {"default": 0.0, **_FREE}}
    OVERRIDES[f"sd_g_{_b}_pdf_s"] = {"N": _N, **_LU, "xi": {"default": 10.0, **_POS}, "lambda": {"default": 1.0, **_POS},
                                     "delta": {"default": 0.5, **_POS}, "gamma": {"default": 0.0, **_FREE}}
    OVERRIDES[f"sd_g_{_b}_pdf_b"] = {"N": _N, **_LU, "xi": {"default": 0.0, **_FREE}, "lambda": {"default": 0.5, **_POS},
                                     "delta": {"default": 0.5, **_POS}, "gamma": {"default": 0.0, **_FREE}}

OVERRIDES.update({
    "sd_std_beta": {"N": _N, "bl": {"default": 0.0, "lower": 0.0}, "bu": {"default": 100.0, "lower": 0.0},
                    "alpha": {"default": 0.0, **_FREE}, "p": {"default": 2.0, **_POS}, "q": {"default": 5.0, **_POS}},
    "sd_wgb1": {"N": _N, "a": {"default": 2.0, **_POS}, "b": {"default": 50.0, **_POS}, "k": {"default": 0.0, **_FREE},
                "p": {"default": 2.0, **_POS}, "q": {"default": 3.0, **_POS}},
    "sd_wgb2": {"N": _N, "a": {"default": 2.0, **_POS}, "b": {"default": 20.0, **_POS}, "k": {"default": 0.0, **_FREE},
                "p": {"default": 2.0, **_POS}, "q": {"default": 3.0, **_POS}},
    "sd_gb": {"N": _N, "bl": {"default": 0.0, "lower": 0.0}, "bu": {"default": 100.0, "lower": 0.0},
              "alpha": {"default": 0.0, **_FREE}, "a": {"default": 2.0, **_FREE}, "b": {"default": 20.0, **_POS},
              "c": {"default": 0.0, **_FREE}, "p": {"default": 2.0, **_POS}, "q": {"default": 3.0, **_POS}},
    "sd_std_lognorm": {"N": _N, "s": {"default": 0.3, **_POS}, "p": {"default": 1.0, **_FREE},
                       "mu": {"default": 10.0, **_POS}},
    "sd_shifted_lognorm": {"N": _N, "s": {"default": 0.3, **_POS}, "x0": {"default": 0.0, "lower": 0.0},
                           "mu": {"default": 10.0, **_POS}},
    "sd_lognorm_fp": {"fp": {"default": 0.01, "lower": 0.0, "kind": "fraction"}, "sigma": {"default": 0.3, **_POS},
                      "p": {"default": 1.0, "lower": 0.0}, "mu": {"default": 10.0, **_POS},
                      "length2": {"default": 2.0, "lower": 0.0}, "length3": {"default": 50.0, "lower": 0.0},
                      "shape": {"default": 1.0, "lower": 0.5, "upper": 18.5, "upper_open": True}},
    "sd_bilognorm": {"N_1": _N, "s_1": {"default": 0.2, **_POS}, "p_1": {"default": 1.0, **_FREE},
                     "mu_1": {"default": 10.0, **_POS}, "N_2": {"default": 0.5, "lower": 0.0},
                     "s_2": {"default": 0.2, **_POS}, "p_2": {"default": 1.0, **_FREE},
                     "mu_2": {"default": 40.0, **_POS}, "shift": {"default": 0.0, "lower": 0.0}},
    "sd_skew_normal": {"N": _N, "omega": {"default": 5.0, **_POS}, "xi": {"default": 20.0, **_FREE},
                       "alpha": {"default": 2.0, **_FREE}},
    "sd_exponentially_modified_gaussian": {"N": _N, "sigma": {"default": 3.0, **_POS}, "mu": {"default": 20.0, **_FREE},
                                           "tau": {"default": 5.0, **_POS}},
    "sd_p_guwelop": {"N": _N, "bl": {"default": 0.0, "lower": 0.0}, "bu": {"default": 200.0, "lower": 0.0},
                     "dummy": {"default": 0.0}, "theta": {"default": 1.0, **_FREE}, "alpha": {"default": 2.0, **_POS},
                     "beta": {"default": 1.0, **_POS}, "gamma": {"default": 1.0, **_POS},
                     "lambda": {"default": 10.0, **_POS}},
    "sd_fractal_series1": {"N": _N, "xmin": {"default": 1.0, **_POS}, "fd1": {"default": 2.0, **_POS},
                           "xmax": {"default": 100.0, **_POS}},
    "sd_fractal_series2": {"N": _N, "xmin": {"default": 1.0, **_POS}, "fd1": {"default": 1.5, **_POS},
                           "x12": {"default": 10.0, **_POS}, "fd2": {"default": 2.5, **_POS},
                           "xmax": {"default": 100.0, **_POS}},
    "sd_fractal_series3": {"N": _N, "xmin": {"default": 1.0, **_POS}, "fd1": {"default": 1.5, **_POS},
                           "x12": {"default": 10.0, **_POS}, "fd2": {"default": 2.5, **_POS},
                           "x23": {"default": 30.0, **_POS}, "fd3": {"default": 1.0, **_POS},
                           "xmax": {"default": 100.0, **_POS}},
})
_SPL = {"xmin": {"default": 0.0, "lower": 0.0}, "xmax": {"default": 100.0, "lower": 0.0},
        **{f"y{i}": {"default": v, **_FREE} for i, v in zip(range(1, 9), (0.3, 0.8, 1.0, 0.8, 0.5, 0.3, 0.15, 0.05))}}
for _k in ("akima", "cspline", "steffen"):
    OVERRIDES[f"ff_{_k}8"] = dict(_SPL)
    OVERRIDES[f"sd_{_k}8"] = dict(_SPL)

_lu = Rule(lambda p: p[1] < p[2], "l < u")
RULES = {
    **{f"sd_johnson_{k}": [Rule(lambda p: min(p[1], p[2]) < max(p[1], p[2]), "l != u")] for k in ("sn", "su", "sl")},
    **{f"sd_g_{b}_pdf{v}": [_lu] for b in "nlc" for v in ("", "_s", "_b")},
    "sd_std_beta": [Rule(lambda p: p[1] != p[2], "bl != bu")],
    "sd_wgb1": [Rule(lambda p: p[4] + p[3] / p[1] > 0, "p + k/a > 0")],
    "sd_wgb2": [Rule(lambda p: -abs(p[1]) * abs(p[4]) < p[3] < abs(p[1]) * abs(p[5]), "-a p < k < a q")],
    "sd_gb": [Rule(lambda p: p[4] != 0, "a != 0")],
    "sd_p_guwelop": [Rule(lambda p: p[4] != 0, "theta != 0")],
    "sd_fractal_series1": [Rule(lambda p: p[1] < p[3], "xmin < xmax")],
    "sd_fractal_series2": [Rule(lambda p: p[1] < p[3] < p[5], "xmin < x12 < xmax")],
    "sd_fractal_series3": [Rule(lambda p: p[1] < p[3] < p[5] < p[7], "xmin < x12 < x23 < xmax")],
    **{f"{t}_{k}8": [Rule(lambda p: p[0] < p[1], "xmin < xmax")] for t in ("ff", "sd") for k in ("akima", "cspline", "steffen")},
}
