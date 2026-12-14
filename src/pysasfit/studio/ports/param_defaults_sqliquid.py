"""Defaults and domains of the liquid-state structure factors (batch 10 / sqliquid, 2026-11-27)."""

from .params import Rule

INF = float("inf")


def _d(default, lower=-INF, upper=INF, lower_open=False, upper_open=False):
    return {"default": default, "lower": lower, "upper": upper, "lower_open": lower_open, "upper_open": upper_open}


_R = _d(50.0, 0.0)
_ETA = _d(0.2, 0.0, 1.0, upper_open=True)
_HS = {"R": _R, "eta": _ETA}

OVERRIDES = {
    **{f"sq_hard_sphere__{k}_": dict(_HS) for k in ("py", "lhr", "mv", "4_3", "cs", "gh")},
    "sq_hard_sphere_hard_shell_py": {"R": _R, "eta": _ETA, "Delta R": _d(5.0, 0.0)},
    "sq_sticky_hard_sphere": {"RHS": _R, "fp": _ETA, "tau": _d(1.0, 0.0)},
    "sq_sticky_hard_sphere_2": {"RHS": _R, "fp": _ETA, "tau": _d(1.0, 0.0), "Delta": _d(2.0, 0.0)},
    "sq_square_well_potential": {"RHS": _R, "fp": _ETA, "epsi/kT": _d(0.5), "lambda": _d(1.5, 1.0, lower_open=True)},
    # first order in the density: valid only for dilute systems, default fp 0.02 (2026-12-13; with 0.2, S(0) < 0)
    "sq_square_well_potential_2": {"RHS": _R, "fp": _d(0.02, 0.0, 1.0, upper_open=True), "epsi/kT": _d(0.5, 0.0),
                                   "Delta": _d(2.0, 0.0)},
    "sq_thin_square_well_potential": {"RHS": _R, "U/kT": _d(0.5), "fp": _ETA,
                                      "epsilon": _d(0.05, 0.0, 1.0, lower_open=True, upper_open=True)},
    "sq_square_well_zepeda_lopez": {"RHS": _R, "fp": _ETA, "epsi/kT": _d(0.5), "lambda": _d(1.5, 1.0, lower_open=True)},
    "sq_square_well_nonlin_orpa": {"RHS": _R, "fp": _ETA, "epsi/kT": _d(0.5), "lambda": _d(1.5, 1.0, lower_open=True)},
    "sq_RMSA": {"RADIUS": _d(30.0, 0.0, lower_open=True), "CHARGE": _d(20.0),
                "VOLFRACTION": _d(0.05, 0.0, 1.0, lower_open=True, upper_open=True),
                "TEMPERATURE": _d(298.15, 0.0, lower_open=True), "SALT_MOLARITY": _d(0.01, 0.0),
                "DIELECTRIC_CONST": _d(78.4, 0.0, lower_open=True)},
    "sq_one_yukawa": {"R": _R, "K": _d(-1.0), "lambda": _d(0.5, 0.0, lower_open=True), "phi": _d(0.1, 0.0, 1.0),
                      "molarity": _d(0.0, 0.0)},
    # defaults of the sasmodels two_yukawa example (K1 = 6, Z1 = 10, K2 = -1, Z2 = 2, phi = 0.2)
    "sq_two_yukawa": {"R": _R, "K1": _d(6.0), "lambda1": _d(0.1, 0.0, lower_open=True), "K2": _d(-1.0),
                      "lambda2": _d(0.5, 0.0, lower_open=True), "phi": _d(0.2, 0.0, 1.0), "molarity": _d(0.0, 0.0)},
    # R > 0: the C code divides by R (2026-12-13)
    "sq_two_yukawa_gr": {"R": _d(50.0, 0.0, lower_open=True), "K1": _d(6.0), "lambda1": _d(0.1, 0.0, lower_open=True), "K2": _d(-1.0),
                         "lambda2": _d(0.5, 0.0, lower_open=True), "phi": _d(0.2, 0.0, 1.0), "molarity": _d(0.0, 0.0)},
    "sq_two_yukawa_potential": {"R": _d(50.0, 0.0, lower_open=True), "K1": _d(6.0), "lambda1": _d(0.1, 0.0, lower_open=True), "K2": _d(-1.0),
                                "lambda2": _d(0.5, 0.0, lower_open=True), "phi": _d(0.2, 0.0, 1.0),
                                "molarity": _d(0.0, 0.0)},
    "sq_clusteryukawa": {"R": _d(20.0, 0.0), "K": _d(-1.0), "lambda": _d(0.5, 0.0, lower_open=True), "phi": _d(0.1, 0.0, 1.0, lower_open=True),
                         "molarity": _d(0.0, 0.0), "D": _d(50.0, 0.0), "n": _d(3.0, 1.0), "Delta": _d(5.0, 0.0, lower_open=True)},
    "sq_extended_cluster_sq": {"R": _d(50.0, 0.0, lower_open=True), "phi": _d(0.1, 0.0, 1.0, upper_open=True), "xi": _d(100.0, 0.0), "epsilon": _d(1.0, 0.0, lower_open=True)},
    "sq_s_pp_pickering": {"R_o": _d(500.0, 0.0), "R_p": _d(20.0, 0.0), "delta": _d(0.5, 0.0), "n": _d(50.0, 1.0)},
    "sq_baba_ahmed_1": {"D_eff": _d(10.0, 0.0, lower_open=True), "psi0_eff": _d(0.02), "epsilon": _d(6.95e-10, 0.0, lower_open=True),
                        "eta": _d(0.1, 0.0, 1.0, upper_open=True), "kD": _d(0.5, 0.0), "T": _d(298.15, 0.0, lower_open=True)},
    "sq_baba_ahmed_2": {"r_eff": _d(5.0, 0.0, lower_open=True), "z_p": _d(10.0), "epsilon_r": _d(78.4, 0.0, lower_open=True),
                        "mB": _d(0.01, 0.0), "zB": _d(1.0), "eta": _d(0.1, 0.0, 1.0, upper_open=True),
                        "T": _d(298.15, 0.0, lower_open=True)},
    "sq_baba_ahmed_syl": {"r_ref": _d(5.0, 0.0, lower_open=True), "alpha": _d(1.0, 0.0, lower_open=True), "z_p": _d(10.0),
                          "epsilon_r": _d(78.4, 0.0, lower_open=True), "mB": _d(0.01, 0.0), "zB": _d(1.0),
                          "eta_ref": _d(0.1, 0.0, 1.0, upper_open=True), "T": _d(298.15, 0.0, lower_open=True)},
    **{f"sq_sq_oz_{n}": {"R": _R} for n in range(1, 7)},
    **{f"sq_RFA{v}": {"RADIUS": _d(50.0, 0.0, lower_open=True), "LAMBDA": _d(1.2, 1.0, lower_open=True),
                       "EPSILON_OVER_KT": _d(0.5), "VOLFRACTION": _d(0.2, 0.0, 1.0, True, True)} for v in (1, 2)},
    **{f"sq_RFA{v}_3step": {"RADIUS": _d(50.0, 0.0, lower_open=True), "LAMBDA1": _d(1.1, 1.0, lower_open=True),
                             "LAMBDA2": _d(1.25, 1.0, lower_open=True), "LAMBDA3": _d(1.4, 1.0, lower_open=True),
                             "EPS1_OVER_KT": _d(0.5), "EPS2_OVER_KT": _d(0.3), "EPS3_OVER_KT": _d(0.1),
                             "VOLFRACTION": _d(0.2, 0.0, 1.0, True, True)} for v in (1, 2)},
}
_TRIAX_BA = {"a": _d(10.0, 0.0), "delta_b": _d(2.0, 0.0), "delta_c": _d(2.0, 0.0), "t": _d(3.0, 0.0), "eta_c": _d(1.0),
             "eta_sh_dry": _d(1.0), "eta_sol": _d(0.0), "phi": _d(0.1, 0.0), "v_pol_ap": _d(0.1, 0.0),
             "alpha": _d(1.0, 0.0, lower_open=True), "z_p": _d(10.0), "epsilon_r": _d(78.4, 0.0, lower_open=True),
             "mB": _d(0.01, 0.0), "zB": _d(1.0), "T": _d(298.15, 0.0, lower_open=True)}
OVERRIDES["ff_triax_ellip_shell_sq_baba_ahmed_1"] = dict(_TRIAX_BA)
OVERRIDES["ff_triax_ellip_shell_sq_baba_ahmed_2"] = dict(_TRIAX_BA)


def _sticky_ok(p):  # Baxter: tau above the stickiness limit
    fp, tau = p[1], p[2]
    if fp == 0:
        return True
    e = tau + fp / (1.0 - fp)
    return e * e - fp * (1 + fp / 2.0) / (3.0 * (1.0 - fp) ** 2) >= 0


RULES = {
    **{f"sq_RFA{v}_3step": [Rule(lambda p: p[1] < p[2] < p[3], "LAMBDA1 < LAMBDA2 < LAMBDA3 required")] for v in (1, 2)},
    "sq_hard_sphere_hard_shell_py": [Rule(lambda p: p[0] > 0 and p[1] * (1 + p[2] / p[0]) ** 3 < 1,
                                          "effective volume fraction eta (1+Delta_R/R)^3 >= 1")],
    "sq_sticky_hard_sphere": [Rule(_sticky_ok, "tau is too small (no solution of the Baxter equation)")],
    "sq_one_yukawa": [Rule(lambda p: p[5] > 0 or p[6] > 0, "phi or molarity must be > 0")],
}


# 2026-11-28 (bound checks against C): the second sticky-hard-sphere variant uses phi = fp (sigma/2R)^3 with
# sigma = 2R + Delta; C rejects tau below the Baxter limit
def _sticky2_ok(p):
    R, fp, tau, D = p[0], p[1], p[2], p[3]
    if fp == 0 or R <= 0:
        return True
    phi = fp * ((2 * R + D) / (2 * R)) ** 3
    if phi >= 1:
        return False
    lt = 6.0 * (tau / phi + 1.0 / (1.0 - phi))
    return lt * lt - 12.0 / phi * (1.0 + 0.5 * phi) / (1.0 - phi) ** 2 >= 0


RULES["sq_sticky_hard_sphere_2"] = list(RULES.get("sq_sticky_hard_sphere_2", [])) + [
    Rule(_sticky2_ok, "tau is too small (no solution of the Baxter equation)")]
# the shell thickness t enters w = ... / t (polymer volume fraction of the shell): t = 0 is rejected by C
for _n in ("ff_triax_ellip_shell_sq_baba_ahmed_1", "ff_triax_ellip_shell_sq_baba_ahmed_2"):
    OVERRIDES[_n]["t"] = {**OVERRIDES[_n].get("t", {}), "lower": 0.0, "lower_open": True}
