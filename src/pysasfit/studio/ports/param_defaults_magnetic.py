"""Defaults and domains of the batch-10 magnetic ports (2026-11-28): ferrofluid, langevin_polaris,
magnetic_correlation, mie, msans, sesans.

Lengths in the unit reciprocal to q (nm for q in nm⁻¹). Scattering length densities and contrasts are unrestricted.
langevin_polaris: x = time (s), the wavelength in Å and the sample-detector distance in m as in the C code
(neutron velocity 3956.034613/λ m/s). Mie: λ in the length unit of R (light, typically nm).
"""


from .params import INF, Rule

_POS = {"lower": 0.0, "lower_open": True}
_NN = {"lower": 0.0, "lower_open": False}
_FREE = {"lower": -INF, "lower_open": False, "upper": INF, "upper_open": False}
_PM1 = {"lower": -1.0, "upper": 1.0, "lower_open": False, "upper_open": False}
_01 = {"lower": 0.0, "upper": 1.0, "lower_open": False, "upper_open": False}


def _d(v, dom):
    return {"default": v, **dom}


OVERRIDES = {}
RULES = {}

# ------------------------------------------------------------------ ferrofluid
_FF_BASE = {
    "R_core": _d(5.0, _NN),  # core radius without the solid shell (grafting surface at R_core + t_shell)
    "t_shell": _d(0.5, _NN),
    "nagg": _d(0.5, _NN),  # chains per unit surface
    "Vbrush": _d(0.5, _NN),  # volume of one chain
    "eta_core": _d(7.0, _FREE),
    "eta_sh": _d(1.0, _FREE),
    "eta_brush": _d(0.6, _FREE),
    "eta_solv": _d(6.3, _FREE),
    "eta_mag_core": _d(1.5, _FREE),
    "eta_mag_shell": _d(0.0, _FREE),
    "R_av": _d(5.0, _NN),
    "alpha": _d(5.0, _FREE),  # mu B / kT of a particle with core radius R_av
    "Rg": _d(1.0, _NN),
    "psi": _d(90.0, _FREE),
    "pol": _d(1.0, _PM1),
}
_SAW = {"t_brush_const": _d(0.0, _NN), "sigma_brush_Gaussian": _d(0.5, _NN), "L_b": _d(5.0, _POS)}
_PAR = {"p": _d(0.6, _POS), "a": _d(0.5, _POS), "tau": _d(0.0, _FREE)}
_POL_RW = {"pep": _d(0.0, _01), "yaw (deg)": _d(0.0, _FREE), "sigma": _d(5.0, _NN)}
_POL_T = {"TPLUS": _d(1.0, _01), "TMINUS": _d(1.0, _01)}


def _parabolic_ok(p):
    """The parabolic brush has a Lagrange parameter in [1e-6, 1e3] (C find_LAMBDA brackets this interval)."""
    from . import magnetic_b10 as m

    try:
        m._FF(p, "parabolic")
    except (ValueError, ZeroDivisionError, OverflowError):
        return False
    return True


def _ff_names():
    for model in ("rw", "saw", "parabolic"):
        b = f"ff_ff_chain_{model}"
        for suf in ("_psi", "_radial", "_psi_pp", "_psi_mm", "_psi_pm", "_psi_mp", "_magnetic", "_cross_term",
                    "_cross_term_radial", "_psi_POLARIS"):  # fmt: skip
            yield model, b + suf
    yield "parabolic", "ff_chain_parabolic_profile"


for _model, _n in _ff_names():
    o = dict(_FF_BASE)
    if _model == "saw":
        o.update(_SAW)
    if _model == "parabolic":
        o.update(_PAR)
        # an empty brush (no chains, no volume, R = 0) has no Lagrange parameter: C rejects it
        o.update({"R_core": _d(5.0, _POS), "nagg": _d(0.5, _POS), "Vbrush": _d(0.5, _POS)})
    if _n.endswith("POLARIS"):
        if _model == "rw":
            o.update(_POL_RW)
        o.update(_POL_T)
    OVERRIDES[_n] = o
    if _model == "parabolic":
        RULES[_n] = [Rule(_parabolic_ok, "no Lagrange parameter of the parabolic brush profile in [1e-6, 1e3]")]
RULES["ff_ff_chain_rw_psi_POLARIS"] = [
    Rule(lambda p: int(round(p[15])) in (0, 1), "pep must be 0 (spheres) or 1 (cubes)"),
    Rule(lambda p: int(round(p[15])) == 0 or p[17] > 0, "sigma (yaw distribution) must be > 0 for pep = 1"),
]

# ------------------------------------------------------------------ langevin_polaris
_LP = {
    "B0": _d(1.0, _FREE), "B1": _d(0.0, _FREE), "NU": _d(500.0, _NN), "RHO_0": _d(0.0, _FREE),
    "PHI_ALPHA": _d(0.0, _FREE), "TAU": _d(1e-4, _FREE), "PSI_DEG": _d(90.0, _FREE), "SQ_AMPL": _d(1.0, _FREE),
    "SQ_PHASE": _d(0.0, _FREE), "SQ_STATIC": _d(0.0, _01), "FNUC_FMAG": _d(1.0, _POS), "MU_KT": _d(2.0, _FREE),
    "LAM_CENTER": _d(6.0, _NN), "D_LAM_LAM": _d(0.1, {"lower": 0.0, "upper": 1.0, "lower_open": False, "upper_open": True}),
    "SD": _d(10.0, _NN), "P_POL": _d(0.95, _PM1), "Epsilon": _d(0.0, _01), "T_up": _d(1.0, _01),
    "T_down": _d(1.0, _01), "B_static": _d(1.0, _FREE), "DELTA_T_(bottom)": _d(1e-4, _NN),
    "DELTA_T_(top)": _d(0.0, _NN),
}  # fmt: skip
for _n in ("ff_langevin", "ff_langevin_static", "ff_langevin_tau", "ff_tisane", "ff_tisane_static", "ff_tisane_tau",
           *[f"ff_langevin_{s}{k}" for s in ("", "static_") for k in ("up_up", "down_down", "up_down", "down_up", "up", "down")]):  # fmt: skip
    OVERRIDES[_n] = dict(_LP)

# ------------------------------------------------------------------ magnetic_correlation
for _n in ("ff_c_r__for_spin_misalignment", "ff_i_q__for_spin_misalignment"):
    OVERRIDES[_n] = {"K": _d(1.0, _NN), "Hi": _d(1.0, _POS), "l_H": _d(5.0, _POS), "R": _d(5.0, _NN)}

# ------------------------------------------------------------------ mie (C: 0 < Re m < 10, |Im m| < 10, x <= 2e4)
# q must stay below 4 pi / lam_sol (backscattering): the defaults use a short wavelength so that q up to ~2 is valid
_MRE = {"lower": 0.0, "upper": 10.0, "lower_open": True, "upper_open": True}
_MIM = {"lower": -10.0, "upper": 10.0, "lower_open": True, "upper_open": True}
OVERRIDES["ff_miesphere"] = {"R": _d(20.0, _NN), "lam_sol": _d(6.0, _POS), "m_re": _d(1.2, _MRE),
                             "m_im": _d(0.0, _MIM), "pol": _d(0.0, _PM1)}  # fmt: skip
OVERRIDES["ff_mieshell"] = {"R": _d(20.0, _NN), "dR": _d(5.0, _NN), "lam_sol": _d(6.0, _POS),
                            "mc_re": _d(1.5, _MRE), "mc_im": _d(0.0, _MIM), "ms_re": _d(1.2, _MRE),
                            "ms_im": _d(0.0, _MIM), "pol": _d(0.0, _PM1)}  # fmt: skip

# ------------------------------------------------------------------ msans / sesans
_MS = {"Sigma_t": _d(0.01, _NN), "t": _d(1.0, _POS), "lambda": _d(0.6, _POS)}
OVERRIDES["ff_msas_spheres"] = {"R": _d(500.0, _NN), **_MS}
OVERRIDES["ff_msas_polydisp_spheres"] = {"mu": _d(500.0, _POS), "sigma": _d(0.1, _POS), **_MS}
OVERRIDES["ff_msas_gdab"] = {"xi": _d(300.0, _POS), "H": _d(0.6, {"lower": -0.5, "lower_open": True}), **_MS}
OVERRIDES["ff_msas_ggc"] = {"Rg": _d(300.0, _POS), "nu": _d(0.4, {"lower": 0.0, "upper": 0.5, "lower_open": True,
                                                                   "upper_open": True}), **_MS}  # fmt: skip
OVERRIDES["ff_gz_sphere"] = {"R": _d(50.0, _NN), "eta": _d(1.0, _FREE)}
OVERRIDES["ff_gz_dab"] = {"xi": _d(50.0, _POS), "eta": _d(1.0, _FREE)}
OVERRIDES["ff_gz_generalized_dab"] = {"a": _d(50.0, _POS), "H": _d(0.6, {"lower": -0.5, "lower_open": True}),
                                      "eta": _d(1.0, _FREE)}  # fmt: skip
OVERRIDES["ff_gz_ggc"] = {"Rg": _d(50.0, _POS), "nu": _d(0.4, {"lower": 0.0, "upper": 0.5, "lower_open": True,
                                                                "upper_open": True}), "beta^2": _d(1.0, _FREE)}  # fmt: skip
