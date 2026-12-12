"""Defaults and domains of the lattice ports (batch 10, 2026-11-28): ordered_particle_systems and paracryst_hex_cyl.

The C domain checks are in param_table.py. Lattice constants, peak widths and the wavelength divide: open lower bound
0. The Euler angles and Psi (deg) are unrestricted (Psi < 0 selects the I(ψ) mode at q = -Psi).
"""

from .params import INF

_POS = {"lower": 0.0, "lower_open": True}
_NN = {"lower": 0.0}
_FREE = {"lower": -INF, "lower_open": False}

OVERRIDES = {}
for _kind in ("sc", "bcc", "bct", "fcc", "hcp", "hex", "sq", "crec", "lam"):
    for _shape in ("lorentzian", "gaussian", "pearson"):
        for _an in ("iso", "aniso"):
            o = {"a": {"default": 20.0, **_POS}, "sigma_a": {"default": 0.05, **_NN},
                 "max(hkl)": {"default": 4.0, **_NN}}  # fmt: skip
            if _kind == "crec":
                o["b"] = {"default": 30.0, **_POS}
            if _kind == "bct":
                o["c"] = {"default": 25.0, **_POS}
            if _an == "iso":
                o["delta"] = {"default": 0.01, **_POS}
                o["cL"] = {"default": 1.0, **_NN}
            else:
                o["delta_q"] = {"default": 0.01, **_POS}
                o["delta_psi"] = {"default": 0.02, **_POS}
                for _a in ("yaw", "pitch", "roll"):
                    o[_a] = {"default": 0.0, **_FREE, "kind": "angle"}
                o["Psi (deg)"] = {"default": 0.0, **_FREE}
                o["lambda"] = {"default": 0.6, **_POS}
            if _shape == "pearson":
                o["nu"] = {"default": 2.0, "lower": 1.0, "upper": 100.0}
            OVERRIDES[f"sq_{_kind}_{_an}_{_shape}"] = o

_PHC = {"R": {"default": 5.0, **_NN}, "dR_ratio": {"default": 0.1, **_NN}, "a": {"default": 15.0, **_POS},
        "da_ratio": {"default": 0.1, **_NN}, "version(SQ)": {"default": 0.0, **_FREE}}  # fmt: skip
OVERRIDES["ff_paracryst_hex_cyl_perp"] = {k: dict(v) for k, v in _PHC.items()}
OVERRIDES["ff_paracryst_hex_cyl_rnd"] = {**{k: dict(v) for k, v in _PHC.items()}, "L": {"default": 100.0, **_NN},
                                         "sigma_L": {"default": 0.0, **_NN}}  # fmt: skip

RULES = {}
