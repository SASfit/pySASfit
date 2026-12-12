"""Defaults and bounds of the ports in planar_micelles.py (2026-12-10): local planar micelles (plugin
local_planar_micelles) and CopolymerMicelleR^-a (libsasfit)."""

_VOL = {"lower": 0.0, "lower_open": True, "kind": "volume"}
_COMMON = {
    "V_brush": {"default": 800.0, "lower": 0.0, "kind": "volume", "doc": "volume of one chain"},
    "eta_core": {"default": 1.5},
    "eta_brush": {"default": 0.8},
    "eta_sol": {"default": 0.1},
    "xsolv_core": {"default": 0.0, "lower": 0.0, "upper": 1.0, "upper_open": True, "kind": "dimensionless",
                   "doc": "solvent fraction of the core"},
    "Rg": {"default": 3.0, "lower": 0.0, "kind": "length", "doc": "radius of gyration of a chain"},
    "d": {"default": 1.0, "lower": 0.0, "kind": "dimensionless", "doc": "chains start at L_core/2 + d Rg"},
    "dummy": {"default": 0.0},
}
_FIRST = {
    "L_core": {"default": 6.0, "lower": 0.0, "kind": "length", "doc": "core thickness of the bilayer"},
    "t_core": {"default": 6.0, "lower": 0.0, "kind": "length", "doc": "core thickness of the bilayer"},
    "nagg": {"default": 0.02, "lower": 0.0, "lower_open": True, "kind": "dimensionless",
             "doc": "chains per area and face"},
    "V_core": {"default": 300.0, **_VOL, "doc": "volume of one core block"},
}
_SHAPE = {
    "disc": {"D": {"default": 200.0, "lower": 0.0, "kind": "length", "doc": "disc diameter"}},
    "sphulv": {"R": {"default": 100.0, "lower": 0.0, "kind": "length", "doc": "radius of the vesicle (mid surface)"}},
    "ellulv": {"R": {"default": 100.0, "lower": 0.0, "kind": "length", "doc": "equatorial radius (mid surface)"},
               "epsilon": {"default": 1.5, "lower": 0.0, "lower_open": True, "kind": "dimensionless",
                           "doc": "axis ratio"}},
    "cylulv": {"R": {"default": 100.0, "lower": 0.0, "kind": "length", "doc": "radius (mid surface)"},
               "L": {"default": 300.0, "lower": 0.0, "kind": "length", "doc": "length of the closed cylinder"}},
}
OVERRIDES = {}
for _s, _sh in _SHAPE.items():
    for _suf in (["_", "__lc", "__nagg"] if _s == "disc" else ["_", "__tc", "__nagg"]):
        OVERRIDES[f"ff_{_s}_chain_rw{_suf}"] = {**_COMMON, **_FIRST, **_sh}
OVERRIDES["ff_CoPolymerMicelleSphericalProfile"] = {
    "Rc": {"default": 8.0, "lower": 0.0, "lower_open": True, "kind": "length", "doc": "core radius"},
    "Vc": {"default": 200.0, **_VOL, "doc": "volume of one core block"},
    "Vsh": {"default": 900.0, "lower": 0.0, "kind": "volume", "doc": "volume of one corona block"},
    "rho_c": {"default": 1.5},
    "rho_sh": {"default": 0.8},
    "rho_solv": {"default": 0.1},
    "alpha": {"default": 2.0, "lower": 0.0, "kind": "exponent", "doc": "corona density ∝ r^-alpha"},
    "t": {"default": 20.0, "lower": 0.0, "kind": "length", "doc": "corona thickness"},
    "L": {"default": 80.0, "lower": 0.0, "lower_open": True, "kind": "length", "doc": "contour length of a chain"},
    "b": {"default": 8.0, "lower": 0.0, "lower_open": True, "kind": "length", "doc": "Kuhn length of a chain"},
}
RULES = {}
