"""Defaults and domains of the opo ports (batch 10, 2026-11-28): oriented_primitive_objects, parallel_epiped,
capped_cylinder, spheroid_sz and ff_alignedcylshell.

oriented_primitive_objects: a, b, c (or the ratios mu = b/a, nu = c/a) >= 0 (> 0 where the C code requires it);
the axis vectors e_a, e_b, e_c are unrestricted but must not vanish and must be linearly independent (rules); the
Euler angles α, β, γ and ψ are in degrees and unrestricted. Default: axes along x, y, z, no rotation.
"""

import numpy as np

from .params import INF, Rule

_POS = {"lower": 0.0, "lower_open": True}
_NN = {"lower": 0.0}
_FREE = {"lower": -INF, "lower_open": False}
_ANGLE = {"default": 0.0, **_FREE, "kind": "angle"}


def _axes_ok(p):
    p = np.asarray(p, float)
    if p.size < 12:
        return True
    E = [p[1:4], p[5:8], p[9:12]]
    if any(float(e @ e) <= 0.0 for e in E):
        return False
    M = np.array([e / np.sqrt(e @ e) for e in E])
    return abs(float(np.linalg.det(M))) > 1e-12


_RULE_AXES = Rule(_axes_ok, "vectors e_a, e_b, e_c must not vanish and must be linearly independent")


def _base(names, rel, strict=True):
    o = {}
    lim = _POS if strict else _NN
    o[names[0]] = {"default": 10.0, **lim}
    o[names[4]] = {"default": 1.0 if rel else 10.0, **lim}
    o[names[8]] = {"default": 1.0 if rel else 10.0, **lim}
    for i, v in zip((1, 2, 3, 5, 6, 7, 9, 10, 11), (1, 0, 0, 0, 1, 0, 0, 0, 1)):
        o[names[i]] = {"default": float(v), **_FREE, "kind": "dimensionless"}
    o["eta_p"] = {"default": 1.0, **_FREE, "kind": "sld"}
    o["eta_m"] = {"default": 0.0, **_FREE, "kind": "sld"}
    if len(names) > 14:
        for n in names[14:18]:
            if n == "dummy":
                o.setdefault("dummy", {"default": 0.0})
            else:
                o[n] = dict(_ANGLE)
    return o


OVERRIDES = {}
RULES = {}


def _register(name, names, rel, strict, extra):
    o = _base(names, rel, strict)
    o.update(extra)
    OVERRIDES[name] = o
    RULES[name] = [_RULE_AXES]


def _setup():
    from . import opo

    _SS_DEF = {"m": 4.0, "theta0": 0.0, "n1": 2.0, "n2": 2.0, "n3": 2.0, "a_th": 1.0, "b_th": 1.0, "sm": 4.0,
               "phi0": 0.0, "N1": 2.0, "N2": 2.0, "N3": 2.0, "A": 1.0, "B": 1.0}  # fmt: skip
    for d in opo.SPECS:
        n = d["name"]
        names = d["parameters"]
        if not n.endswith(("_opo", "_opo_", "_random", "_random_")):
            continue
        rel = names[4].startswith("mu") or n.startswith(("ff_superegg", "ff_superellipsoid", "ff_superquadrics",
                                                          "ff_supershape", "ff_rationalsupershape", "ff_supertoroid"))  # fmt: skip
        strict = n.startswith(("ff_cylinder", "ff_parallelepiped", "ff_ellipsoid", "ff_octahedra", "ff_rhombic"))
        extra = {}
        if "tilt" in names:
            extra["tilt"] = {"default": 60.0, **_FREE, "kind": "angle"}
            extra["H_R"] = {"default": 0.5, **_NN, "kind": "dimensionless"}
        if "eps1" in names:
            extra["eps1"] = {"default": 1.0, **_POS, "kind": "exponent"}
        if "eps_1" in names:
            extra["eps_1"] = {"default": 1.0, **_POS, "kind": "exponent"}
            extra["eps_2"] = {"default": 1.0, **_POS, "kind": "exponent"}
        if names[-2:] == ["p", "q"]:
            extra["p"] = {"default": 1.0, **_POS, "kind": "exponent"}
            extra["q"] = {"default": 1.0, **_POS, "kind": "exponent"}
        if "m" in names:
            for k, v in _SS_DEF.items():
                lim = _FREE if k in ("m", "sm", "theta0", "phi0") else _POS
                extra[k] = {"default": v, **lim, "kind": "dimensionless"}
            if n.startswith("ff_rationalsupershape"):
                for k in ("n2", "n3", "N2", "N3"):
                    extra[k] = {"default": 0.5, **_POS, "upper": 1.0, "kind": "dimensionless"}
        if "R" in names[18:]:
            extra["R"] = {"default": 3.0, **_NN, "kind": "dimensionless"}
            extra["P"] = {"default": 0.0, **_FREE, "kind": "dimensionless"}
            extra["gamma_tw"] = {"default": 0.0, **_FREE, "kind": "dimensionless"}
            extra["T"] = {"default": 1.0, **_POS, "kind": "dimensionless"}
        _register(n, names, rel, strict, extra)
    OVERRIDES["ff_cylinder_opo_azimuthal_avg"] = _base(
        ["a", "ea_x", "ea_y", "ea_z", "b", "eb_x", "eb_y", "eb_z", "c", "ec_x", "ec_y", "ec_z", "eta_p", "eta_m",
         "alpha", "beta", "gamma", "dummy"], False, True)  # fmt: skip
    RULES["ff_cylinder_opo_azimuthal_avg"] = [_RULE_AXES]


_setup()

# cone, cone6, pyramid4, tetrahedra: height H/R at most the apex height tan(tilt) (tetrahedra: tan(tilt)/√3)
for _n in ("ff_cone_opo", "ff_cone_opo_random", "ff_cone6_opo", "ff_cone6_opo_random"):
    RULES[_n].append(Rule(lambda p: not (p[19] > np.tan(np.radians(p[18])) > 0), "H/R > tan(TILT)"))
for _n in ("ff_tetrahedra__opo_", "ff_tetrahedra__opo_random_"):
    RULES[_n].append(Rule(lambda p: not (p[19] > np.tan(np.radians(p[18])) / np.sqrt(3.0) and np.tan(np.radians(p[18])) > 0),
                          "H/R > tan(TILT)/sqrt(3)"))  # fmt: skip
for _n in ("ff_pyramid4_opo", "ff_pyramid4_opo_random"):
    RULES[_n].append(Rule(lambda p: not (p[19] > np.tan(np.radians(p[18])) and np.tan(np.radians(p[18])) != 0),
                          "H/R > tan(TILT)"))  # fmt: skip

for _n in ("ff_parallelepiped_abc", "ff_parallelepiped_abc1", "ff_parallelepiped_abc2", "ff_parallelepiped_abc3"):
    OVERRIDES[_n] = {"eta": {"default": 1.0, **_FREE, "kind": "sld"}}
OVERRIDES["ff_parallelepiped_abc"].update({"A": {"default": 10.0, **_NN, "kind": "length"},
                                           "B": {"default": 20.0, **_NN, "kind": "length"},
                                           "C": {"default": 30.0, **_NN, "kind": "length"}})  # fmt: skip
for _n, _ns in (("ff_parallelepiped_abc1", ["nu*a", "B", "C"]), ("ff_parallelepiped_abc2", ["nu*a", "nu*b", "C"]),
                ("ff_parallelepiped_abc3", ["nu*a", "nu*b", "nu*c"])):  # fmt: skip
    for _k, _v in zip(_ns, (10.0, 20.0, 30.0)):
        OVERRIDES[_n][_k] = {"default": _v, **_NN, "kind": "length"}
    OVERRIDES[_n]["sigma"] = {"default": 0.1, **_NN, "kind": "dimensionless"}

OVERRIDES["ff_capped_cylinder"] = {"r": {"default": 10.0, **_NN}, "sigma_r": {"default": 0.1, **_POS, "kind": "dimensionless"},
                                   "h": {"default": 0.0, **_FREE, "kind": "length"}, "L": {"default": 50.0, **_NN},
                                   "sigma_L": {"default": 0.1, **_POS, "kind": "dimensionless"},
                                   "eta": {"default": 1.0, **_FREE, "kind": "sld"}}  # fmt: skip
OVERRIDES["ff_spheroid_w__sz_distr"] = {"nu": {"default": 2.0, **_POS, "kind": "dimensionless"},
                                        "R_equatorial": {"default": 10.0, **_POS},
                                        "k": {"default": 10.0, "lower": 1.0, "lower_open": True, "kind": "dimensionless"},
                                        "eta_core": {"default": 1.0, **_FREE}, "eta_solv": {"default": 0.0, **_FREE}}  # fmt: skip
OVERRIDES["ff_alignedcylshell"] = {"R": {"default": 10.0, **_NN}, "t": {"default": 2.0, **_NN},
                                   "L": {"default": 50.0, **_NN}, "eta_core": {"default": 1.0, **_FREE},
                                   "eta_shell": {"default": 0.5, **_FREE}, "eta_solv": {"default": 0.0, **_FREE},
                                   "psi": {"default": 0.0, **_FREE}, "theta": dict(_ANGLE, default=90.0),
                                   "phi": dict(_ANGLE)}  # fmt: skip

# supertoroid helix: the ring (major radius R a, here 3 a) makes the object large; a = 2 keeps the orientation
# average at the default parameters affordable (the number of directions grows with q times the size)
for _n in ("ff_supertoroid_helix_opo", "ff_supertoroid_helix_opo_random"):
    OVERRIDES[_n]["a"] = {**OVERRIDES[_n].get("a", {}), "default": 2.0}
# pyramid4: C rejects a, b, c <= 0
for _n in ("ff_pyramid4_opo", "ff_pyramid4_opo_random"):
    for _k in ("a", "b", "c"):
        OVERRIDES[_n][_k] = {**OVERRIDES[_n].get(_k, {}), "lower": 0.0, "lower_open": True}
