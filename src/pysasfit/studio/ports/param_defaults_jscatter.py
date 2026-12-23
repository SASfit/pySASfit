"""Defaults, domains and descriptions of the Jscatter models (jscatter_polymers.py, jscatter_shapes.py; 2026-12-23).

Lengths in nm (q in nm⁻¹) as in Jscatter; the defaults give instructive curves for q = 0.01 ... 5 nm⁻¹.
"""

from .params import Rule


def _d(default, lower=None, upper=None, kind=None, doc="", lower_open=False, upper_open=False, unit=""):
    out = {"default": float(default)}
    if lower is not None:
        out["lower"] = float(lower)
    if upper is not None:
        out["upper"] = float(upper)
    if kind:
        out["kind"] = kind
    if doc:
        out["doc"] = doc
    if lower_open:
        out["lower_open"] = True
    if upper_open:
        out["upper_open"] = True
    if unit:
        out["unit"] = unit
    return out


def _flag(default, upper, doc):
    return _d(default, 0, upper, "count", doc)


def _len(default, doc, lower=0.0, lower_open=False):
    return _d(default, lower, None, "length", doc, lower_open=lower_open)


def _sld(default, doc):
    return _d(default, None, None, "sld", doc)


OVERRIDES = {
    # ------------------------------------------------------------------------------------------------ polymers
    "ff_js_linear_chain_orz": {
        "N": _d(100, 1, None, "count", "number of beads"),
        "l": _len(0.5, "bond length", lower_open=True),
        "cos_theta": _d(0.0, -1, 1, "dimensionless", "bond correlation g = <cos> of consecutive bonds",
                        lower_open=True, upper_open=True),
        "I0": _d(1.0, 0, None, "intensity", "forward scattering"),
    },
    "ff_js_star_orz": {
        "f": _d(4, 1, None, "count", "number of arms"),
        "n": _d(25, 1, None, "count", "beads per arm (without the centre)"),
        "l": _len(0.5, "bond length", lower_open=True),
        "cos_theta": _d(0.0, -1, 1, "dimensionless", "bond correlation g of consecutive bonds",
                        lower_open=True, upper_open=True),
        "I0": _d(1.0, 0, None, "intensity", "forward scattering"),
    },
    "ff_js_ring_orz": {
        "N": _d(100, 3, None, "count", "number of beads"),
        "l": _len(0.5, "bond length", lower_open=True),
        "I0": _d(1.0, 0, None, "intensity", "forward scattering"),
    },
    "ff_js_alternating_copolymer": {
        "N": _d(10, 1, None, "count", "number of blocks (A first; A also last for odd N)"),
        "n_a": _d(20, 1, None, "count", "monomers per A block"),
        "n_b": _d(20, 1, None, "count", "monomers per B block"),
        "b_a": _d(1.0, None, None, "sld", "excess scattering length of an A monomer"),
        "b_b": _d(0.5, None, None, "sld", "excess scattering length of a B monomer"),
        "l_a": _len(0.3, "segment length of A"),
        "l_b": _len(0.3, "segment length of B"),
        "nu_a": _d(0.5, 0.0, 1.0, "exponent", "Flory exponent of A blocks", lower_open=True),
        "nu_b": _d(0.5, 0.0, 1.0, "exponent", "Flory exponent of B blocks", lower_open=True),
    },
    "ff_js_polymer_cor_length": {
        "xi": _len(5.0, "correlation length"),
        "m": _d(2.0, 0, None, "exponent", "Porod exponent", lower_open=True),
        "I0": _d(1.0, 0, None, "intensity", "forward scattering"),
    },
    "ff_js_weak_polyelectrolyte": {
        "c_p": _d(0.1, 0, None, "dimensionless", "monomer concentration", lower_open=True, unit="mol/l"),
        "l": _d(0.38, 0, None, "dimensionless", "monomer length", lower_open=True, unit="nm"),
        "f": _d(0.1, -1, 1, "fraction", "fraction of charged monomers"),
        "c_s": _d(0.001, 0, None, "dimensionless", "monovalent salt concentration", unit="mol/l"),
        "h": _d(0.0, None, None, "dimensionless", "additional inverse osmotic compressibility v + w^2 c",
                unit="nm^3"),
        "eps_r": _d(80.08, 1, None, "dimensionless", "relative dielectric constant of the solvent"),
        "T": _d(293.15, 0, None, "dimensionless", "temperature", lower_open=True, unit="K"),
        "Delta_eta": _d(0.0, None, None, "dimensionless", "monomer contrast (0: S(q) only)", unit="nm^-2"),
        "V_mon": _d(0.0, 0, None, "dimensionless", "monomer volume (0: S(q) only)", unit="nm^3"),
    },
    # ------------------------------------------------------------------------------------------------- micelles
    "ff_js_core_shell_gaussian_corona": {
        "R_c": _len(4.0, "core radius"),
        "R_s": _len(5.0, "outer radius of the shell"),
        "N_agg": _d(30, 0, None, "count", "number of chains"),
        "N_mon": _d(60, 1, None, "count", "monomers per chain"),
        "V_mon": _d(0.1, 0, None, "volume", "monomer volume"),
        "a": _len(0.5, "monomer segment length"),
        "nu": _d(0.5, 0.0, 1.0, "exponent", "Flory exponent of the chains", lower_open=True, upper_open=True),
        "eta_core": _sld(2.0, "SLD of the core"),
        "eta_shell": _sld(1.0, "SLD of the shell"),
        "eta_coil": _sld(0.8, "SLD of the chain material"),
        "eta_solv": _sld(0.1, "SLD of the solvent"),
        "d": _d(1.0, 0, None, "dimensionless", "chains start at R_s + d Rg"),
        "mode": _flag(0, 1, "0: amplitude about the grafted end (Pedersen), 1: sqrt(P) (Jscatter)"),
    },
    "ff_js_flowerlike_micelle": {
        "R": _len(5.0, "sphere radius"),
        "N_ring": _d(30, 0, None, "count", "number of loops"),
        "N_mon": _d(60, 1, None, "count", "monomers per loop"),
        "V_mon": _d(0.1, 0, None, "volume", "monomer volume"),
        "a": _len(0.5, "monomer segment length"),
        "nu": _d(0.5, 0.0, 1.0, "exponent", "Flory exponent of the loops", lower_open=True, upper_open=True),
        "eta_sphere": _sld(2.0, "SLD of the sphere"),
        "eta_ring": _sld(0.8, "SLD of the loop material"),
        "eta_solv": _sld(0.1, "SLD of the solvent"),
        "d": _d(1.0, 0, None, "dimensionless", "loops are anchored at R + d Rg_ring"),
        "mode": _flag(0, 1, "0: amplitude about the anchor (= ring form factor), 1: sqrt(P) (Jscatter)"),
    },
}

# ------------------------------------------------------------------------------------------- multi-shell bodies
_SH = {"n": _d(3, 1, 6, "count", "number of shells")}
_SH.update({f"t{i}": _len(v, f"thickness of shell {i} (shell 1: core radius)") for i, v in
            zip(range(1, 7), (4.0, 1.0, 2.0, 1.0, 1.0, 1.0), strict=True)})  # fmt: skip
_SH.update({f"eta{i}": _sld(v, f"SLD of shell {i}") for i, v in
            zip(range(1, 7), (1.0, 2.0, 0.5, 1.0, 1.0, 1.0), strict=True)})  # fmt: skip
_SH["eta_solv"] = _sld(0.0, "SLD of the solvent")
OVERRIDES["ff_js_multishell_sphere"] = _SH

_E = {"n": _d(2, 1, 4, "count", "number of shells")}
_E.update({f"tp{i}": _len(v, f"polar thickness of shell {i}") for i, v in zip(range(1, 5), (8.0, 1.0, 1.0, 1.0), strict=True)})
_E.update({f"te{i}": _len(v, f"equatorial thickness of shell {i}") for i, v in zip(range(1, 5), (3.0, 1.0, 1.0, 1.0), strict=True)})
_E.update({f"eta{i}": _sld(v, f"SLD of shell {i}") for i, v in zip(range(1, 5), (1.0, 2.0, 1.0, 1.0), strict=True)})
_E["eta_solv"] = _sld(0.0, "SLD of the solvent")
OVERRIDES["ff_js_multishell_ellipsoid"] = _E

_C = {"n": _d(2, 1, 4, "count", "number of shells"), "L": _len(30.0, "length of the cylinder (flat part)")}
_C.update({f"t{i}": _len(v, f"radial thickness of shell {i} (shell 1: core radius)") for i, v in
           zip(range(1, 5), (3.0, 1.0, 1.0, 1.0), strict=True)})  # fmt: skip
_C.update({f"eta{i}": _sld(v, f"SLD of shell {i}") for i, v in zip(range(1, 5), (1.0, 2.0, 1.0, 1.0), strict=True)})
_C.update({"eta_solv": _sld(0.0, "SLD of the solvent"), "caps": _flag(0, 1, "0: flat ends, 1: spherical caps"),
           "h": _d(0.0, None, None, "length", "cap centres lie h beyond the flat ends (h < 0: lens, h > 0: barbell)")})
OVERRIDES["ff_js_multishell_cylinder"] = _C

_D = {"n": _d(2, 1, 4, "count", "number of shells")}
_D.update({f"r{i}": _len(v, f"radial thickness of shell {i} (shell 1: core radius)") for i, v in
           zip(range(1, 5), (10.0, 1.0, 1.0, 1.0), strict=True)})  # fmt: skip
_D.update({f"t{i}": _len(v, f"axial thickness of shell {i} on each face (shell 1: half the core thickness)") for i, v in
           zip(range(1, 5), (1.5, 1.0, 1.0, 1.0), strict=True)})  # fmt: skip
_D.update({f"eta{i}": _sld(v, f"SLD of shell {i}") for i, v in zip(range(1, 5), (1.0, 2.0, 1.0, 1.0), strict=True)})
_D["eta_solv"] = _sld(0.0, "SLD of the solvent")
OVERRIDES["ff_js_multishell_disc"] = _D

_B = {"n": _d(2, 1, 4, "count", "number of layers"), "R": _len(10.0, "radius of the flat disc (inner radius of the rim)")}
_B.update({f"t{i}": _len(v, f"axial thickness of layer {i} on each face (layer 1: half the core)") for i, v in
           zip(range(1, 5), (1.5, 1.0, 1.0, 1.0), strict=True)})  # fmt: skip
_B.update({f"r{i}": _len(v, f"rim thickness of layer {i} at the equator") for i, v in
           zip(range(1, 5), (1.5, 1.0, 1.0, 1.0), strict=True)})  # fmt: skip
_B["p_rim"] = _d(1.0, 0, None, "exponent", "superellipse exponent of the rim (1: round, large: rectangular)",
                 lower_open=True)
_B.update({f"eta{i}": _sld(v, f"SLD of disc layer {i}") for i, v in zip(range(1, 5), (0.0, 1.0, 1.0, 1.0), strict=True)})
_B.update({f"etar{i}": _sld(v, f"SLD of rim layer {i}") for i, v in zip(range(1, 5), (0.5, 1.0, 1.0, 1.0), strict=True)})
_B["eta_solv"] = _sld(0.2, "SLD of the solvent")
OVERRIDES["ff_js_multishell_bicelle"] = _B

_M = {"n_box": _d(3, 0, 4, "count", "number of box layers")}
_M.update({f"d{i}": _len(v, f"thickness of box {i}") for i, v in zip(range(1, 5), (1.0, 3.0, 1.0, 1.0), strict=True)})
_M.update({f"eta{i}": _sld(v, f"SLD of box {i}") for i, v in zip(range(1, 5), (1.0, -0.5, 1.0, 0.0), strict=True)})
_M["n_gauss"] = _d(0, 0, 3, "count", "number of Gaussian layers")
_M.update({f"z{i}": _d(v, None, None, "length", f"centre of Gaussian {i}") for i, v in zip(range(1, 4), (0.0, 0.0, 0.0), strict=True)})
_M.update({f"s{i}": _len(0.5, f"width (sigma) of Gaussian {i}") for i in range(1, 4)})
_M.update({f"etag{i}": _sld(0.0, f"SLD of Gaussian {i} (area eta s)") for i in range(1, 4)})
_M.update({"ds": _len(0.0, "Gaussian fluctuation of the central layer thickness"),
           "eta_solv": _sld(0.0, "SLD of the solvent"), "centred": _flag(1, 1, "1: box layers centred around z = 0")})
OVERRIDES["ff_js_multilayer"] = _M

# ---------------------------------------------------------------------------------- decorated and inhomogeneous
_CS = {"R_core": _len(10.0, "core radius"), "n_sh": _d(1, 0, 3, "count", "number of shells"),
       "t1": _len(2.0, "thickness of shell 1"), "t2": _len(1.0, "thickness of shell 2"),
       "t3": _len(1.0, "thickness of shell 3"), "eta_core": _sld(1.0, "SLD of the core"),
       "eta1": _sld(0.5, "SLD of shell 1"), "eta2": _sld(0.5, "SLD of shell 2"), "eta3": _sld(0.5, "SLD of shell 3"),
       "eta_solv": _sld(0.0, "SLD of the solvent")}
OVERRIDES["ff_js_drop_decorated_core_shell"] = {
    **_CS, "R_drop": _len(2.0, "drop radius", lower_open=True), "N_drop": _d(20, 0, None, "count", "number of drops"),
    "H_drop": _d(1.0, None, None, "length", "drop centres at R_out + H_drop"),
    "eta_drop": _sld(2.0, "SLD of the drops"),
    "cut": _flag(0, 1, "0: drops replace core/shell where they overlap, 1: only outside R_out"),
}
OVERRIDES["ff_js_raft_decorated_core_shell"] = {
    **_CS, "n_sh": _d(2, 1, 3, "count", "number of shells"), "t1": _len(1.0, "thickness of shell 1"),
    "eta_core": _sld(0.0, "SLD of the core"), "eta1": _sld(1.0, "SLD of shell 1"), "eta2": _sld(0.4, "SLD of shell 2"),
    "R_raft": _len(4.0, "raft radius", lower_open=True), "N_raft": _d(10, 0, None, "count", "number of rafts"),
    "etar1": _sld(1.5, "SLD of the raft in shell 1"), "etar2": _sld(0.8, "SLD of the raft in shell 2"),
    "etar3": _sld(0.5, "SLD of the raft in shell 3"),
}
_IN = {"R_core": _len(20.0, "core radius", lower_open=True), "t_shell": _len(0.0, "shell thickness"),
       "R_drop": _len(1.5, "drop radius"), "D_drops": _len(6.0, "mean drop distance (one drop per D^3)", lower_open=True),
       "eta_core": _sld(1.0, "SLD of the core"), "eta_shell": _sld(0.5, "SLD of the shell"),
       "eta_drop": _sld(0.0, "SLD of the drops"), "eta_solv": _sld(0.0, "SLD of the solvent"),
       "where": _flag(0, 2, "drops in 0: core, 1: shell, 2: core and shell")}
OVERRIDES["ff_js_inhomogeneous_sphere"] = _IN
OVERRIDES["ff_js_inhomogeneous_cylinder"] = {
    **_IN, "R_core": _len(8.0, "core radius", lower_open=True), "L": _len(50.0, "length (flat part)"),
    "caps": _flag(0, 1, "0: flat ends, 1: spherical caps"),
    "h": _d(0.0, None, None, "length", "cap centres h beyond the flat ends"), "D_drops": _len(4.0, "mean drop distance",
                                                                                            lower_open=True),
    "R_drop": _len(1.0, "drop radius"),
}
OVERRIDES["ff_js_ellipsoid_filled_cylinder"] = {
    "R": _len(15.0, "cylinder radius", lower_open=True), "L": _len(100.0, "cylinder length", lower_open=True),
    "R_a": _len(2.0, "ellipsoid semi-axis of revolution", lower_open=True),
    "R_b": _len(3.0, "ellipsoid equatorial semi-axis", lower_open=True),
    "phi": _d(0.2, 0, 1, "fraction", "volume fraction of ellipsoids in the cylinder", upper_open=True),
    "eta_cyl": _sld(1.0, "SLD of the cylinder material"), "eta_ell": _sld(2.0, "SLD of the ellipsoids"),
    "eta_matrix": _sld(0.0, "SLD outside the cylinder"),
    "f_PY": _d(1.0, 0, None, "dimensionless", "hard-sphere radius / volume-equivalent radius", lower_open=True),
}
# --------------------------------------------------------------------------------------------------- bead models
OVERRIDES["ff_js_ideal_helix"] = {
    "L": _len(6.0, "length of the helix along its axis", lower_open=True), "R": _len(0.3, "helix radius"),
    "P": _len(0.54, "pitch", lower_open=True), "n": _d(3.6, 0, None, "dimensionless", "beads per turn", lower_open=True),
    "R_bead": _len(0.0, "bead radius (0: point scatterers)"), "b": _d(1.0, None, None, "sld", "scattering length per bead"),
}
OVERRIDES["ff_js_polygon_beads"] = {
    "L": _len(5.0, "side length", lower_open=True), "n": _d(10, 1, None, "count", "beads per side"),
    "N": _d(6, 3, None, "count", "number of sides"), "R_bead": _len(0.25, "bead radius (0: point scatterers)"),
    "b": _d(1.0, None, None, "sld", "scattering length per bead"),
}

RULES = {
    "ff_js_core_shell_gaussian_corona": [Rule(lambda p: p[1] >= p[0], "R_s >= R_c")],
    "ff_js_weak_polyelectrolyte": [Rule(lambda p: p[2] != 0, "f != 0")],
    "ff_js_multishell_cylinder": [Rule(lambda p: p[1] > 0 or round(p[11]) != 0, "L > 0 (or caps)")],
    "ff_js_raft_decorated_core_shell": [Rule(lambda p: round(p[1]) >= 1, "rafts need n_sh >= 1")],
    "ff_js_drop_decorated_core_shell": [
        Rule(lambda p: p[0] + sum(abs(p[2 + i]) for i in range(round(p[1]))) + p[12] >= 0, "R_out + H_drop >= 0")],
    "ff_js_multilayer": [Rule(lambda p: round(p[0]) + round(p[9]) >= 1, "n_box + n_gauss >= 1")],
    "ff_js_inhomogeneous_cylinder": [Rule(lambda p: p[2] > 0 or round(p[3]) != 0, "L > 0 (or caps)")],
}
