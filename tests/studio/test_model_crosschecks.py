"""Cross-checks between model functions (2026-12-23).

The same physics is implemented several times: SASfit functions that are special cases or other parametrisations of
each other, the SasView models (sasmodels), SasView marketplace plugins, the BornAgain polyhedra, the oriented
primitive objects, pySCAtter and pySEBpolymers. Each relation below was found by evaluating both sides; the
tolerance is the agreement found, with the reason where it is not at rounding level (sasmodels' fixed orientation
quadrature at high q, its approximation of Si(x), documented approximations). The relations are listed under "See
also" on the function sheets (tools/plugin_sheets/content/_related.py); the polymer ports are compared with
pySEBpolymers in test_polymer_seb_crosscheck.py.

Conventions: SasView intensities (bridge, lengths in Å) are 10⁻⁴ × the SASfit intensity for contrasts in
10⁻⁶ Å⁻² (``scale=SV``); ``scale=None`` compares the shapes (median ratio of the two curves).
"""

from __future__ import annotations

import numpy as np
import pytest

from pysasfit.studio import ports

SV = 1e4
CASES = []
NQ = 60


def _section(rtol, scale):
    """``rel(a, b, kind, fa, fb, sets, ...)`` adds one case per parameter set ``s``: ``fa(s)`` and ``fb(s)`` return
    I(q) functions of the two sides; the defaults of ``rtol`` and ``scale`` are those of the section."""

    def rel(a, b, kind, fa, fb, sets, q=(1e-3, 0.5), rtol=rtol, scale=scale, note=""):
        needs_sv = any(x.startswith(("sv:", "mp:")) for x in (a, b))
        for k, s in enumerate(sets):
            CASES.append(pytest.param(fa, fb, s, q, rtol, scale, needs_sv, id=f"{a}~{b}[{k}]"))

    return rel


def port(name, **kw):
    spec = ports.get(name)
    p = np.array(spec.defaults(), float)
    names = list(spec.parameters)
    for k, v in kw.items():
        if k.startswith("p") and k[1:].isdigit():
            p[int(k[1:])] = v
        else:
            p[names.index(k)] = v
    return lambda q: np.asarray(spec.intensity(np.asarray(q, float), p), float)


def opo(name, a, mu=1.0, nu=1.0, eta=1.0, **kw):
    return port(name, a=a, **{"mu=b/a": mu, "nu=c/a": nu}, eta_p=eta, eta_m=0.0, **kw)


def mul(f, g):
    return lambda q: f(q) * g(q)


def scaled(f, c):
    return lambda q: c * f(q)


def _function(name):
    from pysasfit.studio import function

    try:
        return function(name)
    except Exception:  # noqa: BLE001
        pytest.skip(f"{name} is not available")


def sv(name, **kw):
    """sasmodels model through the bridge (lengths in Å)."""
    from pysasfit.studio import functions

    known = functions._PYTHON_FUNCTIONS
    f = _function(f"sq_sv_{name}" if f"sq_sv_{name}" in known and f"ff_sv_{name}" not in known else f"ff_sv_{name}")
    return lambda q: np.asarray(f(np.asarray(q, float), **kw), float)


def svp(name, **kw):
    """SasView plugin model (e.g. downloaded from the marketplace) of the plugin folders; skipped if not there."""
    return sv(f"plugin_{name}", **kw)


def sc(shape):
    return lambda q: np.asarray(shape.P(q), float)


class _Lazy:
    """pySCAtter modules imported when a case runs (the module is optional)."""

    def __init__(self, mod):
        self.mod = mod

    def __getattr__(self, attr):
        import importlib

        return getattr(importlib.import_module(self.mod), attr)


S, SE, CS = _Lazy("pysasfit.scatter.shapes"), _Lazy("pysasfit.scatter.shapes_ext"), _Lazy("pysasfit.scatter.coreshell")


@pytest.fixture(scope="module")
def _sasview():
    """SasView models in Å, as SasView uses them."""
    sb = pytest.importorskip("pysasfit.studio.sasmodels_bridge")
    if not sb.available():
        pytest.skip("sasmodels is not installed")
    old = sb.length_unit()
    sb.set_length_unit("A")
    sb.register_all()
    yield
    sb.set_length_unit(old)
    sb.register_all()


# ----------------------------------------------------------------------------------------------------
# Spheres, shells, ellipsoids, cylinders, boxes
rel = _section(rtol=1e-06, scale=1.0)
rel(
    "ff_sphere",
    "sv:sphere",
    "same",
    lambda s: port("ff_sphere", R=s["R"], eta=s["d"]),
    lambda s: sv("sphere", radius=s["R"], sld=s["d"], sld_solvent=0),
    [{"R": 50, "d": 1}, {"R": 300, "d": 2.5}],
    scale=SV,
)
rel(
    "ff_spherical_shell_i",
    "sv:core_shell_sphere",
    "same",
    lambda s: port("ff_spherical_shell_i", R1=s["R"] + s["t"], R2=s["R"], mu=s["c"] / s["sh"], eta=s["sh"]),
    lambda s: sv(
        "core_shell_sphere", radius=s["R"], thickness=s["t"], sld_core=s["c"], sld_shell=s["sh"], sld_solvent=0
    ),
    [{"R": 50, "t": 10, "c": 1, "sh": 2}, {"R": 30, "t": 40, "c": -1, "sh": 0.5}],
    scale=SV,
)
rel(
    "ff_spherical_shell_iii",
    "sv:core_shell_sphere",
    "same",
    lambda s: port("ff_spherical_shell_iii", R=s["R"], dR=s["t"], eta1=s["c"], eta2=s["sh"]),
    lambda s: sv(
        "core_shell_sphere", radius=s["R"], thickness=s["t"], sld_core=s["c"], sld_shell=s["sh"], sld_solvent=0
    ),
    [{"R": 50, "t": 10, "c": 1, "sh": 2}, {"R": 30, "t": 40, "c": -1, "sh": 0.5}],
    scale=SV,
)
rel(
    "ff_spherical_shell_ii",
    "ff_spherical_shell_iii",
    "same parametrisation",
    lambda s: port(
        "ff_spherical_shell_ii", R=s["R"] + s["t"], nu=s["R"] / (s["R"] + s["t"]), mu=s["c"] / s["sh"], eta=s["sh"]
    ),
    lambda s: port("ff_spherical_shell_iii", R=s["R"], dR=s["t"], eta1=s["c"], eta2=s["sh"]),
    [{"R": 50, "t": 10, "c": 1, "sh": 2}, {"R": 30, "t": 40, "c": -1, "sh": 0.5}],
)
rel(
    "ff_hollow_sphere",
    "sv:vesicle",
    "same",
    lambda s: port("ff_hollow_sphere", R=s["R"], dR=s["t"], eta=s["sh"]),
    lambda s: sv("vesicle", radius=s["R"], thickness=s["t"], sld=s["sh"], sld_solvent=0, volfraction=1),
    [{"R": 100, "t": 30, "sh": 1}, {"R": 20, "t": 5, "sh": 2}],
    scale=SV,
)
rel(
    "ff_sphere_with_3_shells",
    "sv:core_multi_shell",
    "same",
    lambda s: port(
        "ff_sphere_with_3_shells",
        R_core=s["R"],
        t_sh1=s["t"][0],
        t_sh2=s["t"][1],
        t_sh3=s["t"][2],
        eta_core=s["c"],
        eta_sh1=s["e"][0],
        eta_sh2=s["e"][1],
        eta_sh3=s["e"][2],
        eta_sol=s["sol"],
    ),
    lambda s: sv(
        "core_multi_shell",
        radius=s["R"],
        sld_core=s["c"],
        sld_solvent=s["sol"],
        n=3,
        sld1=s["e"][0],
        sld2=s["e"][1],
        sld3=s["e"][2],
        thickness1=s["t"][0],
        thickness2=s["t"][1],
        thickness3=s["t"][2],
    ),
    [{"R": 50, "t": (10, 20, 5), "c": 1, "e": (2, -1, 0.5), "sol": 0.3}],
    scale=SV,
)
rel(
    "ff_fuzzysphere",
    "sv:fuzzy_sphere",
    "same",
    lambda s: port("ff_fuzzysphere", R=s["R"], sigma=s["s"], eta_sph=s["d"], eta_sol=0),
    lambda s: sv("fuzzy_sphere", radius=s["R"], fuzziness=s["s"], sld=s["d"], sld_solvent=0),
    [{"R": 60, "s": 10, "d": 1}, {"R": 200, "s": 5, "d": 1}],
    scale=SV,
)
rel(
    "ff_fuzzysphere",
    "ff_sphere",
    "special case sigma = 0",
    lambda s: port("ff_fuzzysphere", R=s["R"], sigma=0, eta_sph=1.5, eta_sol=0.5),
    lambda s: port("ff_sphere", R=s["R"], eta=1.0),
    [{"R": 60}],
)
rel(
    "ff_multilamellar_vesicle",
    "sv:multilayer_vesicle",
    "same",
    lambda s: port(
        "ff_multilamellar_vesicle", R_c=s["R"], t_sh=s["ts"], t_sol=s["tw"], eta_shell=s["d"], eta_sol=0, n=s["n"]
    ),
    lambda s: sv(
        "multilayer_vesicle",
        radius=s["R"],
        thick_shell=s["ts"],
        thick_solvent=s["tw"],
        sld=s["d"],
        sld_solvent=0,
        n_shells=s["n"],
        volfraction=1,
    ),
    [{"R": 60, "ts": 10, "tw": 10, "d": 1, "n": 2}, {"R": 100, "ts": 40, "tw": 25, "d": 1, "n": 5}],
    scale=SV,
)
rel(
    "ff_spheroid_R",
    "sv:ellipsoid",
    "same",
    lambda s: port("ff_spheroid_R", R_polar=s["Rp"], R_equatorial=s["Re"], eta_core=s["d"], eta_solv=0),
    lambda s: sv("ellipsoid", radius_polar=s["Rp"], radius_equatorial=s["Re"], sld=s["d"], sld_solvent=0),
    [{"Rp": 20, "Re": 100, "d": 1}, {"Rp": 200, "Re": 30, "d": 1}],
    scale=SV,
)
rel(
    "ff_spheroid_nu",
    "ff_spheroid_R",
    "same parametrisation",
    lambda s: port("ff_spheroid_nu", nu=s["Rp"] / s["Re"], R_equatorial=s["Re"], eta_core=1, eta_solv=0),
    lambda s: port("ff_spheroid_R", R_polar=s["Rp"], R_equatorial=s["Re"], eta_core=1, eta_solv=0),
    [{"Rp": 20, "Re": 100}],
)
rel(
    "ff_spheroid_V",
    "ff_spheroid_R",
    "same parametrisation",
    lambda s: port(
        "ff_spheroid_V", V=4 * np.pi / 3 * s["Rp"] * s["Re"] ** 2, R_equatorial=s["Re"], eta_core=1, eta_solv=0
    ),
    lambda s: port("ff_spheroid_R", R_polar=s["Rp"], R_equatorial=s["Re"], eta_core=1, eta_solv=0),
    [{"Rp": 20, "Re": 100}],
)
rel(
    "ff_spheroid_R",
    "ff_sphere",
    "special case R_p = R_e",
    lambda s: port("ff_spheroid_R", R_polar=s["R"], R_equatorial=s["R"], eta_core=1.5, eta_solv=0.5),
    lambda s: port("ff_sphere", R=s["R"], eta=1),
    [{"R": 50}],
)
rel(
    "ff_triax_ellip_shell",
    "sv:triaxial_ellipsoid",
    "special case t = 0",
    lambda s: port(
        "ff_triax_ellip_shell", a=s["a"], b=s["b"], c=s["c"], t=0, sigma=0, eta_c=s["d"], eta_sh=0, eta_sol=0
    ),
    lambda s: sv(
        "triaxial_ellipsoid",
        radius_equat_minor=s["a"],
        radius_equat_major=s["b"],
        radius_polar=s["c"],
        sld=s["d"],
        sld_solvent=0,
    ),
    [{"a": 20, "b": 60, "c": 150, "d": 1}],
    scale=SV,
    rtol=1e-5,
)
rel(
    "ff_triax_ellip_shell",
    "ff_spheroid_R",
    "special case a = b, t = 0",
    lambda s: port("ff_triax_ellip_shell", a=s["Re"], b=s["Re"], c=s["Rp"], t=0, sigma=0, eta_c=1, eta_sh=0, eta_sol=0),
    lambda s: port("ff_spheroid_R", R_polar=s["Rp"], R_equatorial=s["Re"], eta_core=1, eta_solv=0),
    [{"Re": 40, "Rp": 100}],
    rtol=1e-5,
)
rel(
    "ff_ellipsoidal_shell_0",
    "sv:core_shell_ellipsoid",
    "same (constant shell thickness)",
    lambda s: port(
        "ff_ellipsoidal_shell_0",
        R_polar=s["X"] * s["Re"],
        R_equatorial=s["Re"],
        t=s["t"],
        eta_core=s["c"],
        eta_shell=s["sh"],
        eta_solv=0,
        x_core=0,
        x_shell=0,
    ),
    lambda s: sv(
        "core_shell_ellipsoid",
        radius_equat_core=s["Re"],
        x_core=s["X"],
        thick_shell=s["t"],
        x_polar_shell=1,
        sld_core=s["c"],
        sld_shell=s["sh"],
        sld_solvent=0,
    ),
    [{"Re": 20, "X": 3, "t": 30, "c": 2, "sh": 1}, {"Re": 60, "X": 0.5, "t": 10, "c": -1, "sh": 1}],
    scale=SV,
)
rel(
    "ff_ellipsoidal_shell_0",
    "ff_triax_ellip_shell",
    "same (a = b = R_e)",
    lambda s: port(
        "ff_ellipsoidal_shell_0",
        R_polar=s["Rp"],
        R_equatorial=s["Re"],
        t=s["t"],
        eta_core=2,
        eta_shell=1,
        eta_solv=0,
        x_core=0,
        x_shell=0,
    ),
    lambda s: port(
        "ff_triax_ellip_shell", a=s["Re"], b=s["Re"], c=s["Rp"], t=s["t"], sigma=0, eta_c=2, eta_sh=1, eta_sol=0
    ),
    [{"Re": 20, "Rp": 60, "t": 10}],
    rtol=1e-5,
)
rel(
    "ff_parallelepiped_abc",
    "sv:parallelepiped",
    "same",
    lambda s: port("ff_parallelepiped_abc", A=s["a"], B=s["b"], C=s["c"], eta=1),
    lambda s: sv("parallelepiped", length_a=s["a"], length_b=s["b"], length_c=s["c"], sld=1, sld_solvent=0),
    [{"a": 35, "b": 75, "c": 400}, {"a": 50, "b": 50, "c": 50}],
    scale=SV,
    rtol=1e-5,
)
rel(
    "ff_cylinder",
    "sv:cylinder",
    "same",
    lambda s: port("ff_cylinder", R=s["R"], L=s["L"], eta=1),
    lambda s: sv("cylinder", radius=s["R"], length=s["L"], sld=1, sld_solvent=0),
    [{"R": 20, "L": 400}, {"R": 100, "L": 30}],
    scale=SV,
    rtol=1e-5,
)
rel(
    "ff_cylshell2",
    "sv:core_shell_cylinder",
    "same",
    lambda s: port(
        "ff_cylshell2", R=s["R"], t=s["t"], epsilon=1, L=s["L"], eta_core=s["c"], eta_shell=s["sh"], eta_solv=0
    ),
    lambda s: sv(
        "core_shell_cylinder",
        radius=s["R"],
        thickness=s["t"],
        length=s["L"],
        sld_core=s["c"],
        sld_shell=s["sh"],
        sld_solvent=0,
    ),
    [{"R": 20, "t": 20, "L": 400, "c": 4, "sh": 2}, {"R": 50, "t": 5, "L": 60, "c": -1, "sh": 1}],
    scale=SV,
    rtol=2e-4,
    note="sasmodels' fixed orientation quadrature: 1e-4 at high q",
)
rel(
    "ff_ellcylshell1",
    "sv:elliptical_cylinder",
    "special case t = 0",
    lambda s: port("ff_ellcylshell1", R=s["R"], t=0, epsilon=s["e"], L=s["L"], eta_core=1, eta_shell=0, eta_solv=0),
    lambda s: sv("elliptical_cylinder", radius_minor=s["R"], axis_ratio=s["e"], length=s["L"], sld=1, sld_solvent=0),
    [{"R": 20, "e": 1.5, "L": 400}, {"R": 30, "e": 3, "L": 50}],
    scale=SV,
    rtol=1e-5,
)
rel(
    "ff_cylshell1",
    "ff_cylinder",
    "special case t = 0",
    lambda s: port("ff_cylshell1", R=s["R"], t=0, epsilon=1, L=s["L"], eta_core=1.5, eta_shell=0, eta_solv=0.5),
    lambda s: port("ff_cylinder", R=s["R"], L=s["L"], eta=1),
    [{"R": 20, "L": 100}],
    rtol=1e-5,
)
rel(
    "ff_capped_cylinder",
    "sv:capped_cylinder",
    "same (lens caps h < 0, sigma -> 0)",
    lambda s: port(
        "ff_capped_cylinder",
        r=s["r"],
        sigma_r=1e-4,
        h=-np.sqrt(s["rc"] ** 2 - s["r"] ** 2),
        L=s["L"],
        sigma_L=1e-4,
        eta=1,
    ),
    lambda s: sv("capped_cylinder", radius=s["r"], radius_cap=s["rc"], length=s["L"], sld=1, sld_solvent=0),
    [{"r": 20, "rc": 25, "L": 400}, {"r": 20, "rc": 20, "L": 100}],
    scale=SV,
    rtol=1e-3,
)


# ----------------------------------------------------------------------------------------------------
# Polymers and shape-independent models
rel = _section(rtol=1e-06, scale=1.0)
rel(
    "ff_gauss",
    "sv:mono_gauss_coil",
    "same",
    lambda s: port("ff_gauss", Rg=s["Rg"], I0=s["I0"]),
    lambda s: sv("mono_gauss_coil", rg=s["Rg"], i_zero=s["I0"]),
    [{"Rg": 75, "I0": 70}, {"Rg": 10, "I0": 1}],
    scale=None,
)
rel(
    "ff_gauspoly",
    "sv:poly_gauss_coil",
    "same",
    lambda s: port("ff_gauspoly", Rg=s["Rg"], Mw=s["pd"], Mn=1, I0=s["I0"]),
    lambda s: sv("poly_gauss_coil", rg=s["Rg"], i_zero=s["I0"], polydispersity=s["pd"]),
    [{"Rg": 75, "I0": 70, "pd": 2}, {"Rg": 30, "I0": 1, "pd": 1.05}],
    scale=None,
)
rel(
    "ff_gauspoly",
    "ff_gauss",
    "special case Mw = Mn",
    lambda s: port("ff_gauspoly", Rg=s["Rg"], Mw=1, Mn=1, I0=3),
    lambda s: port("ff_gauss", Rg=s["Rg"], I0=3),
    [{"Rg": 40}],
)
rel(
    "ff_generalized_gaussian_coil",
    "sv:polymer_excl_volume",
    "same",
    lambda s: port("ff_generalized_gaussian_coil", Rg=s["Rg"], nu=1 / s["m"], I0=1),
    lambda s: sv("polymer_excl_volume", rg=s["Rg"], porod_exp=s["m"]),
    [{"Rg": 60, "m": 3}, {"Rg": 60, "m": 1 / 0.588}, {"Rg": 20, "m": 2}],
    scale=None,
)
rel(
    "ff_generalized_gaussian_coil",
    "ff_gauss",
    "special case nu = 1/2",
    lambda s: port("ff_generalized_gaussian_coil", Rg=s["Rg"], nu=0.5, I0=2),
    lambda s: port("ff_gauss", Rg=s["Rg"], I0=2),
    [{"Rg": 40}],
)
rel(
    "ff_benoitstar",
    "sv:star_polymer",
    "same",
    lambda s: port("ff_benoitstar", I0=1, Rg=s["Rg"], f=s["f"]),
    lambda s: sv("star_polymer", rg_squared=s["Rg"] ** 2, arms=s["f"]),
    [{"Rg": 10, "f": 3}, {"Rg": 50, "f": 12}],
    scale=None,
)
rel(
    "ff_benoitstar",
    "ff_gauss",
    "special case f = 2 (and 1)",
    lambda s: port("ff_benoitstar", I0=1, Rg=s["Rg"], f=s["f"]),
    lambda s: port("ff_gauss", Rg=s["Rg"], I0=1),
    [{"Rg": 30, "f": 2}, {"Rg": 30, "f": 1}],
)
rel(
    "ff_linear_pearls",
    "sv:linear_pearls",
    "same",
    lambda s: port("ff_linear_pearls", R=s["R"], edge_sep=s["e"], num_pearls=s["n"], eta=s["d"], eta_sol=0),
    lambda s: sv("linear_pearls", radius=s["R"], edge_sep=s["e"], num_pearls=s["n"], sld=s["d"], sld_solvent=0),
    [{"R": 80, "e": 350, "n": 3, "d": 1}, {"R": 20, "e": 5, "n": 10, "d": 1}],
    scale=None,
)
rel(
    "ff_teubner_strey",
    "sv:teubner_strey",
    "same (up to scale)",
    lambda s: port("ff_teubner_strey", eta=1, xi=s["xi"], d=s["d"]),
    lambda s: sv("teubner_strey", d=s["d"], xi=s["xi"]),
    [{"xi": 30, "d": 100}, {"xi": 200, "d": 50}],
    scale=None,
)
rel(
    "ff_dab_1d",
    "sv:dab",
    "H = 3/2 gives (1+q2xi2)^-2",
    lambda s: port("ff_dab_1d", xi=s["xi"], H=1.5, eta=1),
    lambda s: sv("dab", cor_length=s["xi"]),
    [{"xi": 50}],
    scale=None,
)
rel(
    "ff_ornstein_zernike",
    "sv:lorentz",
    "same",
    lambda s: port("ff_ornstein_zernike", I0=1, xi=s["xi"]),
    lambda s: sv("lorentz", cor_length=s["xi"]),
    [{"xi": 50}],
    scale=None,
)
rel(
    "ff_broad_peak",
    "sv:broad_peak",
    "same (peak part)",
    lambda s: port("ff_broad_peak", I0=10, xi=s["xi"], q0=s["q0"], m=s["m"], p=s["p"]),
    lambda s: sv(
        "broad_peak",
        porod_scale=0,
        peak_scale=10,
        correlation_length=s["xi"],
        peak_pos=s["q0"],
        width_exp=s["m"],
        shape_exp=s["p"],
    ),
    [{"xi": 50, "q0": 0.1, "m": 2, "p": 1}, {"xi": 20, "q0": 0.05, "m": 1.5, "p": 2}],
    scale=None,
)
rel(
    "ff_beaucage_exppowlaw_2",
    "sv:unified_power_Rg",
    "same (one level, k = 1)",
    lambda s: port(
        "ff_beaucage_exppowlaw_2", G=s["G"], B=s["B"], **{"Rg_i": s["Rg"], "Rg_i+1": 0, "k": 1, "P": s["P"]}
    ),
    lambda s: sv("unified_power_Rg", level=1, rg1=s["Rg"], power1=s["P"], B1=s["B"], G1=s["G"]),
    [{"Rg": 15.8, "P": 4, "B": 4.5e-6, "G": 400}, {"Rg": 100, "P": 2.2, "B": 1e-3, "G": 50}],
    scale=1,
)
rel(
    "ff_beaucage_exppowlaw",
    "ff_beaucage_exppowlaw_2",
    "special case (no substructure, k = 1)",
    lambda s: port(
        "ff_beaucage_exppowlaw", G=s["G"], B=s["B"], Gs=0, Bs=0, Rg=s["Rg"], Rsub=s["Rsub"], Rs=10, P=s["P"], Ps=4
    ),
    lambda s: port(
        "ff_beaucage_exppowlaw_2", G=s["G"], B=s["B"], **{"Rg_i": s["Rg"], "Rg_i+1": s["Rsub"], "k": 1, "P": s["P"]}
    ),
    [{"Rg": 100, "Rsub": 5, "P": 2.2, "B": 1e-3, "G": 50}],
)
rel(
    "ff_spinodal",
    "sv:spinodal",
    "same (up to scale)",
    lambda s: port("ff_spinodal", Imax=1, Qmax=s["q0"], gamma=s["g"]),
    lambda s: sv("spinodal", q_0=s["q0"], gamma=s["g"]),
    [{"q0": 0.1, "g": 3}, {"q0": 0.02, "g": 4}],
    scale=None,
)
rel(
    "ff_generalized_guinier_porod_law",
    "sv:guinier_porod",
    "special case (one Guinier regime)",
    lambda s: port("ff_generalized_guinier_porod_law", G2=1, s2=s["s"], Rg2=s["Rg"], s1=s["s"], Rg1=s["Rg"], m=s["m"]),
    lambda s: sv("guinier_porod", rg=s["Rg"], s=s["s"], porod_exp=s["m"]),
    [{"Rg": 60, "s": 1, "m": 3}, {"Rg": 30, "s": 0, "m": 4}],
    scale=None,
)
rel(
    "ff_massfractexp",
    "sv:mass_fractal",
    "special case (point particles)",
    lambda s: port("ff_massfractexp", Rg=np.sqrt(s["D"] * (s["D"] + 1) / 2) * s["xi"], D=s["D"], I0=1),
    lambda s: sv("mass_fractal", radius=1e-3, fractal_dim_mass=s["D"], cutoff_length=s["xi"]),
    [{"D": 1.9, "xi": 100}, {"D": 2.5, "xi": 30}],
    scale=None,
)
rel(
    "ff_stackdiscs",
    "sv:stacked_disks",
    "n x this; sigma_d = sigma/D",
    lambda s: port(
        "ff_stackdiscs",
        R=s["R"],
        t=s["t"],
        h=s["h"],
        n=s["n"],
        eta_c=s["c"],
        eta_l=s["l"],
        sigma=s["sg"],
        D=s["t"] + 2 * s["h"],
    ),
    lambda s: scaled(
        sv(
            "stacked_disks",
            radius=s["R"],
            thick_core=s["t"],
            thick_layer=s["h"],
            n_stacking=s["n"],
            sigma_d=s["sg"] / (s["t"] + 2 * s["h"]),
            sld_core=s["c"],
            sld_layer=s["l"],
            sld_solvent=0,
        ),
        1 / s["n"],
    ),
    [
        {"R": 150, "t": 10, "h": 10, "n": 3, "c": 4, "l": 1, "sg": 2},
        {"R": 50, "t": 20, "h": 5, "n": 1, "c": 1, "l": 2, "sg": 1},
    ],
    scale=SV,
    rtol=1e-4,
)


# ----------------------------------------------------------------------------------------------------
# Structure factors
rel = _section(rtol=1e-06, scale=1.0)
rel(
    "sq_hard_sphere__py_",
    "sv:hardsphere",
    "same",
    lambda s: port("sq_hard_sphere__py_", R=s["R"], eta=s["f"]),
    lambda s: sv("hardsphere", radius_effective=s["R"], volfraction=s["f"]),
    [{"R": 50, "f": 0.2}, {"R": 20, "f": 0.45}, {"R": 50, "f": 0.01}],
)
rel(
    "sq_sticky_hard_sphere_2",
    "sv:stickyhardsphere",
    "same (Delta = 2R eps/(1-eps))",
    lambda s: port(
        "sq_sticky_hard_sphere_2", RHS=s["R"], fp=s["f"], tau=s["tau"], Delta=2 * s["R"] * s["e"] / (1 - s["e"])
    ),
    lambda s: sv("stickyhardsphere", radius_effective=s["R"], volfraction=s["f"], perturb=s["e"], stickiness=s["tau"]),
    [{"R": 50, "f": 0.2, "e": 0.05, "tau": 0.2}, {"R": 50, "f": 0.1, "e": 0.01, "tau": 0.5}],
)
rel(
    "sq_sticky_hard_sphere",
    "sq_hard_sphere__py_",
    "limit tau -> infinity",
    lambda s: port("sq_sticky_hard_sphere", RHS=s["R"], fp=s["f"], tau=1e8),
    lambda s: port("sq_hard_sphere__py_", R=s["R"], eta=s["f"]),
    [{"R": 50, "f": 0.3}],
    rtol=1e-6,
)
rel(
    "sq_sticky_hard_sphere_2",
    "sq_sticky_hard_sphere",
    "special case Delta = 0",
    lambda s: port("sq_sticky_hard_sphere_2", RHS=s["R"], fp=s["f"], tau=s["tau"], Delta=0),
    lambda s: port("sq_sticky_hard_sphere", RHS=s["R"], fp=s["f"], tau=s["tau"]),
    [{"R": 50, "f": 0.2, "tau": 0.3}],
)
rel(
    "sq_square_well_potential",
    "sv:squarewell",
    "same",
    lambda s: port("sq_square_well_potential", RHS=s["R"], fp=s["f"], **{"epsi/kT": s["e"], "lambda": s["l"]}),
    lambda s: sv("squarewell", radius_effective=s["R"], volfraction=s["f"], welldepth=s["e"], wellwidth=s["l"]),
    [{"R": 50, "f": 0.04, "e": 1.5, "l": 1.2}, {"R": 30, "f": 0.1, "e": -0.5, "l": 1.5}],
)
rel(
    "sq_square_well_potential",
    "sq_hard_sphere__py_",
    "special case depth 0 (MSA hard sphere = PY)",
    lambda s: port("sq_square_well_potential", RHS=s["R"], fp=s["f"], **{"epsi/kT": 0.0, "lambda": 1.2}),
    lambda s: port("sq_hard_sphere__py_", R=s["R"], eta=s["f"]),
    [{"R": 50, "f": 0.2}],
    rtol=0.02,
    note="Sharma-Sharma approximation: S(0) 1.6 % off PY at depth 0 (same in sasmodels)",
)
rel(
    "sq_RMSA",
    "sv:hayter_msa",
    "same",
    lambda s: port(
        "sq_RMSA",
        RADIUS=s["R"],
        CHARGE=s["Z"],
        VOLFRACTION=s["f"],
        TEMPERATURE=s["T"],
        SALT_MOLARITY=s["c"],
        DIELECTRIC_CONST=s["e"],
    ),
    lambda s: sv(
        "hayter_msa",
        radius_effective=s["R"],
        charge=s["Z"],
        volfraction=s["f"],
        temperature=s["T"],
        concentration_salt=s["c"],
        dielectconst=s["e"],
    ),
    [
        {"R": 20.75, "Z": 19, "f": 0.0192, "T": 318.16, "c": 0.0, "e": 71.08},
        {"R": 30, "Z": 30, "f": 0.2, "T": 298, "c": 0.01, "e": 78.4},
        {"R": 15, "Z": 5, "f": 0.3, "T": 298, "c": 0.1, "e": 78.4},
    ],
    rtol=1e-5,
)
rel(
    "sq_RMSA",
    "sq_hard_sphere__py_",
    "limit charge -> 0 (MSA hard sphere = PY)",
    lambda s: port(
        "sq_RMSA",
        RADIUS=s["R"],
        CHARGE=1e-6,
        VOLFRACTION=s["f"],
        TEMPERATURE=298,
        SALT_MOLARITY=0.1,
        DIELECTRIC_CONST=78.4,
    ),
    lambda s: port("sq_hard_sphere__py_", R=s["R"], eta=s["f"]),
    [{"R": 30, "f": 0.2}],
    rtol=1e-5,
)
rel(
    "sq_two_yukawa",
    "sv:two_yukawa",
    "same (K = -k, lambda = 1/z)",
    lambda s: port(
        "sq_two_yukawa",
        R=s["R"],
        K1=-s["k1"],
        lambda1=1 / s["z1"],
        K2=-s["k2"],
        lambda2=1 / s["z2"],
        phi=s["f"],
        molarity=0,
    ),
    lambda s: sv(
        "two_yukawa", radius_effective=s["R"], volfraction=s["f"], k1=s["k1"], k2=s["k2"], z1=s["z1"], z2=s["z2"]
    ),
    [
        {"R": 50, "f": 0.1, "k1": 6, "k2": -2, "z1": 10, "z2": 2},
        {"R": 30, "f": 0.2, "k1": 2, "k2": -1, "z1": 5, "z2": 1.5},
        {"R": 50, "f": 0.1, "k1": -2, "k2": -0.01, "z1": 1 / 0.3, "z2": 2},
        {"R": 50, "f": 0.2, "k1": -1, "k2": 0.5, "z1": 3, "z2": 1},
    ],
    rtol=1e-5,
    note="before 2026-12-23 the port and the C code picked unphysical roots for the last two sets",
)
rel(
    "sq_two_yukawa",
    "sq_one_yukawa",
    "special case K2 = 0",
    lambda s: port("sq_two_yukawa", R=s["R"], K1=s["k"], lambda1=s["l"], K2=0, lambda2=0.5, phi=s["f"], molarity=0),
    lambda s: port("sq_one_yukawa", R=s["R"], K=s["k"], **{"lambda": s["l"]}, phi=s["f"], molarity=0),
    [{"R": 50, "f": 0.1, "k": 2, "l": 0.3}],
    rtol=1e-3,
    note="|K2| is raised to 1e-4 (the C clamp; 1e-3 before 2026-12-23, then 5e-3 apart)",
)
rel(
    "sq_one_yukawa",
    "sq_hard_sphere__py_",
    "special case K = 0 (MSA hard sphere = PY)",
    lambda s: port("sq_one_yukawa", R=s["R"], K=0.0, **{"lambda": 0.3}, phi=s["f"], molarity=0),
    lambda s: port("sq_hard_sphere__py_", R=s["R"], eta=s["f"]),
    [{"R": 50, "f": 0.2}],
    rtol=2e-4,
    note="|K| is raised to 1e-4 (the C clamp; 1e-3 before 2026-12-23)",
)
rel(
    "sq_hard_sphere_hard_shell_py",
    "sq_hard_sphere__py_",
    "special case Delta R = 0",
    lambda s: port("sq_hard_sphere_hard_shell_py", R=s["R"], eta=s["f"], **{"Delta R": 0.0}),
    lambda s: port("sq_hard_sphere__py_", R=s["R"], eta=s["f"]),
    [{"R": 50, "f": 0.2}],
)


# ----------------------------------------------------------------------------------------------------
# Oriented primitive objects (random orientation), BornAgain polyhedra, sasmodels polyhedra
rel = _section(rtol=1e-05, scale=1.0)
rel(
    "ff_ellipsoid_opo_random",
    "ff_triax_ellip_shell",
    "same (random orientation)",
    lambda s: opo("ff_ellipsoid_opo_random", s["a"], s["mu"], s["nu"]),
    lambda s: port(
        "ff_triax_ellip_shell",
        a=s["a"],
        b=s["mu"] * s["a"],
        c=s["nu"] * s["a"],
        t=0,
        sigma=0,
        eta_c=1,
        eta_sh=0,
        eta_sol=0,
    ),
    [{"a": 20, "mu": 1.5, "nu": 3.0}],
    q=(1e-3, 0.6),
)
rel(
    "ff_ellipsoid_opo_random",
    "ff_sphere",
    "special case mu = nu = 1",
    lambda s: opo("ff_ellipsoid_opo_random", s["a"]),
    lambda s: port("ff_sphere", R=s["a"], eta=1),
    [{"a": 30}],
    q=(1e-3, 0.6),
)
rel(
    "ff_superellipsoid_opo_random",
    "ff_ellipsoid_opo_random",
    "special case eps1 = eps2 = 1",
    lambda s: opo("ff_superellipsoid_opo_random", s["a"], s["mu"], s["nu"], eps_1=1.0, eps_2=1.0),
    lambda s: opo("ff_ellipsoid_opo_random", s["a"], s["mu"], s["nu"]),
    [{"a": 20, "mu": 1.5, "nu": 2.0}],
    q=(1e-3, 0.6),
)
rel(
    "ff_superellipsoid_opo_random",
    "sv:superball",
    "same (superball: eps1 = eps2 = 1/p, a = edge/2)",
    lambda s: opo("ff_superellipsoid_opo_random", s["L"] / 2, eps_1=1 / s["p"], eps_2=1 / s["p"]),
    lambda s: sv("superball", length_a=s["L"], exponent_p=s["p"], sld=1, sld_solvent=0),
    [{"L": 50, "p": 2.5}, {"L": 40, "p": 1.0}],
    scale=SV,
    q=(1e-3, 0.2),
    rtol=1.5e-3,
    note="sasmodels' quadrature: 2-7e-3 at qL ~ 20, also for p = 1 (sphere)",
)
rel(
    "ff_superquadrics_opo_random",
    "ff_superellipsoid_opo_random",
    "same (p = eps2, q = eps1)",
    lambda s: opo("ff_superquadrics_opo_random", s["a"], s["mu"], s["nu"], p=s["e2"], q=s["e1"]),
    lambda s: opo("ff_superellipsoid_opo_random", s["a"], s["mu"], s["nu"], eps_1=s["e1"], eps_2=s["e2"]),
    [{"a": 20, "mu": 1.2, "nu": 1.6, "e1": 0.5, "e2": 0.8}],
    q=(1e-3, 0.6),
)
rel(
    "ff_superegg_opo_random",
    "ff_sphere",
    "special case eps = 1, mu = nu = 1",
    lambda s: opo("ff_superegg_opo_random", s["a"], eps1=1.0),
    lambda s: port("ff_sphere", R=s["a"], eta=1),
    [{"a": 30}],
    q=(1e-3, 0.6),
)
rel(
    "ff_cylinder_opo_random",
    "ff_cylinder",
    "same (R = a, L = 2 nu a)",
    lambda s: opo("ff_cylinder_opo_random", s["R"], 1.0, s["L"] / (2 * s["R"])),
    lambda s: port("ff_cylinder", R=s["R"], L=s["L"], eta=1),
    [{"R": 20, "L": 200}, {"R": 50, "L": 40}],
    q=(1e-3, 0.5),
)
rel(
    "ff_parallelepiped_opo_random",
    "ff_parallelepiped_abc",
    "same (half edges)",
    lambda s: opo("ff_parallelepiped_opo_random", s["A"] / 2, s["B"] / s["A"], s["C"] / s["A"]),
    lambda s: port("ff_parallelepiped_abc", A=s["A"], B=s["B"], C=s["C"], eta=1),
    [{"A": 30, "B": 50, "C": 120}],
    q=(1e-3, 0.5),
)
rel(
    "ff_hexahedra__opo_random_",
    "ff_ba_plat_cube",
    "same (edge a)",
    lambda s: opo("ff_hexahedra__opo_random_", s["a"]),
    lambda s: port("ff_ba_plat_cube", a=s["a"], eta=1),
    [{"a": 40}],
    q=(1e-3, 0.6),
)
rel(
    "ff_ba_box",
    "ff_parallelepiped_abc",
    "same",
    lambda s: port("ff_ba_box", L=s["A"], W=s["B"], H=s["C"], eta=1),
    lambda s: port("ff_parallelepiped_abc", A=s["A"], B=s["B"], C=s["C"], eta=1),
    [{"A": 30, "B": 50, "C": 120}],
    q=(1e-3, 0.5),
)
rel(
    "ff_ba_plat_cube",
    "sv:rectangular_prism",
    "same (cube)",
    lambda s: port("ff_ba_plat_cube", a=s["a"], eta=1),
    lambda s: sv("rectangular_prism", length_a=s["a"], b2a_ratio=1, c2a_ratio=1, sld=1, sld_solvent=0),
    [{"a": 40}],
    scale=SV,
    q=(1e-3, 0.6),
    rtol=1e-4,
)
rel(
    "ff_octahedra__opo_random_",
    "ff_ba_plat_octahedron",
    "same (edge a)",
    lambda s: opo("ff_octahedra__opo_random_", s["a"]),
    lambda s: port("ff_ba_plat_octahedron", a=s["a"], eta=1),
    [{"a": 40}],
    q=(1e-3, 0.6),
)
rel(
    "ff_ba_plat_octahedron",
    "sv:truncated_octahedron",
    "same (truncation 0, edge = sqrt2 radius_a)",
    lambda s: port("ff_ba_plat_octahedron", a=np.sqrt(2) * s["r"], eta=1),
    lambda s: sv("truncated_octahedron", radius_a=s["r"], b2a_ratio=1, c2a_ratio=1, truncation=0, sld=1, sld_solvent=0),
    [{"r": 30}],
    scale=SV,
    q=(1e-3, 0.6),
    rtol=1e-4,
)
rel(
    "ff_ba_octahedron",
    "ff_ba_plat_octahedron",
    "same",
    lambda s: port("ff_ba_octahedron", a=s["a"], eta=1),
    lambda s: port("ff_ba_plat_octahedron", a=s["a"], eta=1),
    [{"a": 40}],
    q=(1e-3, 0.6),
)
rel(
    "ff_icosahedra__opo_random_",
    "ff_ba_plat_icosahedron",
    "same (edge a)",
    lambda s: opo("ff_icosahedra__opo_random_", s["a"]),
    lambda s: port("ff_ba_plat_icosahedron", a=s["a"], eta=1),
    [{"a": 30}],
    q=(1e-3, 0.6),
)
rel(
    "ff_ba_icosahedron",
    "ff_ba_plat_icosahedron",
    "same",
    lambda s: port("ff_ba_icosahedron", a=s["a"], eta=1),
    lambda s: port("ff_ba_plat_icosahedron", a=s["a"], eta=1),
    [{"a": 30}],
    q=(1e-3, 0.6),
)
rel(
    "ff_ba_dodecahedron",
    "ff_ba_plat_dodecahedron",
    "same",
    lambda s: port("ff_ba_dodecahedron", a=s["a"], eta=1),
    lambda s: port("ff_ba_plat_dodecahedron", a=s["a"], eta=1),
    [{"a": 30}],
    q=(1e-3, 0.6),
)
rel(
    "ff_tetrahedra__opo_random_",
    "ff_ba_plat_tetrahedron",
    "same (regular: a = edge/2, tilt = atan(2 sqrt2))",
    lambda s: opo(
        "ff_tetrahedra__opo_random_",
        s["E"] / 2,
        tilt=np.degrees(np.arctan(2 * np.sqrt(2))),
        H_R=2 * np.sqrt(2) / np.sqrt(3),
    ),
    lambda s: port("ff_ba_plat_tetrahedron", a=s["E"], eta=1),
    [{"E": 50}],
    q=(1e-3, 0.6),
)
rel(
    "ff_ba_plat_tetrahedron",
    "sv:tetrahedron",
    "same (edge = sqrt(8/3) circumradius)",
    lambda s: port("ff_ba_plat_tetrahedron", a=np.sqrt(8 / 3) * s["r"], eta=1),
    lambda s: sv("tetrahedron", radius=s["r"], sld=1, sld_solvent=0),
    [{"r": 40}],
    scale=SV,
    q=(1e-3, 0.6),
    rtol=5e-4,
    note="sasmodels' quadrature: 2.2e-4 at high q",
)
rel(
    "ff_ba_tetrahedron",
    "ff_ba_plat_tetrahedron",
    "same",
    lambda s: port("ff_ba_tetrahedron", a=s["a"], eta=1),
    lambda s: port("ff_ba_plat_tetrahedron", a=s["a"], eta=1),
    [{"a": 50}],
    q=(1e-3, 0.6),
)
rel(
    "ff_pyramid4_opo_random",
    "ff_ba_pyramid4",
    "same (a = base/2, H_R = 2H/base)",
    lambda s: opo("ff_pyramid4_opo_random", s["b"] / 2, tilt=s["al"], H_R=2 * s["H"] / s["b"]),
    lambda s: port("ff_ba_pyramid4", a=s["b"], H=s["H"], dihedral_deg=s["al"], eta=1),
    [{"b": 60, "H": 20, "al": 60.0}],
    q=(1e-3, 0.6),
)
rel(
    "ff_ba_prism6",
    "sv:prism",
    "same (n = 6, R_ave^2 = 3 sqrt3 a^2/(2 pi))",
    lambda s: port("ff_ba_prism6", a=s["a"], H=s["H"], eta=1),
    lambda s: sv(
        "prism",
        n_sides=6,
        radius_average=np.sqrt(3 * np.sqrt(3) / (2 * np.pi)) * s["a"],
        length=s["H"],
        sld=1,
        sld_solvent=0,
    ),
    [{"a": 30, "H": 100}],
    scale=SV,
    q=(1e-3, 0.5),
    rtol=3e-3,
    note="sasmodels' quadrature: 2e-3 at high q",
)
rel(
    "ff_ba_prism_hexagonal",
    "ff_ba_prism6",
    "same",
    lambda s: port("ff_ba_prism_hexagonal", a=s["a"], H=s["H"], eta=1),
    lambda s: port("ff_ba_prism6", a=s["a"], H=s["H"], eta=1),
    [{"a": 30, "H": 100}],
    q=(1e-3, 0.5),
)
rel(
    "ff_ba_prism3",
    "ff_ba_prism_triangular",
    "same",
    lambda s: port("ff_ba_prism3", a=s["a"], H=s["H"], eta=1),
    lambda s: port("ff_ba_prism_triangular", a=s["a"], H=s["H"], eta=1),
    [{"a": 30, "H": 100}],
    q=(1e-3, 0.5),
)


# ----------------------------------------------------------------------------------------------------
# SasView marketplace models
rel = _section(rtol=1e-06, scale=1.0)
rel(
    "ff_broad_peak",
    "mp:sasfit_broad_peak",
    "same",
    lambda s: port("ff_broad_peak", I0=10, xi=s["xi"], q0=s["q0"], m=s["m"], p=s["p"]),
    lambda s: svp("sasfit_broad_peak", I0=10, XI=s["xi"], Q0=s["q0"], M=s["m"], P=s["p"]),
    [{"xi": 50, "q0": 0.01, "m": 2, "p": 1}, {"xi": 20, "q0": 0.05, "m": 1.5, "p": 2}],
    scale=None,
)
rel(
    "ff_coreshellmicrogel",
    "mp:sasfit_coreshellmicrogel",
    "same",
    lambda s: port(
        "ff_coreshellmicrogel",
        W_core=s[0],
        sigma_core=s[1],
        W_sh=s[2],
        **{"sigma_sh,in": s[3]},
        D=s[4],
        sigma_out=s[5],
        eta_core=s[6],
        eta_shell=s[7],
        eta_sol=s[8],
    ),
    lambda s: svp(
        "sasfit_coreshellmicrogel",
        W_CORE=s[0],
        SIGMA_CORE=s[1],
        W_SH=s[2],
        SIGMA_SHIN=s[3],
        D=s[4],
        SIGMA_OUT=s[5],
        ETA_CORE=s[6],
        ETA_SHELL=s[7],
        ETA_SOL=s[8],
    ),
    [(100, 30, 40, 30, 30, 40, 3.5, 2.5, 1.0), (50, 5, 20, 10, 5, 8, 1.0, 2.0, 0.0)],
    scale=None,
)
rel(
    "ff_generalized_guinier_porod_law",
    "mp:general_guinier_porod",
    "same",
    lambda s: port(
        "ff_generalized_guinier_porod_law", G2=1, s2=s["s2"], Rg2=s["R2"], s1=s["s1"], Rg1=s["R1"], m=s["m"]
    ),
    lambda s: svp("general_guinier_porod", rg2=s["R2"], s2=s["s2"], rg1=s["R1"], s1=s["s1"], porod_exp=s["m"]),
    [{"R2": 100, "s2": 0, "R1": 10, "s1": 1, "m": 3}, {"R2": 300, "s2": 0.5, "R1": 20, "s1": 2, "m": 4}],
    scale=None,
)
rel(
    "ff_benoitstar",
    "mp:star_polymer_v2",
    "same (its rg is Rg despite the unit Ang^2)",
    lambda s: port("ff_benoitstar", I0=1, Rg=s["Rg"], f=s["f"]),
    lambda s: svp("star_polymer_v2", rg=s["rg"], arms=s["f"]),
    [{"Rg": 10, "rg": 10, "f": 3}, {"Rg": 30, "rg": 30, "f": 5}],
    scale=None,
)
rel(
    "ff_gauss_exvol_star",
    "mp:star_excl_vol",
    "same (Rg = b n^nu / sqrt((2nu+1)(2nu+2)))",
    lambda s: port(
        "ff_gauss_exvol_star",
        I0=1,
        Rg=s["b"] * s["n"] ** s["nu"] / np.sqrt((2 * s["nu"] + 1) * (2 * s["nu"] + 2)),
        nu=s["nu"],
        f=s["f"],
    ),
    lambda s: svp("star_excl_vol", nu=s["nu"], f=s["f"], b=s["b"], n=s["n"], sldp=1.4, slds=6.7),
    [{"nu": 0.5, "f": 3, "b": 7, "n": 30}, {"nu": 0.588, "f": 6, "b": 10, "n": 200}],
    scale=None,
)
rel(
    "ff_ba_plat_octahedron",
    "mp:octahedron_truncated",
    "special case t = 1 (no truncation)?",
    lambda s: port("ff_ba_plat_octahedron", a=np.sqrt(2) * s["r"], eta=1),
    lambda s: svp("octahedron_truncated", length_a=s["r"], b2a_ratio=1, c2a_ratio=1, t=1.0, sld=1, sld_solvent=0),
    [{"r": 30}],
    scale=None,
    rtol=1e-4,
)
rel(
    "ff_cylinder",
    "mp:long_cylinder",
    "same (501-point quadrature)",
    lambda s: port("ff_cylinder", R=s["R"], L=s["L"], eta=1),
    lambda s: svp("long_cylinder", radius=s["R"], length=s["L"], sld=1, sld_solvent=0),
    [{"R": 20, "L": 4000}],
    q=(1e-2, 0.5),
    scale=None,
    rtol=1e-2,
)


# ----------------------------------------------------------------------------------------------------
# Micelles: parametrisations, sasmodels and marketplace
rel = _section(rtol=1e-08, scale=1.0)
M = {"R": 40.0, "n": 0.02, "Vb": 4000.0, "ec": 2.0, "eb": 1.5, "es": 0.5, "x": 0.1, "Rg": 10.0, "d": 1.0}


def common(s):
    return {
        "V_brush": s["Vb"],
        "eta_core": s["ec"],
        "eta_brush": s["eb"],
        "eta_solv": s["es"],
        "xsolv_core": s["x"],
        "Rg": s["Rg"],
        "d": s["d"],
    }


def N_sph(s):
    return 4 * np.pi * s["R"] ** 2 * s["n"]


def Vc_sph(s):
    return 4 / 3 * np.pi * s["R"] ** 3 * (1 - s["x"]) / N_sph(s)


rel(
    "ff_sphere_chains_rw__nagg",
    "ff_sphere_chains_rw_",
    "same parametrisation (N = 4 pi R^2 n_agg)",
    lambda s: port("ff_sphere_chains_rw__nagg", Nagg=N_sph(s), V_core=Vc_sph(s), **common(s)),
    lambda s: port("ff_sphere_chains_rw_", R_core=s["R"], n_agg=s["n"], **common(s)),
    [M],
)
rel(
    "ff_sphere_chains_rw__rc",
    "ff_sphere_chains_rw_",
    "same parametrisation",
    lambda s: port("ff_sphere_chains_rw__rc", R_core=s["R"], V_core=Vc_sph(s), **common(s)),
    lambda s: port("ff_sphere_chains_rw_", R_core=s["R"], n_agg=s["n"], **common(s)),
    [M],
)
rel(
    "ff_sphere_chains_rw_",
    "sv:polymer_micelle",
    "same (x_solv = 0)",
    lambda s: port("ff_sphere_chains_rw_", R_core=s["R"], n_agg=s["n"], **{**common(s), "xsolv_core": 0.0}),
    lambda s: sv(
        "polymer_micelle",
        ndensity=1.0,
        v_core=4 / 3 * np.pi * s["R"] ** 3 / N_sph(s),
        v_corona=s["Vb"],
        sld_solvent=s["es"],
        sld_core=s["ec"],
        sld_corona=s["eb"],
        radius_core=s["R"],
        rg=s["Rg"],
        d_penetration=s["d"],
        n_aggreg=N_sph(s),
    ),
    [M, {**M, "R": 60.0, "n": 0.01, "d": 0.5}],
    scale=None,
    rtol=1e-6,
)
rel(
    "ff_sphere_chains_rw_",
    "mp:spherical_micelle",
    "same",
    lambda s: port("ff_sphere_chains_rw_", R_core=s["R"], n_agg=s["n"], **common(s)),
    lambda s: svp(
        "spherical_micelle",
        v_core=Vc_sph(s),
        v_corona=s["Vb"],
        sld_solvent=s["es"],
        sld_core=s["ec"],
        sld_corona=s["eb"],
        radius_core=s["R"],
        rg=s["Rg"],
        d_penetration=s["d"],
        x_solv=s["x"],
    ),
    [M],
    scale=None,
    rtol=1e-6,
)
rel(
    "ff_ell_chains_rw_",
    "ff_sphere_chains_rw_",
    "special case epsilon = 1",
    lambda s: port("ff_ell_chains_rw_", R_core=s["R"], n_agg=s["n"], **common(s), epsilon=1.0),
    lambda s: port("ff_sphere_chains_rw_", R_core=s["R"], n_agg=s["n"], **common(s)),
    [M],
    rtol=1e-6,
)


def N_cyl(s):
    return s["n"] * (2 * np.pi * s["R"] * s["H"] + 2 * np.pi * s["R"] ** 2)


def Vc_cyl(s):
    return np.pi * s["R"] ** 2 * s["H"] * (1 - s["x"]) / N_cyl(s)


C = {**M, "R": 30.0, "H": 200.0}
rel(
    "ff_cyl_chains_rw__nagg",
    "ff_cyl_chains_rw_",
    "same parametrisation",
    lambda s: port("ff_cyl_chains_rw__nagg", Nagg=N_cyl(s), V_core=Vc_cyl(s), **common(s), H=s["H"]),
    lambda s: port("ff_cyl_chains_rw_", R_core=s["R"], n_agg=s["n"], **common(s), H=s["H"]),
    [C],
    rtol=1e-6,
)
rel(
    "ff_cyl_chains_rw__rc",
    "ff_cyl_chains_rw_",
    "same parametrisation",
    lambda s: port("ff_cyl_chains_rw__rc", R_core=s["R"], V_core=Vc_cyl(s), **common(s), H=s["H"]),
    lambda s: port("ff_cyl_chains_rw_", R_core=s["R"], n_agg=s["n"], **common(s), H=s["H"]),
    [C],
    rtol=1e-6,
)
rel(
    "ff_cyl_chains_rw_",
    "mp:cylindrical_micelle",
    "same?",
    lambda s: port("ff_cyl_chains_rw_", R_core=s["R"], n_agg=s["n"], **common(s), H=s["H"]),
    lambda s: svp(
        "cylindrical_micelle",
        v_core=Vc_cyl(s),
        v_corona=s["Vb"],
        sld_solvent=s["es"],
        sld_core=s["ec"],
        sld_corona=s["eb"],
        radius_core=s["R"],
        length_core=s["H"],
        rg=s["Rg"],
        d_penetration=s["d"],
        x_solv=s["x"],
    ),
    [C],
    scale=None,
    rtol=1e-4,
)


# ----------------------------------------------------------------------------------------------------
# pySCAtter shapes (normalised P(q))
rel = _section(rtol=1e-05, scale=None)
rel(
    "scatter:Sphere",
    "ff_sphere",
    "same",
    lambda s: sc(S.Sphere(s["R"])),
    lambda s: port("ff_sphere", R=s["R"], eta=1),
    [{"R": 30}],
)
rel(
    "scatter:Ellipsoid",
    "ff_spheroid_nu",
    "same (R_eq = R, nu)",
    lambda s: sc(S.Ellipsoid(s["R"], s["nu"])),
    lambda s: port("ff_spheroid_nu", nu=s["nu"], R_equatorial=s["R"], eta_core=1, eta_solv=0),
    [{"R": 20, "nu": 0.5}, {"R": 15, "nu": 3.0}],
)
rel(
    "scatter:TriaxialEllipsoid",
    "ff_triax_ellip_shell",
    "same (a = R, b = bR, c = cR)",
    lambda s: sc(S.TriaxialEllipsoid(s["R"], s["b"], s["c"])),
    lambda s: port(
        "ff_triax_ellip_shell",
        a=s["R"],
        b=s["b"] * s["R"],
        c=s["c"] * s["R"],
        t=0,
        sigma=0,
        eta_c=1,
        eta_sh=0,
        eta_sol=0,
    ),
    [{"R": 20, "b": 1.5, "c": 3.0}],
)
rel(
    "scatter:Cylinder",
    "ff_cylinder",
    "same (L = 2 nu R)",
    lambda s: sc(S.Cylinder(s["R"], s["nu"])),
    lambda s: port("ff_cylinder", R=s["R"], L=2 * s["nu"] * s["R"], eta=1),
    [{"R": 20, "nu": 3.0}, {"R": 40, "nu": 0.1}],
)
rel(
    "scatter:Parallelepiped",
    "ff_parallelepiped_abc",
    "same (edges 2R, 2bR, 2cR)",
    lambda s: sc(S.Parallelepiped(s["R"], s["b"], s["c"])),
    lambda s: port("ff_parallelepiped_abc", A=2 * s["R"], B=2 * s["b"] * s["R"], C=2 * s["c"] * s["R"], eta=1),
    [{"R": 15, "b": 1.5, "c": 2.5}, {"R": 20, "b": 1, "c": 1}],
)
rel(
    "scatter:Superball",
    "ff_superellipsoid_opo_random",
    "same (eps1 = eps2 = 2/p)",
    lambda s: sc(SE.Superball(s["R"], s["p"], s["b"], s["c"], xmax=12.0)),
    lambda s: opo("ff_superellipsoid_opo_random", s["R"], s["b"], s["c"], eps_1=2 / s["p"], eps_2=2 / s["p"]),
    [
        {"R": 1.0, "p": 2.0, "b": 1, "c": 1},
        {"R": 1.0, "p": 4.0, "b": 1, "c": 1},
        {"R": 1.0, "p": 3.0, "b": 1.3, "c": 2.0},
    ],
    q=(1e-2, 8.0),
    rtol=5e-3,
    note="pySCAtter's tables (dx = 0.1): 4e-3 in the minima",
)
rel(
    "scatter:SuperEllipsoid",
    "ff_superellipsoid_opo_random",
    "same (k = 2/eps1, alpha = 0, elliptical cross-section)",
    lambda s: sc(SE.SuperEllipsoid(s["R"], s["b"], s["nu"], s["k"], 0.0)),
    lambda s: opo("ff_superellipsoid_opo_random", s["R"], s["b"], s["nu"], eps_1=2 / s["k"], eps_2=1.0),
    [{"R": 20, "b": 1.0, "nu": 2.0, "k": 2.0}, {"R": 20, "b": 1.5, "nu": 1.5, "k": 4.0}],
    q=(1e-3, 0.5),
    rtol=1e-4,
)
rel(
    "scatter:LensDumbbell",
    "ff_superellipsoid_opo_random",
    "alpha = 0 is the superellipsoid",
    lambda s: sc(SE.LensDumbbell(s["R"], s["nu"], 0.0, s["k"])),
    lambda s: opo("ff_superellipsoid_opo_random", s["R"], 1.0, s["nu"], eps_1=2 / s["k"], eps_2=1.0),
    [{"R": 20, "nu": 1.5, "k": 3.0}],
    q=(1e-3, 0.5),
    rtol=1e-4,
)
rel(
    "scatter:CoreShellSphere",
    "ff_spherical_shell_iii",
    "same",
    lambda s: sc(CS.CoreShellSphere(s["R"], [s["p"], 1.0], [s["rc"], s["rs"]])),
    lambda s: port("ff_spherical_shell_iii", R=s["p"] * s["R"], dR=(1 - s["p"]) * s["R"], eta1=s["rc"], eta2=s["rs"]),
    [{"R": 30, "p": 0.6, "rc": 1.0, "rs": 0.4}, {"R": 30, "p": 0.8, "rc": -1.0, "rs": 0.4}],
)
rel(
    "scatter:CoreShellSphere",
    "ff_sphere_with_3_shells",
    "same (four layers)",
    lambda s: sc(CS.CoreShellSphere(s["R"], [0.4, 0.6, 0.8, 1.0], [1.0, 0.3, -0.5, 0.7], rho_solvent=0.1)),
    lambda s: port(
        "ff_sphere_with_3_shells",
        R_core=0.4 * s["R"],
        t_sh1=0.2 * s["R"],
        t_sh2=0.2 * s["R"],
        t_sh3=0.2 * s["R"],
        eta_core=1.0,
        eta_sh1=0.3,
        eta_sh2=-0.5,
        eta_sh3=0.7,
        eta_sol=0.1,
    ),
    [{"R": 40}],
)


# ----------------------------------------------------------------------------------------------------
# Peaks, necklace, vesicle, worm-like chains, mass fractal vs sasmodels
rel = _section(rtol=1e-06, scale=None)
rel(
    "peak_gaussian_amplitude",
    "sv:gaussian_peak",
    "same (width = sigma)",
    lambda s: port("peak_gaussian_amplitude", A=1, center=s["q0"], width=s["w"], backgr=0),
    lambda s: sv("gaussian_peak", peak_pos=s["q0"], sigma=s["w"]),
    [{"q0": 0.05, "w": 0.005}],
    q=(0.01, 0.1),
)
rel(
    "peak_lorentzian_amplitude",
    "sv:peak_lorentz",
    "same (width = HWHM)",
    lambda s: port("peak_lorentzian_amplitude", A=1, center=s["q0"], width=s["w"], backgr=0),
    lambda s: sv("peak_lorentz", peak_pos=s["q0"], peak_hwhm=s["w"]),
    [{"q0": 0.05, "w": 0.005}],
    q=(0.01, 0.1),
)
rel(
    "ff_pearl_necklace",
    "sv:pearl_necklace",
    "same (thin string)",
    lambda s: port(
        "ff_pearl_necklace",
        R=s["R"],
        l=s["l"],
        beta_r=np.pi / 4 * s["t"] ** 2 * s["l"] * s["er"],
        beta_s=4 / 3 * np.pi * s["R"] ** 3 * s["es"],
        Np=s["n"],
    ),
    lambda s: sv(
        "pearl_necklace",
        radius=s["R"],
        edge_sep=s["l"],
        thick_string=s["t"],
        num_pearls=s["n"],
        sld=s["es"],
        sld_string=s["er"],
        sld_solvent=0,
    ),
    [{"R": 80, "l": 350, "t": 2.5, "n": 3, "es": 1, "er": 1}, {"R": 40, "l": 100, "t": 10, "n": 5, "es": 1, "er": 3}],
    rtol=1e-2,
    note="sasmodels' Si(x) is a 0.1 %-approximation (0.7 % in the rod term); the port is exact, see below",
)
rel(
    "ff_bilayered_vesicle",
    "sv:core_multi_shell",
    "same (core = solvent, head/tail/head shells)",
    lambda s: port(
        "ff_bilayered_vesicle", R_c=s["Rc"], t_h=s["th"], t_t=s["tt"], eta_sol=s["es"], eta_h=s["eh"], eta_t=s["et"]
    ),
    lambda s: sv(
        "core_multi_shell",
        sld_core=s["es"],
        radius=s["Rc"],
        sld_solvent=s["es"],
        n=3,
        sld1=s["eh"],
        thickness1=s["th"],
        sld2=s["et"],
        thickness2=s["tt"],
        sld3=s["eh"],
        thickness3=s["th"],
    ),
    [{"Rc": 200, "th": 8, "tt": 30, "es": 6.3, "eh": 2.0, "et": -0.4}],
)
rel(
    "ff_worms_ps3_",
    "sv:flexible_cylinder",
    "same chain (thin cylinder, excluded volume)",
    lambda s: port("ff_worms_ps3_", lb=s["b"], L=s["L"], exvol=1, I0=1),
    lambda s: sv("flexible_cylinder", length=s["L"], kuhn_length=s["b"], radius=0.01, sld=1, sld_solvent=0),
    [{"L": 1000, "b": 100}, {"L": 5000, "b": 50}],
    rtol=2e-2,
    note="exponent of alpha^2: 0.170 (Pedersen & Schurtenberger) here, 0.176 (Chen et al.) in sasmodels",
)
rel(
    "sq_mass_fractal__exp_cut_off_ * ff_sphere",
    "sv:fractal",
    "same (Teixeira)",
    lambda s: mul(
        port("sq_mass_fractal__exp_cut_off_", r0=s["r0"], xi=s["xi"], D=s["D"]), port("ff_sphere", R=s["r0"], eta=1)
    ),
    lambda s: sv(
        "fractal", volfraction=0.05, radius=s["r0"], fractal_dim=s["D"], cor_length=s["xi"], sld_block=1, sld_solvent=0
    ),
    [{"r0": 5, "xi": 100, "D": 2.0}, {"r0": 20, "xi": 500, "D": 2.5}],
)


# ----------------------------------------------------------------------------------------------------
# Lamellar stacks and paracrystals, P'(q) of thin objects, spheres with radial profiles (2026-12-23)
rel = _section(rtol=1e-12, scale=1.0)
for _f, _third in (("sq_paracrystalline", "Delta"), ("sq_thermaldisorder", "Delta"), ("sq_modifiedcaille", "eta")):
    rel(
        _f,
        "sq_perfect_ordered",
        "no disorder",
        lambda s, _f=_f, _third=_third: port(_f, N=s["N"], d=s["d"], **{_third: 0.0}, Nu=s["nu"]),
        lambda s: port("sq_perfect_ordered", N=s["N"], d=s["d"], Nu=s["nu"]),
        [{"N": 10, "d": 50, "nu": 0.0}, {"N": 3.6, "d": 20, "nu": 0.5}],
    )
rel(
    "sq_paracrystalline",
    "sq_paracrystal_1d_aligned",
    "N x 1D paracrystal along Q (integer N)",
    lambda s: port("sq_paracrystalline", N=s["N"], d=s["d"], Delta=s["D"]),
    lambda s: scaled(port("sq_paracrystal_1d_aligned", D=s["d"], sigma=s["D"], N=s["N"], theta=0.0, psi=0.0), s["N"]),
    [{"N": 10, "d": 50, "D": 3.0}, {"N": 4, "d": 20, "D": 1.0}],
    rtol=1e-11,
)
rel(
    "sq_perfect_ordered",
    "sq_paracrystal_orig_1d_aligned",
    "N x 1D paracrystal with sigma = 0 along Q",
    lambda s: port("sq_perfect_ordered", N=s["N"], d=s["d"]),
    lambda s: scaled(port("sq_paracrystal_orig_1d_aligned", D=s["d"], sigma=0.0, N=s["N"], theta=0.0), s["N"]),
    [{"N": 7, "d": 40}],
    rtol=1e-10,
)
rel(
    "sq_clusteryukawa",
    "sq_one_yukawa * sq_paracrystal_1d_random",
    "product",
    lambda s: port("sq_clusteryukawa", R=10, K=s["K"], **{"lambda": 0.5}, phi=0.1, molarity=0, D=40, n=s["n"], Delta=5),
    lambda s: mul(
        port("sq_one_yukawa", R=10, K=s["K"], **{"lambda": 0.5}, phi=0.1, molarity=0),
        port("sq_paracrystal_1d_random", D=40, sigma=5, N=s["n"]),
    ),
    [{"K": 1.0, "n": 4}, {"K": -2.0, "n": 2.5}],
)
rel(
    "ff_paracryst_hex_cyl_perp",
    "ff_pcs_homogeneouscyl",
    "no lattice order (Z = 1); 1/4 before 2026-12-24 (amplitude without the factor 2)",
    lambda s: port("ff_paracryst_hex_cyl_perp", R=s["R"], dR_ratio=0.0, a=15, da_ratio=50.0, **{"version(SQ)": 1.0}),
    lambda s: port("ff_pcs_homogeneouscyl", R=s["R"], eta_core=1, eta_sol=0),
    [{"R": 5}],
    q=(1e-2, 3.0),
    rtol=1e-6,
    note="Z(q) = 1 to 3e-7 at q = 0.01 for da_ratio = 50",
)
rel(
    "sq_p__q___thin_ellipsoidal_shell",
    "sq_p__q___thin_spherical_shell",
    "epsilon = 1",
    lambda s: port("sq_p__q___thin_ellipsoidal_shell", R=50, epsilon=1.0, sigma_R=s["sig"]),
    lambda s: port("sq_p__q___thin_spherical_shell", R=50, sigma=s["sig"]),
    [{"sig": 0.0}, {"sig": 0.2}],
    rtol=1e-13,
)
rel(
    "sq_p__q___thin_ellipsoidal_shell",
    "ff_ellipsoidal_shell_0 / t^2",
    "thin limit, t = 1e-5",
    lambda s: port("sq_p__q___thin_ellipsoidal_shell", R=50, epsilon=s["eps"], sigma_R=0),
    lambda s: scaled(port("ff_ellipsoidal_shell_0", R_polar=50 * s["eps"], R_equatorial=50, t=1e-5, eta_core=0,
                          eta_shell=1, eta_solv=0), 1e10),
    [{"eps": 0.5}, {"eps": 2.0}],
    rtol=5e-6,
    note="the difference is proportional to t",
)
rel(
    "sq_p__q___thin_spherical_shell",
    "ff_hollow_sphere / dR^2",
    "thin limit, dR = 1e-5",
    lambda s: port("sq_p__q___thin_spherical_shell", R=50, sigma=0),
    lambda s: scaled(port("ff_hollow_sphere", R=50, dR=1e-5, eta=1), 1e10),
    [{}],
    rtol=1e-4,
    note="the difference is proportional to dR (3.7e-5 at dR = 1e-5 in the minima)",
)
rel(
    "sq_p__q___thin_disc",
    "ff_disc",
    "sigma = 0",
    lambda s: port("sq_p__q___thin_disc", R=s["R"], sigma=0),
    lambda s: port("ff_disc", R=s["R"], eta=1),
    [{"R": 50}, {"R": 5}],
)
rel(
    "sq_p__q___rod",
    "ff_rod",
    "sigma = 0",
    lambda s: port("sq_p__q___rod", L=s["L"], sigma=0),
    lambda s: port("ff_rod", L=s["L"], eta=1),
    [{"L": 50}, {"L": 500}],
)
_PLATE = lambda s: port("ff_pcs_homogeneousplate", t=4, sigma_t=s["st"], eta_L=1, eta_solv=0.2)
rel(
    "ff_disc_sd_homoxs",
    "sq_p__q___thin_disc * ff_pcs_homogeneousplate",
    "decoupling",
    lambda s: port("ff_disc_sd_homoxs", t=4, sigma_t=s["st"], R0=50, sigma_R0=s["sr"], eta_l=1, eta_sol=0.2),
    lambda s: mul(port("sq_p__q___thin_disc", R=50, sigma=s["sr"]), _PLATE(s)),
    [{"st": 0.0, "sr": 0.0}, {"st": 0.2, "sr": 0.2}],
)
rel(
    "ff_ellsh_sd_homoxs",
    "sq_p__q___thin_ellipsoidal_shell * ff_pcs_homogeneousplate",
    "decoupling",
    lambda s: port("ff_ellsh_sd_homoxs", t=4, sigma_t=s["st"], R0=50, sigma_R0=s["sr"], epsilon=0.6, eta_l=1,
                   eta_sol=0.2),
    lambda s: mul(port("sq_p__q___thin_ellipsoidal_shell", R=50, epsilon=0.6, sigma_R=s["sr"]), _PLATE(s)),
    [{"st": 0.0, "sr": 0.0}, {"st": 0.1, "sr": 0.1}],
)
rel(
    "ff_cylsh_sd_homoxs",
    "sq_p__q___thin_hollow_cylinder * ff_pcs_homogeneousplate",
    "decoupling",
    lambda s: port("ff_cylsh_sd_homoxs", t=4, sigma_t=s["st"], R=50, sigma_R=s["sr"], H=100, sigma_H=s["sr"], eta_l=1,
                   eta_sol=0.2),
    lambda s: mul(port("sq_p__q___thin_hollow_cylinder", R=50, sigma_R=s["sr"], H=100, sigma_H=s["sr"]), _PLATE(s)),
    [{"st": 0.0, "sr": 0.0}, {"st": 0.1, "sr": 0.1}],
)
rel(
    "ff_pcs_ellcylsh",
    "ff_pcs_homogeneouscyl",
    "epsilon = 1 and t0 = 0, or eta_shell = eta_solv",
    lambda s: port("ff_pcs_ellcylsh", R0=5, sigma_R0=s["sr"], epsilon=1, t0=s["t"], eta_core=1, eta_shell=s["es"],
                   eta_solv=0),
    lambda s: port("ff_pcs_homogeneouscyl", R=5, sigma_R=s["sr"], eta_core=1, eta_sol=0),
    [{"t": 0.0, "es": 0.5, "sr": 0.0}, {"t": 2.0, "es": 0.0, "sr": 0.0}, {"t": 0.0, "es": 0.5, "sr": 0.2}],
)
_PCS = lambda: port("ff_pcs_ellcylsh", R0=5, epsilon=1.5, t0=2, eta_core=1, eta_shell=0.5, eta_solv=0)
rel(
    "ff_rod_sd_ellcylsh",
    "sq_p__q___rod * ff_pcs_ellcylsh",
    "decoupling",
    lambda s: port("ff_rod_sd_ellcylsh", R0=5, epsilon=1.5, t0=2, eta_core=1, eta_shell=0.5, eta_solv=0, L0=100,
                   sigma_L0=s["sl"]),
    lambda s: mul(port("sq_p__q___rod", L=100, sigma=s["sl"]), _PCS()),
    [{"sl": 0.0}, {"sl": 0.2}],
)
rel(
    "ff_worm_ps3_sd_ellcylsh",
    "sq_p__q___worm_ps3_(exvol 0) * ff_pcs_ellcylsh",
    "decoupling",
    lambda s: port("ff_worm_ps3_sd_ellcylsh", R=5, epsilon=1.5, t=2, lb=20, L=500, eta_core=1, eta_shell=0.5,
                   eta_solv=0),
    lambda s: mul(port("sq_p__q___worm_ps3_", lb=20, L=500, exvol=0), _PCS()),
    [{}],
)
rel(
    "ff_worm_kholodenko_sd_ellcylsh",
    "sq_p__q___kholodenko_worm * ff_pcs_ellcylsh",
    "decoupling",
    lambda s: port("ff_worm_kholodenko_sd_ellcylsh", R=5, epsilon=1.5, t0=2, lb=20, L=500, eta_core=1, eta_shell=0.5,
                   eta_solv=0),
    lambda s: mul(port("sq_p__q___kholodenko_worm", lb=20, L=500), _PCS()),
    [{}],
)
for _sq, _ff, _ex in (("sq_p__q___worm_ps1_", "ff_worms_ps1_", True), ("sq_p__q___worm_ps2_", "ff_worms_ps2_", False),
                      ("sq_p__q___worm_ps3_", "ff_worms_ps3_", True),
                      ("sq_p__q___kholodenko_worm", "ff_kholodenko_worm", False)):  # fmt: skip
    rel(
        _sq,
        _ff,
        "L^2 x the form factor with I0 = 1",
        lambda s, _sq=_sq, _ex=_ex: port(_sq, lb=20, L=s["L"], **({"exvol": s["ex"]} if _ex else {})),
        lambda s, _ff=_ff, _ex=_ex: scaled(port(_ff, lb=20, L=s["L"], I0=1, **({"exvol": s["ex"]} if _ex else {})),
                                           s["L"] ** 2),
        [{"L": 1000, "ex": 1}, {"L": 300, "ex": 0}],
    )
rel(
    "ff_boucher_sphere",
    "ff_sphere",
    "alpha = 4",
    lambda s: port(s["f"], R=10, alpha=4.0, Delta_eta=1.0),
    lambda s: port("ff_sphere", R=10, eta=1.0),
    [{"f": "ff_boucher_sphere"}, {"f": "ff_boucher_sphere2"}],
    q=(1e-3, 2.0),
    rtol=1e-12,
)
_SH = {"R_core": 20, "dR": 10, "eta_core": 1, "eta_sh": 0.8, "eta_solv": 0.1}
rel(
    "ff_expshell",
    "ff_linshell",
    "alpha = 0",
    lambda s: port("ff_expshell", **_SH, x_in_solv=s["xi"], x_out_solv=s["xo"], alpha=0.0),
    lambda s: port("ff_linshell", **_SH, x_in_solv=s["xi"], x_out_solv=s["xo"]),
    [{"xi": 0.1, "xo": 0.9}, {"xi": 0.8, "xo": 0.2}],
    q=(1e-3, 2.0),
    rtol=1e-10,
)
_ONE = lambda x: port("ff_sphere_with_3_shells", R_core=20, t_sh1=10, t_sh2=0, t_sh3=0, eta_core=1,
                      eta_sh1=(1 - x) * 0.8 + x * 0.1, eta_sh2=0, eta_sh3=0, eta_sol=0.1)
rel(
    "ff_linshell, ff_expshell",
    "ff_sphere_with_3_shells",
    "constant solvent fraction in the shell",
    lambda s: port(s["f"], **_SH, x_in_solv=0.3, x_out_solv=0.3, **({"alpha": 2.0} if s["f"] == "ff_expshell" else {})),
    lambda s: _ONE(0.3),
    [{"f": "ff_linshell"}, {"f": "ff_expshell"}],
    q=(1e-3, 2.0),
    rtol=1e-11,
)
rel(
    "ff_coreshellmicrogel",
    "ff_sphere_with_3_shells",
    "sharp interfaces",
    lambda s: port("ff_coreshellmicrogel", W_core=15, sigma_core=0, W_sh=10, **{"sigma_sh,in": 0.0}, D=s["D"],
                   sigma_out=0, eta_core=1, eta_shell=0.5, eta_sol=0.1),
    lambda s: port("ff_sphere_with_3_shells", R_core=15, t_sh1=s["D"], t_sh2=10, t_sh3=0, eta_core=1, eta_sh1=0.1,
                   eta_sh2=0.5, eta_sh3=0, eta_sol=0.1),
    [{"D": 0.0}, {"D": 5.0}],
    q=(1e-3, 2.0),
)
rel(
    "ff_bilayered_vesicle",
    "ff_sphere_with_3_shells",
    "solvent core, shells head/tail/head",
    lambda s: port("ff_bilayered_vesicle", R_c=50, t_h=1, t_t=3, eta_sol=6, eta_h=2, eta_t=0),
    lambda s: port("ff_sphere_with_3_shells", R_core=50, t_sh1=1, t_sh2=3, t_sh3=1, eta_core=6, eta_sh1=2, eta_sh2=0,
                   eta_sh3=2, eta_sol=6),
    [{}],
    q=(1e-3, 2.0),
    rtol=1e-11,
)
rel(
    "ff_multilamellar_vesicle",
    "ff_sphere_with_3_shells",
    "n = 1",
    lambda s: port("ff_multilamellar_vesicle", R_c=10, t_sh=2, t_sol=1, eta_shell=1, eta_sol=1.2, n=1),
    lambda s: port("ff_sphere_with_3_shells", R_core=10, t_sh1=2, t_sh2=0, t_sh3=0, eta_core=1.2, eta_sh1=1,
                   eta_sh2=1.2, eta_sh3=1.2, eta_sol=1.2),
    [{}],
    q=(1e-3, 2.0),
)
rel(
    "ff_spherical_shell_iii, ff_hollow_sphere",
    "ff_sphere_with_3_shells",
    "one shell",
    lambda s: (port("ff_spherical_shell_iii", R=10, dR=2, eta1=s["e1"], eta2=s["e2"]) if s["e1"] else
               port("ff_hollow_sphere", R=10, dR=2, eta=s["e2"])),
    lambda s: port("ff_sphere_with_3_shells", R_core=10, t_sh1=2, t_sh2=0, t_sh3=0, eta_core=s["e1"], eta_sh1=s["e2"],
                   eta_sh2=0, eta_sh3=0, eta_sol=0),
    [{"e1": 1.0, "e2": -0.5}, {"e1": 0.0, "e2": 1.0}],
    q=(1e-3, 2.0),
)
rel(
    "ff_sphere_with_3_shells",
    "ff_sphere",
    "equal scattering length densities",
    lambda s: port("ff_sphere_with_3_shells", R_core=5, t_sh1=2, t_sh2=2, t_sh3=2, eta_core=1, eta_sh1=1, eta_sh2=1,
                   eta_sh3=1, eta_sol=0),
    lambda s: port("ff_sphere", R=11, eta=1),
    [{}],
    q=(1e-3, 2.0),
)
rel(
    "ff_gen__gauss__sphere",
    "ff_extended_guinier_law",
    "alpha = 0",
    lambda s: port("ff_gen__gauss__sphere", Rg=s["Rg"], alpha=0.0, **{"Delta eta": 1.0}),
    lambda s: port("ff_extended_guinier_law", I0=(4 * np.pi * s["Rg"] ** 3) ** 2, a=0.0, Ra=s["Rg"]),
    [{"Rg": 10}, {"Rg": 3}],
    q=(1e-3, 2.0),
)


# ----------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("fa, fb, s, q, rtol, scale, needs_sv", CASES)
def test_relation(request, fa, fb, s, q, rtol, scale, needs_sv):
    if needs_sv:
        request.getfixturevalue("_sasview")
    qq = np.geomspace(*q, NQ)
    a, b = fa(s)(qq), fb(s)(qq)
    assert np.all(np.isfinite(a)) and np.all(np.isfinite(b))
    if scale is None:
        good = b > 1e-3 * b.max()
        scale = np.median(a[good] / b[good])
    b = scale * b
    err = np.abs(a - b) / np.maximum(np.abs(b), 1e-7 * np.abs(b).max())
    i = int(np.argmax(err))
    assert err[i] <= rtol, f"relative deviation {err[i]:.2e} at q = {qq[i]:.4g} (tolerance {rtol:g})"


# ---------------------------------------------------------------------------------------------- further checks
def _close(a, b, rtol):
    err = np.abs(a - b) / np.maximum(np.abs(b), 1e-7 * np.abs(b).max())
    assert err.max() <= rtol, f"relative deviation {err.max():.2e}"


def test_spheroid_schulz_closed_form_is_the_size_average():
    from scipy.stats import gamma

    nu, Re, k = 0.6, 30.0, 12.0
    q = np.geomspace(1e-3, 0.5, NQ)
    x, w = np.polynomial.legendre.leggauss(300)
    rmax = gamma.ppf(1 - 1e-12, k, scale=Re / (k - 1))
    R, W = (x + 1) / 2 * rmax, w * rmax / 2 * gamma.pdf((x + 1) / 2 * rmax, k, scale=Re / (k - 1))
    ref = sum(
        wi * port("ff_spheroid_nu", nu=nu, R_equatorial=ri, eta_core=1, eta_solv=0)(q)
        for ri, wi in zip(R, W, strict=True)
    )
    _close(port("ff_spheroid_w__sz_distr", nu=nu, R_equatorial=Re, k=k, eta_core=1, eta_solv=0)(q), ref, 1e-7)


@pytest.mark.parametrize("R0, nu, sig", [(30.0, 0.6, 0.15), (20.0, 2.5, 0.3)])
def test_scatter_polydisperse_ellipsoid_is_the_schulz_spheroid(R0, nu, sig):
    shapes = pytest.importorskip("pysasfit.scatter.shapes")
    z = (1 - sig**2) / sig**2
    sh = shapes.Ellipsoid(R0, nu, sig)
    sh.weighting = "volume"
    q = np.geomspace(1e-3, 0.5, NQ)
    f = port("ff_spheroid_w__sz_distr", nu=nu, R_equatorial=z * R0 / (z + 1), k=z + 1, eta_core=1, eta_solv=0)
    _close(sh.P(q), f(q) / f(np.array([1e-9]))[0], 1e-6)


def test_pearl_necklace_against_explicit_pair_sums():
    """The port against the pair sums of Schweins & Huber written out (sasmodels' Si(x) is approximate)."""
    from scipy.special import sici

    R, ell, t, n = 40.0, 100.0, 10.0, 5
    bs, br = 4 / 3 * np.pi * R**3, np.pi / 4 * t**2 * ell * 3.0
    q = np.geomspace(1e-3, 0.5, NQ)
    x, A = q * R, ell + 2 * R
    psi = 3 * (np.sin(x) - x * np.cos(x)) / x**3
    beta = (sici(q * (ell + R))[0] - sici(q * R)[0]) / (q * ell)
    g = np.sinc(q * A / np.pi)
    rod = 2 * sici(q * ell)[0] / (q * ell) - np.sinc(q * ell / 2 / np.pi) ** 2
    m = n - 1
    ref = n * bs**2 * psi**2 + 2 * bs**2 * psi**2 * sum((n - k) * g**k for k in range(1, n))
    ref += m * br**2 * rod + 2 * br**2 * beta**2 * sum((m - k) * g ** (k - 1) for k in range(1, m))
    ref += 2 * bs * br * beta * psi * sum(g ** ((i - j) if j <= i else (j - i - 1)) for i in range(m) for j in range(n))
    _close(port("ff_pearl_necklace", R=R, l=ell, beta_r=br, beta_s=bs, Np=n)(q), ref, 1e-10)


def _seb_micelle(n, core, ref, prm, q):
    from pysasfit.seb import Structure

    s = Structure("m")
    s.add(core, "core")
    for i in range(n):
        s.link("GaussianPolymer", f"chain{i}.end1", f"core.{ref}#a{i}", tag="chain")
    return s.form_factor(q, prm, normalized=False)


_MIC = {"V_brush": 20.0, "eta_core": 2.0, "eta_brush": 1.5, "eta_solv": 0.5, "xsolv_core": 0.0, "Rg": 2.0, "d": 0.0}


def test_spherical_micelle_is_the_scattering_equation_micelle():
    R, n = 6.0, 30
    q = np.geomspace(1e-2, 10, NQ)
    a = port("ff_sphere_chains_rw_", R_core=R, n_agg=n / (4 * np.pi * R**2), **_MIC)(q)
    b = _seb_micelle(
        n,
        "SolidSphere",
        "surface",
        {"R_core": R, "beta_core": 4 / 3 * np.pi * R**3 * 1.5, "Rg_chain": 2.0, "beta_chain": 20.0},
        q,
    )
    _close(a, b, 1e-10)


def test_cylindrical_micelle_is_the_scattering_equation_micelle():
    R, H, n = 4.0, 40.0, 30
    q = np.geomspace(1e-2, 10, NQ)
    a = port("ff_cyl_chains_rw_", R_core=R, n_agg=n / (2 * np.pi * R * H + 2 * np.pi * R**2), **_MIC, H=H)(q)
    b = _seb_micelle(
        n,
        "SolidCylinder",
        "surface",
        {"R_core": R, "L_core": H, "beta_core": np.pi * R**2 * H * 1.5, "Rg_chain": 2.0, "beta_chain": 20.0},
        q,
    )
    _close(a, b, 1e-9)


def test_rod_micelle_factorisation():
    """Long-rod factorisation against the scattering equations (chains on the mantle): good where the corona
    dominates, poor in the minima of a dominant core (documented on the sheet)."""
    R, H, Rg = 5.0, 400.0, 3.0
    q = np.geomspace(1e-2, 10, 120)
    out = []
    for n, vb in ((300, 200.0), (30, 20.0)):
        prm = dict(_MIC, V_brush=vb, Rg=Rg)
        a = port("ff_rod_chains_rw_", R_core=R, n_agg=n / (2 * np.pi * R * H), **prm, H=H)(q)
        b = _seb_micelle(
            n,
            "SolidCylinder",
            "hull",
            {"R_core": R, "L_core": H, "beta_core": np.pi * R**2 * H * 1.5, "Rg_chain": Rg, "beta_chain": vb},
            q,
        )
        out.append(np.max(np.abs(a / b - 1)))
    assert out[0] < 0.012
    assert 0.1 < out[1] < 0.6


def test_two_yukawa_physical_root():
    """Cases where the reduced polynomial of 2Y_TwoYukawa.c missed the physical root before 2026-12-23 (SASfit sign
    convention: K > 0 attractive); reference values from the numerical OZ/MSA solution (pysasfit.oz)."""
    sq = ports.get("sq_two_yukawa")
    names = list(sq.parameters)

    def S(q, **kw):
        p = np.array(sq.defaults(), float)
        for k, v in kw.items():
            p[names.index(k)] = v
        return sq.intensity(np.asarray(q, float), p)

    # phi = 0.1, K1 = 2, lambda1 = 0.3 (K2 ~ 0): S(0) of the one-Yukawa fluid
    s0 = S([1e-6], R=0.5, K1=2.0, lambda1=0.3, K2=-1e-3, lambda2=0.5, phi=0.1, molarity=0)[0]
    s1 = ports.get("sq_one_yukawa")
    p1 = np.array(s1.defaults(), float)
    n1 = list(s1.parameters)
    for k, v in {"R": 0.5, "K": 2.0, "phi": 0.1, "molarity": 0}.items():
        p1[n1.index(k)] = v
    p1[n1.index("lambda")] = 0.3
    assert s0 == pytest.approx(s1.intensity(np.array([1e-6]), p1)[0], rel=2e-2)
    assert 4.0 < s0 < 5.0  # 8.08 before the fix
    # phi = 0.2, K1 = 1, lambda1 = 1/3, K2 = -0.5, lambda2 = 1 at q sigma = 0.192
    assert S([0.192], R=0.5, K1=1.0, lambda1=1 / 3, K2=-0.5, lambda2=1.0, phi=0.2, molarity=0)[0] == pytest.approx(
        0.147, abs=2e-3
    )  # 0.101 before the fix


@pytest.mark.parametrize(("Z1", "Z2", "K1", "K2", "phi"), [
    (3.0, 1.0, 1.0, -0.5, 0.2),  # missed because of the wrong coefficient TY_A22
    (18.77, 2.87, -0.6637, -2.602, 0.06769),  # repulsive, short-ranged: g(Z1) of the physical root -2e-10
    (9.512, 2.078, -2.192, -1.179, 0.06515),  # g(Z1) = -1e-6
    (5.894, 2.807, -2.094, -0.8056, 0.02895),  # g(Z1) = -3e-5
])  # fmt: skip
def test_two_yukawa_polynomial_alone_finds_the_physical_root(monkeypatch, Z1, Z2, K1, K2, phi):
    """Since 2026-12-23 (TY_A22 fixed, roots polished by Newton iteration, no filter g(Z_i) > 0; C plugin and port) the
    polynomial of 2Y_TwoYukawa.c alone gives the physical solution, without Liu's algorithm from sasmodels: the two
    nonlinear equations hold to rounding and g(r) vanishes inside the core."""
    from pysasfit.studio.ports import sqliquid as sl

    monkeypatch.setattr(sl, "_ty_solve_liu", lambda *a: None)
    s = sl._ty_solve(Z1, Z2, K1, K2, phi)
    T, _w = sl._ty_reduce(Z1, Z2, K1, K2, phi)
    f1, f2 = sl._ty_residuals(T, Z1, Z2, phi, s[4], s[5])
    scale = 1.0 + abs(s[2]) + abs(s[3]) + abs(s[4]) + abs(s[5])
    assert abs(f1) < 1e-12 * scale and abs(f2) < 1e-12 * scale
    assert sl._ty_core_g(Z1, Z2, K1, K2, phi, s) < 0.01


def test_two_yukawa_a22_matches_the_nonlinear_equation():
    """TY_A22 of the reduction (fixed 2026-12-23: -12 phi instead of -2 phi in one term): the polynomial
    sum A_ij d1^(i-1) d2^j equals (d1 d2)^2 times the first nonlinear equation (least-squares fit on random points)."""
    import math

    from pysasfit.studio.ports import sqliquid as sl

    Z1, Z2, K1, K2, phi = 3.0, 1.0, 1.0, -0.5, 0.2
    T, _w = sl._ty_reduce(Z1, Z2, K1, K2, phi)
    rng = np.random.default_rng(0)
    for d1, d2 in rng.uniform(-3, 3, (5, 2)):
        a, b, c1, c2 = sl._ty_linear(T, d1, d2)
        ne1 = c1 + d1 - 12 * phi * ((c1 + d1) * sl._ty_sigma(Z1, Z1, Z2, a, b, c1, c2, d1, d2)
                                    - c1 * sl._ty_tau(Z1, Z1, Z2, a, b, c1, c2) * math.exp(-Z1))  # fmt: skip
        A = sum(v * d1 ** (int(k[-2]) - 1) * d2 ** int(k[-1]) for k, v in T.items() if k.startswith("TY_A") and len(k) == 6)
        assert A == pytest.approx(ne1 * (d1 * d2) ** 2, rel=1e-9, abs=1e-9)


# ------------------------------------------------------------------------------------------ Jscatter (2026-12-23)
def _jscatter():
    js = pytest.importorskip("jscatter")
    return js


_RMSA_SETS = [
    (20.75, 19.0, 0.0192, 318.16, 0.0, 71.08),  # SASfit defaults
    (30.0, 30.0, 0.2, 298.0, 0.01, 78.4),
    (15.1, 24.1, 0.0041, 298.0, 4.46e-3, 78.4),  # strong rescaling; the original Hayter-Penfold search finds no root
    (57.4, 3.74, 0.3886, 298.0, 2.629e-3, 78.4),  # the original Hayter-Penfold search picks a wrong root
]


@pytest.mark.parametrize("R, Z, phi, T, cs, eps", _RMSA_SETS)
def test_rmsa_is_jscatters_rmsa(R, Z, phi, T, cs, eps):
    """Jscatter's RMSA (all four roots of the quartic, physical one by g(r < sigma) = 0, as SASfit's rmsa.c) agrees
    for q sigma >= 0.05; below q sigma ~ 3e-3 Jscatter's S(q) loses its precision (no series)."""
    import contextlib
    import io

    from pysasfit.studio.ports import sqliquid

    js = _jscatter()
    gamma, lscr = sqliquid._rmsa_phys(R, Z, phi, T, cs, eps)
    q = np.geomspace(0.05, 8.0, NQ) / (2 * R)
    a = port("sq_RMSA", RADIUS=R, CHARGE=Z, VOLFRACTION=phi, TEMPERATURE=T, SALT_MOLARITY=cs, DIELECTRIC_CONST=eps)(q)
    with contextlib.redirect_stdout(io.StringIO()):
        b = np.asarray(js.sf.RMSA(q, R, lscr, gamma, eta=phi).Y, float)
    _close(a, b, 1e-5)


def test_rmsa_physical_root_where_hayter_penfold_fails():
    """phi = 0.389, weak charge: the numerical OZ/MSA solution (pysasfit.oz) gives S = 0.0412 at q sigma = 0.093,
    below the Percus-Yevick value 0.0442; the original Hayter-Penfold root search (sasmodels hayter_msa, Jscatter with
    rescale='useHP') gives 0.1525."""
    R = 57.4
    s = port("sq_RMSA", RADIUS=R, CHARGE=3.74, VOLFRACTION=0.3886, TEMPERATURE=298.0, SALT_MOLARITY=2.629e-3,
             DIELECTRIC_CONST=78.4)(np.array([0.093]) / (2 * R))[0]  # fmt: skip
    assert s == pytest.approx(0.0412, abs=2e-4)


@pytest.mark.parametrize("K1", [0.01, 3.0, 6.0, 10.0])
def test_two_yukawa_is_jscatters_where_its_root_is_physical(K1):
    """Liu, Chen & Chen (2005), fig. 1 (Z1 = 10, K2 = -1, Z2 = 0.5, phi = 0.2). Jscatter's twoYukawa is a Python
    version of the same NCNR code as SASfit's 2Y_TwoYukawa.c and returns the same unphysical roots where that code
    fails (e.g. the two cases of test_two_yukawa_physical_root)."""
    import contextlib
    import io

    _jscatter()
    from jscatter.libs import Two_Yukawa

    q = np.geomspace(0.05, 20, NQ)
    a = port("sq_two_yukawa", R=0.5, K1=K1, lambda1=0.1, K2=-1.0, lambda2=2.0, phi=0.2, molarity=0)(q)
    with contextlib.redirect_stdout(io.StringIO()):
        b = np.asarray(Two_Yukawa.twoYukawa(q, 0.5, K1, -1.0, 10.0, 0.5, 0.2), float)
    _close(a, b, 1e-6)
