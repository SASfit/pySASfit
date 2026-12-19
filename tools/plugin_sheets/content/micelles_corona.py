"""Sheets of the spherical block copolymer micelles with a structured corona (plugin spherical_ellipsoidal_micelles,
menu group "spherical & ellipsoidal micelles"): sphere+chains(SAW) with interacting self-avoiding worm-like chains
and a Gaussian-smeared corona (three parametrisations), and sphere+R^-a with a power-law corona profile (three
parametrisations, the smooth-interface variant and sphere_2nd+R^-a_Rc)."""

import math

import numpy as np

from .. import sketches
from ..model import P, Plot, Sheet
from .common import PEDERSEN, SASFIT
from .micelles_rw import PED00, PG96

_VOL = "nm³"

SAW_MATH = r"""
**Model** (Pedersen; interacting chains in the corona). $N$ diblock copolymers form a homogeneous core of radius $R$
and a corona of self-avoiding worm-like chains. The excess scattering lengths are
$\rho_s = N V_{\rm core}(\eta_{\rm core}-\eta_{\rm solv})$ for the whole core (with the solvent fraction
$x_{\rm solv}$ for the parametrisation by $R$ and $n_{\rm agg}$) and $\rho_c = V_{\rm brush}(\eta_{\rm brush}-\eta_{\rm
solv})$ per chain:

$$
I(q) = \rho_s^2\Phi^2(qR) + N\rho_c^2\,P_{\rm ch}(q) + N\,(N - p_0)\,\rho_c^2A_c^2(q) + 2N\rho_s\rho_c\,\Phi(qR)A_c(q).
$$

**Chains.** $P_{\rm ch} = P_{\rm worm}(q;L,b)/\big(1+\nu P_{21}(qR_g)\big)$, $P_{\rm worm}$ the worm-like chain with
excluded volume of Pedersen & Schurtenberger (method 3), $R_g^2 = \alpha^2(L/b)\,R_{g,\rm ideal}^2$ its radius of
gyration, $P_{21}(x) = 2(e^{-x^2} - 1 + x^2)/x^4$. The factor $1/(1+\nu P_{21})$ describes the repulsion between the chains of the
corona (an RPA-like approximation) with the strength fitted to simulations,

$$
\nu = 1.4\,\sigma^{1.04},\qquad \sigma = \frac{N R_g^2}{4(R + R_g)^2}\quad\text{(surface coverage)},\qquad
p_0 = \frac{1}{1+\nu} = P_{\rm ch}(0).
$$

**Corona profile.** The chain density decays from the core surface as a half Gaussian of width $R_g$,
$\rho(r) \propto \exp\!\big(-(r-R)^2/2R_g^2\big)$ for $r \ge R$, with the normalised amplitude

$$
A_c(q) = \frac{1}{q R\,v_0}\Big[2Rs\sin qR + \sqrt{2\pi}\,e^{-q^2s^2/2}\big(qRs^2\cos qR + R^2\sin qR\big)
+ 2\sqrt2\,F\!\big(qs/\sqrt2\big)\big(R^2\cos qR - qRs^2\sin qR\big)\Big],
$$

$s = R_g$, $v_0 = 4Rs + \sqrt{2\pi}(R^2+s^2)$, $F$ Dawson's integral; $A_c(0) = 1$.

**Forward scattering.** $I(0) = (\rho_s + N\rho_c)^2$ (checked numerically for the default parameters), the squared
excess scattering length of the micelle: the interaction factor moves intensity between the self and the
interference term but does not change $I(0)$.
"""

RMA_MATH = r"""
**Model.** $N$ diblock copolymers form a homogeneous core of radius $R$ and a corona whose radial density decays as
$r^{-\alpha}$ between $R$ and $R + t$. With the excess scattering lengths $b_c = V_{\rm core}(\eta_{\rm core}-\eta_{\rm
solv})$ and $b_{sh} = |V_{\rm brush}|(\eta_{\rm brush}-\eta_{\rm solv})$ per molecule:

$$
I(q) = N^2b_c^2\,\Phi^2(qR) + N(N-1)\,b_{sh}^2F_{sh}^2(q) + 2N^2b_cb_{sh}\,\Phi(qR)F_{sh}(q) + N b_{sh}^2P_{\rm ch}(q),
$$

$$
F_{sh}(q) = \frac{\int_R^{R+t} r^{2-\alpha}\,\frac{\sin qr}{qr}\,\mathrm dr}{\int_R^{R+t} r^{2-\alpha}\,\mathrm dr} .
$$

$\alpha = 0$ is a homogeneous shell (then $F_{sh}$ is the shell amplitude
$[(R+t)^3\Phi(q(R+t)) - R^3\Phi(qR)]/[(R+t)^3-R^3]$, checked to $4\cdot10^{-14}$), $\alpha = 4/3$ the profile of a star
polymer (Daoud–Cotton), $\alpha = 2$ a stretched polyelectrolyte brush. $F_{sh}$ is integrated by Gauss–Legendre on
panels of at most 1.5 rad phase (Gauss–Jacobi with the weight $r^{2-\alpha}$ near $r = 0$ when $R = 0$).

**Chain term.** The self term of the corona chains: exvol = 0 the worm-like chain of Pedersen & Schurtenberger
(contour length $L$, Kuhn length $b$) without, exvol = 1 with excluded volume; exvol ≥ 2 the generalized Gaussian coil,
then the two parameters are read as $R_g$ and the Flory exponent $\nu$. The chain term and the smooth density profile
are not coupled: the profile describes the corona as a whole, the chain term the fluctuations at high $q$.

**Special cases.** $V_{\rm brush} < 0$ returns only $N b_{sh}^2 P_{\rm ch}$; $N < 1$ drops the corona interference term;
$t = 0$ or $b_{sh} = 0$ leaves the core. $\alpha \ge 3$ requires $R > 0$.

**Forward scattering.** $I(0) = N^2(b_c + b_{sh})^2$ (checked numerically).
"""

PARAM_SAW = {
    2: P("V_brush: molecular volume of the corona block (nm³ for q in nm⁻¹)", _VOL),
    3: P("η_core: scattering length density of the core block", "[η]"),
    4: P("η_brush: scattering length density of the corona block", "[η]"),
    5: P("η_solv: scattering length density of the solvent", "[η]"),
    6: P("xsolv_core: volume fraction of solvent in the core", "–", "[0, 1)"),
    7: P("L: contour length of a corona chain", "nm", "(0, ∞)"),
    8: P("b: Kuhn length of a corona chain", "nm", "[0, ∞)"),
}
PARAM_RMA = {
    2: P("V_brush: molecular volume of the corona block (< 0: only the chain term)", _VOL),
    3: P("η_core: scattering length density of the core block", "[η]"),
    4: P("η_brush: scattering length density of the corona block", "[η]"),
    5: P("η_solv: scattering length density of the solvent", "[η]"),
    6: P("α: exponent of the corona profile r^−α (0 shell, 4/3 star, 2 polyelectrolyte)", "–", "[0, ∞)"),
    7: P("t: thickness of the corona", "nm", "[0, ∞)"),
    8: P("L: contour length of a chain (exvol ≥ 2: R_g of the chain)", "nm", "(0, ∞)"),
    9: P("b: Kuhn length (exvol ≥ 2: Flory exponent ν)", "nm / –", "[0, ∞)"),
    10: P("xsolv_core: volume fraction of solvent in the core", "–", "[0, 1)"),
    11: P("exvol: chain term, 0 worm without, 1 with excluded volume, ≥ 2 generalized Gaussian coil", "–", "[0, ∞)"),
}
FIRST = {"": {0: P("R_core: core radius", "nm", "[0, ∞)"),
              1: P("n_agg: number of chains per core surface area", "nm⁻²", "[0, ∞)")},
         "rc": {0: P("R_core: core radius", "nm", "[0, ∞)"),
                1: P("V_core: molecular volume of the core block", _VOL, "(0, ∞)")},
         "nagg": {0: P("N_agg: aggregation number (molecules per micelle)", "–", "[0, ∞)"),
                  1: P("V_core: molecular volume of the core block", _VOL, "(0, ∞)")},
         "2nd": {0: P("R_core: core radius", "nm", "[0, ∞)"),
                 1: P("V_tot: total molecular volume of the copolymer (V_core = V_tot − |V_brush|)", _VOL, "(0, ∞)")}}
VARIANT = {
    "": r"""
**Parametrisation R_core, n_agg.** $N = 4\pi R^2 n_{\rm agg}$; the core block of one molecule has
$V_{\rm core} = \frac43\pi R^3(1-x_{\rm solv})/N$.
""",
    "rc": r"""
**Parametrisation R_core, V_core.** $N = \frac43\pi R^3(1-x_{\rm solv})/V_{\rm core}$.
""",
    "nagg": r"""
**Parametrisation N_agg, V_core.** $R = \big(3NV_{\rm core}/(4\pi(1-x_{\rm solv}))\big)^{1/3}$.
""",
    "2nd": r"""
**Parametrisation R_core, V_tot.** As sphere+R^-a_Rc with $V_{\rm core} = V_{\rm tot} - |V_{\rm brush}|$ (must be
positive), $N = \frac43\pi R^3(1-x_{\rm solv})/V_{\rm core}$ (checked: identical to sphere+R^-a_Rc).
""",
}
SMOOTH = r"""
**Smooth interface.** The core and the corona amplitudes are multiplied by $\exp(-q^2\sigma^2/2)$, which smears the
radial profile with a Gaussian of width $\sigma$ (convolution in real space): $\Phi \to \Phi\,e^{-q^2\sigma^2/2}$,
$F_{sh} \to F_{sh}\,e^{-q^2\sigma^2/2}$; the chain term is unchanged. $\sigma = 0$ is sphere+R^-a_Nagg (checked).
"""


def _geom(p, kind, rma):
    """(R, N) of the micelle for the parameter vector p."""
    x = float(p[10] if rma else p[6])
    x = x if 0 <= x < 1 else 0.0
    if kind == "":
        r = float(p[0])
        return r, float(p[1]) * 4 * math.pi * r * r
    if kind in ("rc", "2nd"):
        r = float(p[0])
        vc = float(p[1]) - (abs(float(p[2])) if kind == "2nd" else 0.0)
        return r, 4 / 3 * math.pi * r**3 * (1 - x) / max(vc, 1e-12)
    n, vc = float(p[0]), float(p[1])
    return (3 * n * vc / (4 * math.pi * (1 - x))) ** (1 / 3), n


def _profile(kind, rma):
    def prof(p):
        from pysasfit.studio.ports.worms import falpha2, frg2

        r_c, n = _geom(p, kind, rma)
        x = float(p[10] if rma else p[6])
        x = x if 0 <= x < 1 else 0.0
        vb = abs(float(p[2]))
        dc = (float(p[3]) - float(p[5])) * (1 - x)
        bsh = n * vb * (float(p[4]) - float(p[5]))
        if rma:
            alpha, t = float(p[6]), float(p[7])
            rmax = r_c + t
            r = np.linspace(0.0, rmax * 1.25, 600)
            shape = np.where((r >= r_c) & (r <= rmax), np.maximum(r, 1e-9) ** -alpha, 0.0)
            rr = np.linspace(r_c, rmax, 2000)
            norm = np.trapezoid(4 * np.pi * rr**2 * rr**-alpha, rr) if t > 0 else 1.0
        else:
            s = math.sqrt(falpha2(float(p[7]), float(p[8])) * frg2(float(p[7]), float(p[8])))
            r = np.linspace(0.0, r_c + 4 * s, 600)
            shape = np.where(r >= r_c, np.exp(-((r - r_c) ** 2) / (2 * s * s)), 0.0)
            norm = 2 * math.pi * (4 * r_c * s * s + math.sqrt(2 * math.pi) * (r_c**2 + s * s) * s)
        eta = np.where(r < r_c, dc, 0.0) + bsh * shape / norm
        return r, eta, r"$r$ [nm]", r"excess SLD $\Delta\eta(r)$"

    return prof


def _sketch(kind, rma):
    def draw(fig, p):
        from pysasfit.studio.ports.worms import falpha2, frg2

        r_c, n = _geom(p, kind, rma)
        if rma:
            rg = float(p[7]) / 2.5
        else:
            rg = math.sqrt(falpha2(float(p[7]), float(p[8])) * frg2(float(p[7]), float(p[8])))
        return sketches.micelle_brush(fig, p, r=max(r_c, 1e-3), rg=rg, d=0.0, n=int(min(max(n, 6), 24)),
                                      note=f"R = {r_c:.3g} nm, N = {n:.3g}")
    return draw


def _sheet(name, title, kind, model, smooth=False):
    rma = model == "rma"
    params = {**FIRST[kind], **(PARAM_RMA if rma else PARAM_SAW)}
    if smooth:
        params[12] = P("σ: width of the smooth core–corona interface", "nm", "[0, ∞)")
    math_ = (RMA_MATH if rma else SAW_MATH) + VARIANT[kind] + (SMOOTH if smooth else "")
    vary = (6, [0.0, 4 / 3, 2.0, 2.5]) if rma else (8, [1.0, 4.0, 10.0])
    if smooth:
        vary = (12, [0.0, 0.5, 1.0, 2.0])
    fam_saw = ["ff_sphere_chains_saw_", "ff_sphere_chains_saw__rc", "ff_sphere_chains_saw__nagg"]
    fam_rma = ["ff_sphere_r__a", "ff_sphere_r__a_rc", "ff_sphere_r__a_nagg", "ff_sphere_smooth_interface_r__a_nagg",
               "ff_sphere_2nd_r__a_rc"]
    see = [n for n in (fam_rma if rma else fam_saw) if n != name] + ["ff_sphere_chains_rw_"]
    hist = []
    if not rma and kind == "":
        hist.append("2026-11-23: the core volume was V/(1 − xsolv_core) instead of V(1 − xsolv_core) (the other "
                    "variants used the latter).")
    if not rma:
        hist.append("2026-11-23: the radius of gyration of the worm (fRg2) cancelled for L ≪ b.")
    if rma and kind == "":
        hist.append("2026-11-23: n_agg = 0 returned the normalised Φ² without volume and contrast.")
    if smooth:
        hist.append("2026-12-11: implemented (the C function was a stub).")
    hist.append("2026-12-19: header documented.")
    summary = ("Spherical block copolymer micelle with " +
               ("a corona of interacting self-avoiding worm-like chains whose density decays as a half Gaussian from "
                "the core surface (Pedersen). " if not rma else
                "a corona whose radial density decays as a power law r^−α, plus the self term of the chains. ")
               + {"": "Parametrised by the core radius and the chains per surface area.",
                  "rc": "Parametrised by the core radius and the molecular volume of the core block.",
                  "nagg": "Parametrised by the aggregation number and the molecular volume of the core block.",
                  "2nd": "Parametrised by the core radius and the total molecular volume of the copolymer."}[kind]
               + (" The core–corona interface is smeared by a Gaussian of width σ." if smooth else "")
               + " Absolute scale: I(0) is the squared excess scattering length of the micelle.")
    return Sheet(
        name=name, title=title, summary=summary, params=params, math=math_,
        plot=Plot(kind="ff", q=(1e-2, 5.0), vary=vary, params={3: 0.0, 7: 15.0} if rma else {3: 0.0}),
        sketch=_sketch(kind, rma), profile=_profile(kind, rma),
        references=([PEDERSEN, PED00, PG96] if not rma else [PEDERSEN, PG96]) + [SASFIT],
        notes=["The intensity is that of one micelle (multiply by the number density).",
               "The plots use η_core = η_solv = 0 (core contrast-matched)" + (" and t = 15 nm" if rma else "")
               + ", so that the corona is visible; with the default η_core = 6 the core dominates.",
               "The model is not covered by the scattering equations of pySEBpolymers: the corona is a smooth "
               "density profile, not a set of grafted chains (for Gaussian chains grafted on the core surface see "
               "sphere+chains(RW), which pySEB reproduces exactly)."]
        + (["For dense coronas the interaction factor 1/(1+νP₂₁) is an approximation fitted to Monte Carlo "
            "simulations; it is not a full structure factor of the chains."] if not rma else
           ["The chain term is not consistent with the profile (the chains in a power-law corona are stretched); "
            "it only adds the high-q blob scattering."]),
        history=hist, see_also=see,
        keywords=["micelle", "block copolymer", "corona", "Pedersen", "sphere"]
        + (["self-avoiding", "worm-like", "excluded volume"] if not rma else ["power law", "star", "polyelectrolyte"]),
    )


SHEETS = [
    _sheet("ff_sphere_chains_saw_", "Spherical micelle with self-avoiding chains (R_core, n_agg)", "", "saw"),
    _sheet("ff_sphere_chains_saw__rc", "Spherical micelle with self-avoiding chains (R_core, V_core)", "rc", "saw"),
    _sheet("ff_sphere_chains_saw__nagg", "Spherical micelle with self-avoiding chains (N_agg, V_core)", "nagg", "saw"),
    _sheet("ff_sphere_r__a", "Spherical micelle with r^−α corona (R_core, n_agg)", "", "rma"),
    _sheet("ff_sphere_r__a_rc", "Spherical micelle with r^−α corona (R_core, V_core)", "rc", "rma"),
    _sheet("ff_sphere_r__a_nagg", "Spherical micelle with r^−α corona (N_agg, V_core)", "nagg", "rma"),
    _sheet("ff_sphere_smooth_interface_r__a_nagg", "Spherical micelle with r^−α corona and smooth interface",
           "nagg", "rma", smooth=True),
    _sheet("ff_sphere_2nd_r__a_rc", "Spherical micelle with r^−α corona (R_core, V_tot)", "2nd", "rma"),
]
