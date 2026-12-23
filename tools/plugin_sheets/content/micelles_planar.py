"""Sheets of the local planar micelles (plugin local_planar_micelles, menu group "local planar micelles"): a planar
bilayer of block copolymers (core of thickness L_core, Gaussian chains on both faces) folded into a thin disc or into
a spherical, spheroidal or closed cylindrical unilamellar vesicle, each in the parametrisations (L_core, n_agg),
(L_core, V_core) and (n_agg, V_core). The spherical vesicle is compared with the scattering equations of
pySEBpolymers."""

import math

import numpy as np

from .. import sketches
from ..model import P, Plot, Sheet
from .common import PEDERSEN, SASFIT
from .micelles_rw import PED00, PG96
from .polymer_stars import SVANEBORG12

_VOL = "nm³"

LOCAL = r"""
**Local planar approximation.** If the radius of curvature of the bilayer is much larger than its thickness, the
scattering factorises into the form factor $P'(q)$ of the infinitely thin mid surface ($P'(0) = 1$) and the terms of a
flat bilayer across its normal. The bilayer has a homogeneous core of thickness $L_c$ and Gaussian chains attached on
both faces; with $N$ molecules, $r_s = V_{\rm core}(\eta_{\rm core}-\eta_{\rm sol})$ and
$r_c = V_{\rm brush}(\eta_{\rm brush}-\eta_{\rm sol})$:

$$
I(q) = P'(q)\Big[N^2r_s^2F_s^2 + N(N-1)\,r_c^2\psi^2\cos^2\!\big(q(L_c/2+dR_g)\big)
+ 2N^2r_sr_c\,F_s\,\psi\cos\!\big(q(L_c/2+dR_g)\big)\Big] + Nr_c^2P_{\rm D}(q),
$$

$$
F_s = \frac{\sin(qL_c/2)}{qL_c/2},\qquad \psi = \frac{1-e^{-u}}{u},\qquad P_{\rm D} = \frac{2(e^{-u}-1+u)}{u^2},
\qquad u = q^2R_g^2 .
$$

$\cos(q(L_c/2+dR_g))$ is the amplitude of the two planes of starting points at $\pm(L_c/2 + dR_g)$ ($d \approx 1$
mimics the non-penetration of the chains into the core); the chain–chain term is dropped for $N < 1$.

**Molecules.** $N = 2Sn_{\rm agg}$, $S$ the area of the mid surface and $n_{\rm agg}$ the number of chains per area
on each face, and $L_c(1-x_{\rm solv}) = 2n_{\rm agg}V_{\rm core}$ (two layers of core blocks).
"""

SHAPES = {
    "disc": r"""
**Thin disc** of diameter $D$ (area of one face $S = \pi D^2/4$), orientation averaged:

$$
P'(q) = \frac{2}{u^2}\Big[1 - \frac{J_1(2u)}{u}\Big],\qquad u = qD/2
$$

(power series for $u < 1$). At large $q$, $P' \to 2/u^2$: the $q^{-2}$ decay of a flat object.
""",
    "sph": r"""
**Spherical vesicle** of mid radius $R$ ($S = 4\pi R^2$): $P'(q) = \big[\sin(qR)/(qR)\big]^2$.
""",
    "ell": r"""
**Spheroidal vesicle** with the semi-axes $R, R, \varepsilon R$ of the mid surface (area of the spheroid, oblate or
prolate), averaged over the orientation $\alpha$ of its axis:

$$
P'(q) = \int_0^{\pi/2}A^2(q,\alpha)\sin\alpha\,\mathrm d\alpha,\qquad
A = \Phi(u) + \frac{3\varepsilon(\varepsilon\cos^2\alpha+\sin^2\alpha)}{(1+2\varepsilon)(\sin^2\alpha+\varepsilon^2
\cos^2\alpha)}\Big[\frac{\sin u}{u}-\Phi(u)\Big],
$$

$$
\Phi(u) = \frac{3(\sin u-u\cos u)}{u^3},\qquad u = qR\sqrt{\sin^2\alpha+\varepsilon^2\cos^2\alpha}
$$

(series for $u < 0.1$, Gauss–Legendre on panels in α). $A$ is the amplitude of the thin shell between the spheroids
$(R, R, \varepsilon R)$ and $(R+t, R+t, \varepsilon R+t)$ in the limit $t \to 0$, normalised to $A(0) = 1$: the thin
limit of the ellipsoidal shell `ff_ellipsoidal_shell_0`, as for the thin spheroidal shells of the thin_objects plugin
and of libsasfit. It stays within 3 % of the $P'$ of a layer of uniform thickness on the spheroid for
$0.5 \le \varepsilon \le 1.25$, and within about 10 % ($\varepsilon = 0.3$, 2) to 16 % ($\varepsilon = 3$) near the first
minimum.
""",
    "cyl": r"""
**Closed cylindrical vesicle** of mid radius $R$ and length $L$ (mantle and caps, $S = 2\pi R^2 + 2\pi RL$), with the
area-weighted amplitude of its surface

$$
\Xi = \frac{R}{R+L}\,\frac{2J_1(qR\sin\alpha)}{qR\sin\alpha}\cos\frac{qL\cos\alpha}{2}
+ \frac{L}{R+L}\,J_0(qR\sin\alpha)\,\frac{\sin(qL\cos\alpha/2)}{qL\cos\alpha/2},\qquad
P'(q) = \int_0^{\pi/2}\Xi^2\sin\alpha\,\mathrm d\alpha .
$$
""",
}

VARIANT = {
    "plain": r"""
**Parametrisation L_core, n_agg.** $V_{\rm core} = L_c(1-x_{\rm solv})/(2n_{\rm agg})$ follows (the molecules need not
be copolymers).
""",
    "lc": r"""
**Parametrisation L_core, V_core.** $n_{\rm agg} = L_c(1-x_{\rm solv})/(2V_{\rm core})$.
""",
    "nagg": r"""
**Parametrisation n_agg, V_core.** $L_c = 2n_{\rm agg}V_{\rm core}/(1-x_{\rm solv})$.
""",
}

SEB_TEXT = r"""
**Check against the scattering equations** (pySEBpolymers: a solid spherical shell $R \pm L_c/2$ with $N/2$ Gaussian
polymers attached by one end on its inner and $N/2$ on its outer surface, $d = 0$). $I(0)$ is the same. The local
planar factorisation puts exact zeros where $\sin(qR) = 0$ and where the bilayer amplitude vanishes; the exact
intensity is small but finite there, so close to these minima the relative deviation is large (up to 25 % for
$L_c = 4$, $R_g = 2$, $R = 30$–60 nm). Between the minima the two agree to 2–6 % when the corona dominates the
contrast, but differ by up to 15 % next to the bilayer minimum when the core does ($V_{\rm core}\Delta\eta_{\rm core}$
7 times $V_{\rm brush}\Delta\eta_{\rm brush}$).
"""

DISC_SEB_TEXT = r"""
**Check against the scattering equations** (pySEBpolymers: a solid cylinder of diameter $D$ and thickness $L_c$ with
$N$ Gaussian polymers attached by one end at random points on either face, $d = 0$). $I(0)$ is the same, which
checks the material balance $L_c(1 - x_{\rm solv}) = 2n_{\rm agg}V_{\rm core}$ with $N = 2Sn_{\rm agg}$. For
$D = 120$ nm, $L_c = 4$ nm, $R_g = 2$ nm and $N = 904$ the three parametrisations of the same disc agree with the
scattering equations to 1.5 % for $q < 0.5$ nm$^{-1}$ and to 5 % up to 3 nm$^{-1}$ (local planar approximation; it
improves with $D$).
"""

NAMES = {"disc": ("ff_disc_chain_rw", {"plain": "_", "lc": "__lc", "nagg": "__nagg"}),
         "sph": ("ff_sphulv_chain_rw", {"plain": "_", "lc": "__tc", "nagg": "__nagg"}),
         "ell": ("ff_ellulv_chain_rw", {"plain": "_", "lc": "__tc", "nagg": "__nagg"}),
         "cyl": ("ff_cylulv_chain_rw", {"plain": "_", "lc": "__tc", "nagg": "__nagg"})}
TITLE = {"disc": "Disc-like bilayer micelle", "sph": "Spherical unilamellar vesicle of a copolymer bilayer",
         "ell": "Spheroidal unilamellar vesicle of a copolymer bilayer",
         "cyl": "Closed cylindrical vesicle of a copolymer bilayer"}
LAB = {"plain": "(L_core, n_agg)", "lc": "(L_core, V_core)", "nagg": "(n_agg, V_core)"}


def _lc(p, variant):
    x = float(p[6]) if 0 <= float(p[6]) < 1 else 0.0
    if variant == "nagg":
        return 2 * float(p[0]) * float(p[1]) / (1 - x)
    return float(p[0])


def _plot_seb(fig, spec, p):
    from pysasfit.seb.structure import Structure
    from pysasfit.studio import ports

    from .. import figures

    Lc, Vb, ec, eb, es, rg, R, Nh = 4.0, 400.0, 2.0, 1.0, 0.3, 2.0, 30.0, 60
    N = 2 * Nh
    nagg = N / (2 * 4 * math.pi * R * R)
    q = np.logspace(-2.5, 0.3, 160)
    qs = np.logspace(-2.5, 0.3, 31)
    f = ports.get("ff_sphulv_chain_rw_").intensity
    pv = np.zeros(50)
    pv[:11] = [Lc, nagg, Vb, ec, eb, es, 0.0, rg, 0.0, R, 0.0]
    vc = Lc / (2 * nagg)
    s = Structure("v")
    s.add("SolidSphericalShell", "core")
    for i in range(Nh):
        s.link("GaussianPolymer", f"ci{i}.end1", f"core.surfacei#a{i}", tag="chain")
        s.link("GaussianPolymer", f"co{i}.end1", f"core.surfaceo#b{i}", tag="chain")
    sb = s.form_factor(qs, {"Ri_core": R - Lc / 2, "Ro_core": R + Lc / 2, "Rg_chain": rg,
                            "beta_core": N * vc * (ec - es), "beta_chain": Vb * (eb - es)}, normalized=False)
    ax = fig.add_subplot(121)
    ax2 = fig.add_subplot(122)
    ax.loglog(q, f(q, pv), color=figures.INK, lw=1.3, label="SASfit (local planar), d = 0")
    ax.loglog(qs, sb, "o", ms=3.5, mfc="none", color=figures.SERIES[1], label="pySEB: shell + chains")
    ax.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax.set_ylabel(r"$I(q)$")
    ax.legend(fontsize=7, title=f"N = {N}, R = {R:g}, L_c = {Lc:g}, R_g = {rg:g} nm", title_fontsize=7)
    ax2.semilogx(qs, sb / f(qs, pv), "o-", ms=3, lw=0.9, color=figures.SERIES[1])
    ax2.axhline(1.0, color="#999", lw=0.6)
    ax2.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax2.set_ylabel(r"$I_{\rm SEB}/I_{\rm SASfit}$")


def _sheet(shape, variant):
    base, suf = NAMES[shape]
    name = base + suf[variant]
    lab = LAB[variant] if shape == "disc" or variant == "nagg" else LAB[variant].replace("L_core", "t_core")
    first = {"plain": {0: P("L_core: thickness of the core layer" if shape == "disc" else
                            "t_core: thickness of the core layer", "nm", "[0, ∞)"),
                       1: P("n_agg: chains per area on each face", "nm⁻²", "(0, ∞)")},
             "lc": {0: P("L_core: thickness of the core layer" if shape == "disc" else
                         "t_core: thickness of the core layer", "nm", "[0, ∞)"),
                    1: P("V_core: molecular volume of the core block", _VOL, "(0, ∞)")},
             "nagg": {0: P("n_agg: chains per area on each face", "nm⁻²", "[0, ∞)"),
                      1: P("V_core: molecular volume of the core block", _VOL, "(0, ∞)")}}[variant]
    size = {"disc": {9: P("D: diameter of the disc", "nm", "[0, ∞)"), 10: P("not used", "–")},
            "sph": {9: P("R: radius of the mid surface of the vesicle", "nm", "[0, ∞)"), 10: P("not used", "–")},
            "ell": {9: P("R: equatorial semi-axis of the mid surface", "nm", "[0, ∞)"),
                    10: P("ε: ratio of the polar to the equatorial semi-axis", "–", "(0, ∞)")},
            "cyl": {9: P("R: radius of the mid surface", "nm", "[0, ∞)"),
                    10: P("L: length of the cylinder", "nm", "[0, ∞)")}}[shape]
    params = {**first,
              2: P("V_brush: molecular volume of the corona block", _VOL, "[0, ∞)"),
              3: P("η_core: scattering length density of the core block", "[η]"),
              4: P("η_brush: scattering length density of the corona block", "[η]"),
              5: P("η_sol: scattering length density of the solvent", "[η]"),
              6: P("xsolv_core: volume fraction of solvent in the core", "–", "[0, 1)"),
              7: P("R_g: radius of gyration of a corona chain", "nm", "[0, ∞)"),
              8: P("d: distance of the chain starting points from the core surface in units of R_g (≈ 1)", "–",
                   "[0, ∞)"),
              **size}
    math_ = LOCAL + SHAPES[shape] + VARIANT[variant]
    if shape == "sph":
        math_ += SEB_TEXT
    elif shape == "disc":
        math_ += DISC_SEB_TEXT
    math_ += r"""
**Forward scattering.** $I(0) = N^2(r_s + r_c)^2$.
"""
    vary = {"disc": (9, [50.0, 200.0, 1000.0]), "sph": (9, [30.0, 100.0, 300.0]),
            "ell": (10, [0.5, 1.0, 1.5, 3.0]), "cyl": (10, [50.0, 300.0, 1000.0])}[shape]
    extras = [("seb", "Comparison with the scattering equations (pySEBpolymers) for a spherical vesicle, "
               "V_brush = 400 nm³, η = 2, 1, 0.3. Right: ratio exact/SASfit.", _plot_seb, (8.6, 3.4))] \
        if shape == "sph" and variant == "plain" else []

    def sk(fig, p, _s=shape, _v=variant):
        b = float(p[10]) if _s in ("ell", "cyl") else 1.0
        return sketches.planar_micelle(fig, p, shape=_s, a=float(p[9]), b=b, lc=_lc(p, _v), rg=float(p[7]),
                                       note="bilayer: core + chains on both faces (thickness exaggerated)")

    others = [base + s for s in ("_", "__lc" if shape == "disc" else "__tc", "__nagg") if base + s != name]
    return Sheet(
        name=name, title=f"{TITLE[shape]} {lab}",
        summary=(f"{TITLE[shape]} in the local planar approximation: a bilayer of diblock copolymers (homogeneous "
                 "core layer, Gaussian chains on both faces) whose mid surface forms "
                 + {"disc": "a thin disc", "sph": "a sphere", "ell": "a spheroid",
                    "cyl": "a closed cylinder"}[shape]
                 + ". Parametrised by " + {"plain": "the core thickness and the chains per area.",
                                           "lc": "the core thickness and the molecular volume of the core block.",
                                           "nagg": "the chains per area and the molecular volume of the core block "
                                                   "(the core thickness follows)."}[variant]
                 + " Absolute scale: I(0) is the squared excess scattering length of the object."),
        params=params, math=math_,
        plot=Plot(kind="ff", q=(1e-3, 5.0), vary=vary),
        sketch=sk, extra_plots=extras,
        references=[PED00, PG96, PEDERSEN] + ([SVANEBORG12] if shape == "sph" else []) + [SASFIT],
        notes=["The intensity is that of one object (multiply by the number density).",
               "The local planar approximation needs a radius of curvature ≫ L_core + 2R_g.",
               "The same number of chains per area is assumed on both faces (for a strongly curved vesicle the "
               "outer face would carry more)."]
              + ([("The libsasfit functions DISC+Chains(RW), _Lc and _nagg give the same intensity (_Lc and _nagg "
                   "since 2026-12-23: they lacked the factor 2 of the material balance).")] if shape == "disc" else []),
        history=["2026-12-10: implemented as plugin (planar terms of DISC+Chains(RW) of libsasfit, P' of the mid "
                 "surface)."]
                + ([("2026-12-23: P' with the thin-shell amplitude of ff_ellipsoidal_shell_0 (was [sin u/u]², the thin "
                     "limit of a homothetic shell, up to a factor 2 off near the first minimum).")]
                   if shape == "ell" else []),
        see_also=others + ["ff_sphere_chains_rw_", "ff_cyl_chains_rw_"],
        keywords=["micelle", "vesicle", "bilayer", "block copolymer", "polymersome", "local planar", "Pedersen"],
    )


SHEETS = [_sheet(s, v) for s in ("disc", "sph", "ell", "cyl") for v in ("plain", "lc", "nagg")]
