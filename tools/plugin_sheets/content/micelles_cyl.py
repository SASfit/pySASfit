"""Sheets of the cylindrical and rod-like block copolymer micelles (plugin local_cyl_micelle, menu group
"cylindrical & rod-like micelles", plugin versions of the libsasfit functions CYL/WORM/ROD+Chains(RW), ROD+R^-a,
ROD+Gauss and ROD+Exp), each in the parametrisations (R_core, n_agg), (R_core, V_core) and (n_agg or N_agg, V_core).
The finite cylinder and the long rod with Gaussian chains are compared with the scattering equations of
pySEBpolymers."""

import math

import numpy as np

from .. import sketches
from ..model import P, Plot, Sheet
from .common import PEDERSEN, SASFIT
from .micelles_rw import PED00, PG96
from .polymer_stars import SVANEBORG12

_VOL = "nm³"

CS_TERMS = r"""
**Cross section with Gaussian chains** (Pedersen 2000). With $b_c = V_{\rm core}(\eta_{\rm core}-\eta_{\rm solv})$,
$b_b = V_{\rm brush}(\eta_{\rm brush}-\eta_{\rm solv})$ and $N$ molecules,

$$
P_{cs}(q) = N^2b_c^2\Big[\frac{2J_1(qR)}{qR}\Big]^2 + N(N-1)\,b_b^2\,\psi^2(q)\,J_0^2\big(q(R+dR_g)\big)
+ 2N^2b_cb_b\,\frac{2J_1(qR)}{qR}\,\psi(q)\,J_0\big(q(R+dR_g)\big),
$$

$\psi = (1-e^{-u})/u$, $u = q^2R_g^2$, the amplitude of a Gaussian chain about its end, $J_0(q(R+dR_g))$ the
amplitude of a ring of starting points at the distance $R + dR_g$ from the axis ($d \approx 1$ mimics the
non-penetration of the chains into the core). The chain–chain term is dropped for $N < 1$.
"""

ROD_FACT = r"""
**Long rod.** For a rod of length $H \gg R$ the orientation average factorises into the thin-rod form factor and the
cross-section term:

$$
I(q) = P_{\rm rod}(qH)\,P_{cs}(q) + N b^2\,P_{\rm self}(q),\qquad
P_{\rm rod}(x) = \frac{2\,\mathrm{Si}(x)}{x} - \frac{\sin^2(x/2)}{(x/2)^2}
$$

(series below $qH = 0.5$), the self term of the corona not being affected by the rod geometry.
"""

PROFILE_CS = r"""
**Cross section with a radial corona profile.** The corona has the normalised radial density $\varphi(r)$ between
$R$ and $r_{\max}$, with the amplitude

$$
F_{sh}(q) = \frac{\int_R^{r_{\max}}\varphi(r)\,J_0(qr)\,r\,\mathrm dr}{\int_R^{r_{\max}}\varphi(r)\,r\,\mathrm dr}
$$

(Gauss–Legendre on panels of at most 1.5 rad phase), and

$$
P_{cs} = N^2b_c^2\Big[\frac{2J_1(qR)}{qR}\Big]^2 + N(N-1)\,b_{sh}^2F_{sh}^2 + 2N^2b_cb_{sh}\frac{2J_1(qR)}{qR}F_{sh},
\qquad I = P_{\rm rod}(qH)\,P_{cs} + N b_{sh}^2P_{\rm self}(q).
$$
"""

PROFILES = {
    "rma": r"""
**Profile r^−α.** $\varphi(r) = r^{-\alpha}$ for $R \le r \le R + t$. The self term of the corona is the form used in
libsasfit, $P_{\rm self} = \sin(\nu\arctan x)/\big(\nu x(1+x^2)^{\nu/2}\big)$ with $x = qt$, $\nu = 2(1-\alpha)$
($\arctan x/x$ for $\alpha = 1$). It is the average of $\sin(xu)/(xu)$ over the Gamma distribution
$u^\nu e^{-u}/\Gamma(\nu+1)$ and is therefore defined only for $\nu > -1$, i.e. $\alpha < 3/2$: for $\alpha \to 3/2$ it
tends to 1 at all $q$ (no decay), for $\alpha > 3/2$ it grows with $q$. Use $\alpha < 3/2$ (not checked by the code).
""",
    "gauss": r"""
**Plateau with Gaussian tail.** $\varphi = 1$ for $R \le r \le R + t$ and
$\varphi = \exp\!\big(-(r-R-t)^2/2\sigma^2\big)$ beyond, cut at $R + t + 4\sigma$. The self term is that of a thin rod of
length $t + 2\sigma$ (stretched chains), $P_{\rm self} = P_{\rm rod}(q(t+2\sigma))$.
""",
    "exp": r"""
**Exponential profile.** With $s = (r-R)/t$, $\varphi(R) = 1$ and $\varphi(R+t) = r_o$:

$$
\varphi = r_o + (1-r_o)(1-s)\,e^{-\alpha s}\quad(\alpha \ge 0),\qquad
\varphi = 1 + (r_o-1)\,s\,e^{(1-s)\alpha}\quad(\alpha < 0),
$$

for $0 \le s \le 1$ ($\alpha > 0$ concave decay, $\alpha < 0$ a profile that increases towards the outer edge for
$r_o > 1$). The self term is the thin rod of length $t$, $P_{\rm self} = P_{\rm rod}(qt)$. This model has no solvent
fraction in the core.
""",
}

VAR_ROD = {
    "plain": r"""
**Parametrisation R_core, n_agg.** $N = 2\pi RHn_{\rm agg}$ (chains per mantle area), $V_{\rm core} =
\pi R^2H(1-x_{\rm solv})/N$.
""",
    "rc": r"""
**Parametrisation R_core, V_core.** $N = \pi R^2H(1-x_{\rm solv})/V_{\rm core}$.
""",
    "nagg": r"""
**Parametrisation n_agg, V_core.** The chains per mantle area $n_{\rm agg}$ and the molecular volume of the core
block fix the core radius, $R = 2n_{\rm agg}V_{\rm core}/(1-x_{\rm solv})$, and $N = 2\pi RHn_{\rm agg}$.
""",
}
VAR_CYL = {
    "plain": r"""
**Parametrisation R_core, n_agg.** $N = n_{\rm agg}(2\pi RH + 2\pi R^2)$ (mantle and caps), $V_{\rm core} =
\pi R^2H(1-x_{\rm solv})/N$.
""",
    "rc": VAR_ROD["rc"],
    "nagg": r"""
**Parametrisation N_agg, V_core.** $R = \sqrt{N V_{\rm core}/((1-x_{\rm solv})\pi H)}$.
""",
}

CYL_MATH = r"""
**Finite cylinder with Gaussian chains** (Pedersen 2000). A homogeneous cylinder of radius $R$ and length $H$ carries
$N$ Gaussian chains whose starting points lie on a cylinder surface of radius $R + dR_g$ and length $H + 2dR_g$,
distributed by area over the mantle and the caps. For the angle $\alpha$ between the cylinder axis and $\mathbf q$:

$$
\Psi = \frac{2J_1(qR\sin\alpha)}{qR\sin\alpha}\,\frac{\sin(qH\cos\alpha/2)}{qH\cos\alpha/2},\qquad
\Xi = \frac{R'}{R'+H'}\,\frac{2J_1(qR'\sin\alpha)}{qR'\sin\alpha}\cos\frac{qH'\cos\alpha}{2}
+ \frac{H'}{R'+H'}\,J_0(qR'\sin\alpha)\,\frac{\sin(qH'\cos\alpha/2)}{qH'\cos\alpha/2},
$$

$R' = R + dR_g$, $H' = H + 2dR_g$, and

$$
I = N^2b_c^2\langle\Psi^2\rangle + Nb_b^2P_{\rm D} + N(N-1)\,b_b^2\psi^2\langle\Xi^2\rangle + 2N^2b_cb_b\,\psi\langle\Psi\Xi\rangle,
$$

$\langle\cdot\rangle = \int_0^{\pi/2}\cdot\sin\alpha\,\mathrm d\alpha$ (Gauss–Legendre, panels adapted to $q$),
$P_{\rm D}$ the Debye function, $\psi = (1-e^{-u})/u$, $u = q^2R_g^2$.

**Check against the scattering equations** (pySEBpolymers: a solid cylinder with $N$ Gaussian polymers attached by
one end at random points of its whole surface, area-weighted). For $d = 0$ the two agree to $10^{-14}$: the formula is
exact, $d > 0$ is the empirical non-penetration correction.

**Forward scattering.** $I(0) = N^2(b_c + b_b)^2$.
"""

WORM_MATH = CS_TERMS + r"""
**Worm-like micelle.** The axis of the micelle is a semiflexible chain (Kholodenko, Kuhn length $l$, contour length
$L$), and the cross-section term is factorised:

$$
I(q) = S_{\rm K}(q;l,L)\,P_{cs}(q) + N b_b^2P_{\rm D}(q),\qquad
S_{\rm K} = \frac{2}{3N_K}\int_0^{3N_K}\Big(1-\frac{x}{3N_K}\Big)f(x)\,\mathrm dx,\ N_K = L/l,
$$

$f(x) = \sinh(Ex)/(E\sinh x)$, $E = \sqrt{1-(ql/3)^2}$ for $ql/3 < 1$ and $\sin(Fx)/(F\sinh x)$,
$F = \sqrt{(ql/3)^2-1}$, above. The starting points of the chains are at $R + R_g$ ($d = 1$, fixed).

**Forward scattering.** $I(0) = N^2(b_c + b_b)^2$.
"""


def _geom_rod(p, variant, x):
    H = float(p[9])
    if variant == "plain":
        r = float(p[0])
        return r, float(p[1]) * 2 * math.pi * r * H
    if variant == "rc":
        r = float(p[0])
        return r, math.pi * r * r * H * (1 - x) / max(float(p[1]), 1e-12)
    r = 2 * float(p[0]) * float(p[1]) / (1 - x)
    return r, float(p[0]) * 2 * math.pi * r * H


def _profile(kind, variant):
    def prof(p):
        from pysasfit.studio.ports.cyl_micelles import _phi

        x = 0.0 if kind == "exp" else float(p[6]) if 0 <= float(p[6]) < 1 else 0.0
        R, N = _geom_rod(p, variant, x)
        H = float(p[9])
        dc = (float(p[3]) - float(p[5])) * (1 - x)
        bsh_tot = N * float(p[2]) * (float(p[4]) - float(p[5]))
        if kind == "rma":
            a, rmax, args = float(p[7]), R + float(p[8]), (float(p[7]), 0.0, 0.0)
        elif kind == "gauss":
            rmax, args = R + float(p[7]) + 4 * float(p[8]), (float(p[7]), float(p[8]), 0.0)
        else:
            rmax, args = R + float(p[7]), (float(p[6]), float(p[7]), float(p[8]))
        r = np.linspace(0.0, rmax * 1.15, 700)
        rr = np.linspace(R, rmax, 3000)
        phi = _phi(np.maximum(rr, 1e-9), kind, R, *args)
        norm = np.trapezoid(2 * np.pi * rr * H * phi, rr)
        ph = np.where((r >= R) & (r <= rmax), _phi(np.maximum(r, 1e-9), kind, R, *args), 0.0)
        eta = np.where(r < R, dc, 0.0) + bsh_tot * ph / norm
        return r, eta, r"$r$ (distance from the axis) [nm]", r"excess SLD $\Delta\eta(r)$"

    return prof


def _plot_seb(fig, spec, p, kind):
    from pysasfit.seb.structure import Structure
    from pysasfit.studio import ports

    from .. import figures

    R, Vb, ec, eb, es, x, rg = 5.0, 500.0, 2.0, 1.0, 0.3, 0.2, 3.0
    H, N, ref, name = (40.0, 8, "surface", "ff_cyl_chains_rw__rc") if kind == "cyl" else \
        (400.0, 60, "hull", "ff_rod_chains_rw__rc")
    vc = math.pi * R * R * H * (1 - x) / N
    q = np.logspace(-2.5, 0.5, 160)
    qs = np.logspace(-2.5, 0.5, 31)
    f = ports.get(name).intensity
    ax = fig.add_subplot(121)
    ax2 = fig.add_subplot(122)
    s = Structure("m")
    s.add("SolidCylinder", "core")
    for i in range(N):
        s.link("GaussianPolymer", f"chain{i}.end1", f"core.{ref}#a{i}", tag="chain")
    sb = s.form_factor(qs, {"R_core": R, "L_core": H, "Rg_chain": rg, "beta_core": N * vc * (ec - es),
                            "beta_chain": Vb * (eb - es)}, normalized=False)
    for d, col in ((0.0, figures.INK), (1.0, figures.SERIES[0])):
        pv = np.zeros(50)
        pv[:10] = [R, vc, Vb, ec, eb, es, x, rg, d, H]
        ax.loglog(q, f(q, pv), color=col, lw=1.3, label=f"SASfit, d = {d:g}")
        if d == 0.0:
            ax2.semilogx(qs, sb / f(qs, pv), "o-", ms=3, lw=0.9, color=figures.SERIES[1])
    ax.loglog(qs, sb, "o", ms=3.5, mfc="none", color=figures.SERIES[1],
              label="pySEB (" + ("whole surface" if kind == "cyl" else "mantle") + ")")
    ax.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax.set_ylabel(r"$I(q)$")
    ax.legend(fontsize=7, title=f"N = {N}, R = {R:g}, H = {H:g}, R_g = {rg:g} nm", title_fontsize=7)
    ax2.axhline(1.0, color="#999", lw=0.6)
    ax2.set_xlabel(r"$q$ [nm$^{-1}$]")
    ax2.set_ylabel(r"$I_{\rm SEB}/I_{\rm SASfit}$ (d = 0)")
    if kind == "cyl":
        ax2.set_ylim(1 - 1e-6, 1 + 1e-6)


TITLES = {"cyl": "Cylindrical micelle with Gaussian chains", "worm": "Worm-like micelle with Gaussian chains",
          "chains": "Rod-like micelle with Gaussian chains", "rma": "Rod-like micelle with r^−α corona",
          "gauss": "Rod-like micelle with Gaussian-tail corona", "exp": "Rod-like micelle with exponential corona"}
BASE = {"cyl": "ff_cyl_chains_rw_", "worm": "ff_worm_chains_rw_", "chains": "ff_rod_chains_rw_",
        "rma": "ff_rod__r__a", "gauss": "ff_rod_gauss", "exp": "ff_rod_exp"}
SUF = {"plain": "", "rc": "_rc", "nagg": "_nagg"}
LAB = {"plain": "(R_core, n_agg)", "rc": "(R_core, V_core)", "nagg": "(n_agg, V_core)"}


def _params(kind, variant):
    first = {"plain": {0: P("R_core: core radius", "nm", "[0, ∞)"),
                       1: P("n_agg: chains per core surface area", "nm⁻²", "[0, ∞)")},
             "rc": {0: P("R_core: core radius", "nm", "[0, ∞)"),
                    1: P("V_core: molecular volume of the core block", _VOL, "(0, ∞)")},
             "nagg": {0: P("n_agg: chains per core (mantle) surface area", "nm⁻²", "[0, ∞)"),
                      1: P("V_core: molecular volume of the core block", _VOL, "(0, ∞)")}}[variant]
    if kind == "cyl" and variant == "nagg":
        first = {0: P("N_agg: aggregation number (chains per micelle)", "–", "[0, ∞)"),
                 1: P("V_core: molecular volume of the core block", _VOL, "(0, ∞)")}
    mid = {2: P("V_brush: molecular volume of the corona block", _VOL, "[0, ∞)"),
           3: P("η_core: scattering length density of the core block", "[η]"),
           4: P("η_brush: scattering length density of the corona block", "[η]"),
           5: P("η_solv: scattering length density of the solvent", "[η]")}
    xs = {6: P("xsolv_core: volume fraction of solvent in the core", "–", "[0, 1)")}
    tail = {"cyl": {7: P("R_g: radius of gyration of a corona chain", "nm", "[0, ∞)"),
                    8: P("d: distance of the chain starting points from the surface in units of R_g (≈ 1)", "–",
                         "[0, ∞)"),
                    9: P("H: length of the cylinder", "nm", "[0, ∞)")},
            "worm": {7: P("R_g: radius of gyration of a corona chain", "nm", "[0, ∞)"),
                     8: P("l: Kuhn length of the worm-like micelle", "nm", "[0, ∞)"),
                     9: P("L: contour length of the worm-like micelle", "nm", "(0, ∞)")},
            "chains": {7: P("R_g: radius of gyration of a corona chain", "nm", "[0, ∞)"),
                       8: P("d: distance of the chain starting points from the surface in units of R_g (≈ 1)", "–",
                            "[0, ∞)"),
                       9: P("H: length of the rod", "nm", "(0, ∞)")},
            "rma": {7: P("α: exponent of the corona profile r^−α", "–"),
                    8: P("t: corona thickness", "nm", "[0, ∞)"), 9: P("H: length of the rod", "nm", "(0, ∞)")},
            "gauss": {7: P("t: thickness of the plateau of the corona", "nm", "[0, ∞)"),
                      8: P("σ: width of the Gaussian tail", "nm", "[0, ∞)"),
                      9: P("H: length of the rod", "nm", "(0, ∞)")},
            "exp": {6: P("r_o: corona density at R + t relative to the one at R", "–"),
                    7: P("t: corona thickness", "nm", "[0, ∞)"),
                    8: P("α: decay parameter of the profile (sign selects the form)", "–"),
                    9: P("H: length of the rod", "nm", "(0, ∞)")}}[kind]
    return {**first, **mid, **({} if kind == "exp" else xs), **tail}


def _sheet(kind, variant):
    name = BASE[kind] + SUF[variant]
    lab = LAB[variant] if not (kind == "cyl" and variant == "nagg") else "(N_agg, V_core)"
    if kind == "cyl":
        math_ = CYL_MATH + VAR_CYL[variant]
    elif kind == "worm":
        math_ = WORM_MATH + VAR_ROD[variant]
    elif kind == "chains":
        math_ = CS_TERMS + ROD_FACT.replace("N b^2", "N b_b^2").replace("P_{\\rm self}(q)", "P_{\\rm D}(q)") \
            + VAR_ROD[variant]
    else:
        math_ = PROFILE_CS + r"""
$P_{\rm rod}(x) = 2\,\mathrm{Si}(x)/x - \sin^2(x/2)/(x/2)^2$ is the thin-rod form factor of the micelle axis
(length $H \gg R$; series below $qH = 0.5$).
""" + PROFILES[kind] + VAR_ROD[variant]
    if kind == "chains":
        math_ += r"""
**Check against the scattering equations** (pySEBpolymers: a solid cylinder of length $H$ with $N$ Gaussian polymers
attached by one end on its mantle, $d = 0$). The factorisation is an approximation. It is good where the corona
dominates: for $H = 400$ nm, $R = 5$ nm, $R_g = 3$ nm and $N = 300$ chains of $V_{\rm brush} = 200$ nm³ the deviation is
below 1 % (0.5 % for $H = 2000$ nm). Close to the zeros of the cross-section amplitudes it is larger, because the
exact orientation average fills them in by a fraction of order $1/(qH)$: with a dominant core ($N = 30$ chains of
$V_{\rm brush} = 20$ nm³) the rod model is up to a factor 2 too low in the first minimum ($qR \approx 3.8$). The finite cylinder
(`ff_cyl_chains_rw_`) is exact.

**Forward scattering.** $I(0) = N^2(b_c + b_b)^2$.
"""
    elif kind in ("rma", "gauss", "exp"):
        math_ += r"""
**Forward scattering.** $I(0) = N^2(b_c + b_{sh})^2$ ($F_{sh}(0) = P_{\rm self}(0) = P_{\rm rod}(0) = 1$).
"""
    vary = {"cyl": (9, [20.0, 40.0, 100.0, 300.0]), "worm": (8, [10.0, 30.0, 100.0]),
            "chains": (7, [1.0, 3.0, 6.0]), "rma": (7, [0.0, 0.5, 1.0, 1.4]), "gauss": (8, [0.5, 2.0, 5.0]),
            "exp": (8, [-2.0, 0.0, 1.0, 3.0])}[kind]
    profile_models = kind in ("rma", "gauss", "exp")
    extras = []
    if kind in ("cyl", "chains") and variant == "rc":
        extras = [("seb", "Comparison with the scattering equations (pySEBpolymers), V_brush = 500 nm³, "
                   "η = 2, 1, 0.3, x_solv = 0.2. Right: ratio exact/SASfit for d = 0.",
                   lambda fig, spec, p, _k=kind: _plot_seb(fig, spec, p, _k), (8.6, 3.4))]

    def sk(fig, p, _k=kind, _v=variant):
        x = 0.0 if _k == "exp" else float(p[6]) if 0 <= float(p[6]) < 1 else 0.0
        if _k == "cyl":
            H = float(p[9])
            if _v == "nagg":
                R = math.sqrt(float(p[0]) * float(p[1]) / ((1 - x) * math.pi * max(H, 1e-9)))
            else:
                R = float(p[0])
            return sketches.cyl_micelle(fig, p, r=R, h=H, rg=float(p[7]), kind="cyl", note=f"R = {R:.3g} nm")
        R, _ = _geom_rod(p, _v, x)
        if _k == "worm":
            return sketches.cyl_micelle(fig, p, r=R, h=14 * R, rg=float(p[7]), kind="worm",
                                        note=f"R = {R:.3g} nm, axis: Kholodenko worm")
        if _k == "chains":
            return sketches.cyl_micelle(fig, p, r=R, h=float(p[9]), rg=float(p[7]), kind="rod",
                                        note=f"R = {R:.3g} nm")
        cor = float(p[8]) if _k == "rma" else float(p[7]) + (2 * float(p[8]) if _k == "gauss" else 0.0)
        return sketches.cyl_micelle(fig, p, r=R, h=float(p[9]), corona=cor, kind="rod",
                                    note=f"R = {R:.3g} nm, corona {cor:.3g} nm")

    fam = [BASE[kind] + s for s in ("", "_rc", "_nagg") if BASE[kind] + s != name]
    hist = ["2026-12-11: implemented as plugin (ports of the libsasfit functions of the same model; ROD+R^-a_nagg "
            "used the kernel selector of the plain variant in libsasfit, its corona capacity missed R_c^α and F_sh "
            "was normalised with the wrong α)." if kind == "rma" else
            "2026-12-11: implemented as plugin (port of the libsasfit function of the same model)."]
    return Sheet(
        name=name, title=f"{TITLES[kind]} {lab}",
        summary=(f"{TITLES[kind]} (block copolymer micelle with a "
                 + {"cyl": "finite cylindrical core, orientation averaged", "worm": "semiflexible worm-like core",
                    "chains": "long cylindrical core", "rma": "long cylindrical core and an r^−α corona",
                    "gauss": "long cylindrical core and a corona of constant density with a Gaussian tail",
                    "exp": "long cylindrical core and an exponentially varying corona"}[kind]
                 + "), parametrised by " + {"plain": "the core radius and the chains per surface area.",
                                            "rc": "the core radius and the molecular volume of the core block.",
                                            "nagg": "the chains per surface area and the molecular volume of the "
                                                    "core block (the core radius follows)."}[variant]
                 if not (kind == "cyl" and variant == "nagg") else
                 f"{TITLES[kind]} (finite cylindrical core, orientation averaged), parametrised by the aggregation "
                 "number and the molecular volume of the core block (the core radius follows from the length H).")
        + " Absolute scale: I(0) is the squared excess scattering length of the micelle.",
        params=_params(kind, variant), math=math_,
        plot=Plot(kind="ff", q=(1e-3, 5.0), vary=vary, params={3: 0.1} if profile_models else {}),
        sketch=sk, profile=_profile(kind, variant) if profile_models else None,
        extra_plots=extras,
        references=[PED00, PG96, PEDERSEN] + ([SVANEBORG12] if kind in ("cyl", "chains") else []) + [SASFIT],
        notes=["The intensity is that of one micelle (multiply by the number density)."]
        + (["The plots use η_core = η_solv (core contrast-matched), so that the corona is visible."]
           if profile_models else [])
        + (["α ≥ 3/2 gives an unphysical self term that does not decay (see the mathematics)."] if kind == "rma"
           else [])
        + (["For the rods only the mantle carries chains; the caps are neglected (H ≫ R)."]
           if kind not in ("cyl", "worm") else []),
        history=hist,
        see_also=fam + ["ff_sphere_chains_rw_", "ff_kholodenko_worm" if kind == "worm" else "ff_cylinder"],
        keywords=["micelle", "block copolymer", "corona", "cylinder", "rod", "Pedersen"]
        + (["worm-like", "Kholodenko"] if kind == "worm" else []),
    )


SHEETS = [_sheet(k, v) for k in ("cyl", "worm", "chains", "rma", "gauss", "exp") for v in ("plain", "rc", "nagg")]
