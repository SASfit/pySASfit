"""Sheets of the form factors in the menu group "wormlike polymers" (plugin polymer_semi_flexible, the work is done
by the worm functions of the thin_objects plugin): the three methods of Pedersen & Schurtenberger, Kholodenko's and
Koyama's worm and the freely jointed chain of rods. All sheets compare the model with a Monte Carlo simulation of
the worm-like chain (stored in wlc_monte_carlo.json) and, where possible, with pySEBpolymers."""

import json
import os

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import PEDERSEN, SASFIT
from .polymer_stars import KHOLODENKO93, SVANEBORG12

PS96 = Ref("Pedersen, J. S. & Schurtenberger, P. (1996). Scattering functions of semiflexible polymers with and "
           "without excluded volume effects. Macromolecules 29, 7602–7612.", doi="10.1021/ma9607630")
PS04 = Ref("Pedersen, J. S. & Schurtenberger, P. (2004). Scattering functions of semidilute solutions of polymers "
           "in a good solvent. J. Polym. Sci. B: Polym. Phys. 42, 3081.")
CHEN06 = Ref("Chen, W.-R., Butler, P. D. & Magid, L. J. (2006). Incorporating intermicellar interactions in the "
             "fitting of SANS data from cationic wormlike micelles. Langmuir 22, 6539–6548.")
POETSCHKE00 = Ref("Pötschke, D., Hickl, P., Ballauff, M., Åstrand, P.-O. & Pedersen, J. S. (2000). Analysis of the "
                  "conformation of worm-like chains by small-angle scattering: Monte-Carlo simulations in comparison to "
                  "analytical theory. Macromol. Theory Simul. 9, 345–353.")
KOYAMA73 = Ref("Koyama, R. (1973). Light scattering of stiff chain polymers. J. Phys. Soc. Jpn. 34, 1029–1038.")
BENOIT53D = Ref("Benoit, H. & Doty, P. (1953). Light scattering from non-Gaussian chains. J. Phys. Chem. 57, 958–963.")

LB = P("Kuhn length l_b (= 2 × persistence length)", "nm", "(0, ∞)")
LL = P("contour length L", "nm", "(0, ∞)")
EXV = P("excluded volume switch: < 1 without, ≥ 1 with excluded volume", "–")
I0 = P("forward scattering I(q = 0)", "[I]")
DUMMY = P("not used", "–")
ALL = ["ff_worms_ps1_", "ff_worms_ps2_", "ff_worms_ps3_", "ff_kholodenko_worm", "ff_koyama_worm",
       "ff_freely_joined_chain_of_rods"]


def _see(name):
    return [n for n in ALL if n != name] + ["ff_broken_worms_star", "ff_gauss"]


def _mc():
    with open(os.path.join(os.path.dirname(__file__), "wlc_monte_carlo.json"), encoding="utf-8") as fh:
        return json.load(fh)


MC_NOTE = ("Monte Carlo reference (this documentation, 2026-12-13): discrete persistent walk with step 0.25 nm and "
           "persistence length 10 nm (l_b = 20 nm), 600–3000 chains, P(q) from the pair-distance histogram; "
           "statistical scatter below 1 %.")


def _accuracy(fig, spec, p):
    """Ratio model/Monte Carlo against q l_b for L/l_b = 1, 5, 20 (this model bold, the others thin)."""
    from .. import figures

    mc = _mc()
    b = mc["b"]
    qb = np.array(mc["qb"])
    axes = [fig.add_subplot(1, 3, k + 1) for k in range(3)]
    for ax, key in zip(axes, ("1", "5", "20")):
        P_mc = np.array(mc["data"][key])
        L = float(key) * b
        for name in ALL:
            sp = figures._ports_get(name)
            y = figures.evaluate(sp, qb / b, [b, L, 0.0, 1.0])
            me = name == spec.name
            ax.plot(qb, y / P_mc, lw=1.8 if me else 0.7, color=figures.SERIES[0] if me else figures.MUTED,
                    alpha=1 if me else 0.6, zorder=3 if me else 1)
        ax.axhline(1.0, color=figures.INK, lw=0.6)
        ax.set_xscale("log")
        ax.set_ylim(0.8, 1.2)
        ax.set_title(f"L/l_b = {key}", fontsize=9)
        ax.set_xlabel(r"$q\,l_b$")
    axes[0].set_ylabel("model / Monte Carlo")
    for ax in axes[1:]:
        ax.set_yticklabels([])


def _holtzer(index, values, fmt):
    """Holtzer plot q L I(q)/I(0) against q l_b."""

    def draw(fig, spec, p):
        from .. import figures

        ax = fig.add_subplot(111)
        for v, col in zip(values, (figures.INK, *figures.SERIES)):
            pv = np.array(p, float).copy()
            pv[index] = v
            qb = np.logspace(-1.5, 2, 400)
            y = figures.evaluate(spec, qb / pv[0], pv)
            ax.plot(qb, qb / pv[0] * pv[1] * y / pv[3], color=col, lw=1.4, label=fmt(pv))
        ax.axhline(np.pi, color=figures.MUTED, lw=0.7, ls="--")
        ax.text(0.04, np.pi * 1.03, "rod limit π", fontsize=8, color=figures.MUTED, transform=ax.get_yaxis_transform())
        ax.set_xscale("log")
        ax.set_xlabel(r"$q\,l_b$")
        ax.set_ylabel(r"$qL\,I(q)/I_0$")
        ax.legend(fontsize=8)

    return draw


def _seb(kind, label, ev=False):
    def draw(fig, spec, p):
        from pysasfit.seb import Structure

        from .. import figures

        q = np.logspace(-3, 1, 120)
        ax = fig.add_axes([0.11, 0.38, 0.86, 0.58])
        ar = fig.add_axes([0.11, 0.12, 0.86, 0.2], sharex=ax)
        for nk, col in zip((1.0, 5.0, 50.0), (figures.INK, *figures.SERIES)):
            pv = [20.0, 20.0 * nk, 1.0 if ev else 0.0, 1.0]
            y = figures.evaluate(spec, q, pv)
            s = Structure("w")
            s.add(kind, "w", tag="w")
            r = s.form_factor(q, {"beta_w": 1.0, "L_w": pv[1], "b_w": pv[0]})
            ax.plot(q, y, color=col, lw=1.3, label=f"L/l_b = {nk:g}")
            ax.plot(q[::6], r[::6], "o", ms=3.5, mfc="none", mec=col)
            ar.plot(q, y / r, color=col, lw=1.2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylabel(r"$I(q)/I_0$")
        ax.legend(fontsize=8, title=f"l_b = 20 nm; lines: port, circles: {label}", title_fontsize=7)
        for t in ax.get_xticklabels():
            t.set_visible(False)
        ar.ticklabel_format(axis="y", useOffset=False)
        lo, hi = ar.get_ylim()
        if hi - lo < 2e-3:
            ar.set_ylim(0.99, 1.01)
        ar.set_xlabel(r"$q$ [nm$^{-1}$]")
        ar.set_ylabel("ratio")
        ar.set_xlim(q[0], q[-1])

    return draw


WLC = r"""
**Worm-like chain.** A chain of contour length $L$ whose tangent decorrelates along the contour,
$\langle\mathbf t(s)\cdot\mathbf t(s')\rangle = e^{-|s-s'|/l_p}$, with the Kuhn length $l_b = 2l_p$. Two points a
contour length $s$ apart have $\langle r^2\rangle = l_b s - \tfrac{l_b^2}{2}\big(1 - e^{-2s/l_b}\big)$; the radius of
gyration is (Benoit & Doty 1953)

$$
R_{g,0}^2 = \frac{Ll_b}{6}\left[1 - \frac{3}{2n} + \frac{3}{2n^2} - \frac{3}{4n^3}\big(1 - e^{-2n}\big)\right],
\qquad n = \frac{L}{l_b} .
$$

$I(q) = I_0\,S(q)$ with $S(0) = 1$; the chain is Gaussian for $q \ll 1/l_b$ ($S \simeq 2/(q^2R_g^2)$ for $L \gg l_b$)
and rod-like for $q \gg 1/l_b$ ($S \simeq \pi/(qL)$, the plateau $\pi$ of the Holtzer plot $qL\,S$). With excluded
volume the chain swells, $R_g^2 = \alpha(n)^2R_{g,0}^2$ with
$\alpha^2 = [1 + (n/3.12)^2 + (n/8.67)^3]^{0.170/3}$ (Pedersen & Schurtenberger 2004, eqs. 3–4), and the Gaussian
regime becomes $S \propto q^{-1/0.585}$.
"""

LOCAL = ("The thin_objects functions that do the work keep scratch values in p[MAXPAR−13 … MAXPAR−1]; since "
         "2026-12-13 the wrapper evaluates them on a local copy of the parameters (they were written into the "
         "caller's parameters), errors are passed on.")

SHEETS = [
    Sheet(
        name="ff_worms_ps2_",
        title="Worm-like chain (Pedersen–Schurtenberger, method 2)",
        summary="""
Form factor of a semiflexible chain without excluded volume in the interpolation (method 2) of Pedersen &
Schurtenberger (1996): a Gaussian-chain function at small $q$ and the local rod-like form at large $q$, joined by a
fitted crossover. Pötschke et al. (2000) found it the most accurate of the analytical expressions.
""",
        params={0: LB, 1: LL, 2: DUMMY, 3: I0},
        math=WLC + r"""
**Method 2.**

$$
S(q) = S_0(q)\,e^{-(ql_b/q_1)^{p_1}} + S_\mathrm{loc}(q)\Big[1 - e^{-(ql_b/q_1)^{p_1}}\Big], \qquad
S_\mathrm{loc} = \frac{a_1}{Ll_bq^2} + \frac{\pi}{qL},
$$

with the Sharp–Bloomfield function $S_0 = S_\mathrm{SB}$ ($R_g^2 = Ll_b/6$), $a_1 = 1$, $q_1 = 5.53$, $p_1 = 5.33$ for
$L/l_b > 2$, and the Debye function of $R_{g,0}$ with $a_1 = 0.0625$, $q_1 = 11.7\,l_b/L$, $p_1 = 3.95$ for
$L/l_b \le 2$. The Sharp–Bloomfield (Daniels) function is

$$
S_\mathrm{SB}(q) = P_\mathrm D(u) + \frac{l_b}{L}\left[\frac{4}{15} + \frac{7}{15u}
 - \Big(\frac{11}{15} + \frac{7}{15u}\Big)e^{-u}\right], \qquad u = q^2R_g^2 ,
$$

with the Debye function $P_\mathrm D$.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [20.0, 2000.0])),
        sketch=lambda fig, p: sketches.worm_chain(fig, p),
        extra_plots=[
            ("holtzer", "Holtzer plot qL·I/I₀ against q l_b for L = 20, 100, 1000 nm (l_b = 10 nm): Gaussian coil at small q l_b, rod plateau π at large q l_b.",
             _holtzer(1, [20.0, 100.0, 1000.0], lambda pv: f"L/l_b = {pv[1] / pv[0]:g}"), (5.2, 3.0)),
            ("accuracy", "All worm models divided by a Monte Carlo simulation of the worm-like chain (this model "
             "bold). " + MC_NOTE, _accuracy, (7.2, 2.8)),
        ],
        references=[PS96, POETSCHKE00, BENOIT53D, SASFIT],
        notes=["Against the Monte Carlo reference: within 3.2 % (L/l_b = 1), 1.5 % (5), 2.5 % (20) for q l_b ≤ 30.",
               LOCAL, "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-23: 1 − e^{−x} by expm1 (thin_objects).", "2026-12-13: local copy of the parameters."],
        see_also=_see("ff_worms_ps2_"),
        keywords=["worm-like chain", "semiflexible", "Kuhn length", "persistence length", "Pedersen-Schurtenberger"],
    ),
    Sheet(
        name="ff_worms_ps3_",
        title="Worm-like chain (Pedersen–Schurtenberger, method 3), with or without excluded volume",
        summary="""
Semiflexible chain in method 3 of Pedersen & Schurtenberger (1996): the exact low-$q$ function (Sharp–Bloomfield or
Debye, or the excluded-volume function $S_\\mathrm{EXV}$) up to $q_0$, a fitted power-law tail with the rod term
$\\pi/(qL)$ above, matched in value and slope at $q_0$. The variant with excluded volume (`exvol` ≥ 1) is the basis of
most worm-like micelle models.
""",
        params={0: LB, 1: LL, 2: EXV, 3: I0},
        math=WLC + r"""
**Method 3.** For $ql_b < q_0$:

* without excluded volume: $S_\mathrm{SB}$ with $R_g^2 = Ll_b/6$ ($L > 4l_b$) or the Debye function of $R_{g,0}$;
* with excluded volume ($L > 4l_b$): $S = S_\mathrm{EXV}(q) + C(n)\,\frac{l_b}{L}\Big[\frac{4}{15} + \frac{7}{15u} -
  \Big(\frac{11}{15} + \frac{7}{15u}\Big)e^{-u}\Big]$, $C = 3.06\,n^{-0.44}$ for $n > 10$, else 1, with

$$
S_\mathrm{EXV} = (1 - w)\,P_\mathrm D(u) + w\,\big[1.22\,x^{-1/\nu} + 0.4288\,x^{-2/\nu} - 1.651\,x^{-3/\nu}\big],
\quad w = \tfrac12\Big[1 + \tanh\frac{x - 1.523}{0.1477}\Big], \quad x = qR_g ,
$$

$\nu = 0.585$, $R_g^2 = \alpha^2Ll_b/6$ (the tail term is dropped where it would make $S$ increase, correction of
Chen et al. 2006).

For $ql_b > q_0$: $S = a_1(ql_b)^{-p_1} + a_2(ql_b)^{-p_2} + \pi/(qL)$ with $(p_1, p_2) = (4.95, 5.29)$ (no EV,
$L > 4l_b$), $(5.13, 7.47)$ (no EV, short), $(4.12, 4.42)$ (EV, long), $(5.36, 5.62)$ (EV, short) and $a_1, a_2$ from the
continuity of $S$ and $\mathrm dS/\mathrm dq$ at $q_0$ ($q_0 l_b = 3.1$ for $L > 4l_b$).

**Radius of gyration with excluded volume.** For $L > 4l_b$ method 3 uses $R_g^2 = \alpha^2 Ll_b/6$ in
$S_\mathrm{EXV}$ (Pedersen & Schurtenberger 1996; Chen, Butler & Magid 2006, eq. A.2): the finite length enters
through the $l_b/L$ term of the Sharp–Bloomfield correction. The finite-size $R_g^2 = \alpha^2R_{g,0}^2$ of Pedersen &
Schurtenberger (2004, eqs. 3–4) is the one of method 1 (`ff_worms_ps1_`) and of the short-chain branch $L \le 4l_b$.
Until 2026-12-13 SASfit used $\alpha^2R_{g,0}^2$ also here (up to 22 % off around $ql_b \approx 3$ for $L = 5l_b$).
The remaining difference to sasmodels/pySEB (plot below, ≤ 2 %) comes from the exponent of $\alpha^2$:
$\epsilon = 0.170$ (Pedersen & Schurtenberger, used here) vs $0.176$ (Chen et al., sasmodels).
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [0.0, 1.0]), params={1: 1000.0}),
        sketch=lambda fig, p: sketches.worm_chain(fig, p),
        extra_plots=[
            ("accuracy", "Without excluded volume: all worm models divided by a Monte Carlo simulation of the "
             "worm-like chain (this model bold). " + MC_NOTE, _accuracy, (7.2, 2.8)),
            ("seb", "With excluded volume against pySEBpolymers WormLikeChainEV (sasmodels code): the remaining "
             "difference comes from ε = 0.170 vs 0.176 in α², see above.", _seb("WormLikeChainEV", "pySEB (sasmodels)", ev=True),
             (5.2, 4.0)),
        ],
        references=[PS96, PS04, CHEN06, POETSCHKE00, SASFIT],
        notes=["Against the Monte Carlo reference (no excluded volume): within 2.5 % (L/l_b = 1), 1.7 % (5), "
               "2.4 % (20) for q l_b ≤ 30.",
               "The excluded-volume branch for L ≤ 4 l_b uses the Debye function of α R_g,0 below q₀.",
               LOCAL, "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-23: dS/dq at q₀ with a relative step (thin_objects); finite-size R_g² series for L ≪ l_b.",
                 "2026-12-13: local copy of the parameters; with excluded volume and L > 4 l_b R_g² = α²Ll_b/6 "
                 "(was α²R_g,0², patch 15z7)."],
        see_also=_see("ff_worms_ps3_"),
        keywords=["worm-like chain", "semiflexible", "excluded volume", "wormlike micelles", "Pedersen-Schurtenberger"],
    ),
    Sheet(
        name="ff_worms_ps1_",
        title="Worm-like chain (Pedersen–Schurtenberger, method 1), with or without excluded volume",
        summary="""
Semiflexible chain in method 1 of Pedersen & Schurtenberger (1996): a crossover between a Gaussian-chain function
(Debye, or $S_\\mathrm{EXV}$ with excluded volume) and the thin rod, multiplied by a correction polynomial fitted to
Monte Carlo data.
""",
        params={0: LB, 1: LL, 2: EXV, 3: I0},
        math=WLC + r"""
**Method 1.**

$$
S(q) = \Big[(1 - \chi)\,S_\mathrm{chain}(q) + \chi\,S_\mathrm{rod}(q)\Big]\,\Gamma(\xi), \qquad
\chi = e^{-1/\xi^5}, \qquad
\Gamma = 1 + (1-\chi)\sum_{i=2}^5 A_i\xi^i + \chi\sum_{i=0}^2 B_i\xi^{-i},
$$

with the scaled variable $\xi = q\,\pi R_g^2/(2L)$ (no EV) or $\xi = ql_b\,(\pi l_b/1.103L)^{3/2}(R_g/l_b)^{2.564}$ (EV),
coefficients $A_i(n), B_i(n)$ from the fit, $S_\mathrm{chain}$ the Debye function of $R_{g,0}$ or $S_\mathrm{EXV}$ of
$\alpha R_{g,0}$, and the thin rod $S_\mathrm{rod} = 2\,\mathrm{Si}(qL)/(qL) - j_0^2(qL/2)$. For $ql_b > 10$:
$S = \pi/(qL) + [S_{10} - \pi/(10n)]\,(10/ql_b)^2$, continuous at $ql_b = 10$.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [20.0, 2000.0])),
        sketch=lambda fig, p: sketches.worm_chain(fig, p),
        extra_plots=[("accuracy", "All worm models divided by a Monte Carlo simulation of the worm-like chain (this "
                      "model bold). " + MC_NOTE, _accuracy, (7.2, 2.8))],
        references=[PS96, POETSCHKE00, SASFIT],
        notes=["Against the Monte Carlo reference: within 1.2 % (L/l_b = 1), 4.1 % (5), 2.7 % (20) for q l_b ≤ 30.",
               LOCAL, "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-12-13: local copy of the parameters."],
        see_also=_see("ff_worms_ps1_"),
        keywords=["worm-like chain", "semiflexible", "Pedersen-Schurtenberger"],
    ),
    Sheet(
        name="ff_kholodenko_worm",
        title="Worm-like chain (Kholodenko)",
        summary="""
Kholodenko's analytical approximation for the semiflexible chain (Dirac propagator, 1993): exact rod and Gaussian
limits and a smooth crossover; one integral over the contour.
""",
        params={0: LB, 1: LL, 2: DUMMY, 3: I0},
        math=WLC + r"""
**Kholodenko.** With $X = 3L/l_b$,

$$
S(q) = \frac{2}{X}\int_0^X\Big(1 - \frac{x}{X}\Big) f(x)\,\mathrm dx, \qquad
f(x) = \begin{cases}
\dfrac{\sinh(Ex)}{E\sinh x}, & E = \sqrt{1 - (ql_b/3)^2},\; ql_b < 3,\\[2mm]
\dfrac{x}{\sinh x}, & ql_b = 3,\\[2mm]
\dfrac{\sin(Fx)}{F\sinh x}, & F = \sqrt{(ql_b/3)^2 - 1},\; ql_b > 3 .
\end{cases}
$$

Beyond $q = 10\pi/l_b$ ($L > l_b$) or $10\pi/L$ ($L \le l_b$) the oscillating integral is replaced by its asymptote

$$
S \simeq \frac{\pi}{L\sqrt{q^2 - 9/l_b^2}} - \frac{2}{(qL)^2}
$$

($\int_0^\infty \sin(Fx)/\sinh x\,\mathrm dx = \tfrac\pi2\tanh\tfrac{\pi F}{2}$ plus the end-point term of the rod);
relative error < 2·10⁻⁴ at the switch.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [20.0, 2000.0])),
        sketch=lambda fig, p: sketches.worm_chain(fig, p),
        extra_plots=[
            ("accuracy", "All worm models divided by a Monte Carlo simulation of the worm-like chain (this model "
             "bold). " + MC_NOTE, _accuracy, (7.2, 2.8)),
            ("seb", "Cross-check with pySEBpolymers WormLikeChain (Kholodenko's two-point function integrated "
             "independently): agreement to 4·10⁻⁴.", _seb("WormLikeChain", "pySEB"), (5.2, 4.0)),
        ],
        references=[KHOLODENKO93, POETSCHKE00, SVANEBORG12, SASFIT],
        notes=["Against the Monte Carlo reference: within 4.5 % (L/l_b = 1), 3.3 % (5), 4.4 % (20) for q l_b ≤ 30.",
               LOCAL, "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-12-13: beyond the switch q the rod asymptote π/(qL) was used (up to 2 % off for L ≈ l_b); now "
                 "π/(L√(q² − 9/l_b²)) − 2/(qL)². Local copy of the parameters."],
        see_also=_see("ff_kholodenko_worm"),
        keywords=["worm-like chain", "semiflexible", "Kholodenko"],
    ),
    Sheet(
        name="ff_koyama_worm",
        title="Worm-like chain (Koyama)",
        summary="""
Koyama's approximation (1973): the distribution of the distance of two points of the worm-like chain is replaced by a
shifted Gaussian with the exact second and fourth moments. Exact for rods and Gaussian chains, but up to 14 % too low
in the crossover region of long chains (see the comparison below).
""",
        params={0: LB, 1: LL, 2: DUMMY, 3: I0},
        math=WLC + r"""
**Koyama.** With $x = 2s/l_b$, $X = 2L/l_b$ and $\sigma = ql_b/2$,

$$
S = \frac{2}{X^2}\int_0^X (X - x)\,\phi(x)\,\mathrm dx, \qquad
\phi(x) = \exp\!\Big(-\frac{\sigma^2}{3}\,xf(x)\Big)\; j_0\big(\sigma\,xg(x)\big),
$$

$$
x^2g^2 = \frac{2\langle r^2\rangle}{l_b^2}\sqrt{10\Big(1 - \frac{3K}{5}\Big)},\quad
xf = \frac{2\langle r^2\rangle}{l_b^2} - \frac{x^2g^2}{2},\quad K = \frac{\langle r^4\rangle}{\langle r^2\rangle^2},
$$

with $\langle r^2\rangle = \tfrac{l_b^2}{2}(x - 1 + e^{-x})$ and
$\langle r^4\rangle = \tfrac{l_b^4}{4}\big[\tfrac53x^2 - \tfrac{52}{9}x - \tfrac{2}{27}(1 - e^{-3x}) + 8(1 - e^{-x})
- 2xe^{-x}\big]$ of the worm-like chain.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [20.0, 2000.0])),
        sketch=lambda fig, p: sketches.worm_chain(fig, p),
        extra_plots=[("accuracy", "All worm models divided by a Monte Carlo simulation of the worm-like chain (this "
                      "model bold). " + MC_NOTE, _accuracy, (7.2, 2.8))],
        references=[KOYAMA73, POETSCHKE00, SASFIT],
        notes=["Against the Monte Carlo reference: within 1.9 % (L/l_b = 1) but 9.7 % (5) and 13.6 % (20) too low "
               "around q l_b ≈ 4; Pötschke et al. (2000) found the same. Prefer `ff_worms_ps2_` or `ff_worms_ps3_`.",
               "The star of worm-like arms `ff_broken_worms_star` uses the same arm model.",
               LOCAL, "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-12-13: the integral was evaluated two or three times per call (a check for non-finite "
                 "values); now once. Local copy of the parameters."],
        see_also=_see("ff_koyama_worm"),
        keywords=["worm-like chain", "semiflexible", "Koyama"],
    ),
    Sheet(
        name="ff_freely_joined_chain_of_rods",
        title="Freely jointed chain of rods",
        summary="""
$N = L/l_b$ thin rigid rods of length $l_b$ joined by free hinges: a discrete model of a stiff chain with kinks at
the joints. Same Gaussian and rod limits as the worm-like chain, but a different crossover.
""",
        params={0: P("length l_b of one rod (segment)", "nm", "(0, ∞)"), 1: LL, 2: DUMMY, 3: I0},
        math=r"""
With $x = ql_b$, the amplitude of a rod about its end $G = \mathrm{Si}(x)/x$, $\gamma = \sin x/x$ (the phase factor
between the two ends of a rod) and $N = L/l_b$,

$$
S(q) = \frac{2}{N}\Big[G - \tfrac12 j_0^2(x/2)\Big]
     + \frac{2}{N}\,G^2\,\frac{N(1 - \gamma) - 1 + \gamma^N}{N(1 - \gamma)^2}:
$$

the form factor of one rod (per segment) plus the correlations of all pairs of segments $i < j$, which carry the
factor $G^2\gamma^{\,j-i-1}$. For non-integer $N$ and $\gamma < 0$, $\gamma^N = |\gamma|^N\cos(\pi N)$. $R_g^2 =
Nl_b^2/6 + \dots$ for large $N$ (Gaussian chain of $N$ steps of length $l_b$); at large $q$, $S \simeq \pi/(qL)$.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [20.0, 2000.0])),
        sketch=lambda fig, p: sketches.worm_chain(fig, p, kind="rods", note=f"N = L/l_b = {p[1] / p[0]:.3g} rods"),
        extra_plots=[("accuracy", "All models divided by a Monte Carlo simulation of the worm-like chain (this "
                      "model bold): the freely jointed chain is a different model (kinks instead of a continuous "
                      "bending). " + MC_NOTE, _accuracy, (7.2, 2.8))],
        references=[POETSCHKE00, PEDERSEN, SASFIT],
        notes=[LOCAL, "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-23: series for small q l_b (cancellation); γ^N NaN for γ < 0 and non-integer N (now "
                 "|γ|^N cos πN).", "2026-12-13: local copy of the parameters."],
        see_also=_see("ff_freely_joined_chain_of_rods"),
        keywords=["freely jointed chain", "Kuhn segment", "rods", "stiff chain"],
    ),
]
