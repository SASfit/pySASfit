"""Sheets of the form factors in the menu group "polymer rings" (plugin polymer_rings): the Gaussian ring (Casassa),
two rings with excluded volume (Bensafi-Maschke-Benmouna, Bloomfield-Zimm) and two multi-loop structures of Gaussian
rings (twisted ring, daisy). Cross-checked with pySEBpolymers (GaussianLoop, FloryLoop) where it builds the same
structure."""

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import SASFIT
from .polymer_stars import SVANEBORG12

CASASSA65 = Ref("Casassa, E. F. (1965). Some statistical properties of flexible ring polymers. J. Polym. Sci. A 3, "
                "605–614.", doi="10.1002/pol.1965.100030217")
BENSAFI00 = Ref("Bensafi, A., Maschke, U. & Benmouna, M. (2000). Cyclic polymers in good solvents. Polym. Int. 49, "
                "175–183.", doi="10.1002/(SICI)1097-0126(200002)49:2<175::AID-PI323>3.0.CO;2-M")
BLOOMFIELD66 = Ref("Bloomfield, V. & Zimm, B. H. (1966). Viscosity, sedimentation, et cetera, of ring- and "
                   "straight-chain polymers in dilute solution. J. Chem. Phys. 44, 315–323.", doi="10.1063/1.1726463")
BURCHARD80 = Ref("Burchard, W. & Schmidt, M. (1980). Static and dynamic structure factors calculated for flexible ring "
                 "macromolecules. Polymer 21, 745.", doi="10.1016/0032-3861(80)90289-X")
BURCHARD96 = Ref("Burchard, W., Michel, E. & Trappe, V. (1996). Conformational properties of multiply twisted ring "
                 "systems and daisy-like structures. Macromolecules 29, 5934–5939.", doi="10.1021/ma9603286")
GOOSSEN15 = Ref("Gooßen, S., Brás, A. R., Pyckhout-Hintzen, W., Wischnewski, A., Richter, D., Rubinstein, M., "
                "Roovers, J., Lutz, P. J., Jeong, Y., Chang, T. & Vlassopoulos, D. (2015). Influence of the solvent "
                "quality on ring polymer dimensions. Macromolecules 48, 1598–1605.", doi="10.1021/ma502518p")

RG = P("radius of gyration R_g of the ring", "nm", "[0, ∞)")
RG1 = P("radius of gyration R_g,1r of one loop", "nm", "[0, ∞)")
NU = P("Flory exponent ν = (1 + ε)/2 (1/2 θ-solvent, 0.588 good solvent)", "–", "(0, ∞)")
I0 = P("forward scattering I(q = 0)", "[I]")
M = P("number m of loops", "–", "[1, ∞)")
DUMMY = P("not used", "–")
SEE = ["ff_ringpolymerCasassa", "ff_ringpolymerBMB", "ff_ringpolymerBZ", "ff_mmemberedtwistedring",
       "ff_daisylikering", "ff_gauss", "ff_generalized_gaussian_coil"]


def _see(name):
    return [n for n in SEE if n != name]


def _seb(build, prm, label):
    """Port (lines) against the structure built with pySEBpolymers (circles) for several parameter vectors."""

    def draw(fig, spec, p):
        from .. import figures

        q = np.logspace(-3, 1, 120)
        ax = fig.add_axes([0.11, 0.38, 0.86, 0.58])
        ar = fig.add_axes([0.11, 0.12, 0.86, 0.2], sharex=ax)
        for (lab, pv), col in zip(prm(p), (figures.INK, *figures.SERIES)):
            y = figures.evaluate(spec, q, pv)
            s = build(pv).form_factor(q, label(pv))
            ax.plot(q, y / pv[3], color=col, lw=1.3, label=lab)
            ax.plot(q[::6], s[::6], "o", ms=3.5, mfc="none", mec=col)
            ar.plot(q, y / pv[3] / s, color=col, lw=1.2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylabel(r"$I(q)/I_0$")
        ax.legend(fontsize=8, title="lines: port, circles: pySEB", title_fontsize=7)
        for t in ax.get_xticklabels():
            t.set_visible(False)
        ar.ticklabel_format(axis="y", useOffset=False)
        lo, hi = ar.get_ylim()
        if hi - lo < 2e-3:  # agreement to rounding: show a ±1 % band instead of noise
            ar.set_ylim(0.99, 1.01)
        ar.set_xlabel(r"$q$ [nm$^{-1}$]")
        ar.set_ylabel("ratio")
        ar.set_xlim(q[0], q[-1])

    return draw


def _single(kind):
    def build(pv):
        from pysasfit.seb import Structure

        s = Structure("ring")
        s.add(kind, "r", tag="r")
        return s

    return build


def _daisy(pv):
    from pysasfit.seb import Structure

    s = Structure("daisy")
    s.add("GaussianLoop", "r0", tag="r")
    for i in range(1, int(pv[1])):
        s.link("GaussianLoop", f"r{i}.contour", "r0.contour#a", tag="r")
    return s


def _kratky_cmp(curves, ylabel=r"$q^2R_g^2\,I(q)/I(0)$"):
    """Kratky plot (q R_g)² I/I(0) against q R_g for [(label, port name, parameter vector, R_g)]."""

    def draw(fig, spec, p):
        from .. import figures

        ax = fig.add_subplot(111)
        x = np.logspace(-1.5, 1.5, 400)
        for (lab, name, pv, rg), col in zip(curves(p), (figures.INK, *figures.SERIES)):
            sp = figures._ports_get(name)
            y = figures.evaluate(sp, x / rg, pv)
            ax.plot(x, x**2 * y / y[0], color=col, lw=1.4, label=lab)
        ax.set_xscale("log")
        ax.set_xlabel(r"$qR_g$")
        ax.set_ylabel(ylabel)
        ax.set_xlim(x[0], x[-1])
        ax.legend(fontsize=8)

    return draw


EV_MATH = r"""
For a ring of $N$ segments the mean square distance of two points depends only on the contour fraction $x$ between
them, $\langle r^2\rangle = A\,s(x)$ with $s(x) = s(1 - x)$. With the Gaussian approximation for the distance
distribution,

$$
P(q) = 2\int_0^1 (1 - x)\,e^{-q^2A s(x)/6}\,\mathrm dx = 2\int_0^{1/2} e^{-\mu s(x)}\,\mathrm dx, \qquad
\mu = \frac{q^2R_g^2}{6K}, \qquad K = \int_0^1 (1 - x)\,s(x)\,\mathrm dx ,
$$

($R_g^2 = A K$), $P(0) = 1$ and $P \simeq 1 - q^2R_g^2/3$. With $\epsilon = 2\nu - 1$:
"""

SHEETS = [
    Sheet(
        name="ff_ringpolymerCasassa",
        title="Gaussian ring polymer (Casassa)",
        summary="""
Form factor of a flexible ring polymer with Gaussian statistics (θ-solvent), Casassa 1965: the ring analogue of the
Debye function.
""",
        params={0: RG, 1: DUMMY, 2: DUMMY, 3: I0},
        math=r"""
Two points of a Gaussian ring a contour fraction $x$ apart are connected by two Gaussian paths of $xN$ and
$(1 - x)N$ segments in parallel: $\langle r^2\rangle = Nb^2x(1 - x)$, $R_g^2 = Nb^2/12$. Averaging
$e^{-q^2\langle r^2\rangle/6}$ over $x$ gives

$$
I(q) = I_0\,\frac{\sqrt2}{u}\,D\!\left(\frac{u}{\sqrt2}\right), \qquad u = qR_g, \qquad
D(x) = e^{-x^2}\int_0^x e^{t^2}\,\mathrm dt
$$

(Dawson function). $I \simeq I_0(1 - u^2/3)$ at small $q$ and $I \simeq I_0/u^2$ at large $q$: the Kratky plot
$u^2I/I_0$ has a maximum and tends to 1, half the plateau of a linear Gaussian chain (Burchard & Schmidt 1980); the
$q^{-2}$ tail itself equals that of a linear chain of the same $N$ (whose $R_g^2$ is twice as large).
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(0, [5.0, 20.0])),
        sketch=lambda fig, p: sketches.polymer_rings(fig, p, kind="single", note="Gaussian ring; dashed: R_g"),
        extra_plots=[
            ("kratky", "Kratky plot against qR_g: ring (maximum, plateau 1) and linear Gaussian chain (plateau 2).",
             _kratky_cmp(lambda p: [("ring (Casassa)", "ff_ringpolymerCasassa", [10.0, 0, 0, 1.0], 10.0),
                                    ("linear chain (Debye)", "ff_gauss", [10.0, 0, 1.0], 10.0)]), (5.2, 3.0)),
            ("seb", "Cross-check with pySEBpolymers (GaussianLoop): agreement to 1e-14.",
             _seb(_single("GaussianLoop"), lambda p: [(f"R_g = {r:g} nm", [r, 0, 0, 1.0]) for r in (5.0, 10.0, 20.0)],
                  lambda pv: {"beta_r": 1.0, "Rg_r": pv[0]}), (5.2, 4.0)),
        ],
        references=[CASASSA65, BURCHARD80, SVANEBORG12, SASFIT],
        notes=["No amplitude and no volume function (`_f`, `_v` return 0)."],
        see_also=_see("ff_ringpolymerCasassa"),
        keywords=["ring polymer", "cyclic polymer", "Casassa", "Gaussian ring", "Dawson"],
    ),
    Sheet(
        name="ff_ringpolymerBMB",
        title="Ring polymer with excluded volume (Bensafi–Maschke–Benmouna)",
        summary="""
Ring polymer with excluded volume (Flory exponent $\\nu$): the Casassa distances $x(1-x)$ are raised to the power
$2\\nu$ (Bensafi, Maschke & Benmouna 2000). It is the ring counterpart of the generalized Gaussian coil;
$\\nu = 1/2$ gives the Casassa ring.
""",
        params={0: RG, 1: DUMMY, 2: NU, 3: I0},
        math=EV_MATH + r"""

$$
s(x) = \big[x(1 - x)\big]^{1+\epsilon}, \qquad K = B(2+\epsilon,\,3+\epsilon)
= \frac{\Gamma(2+\epsilon)\,\Gamma(3+\epsilon)}{\Gamma(5+2\epsilon)} .
$$

At large $q$, $I \propto q^{-1/\nu}$. The integrand of $2\int_0^{1/2}$ is concentrated near $x = 0$ for large
$qR_g$; the integration is cut where $\mu s(x) > 45$ (integrand < 3·10⁻²⁰). This is the FloryLoop sub-unit of
pySEBpolymers (same $s(x)$, $R_g^2 = A\,B(2\nu+1, 2\nu+1)/2$).
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [1.0 / 3.0, 0.588])),
        sketch=lambda fig, p: sketches.polymer_rings(fig, p, kind="single", swollen=True,
                                                     note="ring with excluded volume; dashed: R_g"),
        extra_plots=[("seb", "Cross-check with pySEBpolymers (FloryLoop) for ν = 0.4, 0.5, 0.588: agreement to 1e-13.",
                      _seb(_single("FloryLoop"), lambda p: [(f"$\\nu$ = {v:g}", [10.0, 0, v, 1.0]) for v in (0.4, 0.5, 0.588)],
                           lambda pv: {"beta_r": 1.0, "Rg_r": pv[0], "nu_r": pv[2]}), (5.2, 4.0))],
        references=[BENSAFI00, GOOSSEN15, SVANEBORG12, SASFIT],
        notes=["The name BMB refers to Bensafi, Maschke and Benmouna.",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-17: the integration is cut at the end-point layer (adaptive integration over [0, 1] "
                 "returned 0 or wrong values for qR_g ≳ 300).",
                 "2026-12-13: the scratch values (p[MAXPAR−4 … MAXPAR−1]) were written into the caller's parameters; "
                 "now a local copy (reentrant), integration errors are passed on."],
        see_also=_see("ff_ringpolymerBMB"),
        keywords=["ring polymer", "excluded volume", "Flory exponent", "good solvent"],
    ),
    Sheet(
        name="ff_ringpolymerBZ",
        title="Ring polymer with excluded volume (Bloomfield–Zimm)",
        summary="""
Ring polymer with excluded volume in the Bloomfield–Zimm picture: the two arcs between two points of the ring act
like two chains with excluded volume in parallel. $\\nu = 1/2$ gives the Casassa ring.
""",
        params={0: RG, 1: DUMMY, 2: NU, 3: I0},
        math=EV_MATH + r"""

$$
s(x) = \frac{\big[x(1 - x)\big]^{1+\epsilon}}{(1 - x)^{1+\epsilon} + x^{1+\epsilon}}
= \left[\frac{1}{x^{1+\epsilon}} + \frac{1}{(1-x)^{1+\epsilon}}\right]^{-1}
$$

(Bloomfield & Zimm 1966; Bensafi et al. 2000), $K$ by numerical integration. For nearby points both models give
$s \simeq x^{1+\epsilon}$, but they differ in how the distance levels off towards $x = 1/2$; at the same $R_g$ the
form factors differ by up to 14 % ($\nu = 0.4$), 9 % ($\nu = 0.588$) and 18 % ($\nu = 0.7$) from
`ff_ringpolymerBMB` (plot below). For $\nu = 1/2$ both are the Casassa ring. The integration is cut where
$\mu s(x) > 90$.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [1.0 / 3.0, 0.588])),
        sketch=lambda fig, p: sketches.polymer_rings(fig, p, kind="single", swollen=True,
                                                     note="ring with excluded volume; dashed: R_g"),
        extra_plots=[("models", "Kratky plot against qR_g for ν = 0.588: Bloomfield–Zimm, Bensafi–Maschke–Benmouna "
                      "(= pySEB FloryLoop) and the Gaussian (Casassa) ring.",
                      _kratky_cmp(lambda p: [("Bloomfield–Zimm, ν = 0.588", "ff_ringpolymerBZ", [10.0, 0, 0.588, 1.0], 10.0),
                                             ("BMB, ν = 0.588", "ff_ringpolymerBMB", [10.0, 0, 0.588, 1.0], 10.0),
                                             ("Casassa (ν = 1/2)", "ff_ringpolymerCasassa", [10.0, 0, 0, 1.0], 10.0)]),
                      (5.2, 3.0))],
        references=[BLOOMFIELD66, BENSAFI00, GOOSSEN15, SASFIT],
        notes=["No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-17: the integration is cut at the end-point layer (see `ff_ringpolymerBMB`).",
                 "2026-12-13: scratch values on a local copy of the parameters (reentrant), errors passed on."],
        see_also=_see("ff_ringpolymerBZ"),
        keywords=["ring polymer", "excluded volume", "Bloomfield-Zimm"],
    ),
    Sheet(
        name="ff_mmemberedtwistedring",
        title="Multiply twisted ring (chain of m loops)",
        summary="""
A Gaussian ring twisted $m - 1$ times forms a linear sequence of $m$ loops, each joined to the next at two opposite
points (Burchard, Michel & Trappe 1996). $m = 1$ is the Casassa ring; $R_{g,1r}$ is the radius of gyration of one
loop.
""",
        params={0: RG1, 1: M, 2: DUMMY, 3: I0},
        math=r"""
With the Casassa form factor $P_{1r}$ of one loop (which is also its amplitude about any of its points) and the
phase factor $e^{-q^2R_{g,1r}^2/2}$ between two opposite points of a loop
($\langle r^2\rangle = Nb^2/4 = 3R_{g,1r}^2$),

$$
I(q) = I_0\left[\frac{P_{1r}}{m} + \frac{2}{m^2}\,P_{1r}^2\sum_{j=1}^{m-1}(m - j)\,
       e^{-q^2R_{g,1r}^2(j-1)/2}\right], \qquad P_{1r} = \frac{\sqrt2}{u}D\!\left(\frac{u}{\sqrt2}\right),
\quad u = qR_{g,1r} .
$$

Two loops $j$ apart are separated by $j - 1$ intermediate loops. For non-integer $m$ the result is interpolated
linearly between $\lfloor m\rfloor$ and $\lfloor m\rfloor + 1$.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [1.0, 8.0])),
        sketch=lambda fig, p: sketches.polymer_rings(fig, p, m=p[1], kind="twisted",
                                                     note=f"m = {int(p[1])} loops in a row"),
        extra_plots=[("kratky", "Kratky plot against qR_g,1r for m = 1, 3, 8.",
                      _kratky_cmp(lambda p: [(f"m = {m}", "ff_mmemberedtwistedring", [10.0, m, 0, 1.0], 10.0)
                                             for m in (1, 3, 8)], ylabel=r"$q^2R_{g,1r}^2\,I(q)/I(0)$"),
                      (5.2, 3.0))],
        references=[BURCHARD96, CASASSA65, SASFIT],
        notes=["pySEBpolymers cannot build this structure (loops joined at two points form closed cycles; the "
               "Svaneborg–Pedersen formalism covers trees of sub-units).",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-27: m < 1 rejected.",
                 "2026-12-10: the junction factor was exp(−qR_g(j−1)/2) (odd in q, no Guinier law); now "
                 "exp(−q²R_g²(j−1)/2).",
                 "2026-12-13: unreachable old code removed."],
        see_also=_see("ff_mmemberedtwistedring"),
        keywords=["ring polymer", "twisted ring", "multiple loops"],
    ),
    Sheet(
        name="ff_daisylikering",
        title="Daisy-like ring (m loops joined at one point)",
        summary="""
$m$ Gaussian rings (petals) joined at one common point (Burchard, Michel & Trappe 1996): a star whose arms are
loops. $m = 1$ is the Casassa ring; $R_{g,1r}$ is the radius of gyration of one loop.
""",
        params={0: RG1, 1: M, 2: DUMMY, 3: I0},
        math=r"""
For a Gaussian ring the amplitude about any of its points equals its form factor $P_{1r}$, so the combinatorial star
of $m$ loops (see `ff_benoitstar`) gives

$$
I(q) = \frac{I_0}{m}\Big[P_{1r} + (m - 1)\,P_{1r}^2\Big], \qquad
P_{1r} = \frac{\sqrt2}{u}D\!\left(\frac{u}{\sqrt2}\right), \quad u = qR_{g,1r} .
$$

For non-integer $m$ the result is interpolated linearly between $\lfloor m\rfloor$ and $\lfloor m\rfloor + 1$.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(1, [1.0, 8.0])),
        sketch=lambda fig, p: sketches.polymer_rings(fig, p, m=p[1], kind="daisy",
                                                     note=f"m = {int(p[1])} loops at one point"),
        extra_plots=[("seb", "Cross-check with pySEBpolymers (m GaussianLoop sub-units linked at one contour point): "
                      "agreement to 1e-14.",
                      _seb(_daisy, lambda p: [(f"m = {m}", [10.0, m, 0, 1.0]) for m in (1, 3, 6)],
                           lambda pv: {"beta_r": 1.0, "Rg_r": pv[0]}), (5.2, 4.0))],
        references=[BURCHARD96, CASASSA65, SVANEBORG12, SASFIT],
        notes=["No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-27: I₀ was applied twice (I₀³ scaling); m < 1 rejected."],
        see_also=_see("ff_daisylikering") + ["ff_benoitstar"],
        keywords=["ring polymer", "daisy", "multiple loops", "star of rings"],
    ),
]
