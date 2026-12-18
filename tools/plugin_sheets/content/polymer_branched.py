"""Sheets of the form factors in the menu group "branched polymers" (plugin hyperbranched_polymer): combs of
Casassa & Berry, the ideal dendrimer, hyperbranched polymers in the fractal approach of Burchard and randomly branched
f-functional polycondensates (cascade theory). The regular comb and the dendrimer are cross-checked against
pySEBpolymers (pysasfit.seb)."""

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import SASFIT
from .polymer_stars import SVANEBORG12

CASASSA66 = Ref("Casassa, E. F. & Berry, G. C. (1966). Angular distribution of intensity of Rayleigh scattering from "
                "comblike branched molecules. J. Polym. Sci. A-2 4, 881–897.", doi="10.1002/pol.1966.160040601")
BURCHARD82 = Ref("Burchard, W., Kajiwara, K. & Nerger, D. (1982). Static and dynamic scattering behavior of regularly "
                 "branched chains: a model of soft-sphere microgels. J. Polym. Sci. Polym. Phys. Ed. 20, 157–171.",
                 doi="10.1002/pol.1982.180200201")
HAMMOUDA92 = Ref("Hammouda, B. (1992). Structure factor for starburst dendrimers. J. Polym. Sci. B Polym. Phys. 30, "
                 "1387–1390.", doi="10.1002/polb.1992.090301209")
JURA23 = Ref("Jura, M. & Bishop, M. (2023). The scattering functions of ideal tri-functional comb and dendrimer "
             "polymers. J. Chem. Phys. 159, 034906.", doi="10.1063/5.0160446")
BURCHARD04 = Ref("Burchard, W. (2004). Angular dependence of scattered light from hyperbranched structures in a good "
                 "solvent. A fractal approach. Macromolecules 37, 3841–3849.", doi="10.1021/ma049950l")
KBG70 = Ref("Kajiwara, K., Burchard, W. & Gordon, M. (1970). Angular distribution of Rayleigh scattering from randomly "
            "branched polycondensates. Br. Polym. J. 2, 110–115.", doi="10.1002/pi.4980020203")
BURCHARD83 = Ref("Burchard, W. (1983). Static and dynamic light scattering from branched polymers and biopolymers. "
                 "Adv. Polym. Sci. 48, 1–124 (section C.2).", doi="10.1007/3-540-12030-0_1")

HAMMOUDA12 = Ref("Hammouda, B. (2012). Small-angle scattering from branched polymers. Macromol. Theory Simul. 21, "
                 "372–381.", doi="10.1002/mats.201100111")


def _kratky_lines(curves, xlabel=r"$q R$", ylabel=r"$(qR)^2\, I(q)/I(0)$", xmax=12.0):
    """curves: [(label, callable(x) -> I/I0 at x = q R)]."""

    def draw(fig, spec, p):
        from .. import figures

        ax = fig.add_subplot(111)
        x = np.linspace(1e-3, xmax, 400)
        cols = (figures.INK, *figures.SERIES, "#9b59b6", "#7f8c8d", "#b08d00")
        for (lab, fn), col in zip(curves, cols):
            ax.plot(x, x**2 * fn(x), color=col, lw=1.4, label=lab)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.set_xlim(0, xmax)
        ax.set_ylim(bottom=0)
        ax.legend(fontsize=8)

    return draw


def _port(name, p):
    from pysasfit.studio import ports

    spec = ports.get(name)
    pv = np.zeros(50)
    pv[: len(p)] = p
    return lambda x: spec(np.asarray(x, float), pv) / pv[3]


def _debye(x):
    u = np.asarray(x, float) ** 2
    return np.where(u < 1e-8, 1.0, 2 * (np.expm1(-u) + u) / np.where(u < 1e-8, 1.0, u * u))


def _seb_ratio(curves, label):
    """[(legend, port I(q), seb I(q))] on a q grid: I(q) of both (lines, circles) and their ratio."""

    def draw(fig, spec, p):
        from .. import figures

        q = np.logspace(-3, 1, 120)
        ax = fig.add_axes([0.11, 0.38, 0.86, 0.58])
        ar = fig.add_axes([0.11, 0.12, 0.86, 0.2], sharex=ax)
        for (lab, fp, fs), col in zip(curves, (figures.INK, *figures.SERIES)):
            y, s = fp(q), fs(q)
            ax.plot(q, y, color=col, lw=1.3, label=lab)
            ax.plot(q[::6], s[::6], "o", ms=3.5, mfc="none", mec=col)
            ar.plot(q, y / s, color=col, lw=1.2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylabel(r"$I(q)/I_0$")
        ax.legend(fontsize=8, title=f"lines: port, circles: {label}", title_fontsize=7)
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


def _seb_comb(f, lam, rg):
    def fn(q):
        from pysasfit.seb import Structure

        s = Structure("comb")
        s.add("GaussianPolymer", "bb0", tag="bb")
        for i in range(1, f + 1):
            s.link("GaussianPolymer", f"bb{i}.end1", f"bb{i-1}.end2", tag="bb")
        for i in range(f):
            s.link("GaussianPolymer", f"sc{i}.end1", f"bb{i}.end2", tag="sc")
        prm = {"beta_bb": lam / (f + 1), "Rg_bb": rg * np.sqrt(lam / (f + 1)),
               "beta_sc": (1 - lam) / f, "Rg_sc": rg * np.sqrt((1 - lam) / f)}
        return s.form_factor(q, prm)

    return fn


def _seb_dendrimer(shells, a):
    def fn(q):
        from pysasfit.seb import builders

        n = 3 * (2**shells - 1)
        prm = {}
        for g in range(shells):
            prm[f"beta_g{g}"] = 1.0
            prm[f"Rg_g{g}"] = a / np.sqrt(n)
        return builders.dendrimer(shells, functionality=3).form_factor(q, prm)

    return fn


def _port_q(name, p):
    from pysasfit.studio import ports

    spec = ports.get(name)
    pv = np.zeros(50)
    pv[: len(p)] = p
    return lambda q: spec(np.asarray(q, float), pv)


def _zimm_plot(fig, spec, p):
    """1/I against q² for the four types: type 0 is a straight line by construction."""
    from .. import figures

    ax = fig.add_subplot(111)
    sig = p[0]
    q = np.linspace(1e-3, 3.0 / sig, 300)
    for t, col in zip(range(4), (figures.INK, *figures.SERIES)):
        pv = np.array(p, float).copy()
        pv[4] = t
        y = figures.evaluate(spec, q, pv)
        ax.plot((q * sig) ** 2, pv[3] / y, color=col, lw=1.4, label=f"type {t}")
    ax.set_xlabel(r"$(q\sigma)^2$")
    ax.set_ylabel(r"$I_0/I(q)$")
    ax.set_xlim(0, 9)
    ax.legend(fontsize=8)


COMB_MATH = r"""
**Model.** A backbone of $N_0 = \lambda N$ segments carries $f$ side chains of $n_b = (1-\lambda)N/f$ segments each;
all sections are Gaussian (random flight). With $k = q^2b^2/6$ the double sum over all segment pairs of a comb with
the side chains at the backbone positions $i_1 \dots i_f$ is (Casassa & Berry 1966, eq. 2)

$$
\frac{k^2N^2P}{2} = e^{-kN_0} - 1 + kN_0 + f\,(e^{-kn_b} - 1 + kn_b)
 + (1 - e^{-kn_b})\sum_{p}\big(2 - e^{-ki_p} - e^{-k(N_0-i_p)}\big)
 + (1 - e^{-kn_b})^2\sum_{p<v} e^{-k|i_p - i_v|} .
$$

In the variables of the function, $x^2 = q^2R_g^2 = kN$, with $R_g$ the radius of gyration of a **linear chain of
all $N$ segments**, the backbone and side-chain Debye variables are $b = \lambda x^2$ and $a = (1-\lambda)x^2/f$.
"""

SHEETS = [
    Sheet(
        name="ff_comb_regular",
        title="Regular comb of Gaussian chains (Casassa–Berry)",
        summary="""
Comb polymer with $f$ identical Gaussian side chains grafted at equal distances to a Gaussian backbone, which is
divided into $f + 1$ equal sections (Casassa & Berry 1966, the "regular, symmetrical comb"). $\\lambda$ is the
fraction of the segments in the backbone.
""",
        params={0: P("R_g of a linear chain with the same total number of segments (not the R_g of the comb)", "nm",
                     "(0, ∞)"),
                1: P("number of side chains f", "–", "(1, ∞)"),
                2: P("fraction λ of the segments in the backbone", "–", "[0, 1]"),
                3: P("forward scattering I(q = 0)", "[I]")},
        math=COMB_MATH + r"""
For equal spacing, $i_p = pN_0/(f+1)$, the sums are geometric series (Casassa & Berry, eq. 4). The code evaluates
them with $c = b/(f+1)$ and the positive auxiliary functions $g(z) = (e^{-z} - 1 + z)/z^2$, $h(z) = (1-e^{-z})/z$,
$G_+(c) = (e^{c} - 1 - c)/c^2$, $H_+(c) = (e^{c} - 1)/c$:

$$
\frac{I}{I_0} = \frac{2}{x^4}\Big[f a^2 g(a) + b^2 g(b) + 2 f a\,h(a)\,c\Big(\frac{G_+(c)}{H_+(c)}
 + f\,\frac{g(fc)}{H_+(c)}\Big) + (f-1)\,a^2h(a)^2\Big(\frac{G_+(c)}{H_+(c)^2} + (f-1)\frac{g((f-1)c)}{H_+(c)^2}\Big)\Big],
$$

which has no cancelling terms. $\lambda = 1$ is the Debye function of the linear chain; for $\lambda = 0$ the comb
degenerates into a star of $f$ arms. The radius of gyration of the comb is smaller than $R_g$; the ratio
$g = R_{g,\mathrm{comb}}^2/R_g^2$ is listed under the characteristic values.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [0.2, 0.8])),
        sketch=lambda fig, p: sketches.polymer_comb(fig, p, f=p[1], lam=p[2], placement="regular"),
        extra_plots=[
            ("kratky", "Kratky plots of the three comb models (f = 10, λ = 0.5) and of the linear chain of the same "
             "mass: the comb is more compact; random placement and a distribution of the number of side chains "
             "change the curve only a little (Casassa & Berry).",
             _kratky_lines([("linear chain", _debye),
                            ("regular comb", _port("ff_comb_regular", [1.0, 10, 0.5, 1.0])),
                            ("random comb", _port("ff_comb_random", [1.0, 10, 0.5, 1.0])),
                            ("heterogeneous comb", _port("ff_comb_hetero", [1.0, 10, 0.5, 1.0]))],
                           xlabel=r"$q R_g$", ylabel=r"$(qR_g)^2 I/I_0$"), (5.2, 3.0)),
            ("seb", "Cross-check with pySEBpolymers: the same comb built from GaussianPolymer sub-units (f + 1 "
             "backbone sections, f side chains). Agreement to 1e-14.",
             _seb_ratio([(f"f = {f}, λ = {lam}", _port_q("ff_comb_regular", [5.0, f, lam, 1.0]), _seb_comb(f, lam, 5.0))
                         for f, lam in ((2, 0.5), (10, 0.3), (20, 0.8))], "pySEB"), (5.2, 4.0)),
        ],
        references=[CASASSA66, SVANEBORG12, SASFIT],
        notes=["R_g is not the radius of gyration of the comb but that of the linear chain of all segments, "
               "R_g² = N b²/6.",
               "f is a real number in the formula; physically meaningful are integers ≥ 2.",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-24: written with positive auxiliary functions (the direct formula cancelled O(x²) terms, "
                 "overflowed in exp(x²λ/(f+1)) and returned 2I₀/x² for its NaN, e.g. at λ = 0)."],
        see_also=["ff_comb_random", "ff_comb_hetero", "ff_benoitstar", "ff_gauss"],
        keywords=["comb polymer", "branched", "Casassa", "Berry", "side chains", "bottlebrush"],
    ),
    Sheet(
        name="ff_comb_random",
        title="Comb with randomly grafted side chains (Casassa–Berry)",
        summary="""
Comb polymer whose $f$ identical Gaussian side chains are grafted at random points of the backbone; the form factor
is the average over all placements (Casassa & Berry 1966, "random combs"). All molecules have the same mass.
""",
        params={0: P("R_g of a linear chain with the same total number of segments", "nm", "(0, ∞)"),
                1: P("number of side chains f", "–", "(1, ∞)"),
                2: P("fraction λ of the segments in the backbone", "–", "[0, 1]"),
                3: P("forward scattering I(q = 0)", "[I]")},
        math=COMB_MATH + r"""
Averaging over independent uniform grafting points gives

$$
\frac{I}{I_0} = \frac{2}{x^4}\Big[f a^2 g(a) + g(b)\Big(b^2 + 2 f a b\,h(a) + f(f-1)\,a^2h(a)^2\Big)\Big],
$$

with $g$ and $h$ as for the regular comb. For $\lambda = 1$ it is the Debye function.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [0.2, 0.8])),
        sketch=lambda fig, p: sketches.polymer_comb(fig, p, f=p[1], lam=p[2], placement="random"),
        references=[CASASSA66, SASFIT],
        notes=["R_g is the radius of gyration of the linear chain of all segments, not of the comb.",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-24: written with positive auxiliary functions (the direct formula cancelled O(x²) terms "
                 "and returned 2I₀/x² for its NaN, e.g. at λ = 0)."],
        see_also=["ff_comb_regular", "ff_comb_hetero"],
        keywords=["comb polymer", "random grafting", "Casassa", "Berry"],
    ),
    Sheet(
        name="ff_comb_hetero",
        title="Heterogeneous comb (random grafting, binomial number of side chains)",
        summary="""
Comb polymers with randomly grafted Gaussian side chains whose number per molecule follows a binomial distribution
with mean $f$ (Casassa & Berry 1966, case 3): the molecules are heterogeneous in mass, and the scattering is the
z-average.
""",
        params={0: P("R_g of a linear chain with the mean total number of segments", "nm", "(0, ∞)"),
                1: P("mean number of side chains f", "–", "(1, ∞)"),
                2: P("mean fraction λ of the segments in the backbone", "–", "[0, 1]"),
                3: P("forward scattering I(q = 0)", "[I]")},
        math=COMB_MATH + r"""
Averaging the random comb over a binomial distribution of the number of side chains (weight-averaged, so that
$I(0) = I_0$) gives

$$
\frac{I}{I_0} = \frac{2\Big[f a^2 g(a) + g(b)\big(b + f a\,h(a)\big)^2\Big]}{x^4\Big(1 + \dfrac{(1-\lambda)^2}{f}\Big)} .
$$
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [0.2, 0.8])),
        sketch=lambda fig, p: sketches.polymer_comb(fig, p, f=p[1], lam=p[2], placement="hetero",
                                                    note="molecules with different numbers of side chains"),
        references=[CASASSA66, SASFIT],
        notes=["The difference to the random comb is largest for few side chains that carry most of the mass "
               "(small f, small λ).",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-24: written with positive auxiliary functions (the direct formula cancelled O(x²) terms "
                 "and returned 2I₀/(x⁴(1 + (1−λ)²/f)) for its NaN)."],
        see_also=["ff_comb_random", "ff_comb_regular"],
        keywords=["comb polymer", "heterogeneous", "binomial", "Casassa", "Berry"],
    ),
    Sheet(
        name="ff_ideal_dendrimer",
        title="Ideal tri-functional dendrimer",
        summary="""
Dendrimer of Gaussian segments of equal length (Burchard, Kajiwara & Nerger 1982; Hammouda 1992): three branches
start at the core and every segment ends in a tri-functional branching point from which two further segments grow,
up to $g$ shells. Exact for ideal (θ-solvent) statistics; the segments are not swollen and do not avoid each other.
""",
        params={0: P("R_g of the linear chain of all n segments (a² = n R²_g,segment)", "nm", "(0, ∞)"),
                1: P("not used", "–"),
                2: P("number of branching shells g (non-integer values interpolate)", "–", "[0, 10]"),
                3: P("forward scattering I(q = 0)", "[I]")},
        math=r"""
**Structure.** With $g$ shells the molecule has $n = 3(2^g - 1)$ segments: $g = 1$ is a star of three arms,
$g = 2 \dots 10$ have $9, 21, 45, 93, 189, 381, 765, 1533, 3069$ segments ($g = 0$: linear chain). The parameter
$a$ is the radius of gyration of the linear chain of all $n$ segments, so one segment has
$R_{g,s}^2 = a^2/n$ and Debye variable $v = q^2a^2/n$.

**Form factor.** Summing over all pairs of segments, a pair separated by $d$ segments contributes
$h(v)^2e^{-dv}$ (each segment seen from its end, Gaussian path between them), a segment with itself the Debye
function:

$$
\frac{I}{I_0} = \frac{1}{n^2}\Big[2n\,g(v) + h(v)^2\sum_{d\ge 0} N_d\,e^{-dv}\Big],\qquad
g(v) = \frac{e^{-v} - 1 + v}{v^2},\quad h(v) = \frac{1 - e^{-v}}{v},
$$

where $N_d$ is the number of ordered pairs of different segments with $d$ segments between them. For the regular
tree it follows from counting pairs through their lowest common branch point ($l_i, l_j$ = shells of the two
segments, $m$ = shell of the branch point):

$$
N_d = \sum_{l_i,l_j}\Big[6\cdot 2^{l_j-1}\,\delta_{d,\,l_j-l_i-1}^{(l_j>l_i)}
 + 6\cdot 2^{l_i+l_j-2}\,\delta_{d,\,l_i+l_j-2}
 + \sum_{m=1}^{\min(l_i,l_j)-1} 3\cdot 2^{l_i+l_j-m-2}\,\delta_{d,\,l_i+l_j-2m-2}\Big],
$$

which reproduces the path counts $w_{d+2} = N_d/2$ of Jura & Bishop (2023, Table I) for all their generations.
All terms are positive. $R_g^2/a^2$ (the $g$-ratio of the dendrimer) is 1, 0.7778, 0.6049, 0.4415, 0.3051,
0.2009, 0.1271, 0.0777, 0.0462, 0.0269, 0.0153 for $g = 0 \dots 10$ (Jura & Bishop, Table II): the dendrimer
becomes ever more compact, and at large $g$ the Kratky plot shows the maximum of a soft sphere.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [1.0, 6.0])),
        sketch=lambda fig, p: sketches.polymer_dendrimer(fig, p, shells=p[2]),
        extra_plots=[
            ("kratky", "Kratky plots against q R_g of the dendrimer (its own radius of gyration) for g = 0 … 8: from "
             "the plateau of the linear chain to the maximum of a soft sphere.",
             _kratky_lines([(f"g = {g}", (lambda g: lambda x: _port("ff_ideal_dendrimer", [1.0, 0, g, 1.0])(
                 x / np.sqrt(_DEND_RATIO[g])))(g)) for g in (0, 1, 2, 4, 6, 8)],
                           xlabel=r"$q R_g$", ylabel=r"$(qR_g)^2 I/I_0$", xmax=10.0), (5.2, 3.0)),
            ("seb", "Cross-check with pySEBpolymers (builders.dendrimer with GaussianPolymer segments): agreement to "
             "1e-14.",
             _seb_ratio([(f"g = {g}", _port_q("ff_ideal_dendrimer", [4.0, 0, g, 1.0]), _seb_dendrimer(g, 4.0))
                         for g in (1, 3, 5)], "pySEB"), (5.2, 4.0)),
        ],
        references=[BURCHARD82, HAMMOUDA92, JURA23, SVANEBORG12, SASFIT],
        notes=["Numbering: g counts the shells of segments (Burchard). Jura & Bishop count generations from the "
               "9-segment dendrimer on, their generation G is g − 1 here.",
               "For non-integer g the function interpolates linearly between the neighbouring integer dendrimers "
               "(useful only as a continuous fit parameter).",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-24: closed forms rewritten with positive terms (the sums of exponentials with "
                 "coefficients up to 786432 lost digits at small q); fractional g interpolated instead of rounded.",
                 "2026-12-18: the tabulated closed forms of 2026-11-24 skipped the dendrimer with 45 segments, so "
                 "g = 4 … 9 were the dendrimers with 5 … 10 shells. Replaced by the general pair-count formula "
                 "(checked against Jura & Bishop and pySEBpolymers); g now runs to 10."],
        see_also=["ff_benoitstar", "ff_fract_hyperbranched_polym", "ff_f_funct_homo_polym", "ff_gauss"],
        keywords=["dendrimer", "starburst", "regularly branched", "soft sphere", "microgel", "Burchard"],
    ),
    Sheet(
        name="ff_fract_hyperbranched_polym",
        title="Hyperbranched polymer, fractal approach (Burchard 2004)",
        summary="""
Hyperbranched (AB₂-type) macromolecules, also in a good solvent: Burchard's particle scattering factor of
unperturbed hyperbranched chains generalised to a fractal dimension $d$ of the chain sections (Burchard 2004).
$1/C$ is the number of branching points per molecule.
""",
        params={0: P("radius of gyration R_g of the molecule", "nm", "(0, ∞)"),
                1: P("fractal dimension d (2: θ solvent, ≈ 1.7: good solvent)", "–", "[1, 3]"),
                2: P("branching parameter C (1/C branching points per molecule)", "–", "[0, 1]"),
                3: P("forward scattering I(q = 0)", "[I]", "[0, ∞)")},
        math=r"""
For unperturbed hyperbranched chains (Gaussian sections) Burchard derived

$$
P_\mathrm{hb}(u) = \frac{1 + C u^2/3}{\big[1 + (C+1)u^2/6\big]^2}, \qquad u = qR_g,
$$

the ratio of a Debye–Bueche term and the particle scattering factor of polydisperse linear chains. Both are replaced
by the corresponding fractal functions (Fourier transform of $r^{d-3}e^{-r/\xi}$):

$$
\frac{I}{I_0} = \frac{P_\mathrm{DB}(q\xi_b)}{P_\mathrm{lin}(q\xi_l)},\qquad
P_\mathrm{lin}(x) = \frac{\sin\big[(d-1)\arctan x\big]}{(d-1)\,x\,(1+x^2)^{(d-1)/2}},\qquad
P_\mathrm{DB} = P_\mathrm{lin}^2,
$$

$$
\xi_b^2 = \frac{C+1}{d(d+1)}R_g^2, \qquad \xi_l^2 = \frac{2C}{d(d+1)}R_g^2
$$

(Burchard 2004, eqs. 12–13), chosen so that the initial slope is $-R_g^2/3$ for every $d$ and $C$. $d = 2$ gives
$P_\mathrm{hb}$, $C = 1$ polydisperse linear chains, $C = 0$ the Debye–Bueche structure. At large $q$,
$P_\mathrm{lin} \propto q^{-d}$, so $I \propto q^{-d}$ for $C > 0$ (fractal of dimension $d$) and $q^{-2d}$ for
$C = 0$. For
$d \to 1$ the limit $\arctan(x)/x\,[1 - \tfrac{d-1}{2}\ln(1+x^2)]$ is used.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [0.05, 1.0])),
        sketch=lambda fig, p: sketches.polymer_hyperbranched(fig, p, kind="hyperbranched", alpha=0.55,
                                                             note="AB₂ hyperbranched molecule; dashed: R_g"),
        extra_plots=[("kratky", "Kratky plots for C = 0.05 … 1 in a θ-solvent (d = 2) and a good solvent (d = 1.7).",
                      _kratky_lines([(f"d = {d}, C = {c}", _port("ff_fract_hyperbranched_polym", [1.0, d, c, 1.0]))
                                     for d, c in ((2.0, 1.0), (2.0, 0.2), (2.0, 0.05), (1.7, 1.0), (1.7, 0.05))],
                                    xlabel=r"$q R_g$", ylabel=r"$(qR_g)^2 I/I_0$", xmax=10.0), (5.2, 3.0))],
        references=[BURCHARD04, SASFIT],
        notes=["The extension to d ≠ 2 is Burchard's conjecture by analogy (the convolution of fractal correlation "
               "functions has no closed form); it reproduces the measured Kratky plots of hyperbranched polyesters.",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=[],
        see_also=["ff_f_funct_homo_polym", "ff_ideal_dendrimer", "ff_polydispersestar"],
        keywords=["hyperbranched", "AB2", "fractal", "Burchard", "good solvent", "Debye-Bueche"],
    ),
    Sheet(
        name="ff_f_funct_homo_polym",
        title="Randomly branched f-functional polycondensate (cascade theory)",
        summary="""
Randomly branched molecules from the polycondensation of $f$-functional monomers below the gel point, z-averaged
over the very broad molecular weight distribution (Flory–Stockmayer statistics, cascade theory of Gordon; Kajiwara,
Burchard & Gordon 1970). $\\alpha$ is the extent of reaction, $\\sigma$ the root-mean-square length of one link.
""",
        params={0: P("rms length σ of one link (bond between two connected units)", "nm", "(0, ∞)"),
                1: P("functionality f of the monomers", "–", "(1, ∞)"),
                2: P("extent of reaction α (fraction of reacted groups)", "–", "[0, 1/(f−1))"),
                3: P("forward scattering I(q = 0)", "[I]"),
                4: P("type: 0 Zimm form, 1 cascade theory (exact), 2, 3 excluded-volume variants", "–", "0 … 3")},
        math=r"""
With $\varphi = e^{-q^2\sigma^2/6}$ (the Fourier transform of one Gaussian link) the cascade theory gives the exact
z-average particle scattering factor and radius of gyration (Kajiwara, Burchard & Gordon 1970, eqs. 17, 20;
Burchard 1983, eqs. C.28–C.30):

$$
\textbf{type 1:}\quad \frac{I}{I_0} = \frac{1 + \alpha\varphi}{1 - \alpha(f-1)\varphi}\cdot
\frac{1 - \alpha(f-1)}{1 + \alpha},\qquad
\langle S^2\rangle_z = \frac{\sigma^2 f\alpha}{2(1+\alpha)\big(1 - \alpha(f-1)\big)},
$$

the sum $1 + f\alpha\sum_{n\ge0}[\alpha(f-1)]^n\varphi^{n+1}$ over the paths of $n+1$ links, divided by the
weight-average degree of polymerisation $DP_w = (1+\alpha)/(1-\alpha(f-1))$ (Stockmayer). It diverges at the gel
point $\alpha_c = 1/(f-1)$. The units are point scatterers: at large $q$ only their self term survives,
$I \to I_0/DP_w = I_0(1-\alpha(f-1))/(1+\alpha)$ (plateau in the plot).

$$
\textbf{type 0:}\quad \frac{I}{I_0} = \frac{1}{1 + q^2\langle S^2\rangle_z/3},
$$

Zimm's form, a straight line in the Zimm plot, which type 1 follows closely as long as $q\sigma \lesssim 1$.

**Types 2 and 3** are SASfit's variants for excluded volume, an average of the Gaussian-like factor of a path of
$n$ units with $\langle r^2\rangle \propto n^{2\nu}$ ($\nu = 0.588$) over an exponential path-length distribution,
$\alpha_s = \alpha(1-f)$:

$$
\frac{I}{I_0} = \int_0^\infty (1-\alpha_s)\,e^{-(1-\alpha_s)n}\,
\exp\!\Big(-\frac{(q\sigma)^2 n^{2\nu}}{6}\Big)\,\mathrm dn \quad (\text{type 2}),
$$

type 3 with $n^{2.18\nu}$ and the denominator 6.2.
""",
        plot=Plot(kind="ff", q=(1e-2, 30.0), vary=(2, [0.05, 0.45])),
        sketch=lambda fig, p: sketches.polymer_hyperbranched(fig, p, kind="polycondensate", f=p[1], alpha=0.42,
                                                             note=f"f = {int(round(p[1]))}: reacted groups linked, "
                                                                  "unreacted drawn as ticks"),
        extra_plots=[("zimm", "Zimm plot I₀/I against (qσ)² for the four types (σ = 1, f = 3, α = 0.2): type 0 is the "
                      "straight line with the exact initial slope of type 1.", _zimm_plot, (5.2, 3.0))],
        references=[KBG70, BURCHARD83, SASFIT],
        notes=["The scattering is the z-average over all molecules of the polycondensate; I₀ is proportional to the "
               "weight-average molar mass.",
               "Types 2 and 3 are not from the cited papers; their path-length distribution does not diverge at the "
               "gel point.",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-24: types 2 and 3 were not multiplied by I₀.",
                 "2026-12-18: types 0 and 1 used ⟨S²⟩ = σ²/(2(1 − α(f−1))) instead of the z-average of the cascade "
                 "theory, and type 1 lacked the self term of the units (I ∝ φ'(1−α(f−1))/(1−α(f−1)φ') with "
                 "φ' = exp(−q²⟨S²⟩/6)); now eqs. C.28–C.30 of Burchard (1983). The C code wrote q into the caller's "
                 "p[MAXPAR−1] (types 2, 3): now a local copy."],
        see_also=["ff_fract_hyperbranched_polym", "ff_ideal_dendrimer", "ff_polydispersestar"],
        keywords=["polycondensate", "randomly branched", "Flory-Stockmayer", "cascade theory", "gel point", "Zimm"],
    ),

    Sheet(
        name="ff_fract_branched_polym",
        title="Branched polymer, mass-fractal scaling model (Hammouda)",
        summary="""
Form factor of a branched polymer from a scaling argument (Hammouda 2012): the minimum path (backbone) through the
molecule is a chain with excluded volume (Flory exponent $\\nu$), and the number of segments grows with the minimum path
length as $n_t = n_m^{\\,c}$. The mass-fractal dimension of the molecule is $c/\\nu$, which is the slope of $I(q)$ at
large $q$. $c = 1$ is the linear generalized Gaussian coil.
""",
        params={0: P("R_gB of Hammouda's eq. 23 (the true radius of gyration only for c = 1, see below)", "nm",
                     "[0, ∞)"),
                1: P("Flory exponent ν of the minimum path (1/2 θ-solvent, 0.588 good solvent)", "–", "(0, ∞)"),
                2: P("scaling exponent c (n_t = n_m^c; 1 linear chain, larger: more branched)", "–", "(0, ∞)"),
                3: P("forward scattering I(q = 0)", "[I]")},
        math=r"""
**Model.** For a linear chain with $\langle r_{ij}^2\rangle = a^2|i-j|^{2\nu}$ the Debye double sum becomes
$P_L = 2\int_0^1 (1-x)\,e^{-U x^{2\nu}}\,\mathrm dx$. For the branched polymer the pair distance is taken along the
minimum path of $n_m$ segments, and each point of the path carries $x^{c-1}$ times more segments (Hammouda 2012,
eqs. 11–19):

$$
P_B(q) = \frac{c(c+1)}{2}\,2\int_0^1 (1-x)\,x^{c-1}\,e^{-U_B x^{2\nu}}\,\mathrm dx
 = \frac{c(c+1)}{2\nu}\Big[U_B^{-c/2\nu}\,\gamma\!\big(\tfrac{c}{2\nu}, U_B\big)
 - U_B^{-(c+1)/2\nu}\,\gamma\!\big(\tfrac{c+1}{2\nu}, U_B\big)\Big],
$$

$$
U_B = \frac{q^2a^2n_m^{2\nu}}{6} = \frac{(2\nu + c)(2\nu + c + 1)}{6}\,q^2R_{gB}^2,\qquad
R_{gB}^2 = \frac{a^2n_m^{2\nu}}{(2\nu+c)(2\nu+c+1)} ,
$$

with the lower incomplete gamma function $\gamma$; $I(q) = I_0P_B(q)$, $P_B(0) = 1$.

**Radius of gyration.** The parameter $R_g$ of the function is Hammouda's $R_{gB}$ (eq. 23), which omits the
normalisation $c(c+1)/2$ of the weight $x^{c-1}(1-x)$. The Guinier expansion of $P_B$ gives the true radius of
gyration

$$
P_B \simeq 1 - \frac{q^2R_g^2}{3},\qquad R_g^2 = \frac{c(c+1)}{2}\,R_{gB}^2 ,
$$

so $R_g = R_{gB}$ only for the linear chain ($c = 1$); for $c = 2$ the true $R_g$ is $\sqrt3\,R_{gB}$ (checked
numerically for several $\nu$). Fitted values of the parameter have to be converted with this factor.

**Large q.** $P_B \simeq \frac{c(c+1)}{2\nu}\,\Gamma(c/2\nu)\,U_B^{-c/2\nu} \propto q^{-c/\nu}$: the mass-fractal
dimension $d_t = c\,d_m = c/\nu$ of the whole molecule (eq. 13). With $\nu = 1/2$, $c = 2$ the slope is −4, i.e. the
model does not reproduce the $q^{-2}$ of the Gaussian branches at the largest $q$ (the paper adds a second length
scale for this, eq. 35, which is not implemented).
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [1.0, 2.0])),
        sketch=lambda fig, p: sketches.polymer_hyperbranched(fig, p, kind="hyperbranched", alpha=0.45,
                                                             note="branched molecule; minimum path n_m, n_t = n_m^c"),
        extra_plots=[("kratky", "Kratky plot (qR_g)²I/I(0) against qR_g with the true R_g² = c(c+1)R_gB²/2, ν = 1/2: "
                      "c = 1 is the Debye function; the maximum of branched molecules grows with c.",
                      _kratky_lines([(f"c = {c:g}", (lambda c: lambda x: _port(
                          "ff_fract_branched_polym", [1.0 / np.sqrt(c * (c + 1) / 2.0), 0.5, c, 1.0])(x))(c))
                          for c in (1.0, 1.5, 2.0, 3.0)], xlabel=r"$q R_g$",
                          ylabel=r"$(qR_g)^2\, I(q)/I(0)$"), (5.2, 3.0))],
        references=[HAMMOUDA12, SASFIT],
        notes=["The parameter R_g is R_gB of Hammouda's eq. 23; the true radius of gyration is "
               "R_g·√(c(c+1)/2). Not changed in the code, to keep fitted values comparable with the paper.",
               "For c = 1 the function equals `ff_generalized_gaussian_coil`.",
               "Only the single-length-scale model (eq. 17) is implemented; no amplitude or volume function "
               "(`_f`, `_v` return 0)."],
        history=["2026-11-18: the C code used exp(−q²R_g²/3) for qR_g < 0.01 and Γ − Γ_inc above, which lost all "
                 "digits at small q; now a series of u^{−a}γ(a, u) for small u (exact for all q).",
                 "2026-12-18: header text rewritten (meaning of R_g, ranges)."],
        see_also=["ff_generalized_gaussian_coil", "ff_fract_hyperbranched_polym", "ff_f_funct_homo_polym",
                  "ff_ideal_dendrimer"],
        keywords=["branched polymer", "mass fractal", "Hammouda", "excluded volume", "scaling", "minimum path"],
    ),
]


def _dend_ratio(g):
    from pysasfit.studio.ports import hyperbranched

    q = np.array([1e-4])
    return float(3 * (1 - hyperbranched.ideal_dendrimer(q, np.r_[1.0, 0, g, 1.0, np.zeros(46)])[0]) / q[0] ** 2)


_DEND_RATIO = {g: _dend_ratio(g) for g in range(0, 11)}
