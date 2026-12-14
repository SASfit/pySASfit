"""Sheets of the form factors in the menu group "polymer stars" (plugin polymer_stars): stars of f Gaussian,
excluded-volume, rod-like and worm-like arms, the polydisperse Gaussian star and the Dozier star (Guinier + blob
term). Where pySEBpolymers (pysasfit.seb, Svaneborg-Pedersen formalism) builds the same structure, the sheets show
the cross-check."""

import numpy as np

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import PEDERSEN, SASFIT
from .polymer_chains import HAMMOUDA93

BENOIT53 = Ref("Benoit, H. (1953). On the effect of branching and polydispersity on the angular distribution of the "
               "light scattered by Gaussian coils. J. Polym. Sci. 11, 507–510.")
BURCHARD74 = Ref("Burchard, W. (1974). Statistics of star-shaped molecules. I. Stars with polydisperse side chains. "
                 "Macromolecules 7, 835.", doi="10.1021/ma60042a027")
HUBER89 = Ref("Huber, K. & Burchard, W. (1989). Scattering behavior of wormlike star macromolecules. "
              "Macromolecules 22, 3332.", doi="10.1021/ma00198a024")
LI14 = Ref("Li, X., Do, C., Liu, Y., Sánchez-Díaz, L., Smith, G. & Chen, W.-R. (2014). A scattering function of "
           "star polymers including excluded volume effects. J. Appl. Cryst. 47 (early view article, 5 pp.).",
           doi="10.1107/S1600576714022249")
DOZIER91 = Ref("Dozier, W. D., Huang, J. S. & Fetters, L. J. (1991). Colloidal nature of star polymer dilute and "
               "semidilute solutions. Macromolecules 24, 2810–2814.")
KHOLODENKO93 = Ref("Kholodenko, A. L. (1993). Analytical calculation of the scattering function for polymers of "
                   "arbitrary flexibility using the Dirac propagator. Macromolecules 26, 4179–4183.")
SVANEBORG12 = Ref("Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite "
                  "structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, "
                  "104105.")


def _seb_star(f, kind, prm, q):
    from pysasfit.seb import builders

    return builders.star(int(f), kind=kind, tag="arm").form_factor(q, prm)


def _kratky(index, values, fmt):
    def draw(fig, spec, p):
        from .. import figures

        ax = fig.add_subplot(111)
        q = np.logspace(-3, 1, 500)
        for v, col in zip(values, (figures.INK, *figures.SERIES)):
            pv = np.array(p, float).copy()
            pv[index] = v
            y = figures.evaluate(spec, q, pv)
            ax.plot(q, q**2 * y / y[0], color=col, lw=1.4, label=fmt(v))
        ax.set_xscale("log")
        ax.set_xlabel(r"$q$ [nm$^{-1}$]")
        ax.set_ylabel(r"$q^2 I(q)/I(0)$ [nm$^{-2}$]")
        ax.set_xlim(q[0], q[-1])
        ax.legend(fontsize=8)

    return draw


def _seb_check(kind, prm_of, label, fs=(2, 6, 12)):
    """I(q) of the port (lines) and of the same star built with pySEBpolymers (dots), and their ratio."""

    def draw(fig, spec, p):
        from .. import figures

        q = np.logspace(-3, 1, 120)
        ax = fig.add_axes([0.11, 0.38, 0.86, 0.58])
        ar = fig.add_axes([0.11, 0.12, 0.86, 0.2], sharex=ax)
        for f, col in zip(fs, (figures.INK, *figures.SERIES)):
            pv = np.array(p, float).copy()
            pv[4] = f
            y = figures.evaluate(spec, q, pv)
            s = _seb_star(f, kind, prm_of(pv), q)
            ax.plot(q, y, color=col, lw=1.3, label=f"f = {f}")
            ax.plot(q[::6], s[::6], "o", ms=3.5, mfc="none", mec=col)
            ar.plot(q, y / s, color=col, lw=1.2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylabel(r"$I(q)/I_0$")
        ax.legend(fontsize=8, title=f"lines: port, circles: {label}", title_fontsize=7)
        plt_hide = ax.get_xticklabels()
        for t in plt_hide:
            t.set_visible(False)
        ar.ticklabel_format(axis="y", useOffset=False)
        lo, hi = ar.get_ylim()
        if hi - lo < 2e-3:  # agreement to rounding: show a ±1 % band instead of noise
            ar.set_ylim(0.99, 1.01)
        ar.set_xlabel(r"$q$ [nm$^{-1}$]")
        ar.set_ylabel("ratio")
        ar.set_xlim(q[0], q[-1])

    return draw


COMB = r"""
**Combinatorial star.** For $f$ identical arms joined at one point and oriented independently of each other
(Huber & Burchard 1989), the double sum over all segment pairs splits into pairs on the same arm and pairs on two
different arms:

$$
P_\mathrm{star}(q) = \frac{1}{f}\Big[P_\mathrm{arm}(q) + (f-1)\,P_\mathrm{ib}(q)\Big], \qquad
P_\mathrm{ib}(q) = A(q)^2 ,
$$

where $P_\mathrm{arm}$ is the form factor of one arm and $A$ its amplitude about the end at the centre. This is the
same rule as in the formalism of Svaneborg & Pedersen (2012) that pySEBpolymers (`pysasfit.seb`) implements, so
these stars can be cross-checked there.
"""

I0 = P("forward scattering I(q = 0)", "[I]")
F_ARMS = P("number of arms f", "–", "[1, ∞)")

SHEETS = [
    Sheet(
        name="ff_benoitstar",
        title="Star of Gaussian arms (Benoit)",
        summary="""
Form factor of a star polymer with $f$ identical Gaussian arms (Benoit 1953): the reference model of star polymers in
a θ-solvent. The parameter $R_g$ is the radius of gyration of the whole star.
""",
        params={0: I0, 1: P("radius of gyration R_g of the star", "nm", "[0, ∞)"), 2: P("not used", "–"),
                3: P("not used", "–"), 4: P("number of arms f", "–", "(2/3, ∞)")},
        math=COMB + r"""
With Gaussian arms ($P_\mathrm{arm}$ the Debye function, $A = (1 - e^{-v})/v$) this gives

$$
I(q) = I_0\,\frac{2}{f v^2}\Big[v - 1 + e^{-v} + \frac{f-1}{2}\big(1 - e^{-v}\big)^2\Big],
\qquad v = \frac{f}{3f-2}\,q^2R_g^2 ,
$$

with $v = q^2R_{g,\mathrm{arm}}^2$ and $R_g^2 = \frac{3f-2}{f}R_{g,\mathrm{arm}}^2$. $I \simeq I_0(1 - q^2R_g^2/3)$ at
small $q$ and $I \simeq 2(3f-2)I_0/(f^2q^2R_g^2)$ at large $q$; $f = 1$ and $f = 2$ are the Debye function of a linear
chain. For $v < 0.05$ the code sums the Taylor series of $v - 1 + e^{-v}$ (cancellation).
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(4, [2.0, 20.0])),
        sketch=lambda fig, p: sketches.polymer_star(fig, p, f=p[4], kind="coil"),
        extra_plots=[
            ("kratky", "Kratky plot: from f ≈ 3 on, the star shows a maximum (more compact than a linear chain of the "
             "same R_g).", _kratky(4, [2.0, 6.0, 20.0], lambda v: f"f = {v:g}"), (5.2, 3.0)),
            ("seb", "Cross-check with pySEBpolymers: star of f GaussianPolymer arms with R_g,arm² = f R_g²/(3f−2). "
             "Agreement to 1e-13.",
             _seb_check("GaussianPolymer", lambda p: {"beta_arm": 1.0, "Rg_arm": p[1] * np.sqrt(p[4] / (3 * p[4] - 2))},
                        "pySEB"), (5.2, 4.0)),
        ],
        references=[BENOIT53, HUBER89, SVANEBORG12, PEDERSEN, SASFIT],
        notes=["f is a real number; values between 2/3 and 1 have no physical meaning.",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-18: Taylor series for small v (digits were lost by cancellation).",
                 "2026-12-13: f = 2/3 (division by zero) is rejected."],
        see_also=["ff_polydispersestar", "ff_gauss_exvol_star", "ff_broken_rods_star", "ff_broken_worms_star",
                  "ff_dozierstar", "ff_gauss"],
        keywords=["star polymer", "Benoit", "Gaussian arms", "branched"],
    ),
    Sheet(
        name="ff_polydispersestar",
        title="Star of polydisperse Gaussian arms (Burchard)",
        summary="""
Star of $f$ Gaussian arms whose lengths follow independent most-probable (Schulz–Flory) distributions (Burchard
1974): the polydispersity of the arms smears the Kratky maximum of the monodisperse star.
""",
        params={0: I0, 1: P("z-average radius of gyration R_g of the star", "nm", "[0, ∞)"), 2: P("not used", "–"),
                3: P("not used", "–"), 4: P("number of arms f", "–", "(0, ∞)")},
        math=r"""
Averaging the combinatorial star of Gaussian arms over a most-probable distribution of every arm length
($M_w/M_n = 2$ per arm) gives (Burchard 1974)

$$
I(q) = I_0\,\frac{1 + \dfrac{u}{3f}}{\Big(1 + \dfrac{(1+f)\,u}{6f}\Big)^{2}}, \qquad u = q^2R_g^2 ,
$$

with the z-average radius of gyration $R_g$ of the star: $I \simeq I_0(1 - u/3)$ for small $q$ and
$I \simeq 12 f I_0/((1+f)^2u)$ at large $q$. $f = 1$ is a linear chain with a most-probable length distribution,
$f = 2$ the same for chains whose two halves are independent.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(4, [2.0, 20.0])),
        sketch=lambda fig, p: sketches.polymer_star(fig, p, f=p[4], kind="coil",
                                                    note=f"f = {int(p[4])} arms of different length"),
        extra_plots=[("kratky", "Kratky plot for f = 2, 6, 20: compare with `ff_benoitstar` (monodisperse arms).",
                      _kratky(4, [2.0, 6.0, 20.0], lambda v: f"f = {v:g}"), (5.2, 3.0))],
        references=[BURCHARD74, SASFIT],
        notes=["No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-12-13: f = 0 (division by zero) is rejected."],
        see_also=["ff_benoitstar", "ff_gauspoly", "ff_gauss_exvol_star"],
        keywords=["star polymer", "polydisperse arms", "Burchard", "Schulz-Flory"],
    ),
    Sheet(
        name="ff_gauss_exvol_star",
        title="Star of arms with excluded volume",
        summary="""
Star of $f$ arms that are generalized Gaussian coils with Flory exponent $\\nu$ (Hammouda), i.e. with excluded volume
within each arm. Two arms joined at the centre are treated as one chain of twice the arm length (Li et al. 2014).
For $\\nu = 1/2$ it is the Benoit star.
""",
        params={0: I0, 1: P("radius of gyration R_g of one arm", "nm", "[0, ∞)"),
                2: P("Flory exponent ν of the arms (1/2 θ-solvent, 0.588 good solvent)", "–", "(0, ∞)"),
                3: P("not used", "–"), 4: F_ARMS},
        math=COMB + r"""
The arms are generalized Gaussian coils, $P_\mathrm{arm}(q) = P_\nu(q, R_g)$ (see `ff_generalized_gaussian_coil`).
For the pairs on two different arms the path between them runs through the centre; two arms are treated as one
chain of $2N$ segments, whose radius of gyration is $2^\nu R_g$ (Li et al. 2014; SASfit manual, Huber & Burchard
1989). From $(2N)^2P_{2N} = 2N^2P_N + 2N^2P_\mathrm{ib}$:

$$
P_\mathrm{ib}(q) = 2P_\nu(q, 2^\nu R_g) - P_\nu(q, R_g) ,
\qquad
I(q) = \frac{I_0}{f}\Big[P_\nu(q,R_g) + (f-1)\,P_\mathrm{ib}(q)\Big] .
$$

For $f = 2$ this is exactly the generalized Gaussian coil of twice the length. In this ansatz the distance of two
segments on different arms has $\langle r^2\rangle \propto (i + j)^{2\nu}$; the combinatorial star with independent
arms ($P_\mathrm{ib} = A^2$, as built by pySEBpolymers from FloryPolymer arms) has
$\langle r^2\rangle \propto i^{2\nu} + j^{2\nu}$ instead. Both are the same for $\nu = 1/2$ (Benoit star); for
$\nu = 0.588$ they differ by up to 3 % ($f = 2$) to 10 % ($f = 12$) around $qR_g \approx 2$ (plot below).
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [0.5, 1.0 / 3.0])),
        sketch=lambda fig, p: sketches.polymer_star(fig, p, f=p[4], kind="swollen"),
        extra_plots=[("seb", "The same star built with pySEBpolymers from FloryPolymer arms (P_ib = A², independent "
                      "arms), ν = 0.588: the two approximations differ by up to 3 % (f = 2) … 10 % (f = 12); for "
                      "ν = 1/2 they agree to 1e-14.",
                      _seb_check("FloryPolymer", lambda p: {"beta_arm": 1.0, "Rg_arm": p[1], "nu_arm": p[2]},
                                 "pySEB (A²)"), (5.2, 4.0))],
        references=[LI14, HAMMOUDA93, HUBER89, SVANEBORG12, SASFIT],
        notes=["R_g is the radius of gyration of one arm, not of the star.",
               "The SASfit manual writes 2^{2ν} R_g for the chain of two arms; the code (correctly) uses 2^ν R_g "
               "(R_g ∝ N^ν).",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-18: p[3] was overwritten with 0 (a switch between two versions of P_ib); "
                 "exp(−q²R_g²/3) for qR_g < 0.1 in the arm form factor."],
        see_also=["ff_benoitstar", "ff_generalized_gaussian_coil", "ff_dozierstar", "ff_broken_worms_star"],
        keywords=["star polymer", "excluded volume", "Flory exponent", "good solvent"],
    ),
    Sheet(
        name="ff_dozierstar",
        title="Star polymer after Dozier (Guinier + blob term)",
        summary="""
Phenomenological star form factor of Dozier, Huang & Fetters (1991): a Guinier term for the star as a whole plus
the scattering of the blobs of the Daoud–Cotton picture, a mass fractal of dimension $1/\\nu$ with the cut-off length
$\\xi = 2R_g/\\sqrt f$. The two amplitudes are independent.
""",
        params={0: P("amplitude I₀ of the Guinier term", "[I]", "[0, ∞)"),
                1: P("radius of gyration R_g of the star", "nm", "[0, ∞)"),
                2: P("amplitude α of the blob term", "[I]", "[0, ∞)"),
                3: P("Flory exponent ν (1/2 θ-solvent, 0.588 good solvent)", "–", "(0, ∞)"), 4: F_ARMS},
        math=r"""
$$
I(q) = I_0\,e^{-q^2R_g^2/3}
     + \frac{4\pi\alpha}{q\xi}\,\Gamma(\mu)\,\frac{\sin\!\big(\mu\arctan(q\xi)\big)}{\big(1 + q^2\xi^2\big)^{\mu/2}},
\qquad \mu = \frac1\nu - 1, \quad \xi = \frac{2R_g}{\sqrt f} .
$$

The blob term is the Fourier transform of the correlation function $r^{1/\nu - 3}e^{-r/\xi}$ of a mass fractal of
dimension $D = 1/\nu$; it tends to $4\pi\alpha\,\Gamma(1+\mu)$ for $q \to 0$ and decays as $q^{-1/\nu}$ for
$q\xi \gg 1$. For $\nu = 1$ ($\mu = 0$) it becomes $4\pi\alpha\arctan(q\xi)/(q\xi)$.
$I(0) = I_0 + 4\pi\alpha\,\Gamma(1+\mu)$.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [0.0, 1.0])),
        sketch=lambda fig, p: sketches.polymer_star(fig, p, f=p[4], kind="swollen", blobs=0.5,
                                                    note="blobs grow with the distance from the centre"),
        references=[DOZIER91, SASFIT],
        notes=["Usually fitted with I₀ and α free; f only sets the blob size ξ.",
               "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-11-18: for ν = 1 the Guinier term lost its factor exp(−q²R_g²/3)."],
        see_also=["ff_dozierstar2", "ff_benoitstar", "ff_gauss_exvol_star", "ff_blob__star_"],
        keywords=["star polymer", "Dozier", "blob", "Daoud-Cotton", "mass fractal"],
    ),
    Sheet(
        name="ff_dozierstar2",
        title="Star polymer after Dozier, blob term scaled by the arm number",
        summary="""
Re-parametrisation of `ff_dozierstar` in which the blob term is fixed relative to the star term by the number of
arms: the weights are $(f-1)/f$ and $1/f$, as for the intra- and inter-arm parts of a combinatorial star.
""",
        params={0: P("scale I₀", "[I]", "[0, ∞)"), 1: P("radius of gyration R_g of the star", "nm", "[0, ∞)"),
                2: P("not used", "–"),
                3: P("Flory exponent ν (1/2 θ-solvent, 0.588 good solvent)", "–", "(0, ∞)"), 4: F_ARMS},
        math=r"""
$$
I(q) = \frac{I_0}{f}\left[(f-1)\,e^{-q^2R_g^2/3}
     + \frac{\Gamma(\mu)}{q\xi}\,\frac{\sin\!\big(\mu\arctan(q\xi)\big)}{\big(1 + q^2\xi^2\big)^{\mu/2}}\right],
\qquad \mu = \frac1\nu - 1, \quad \xi = \frac{2R_g}{\sqrt f} .
$$

The forward scattering is $I(0) = I_0\,[f - 1 + \Gamma(1+\mu)]/f$: equal to $I_0$ only for $\nu = 1/2$ and $\nu = 1$,
otherwise slightly smaller ($\Gamma(1.70) = 0.909$ for $\nu = 0.588$).
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(4, [2.0, 30.0])),
        sketch=lambda fig, p: sketches.polymer_star(fig, p, f=p[4], kind="swollen", blobs=0.5,
                                                    note="blobs grow with the distance from the centre"),
        references=[DOZIER91, SASFIT],
        notes=["No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-12-13: q = 0 returned I₀ instead of the limit I₀[f − 1 + Γ(1+μ)]/f (a jump in the curve for "
                 "ν ≠ 1/2, 1); ν = 0 is rejected."],
        see_also=["ff_dozierstar", "ff_benoitstar", "ff_gauss_exvol_star"],
        keywords=["star polymer", "Dozier", "blob", "mass fractal"],
    ),
    Sheet(
        name="ff_broken_rods_star",
        title="Star of rigid rods",
        summary="""
Star of $f$ thin rigid rods of length $L$ hinged at a common end (combinatorial star, Huber & Burchard 1989): the
stiff limit of `ff_broken_worms_star`.
""",
        params={0: I0, 1: P("length L of one rod (arm)", "nm", "[0, ∞)"), 2: P("not used", "–"),
                3: P("not used", "–"), 4: F_ARMS},
        math=COMB + r"""
For a thin rod seen from one end,

$$
P_\mathrm{arm} = \frac{2\,\mathrm{Si}(qL)}{qL} - j_0^2\!\left(\frac{qL}{2}\right), \qquad
A = \frac{\mathrm{Si}(qL)}{qL},
$$

with the sine integral $\mathrm{Si}$ and $j_0(x) = \sin x/x$. $R_g^2 = L^2(4f-3)/(12f)$ ($L^2/12$ for one rod; the
centre of mass of the star is not the centre of the star). At large $q$, $I \simeq \pi I_0/(fqL)$.
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(4, [1.0, 20.0])),
        sketch=lambda fig, p: sketches.polymer_star(fig, p, f=p[4], kind="rod"),
        extra_plots=[("seb", "Cross-check with pySEBpolymers (star of f ThinRod arms): agreement to 1e-15.",
                      _seb_check("ThinRod", lambda p: {"beta_arm": 1.0, "L_arm": p[1]}, "pySEB"), (5.2, 4.0))],
        references=[HUBER89, SVANEBORG12, SASFIT],
        notes=["No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-12-13: cosmetic (`fabs(u<1e-6)` → `u < 1e-6`)."],
        see_also=["ff_broken_worms_star", "ff_benoitstar", "ff_rod"],
        keywords=["star polymer", "rigid rods", "stiff arms"],
    ),
    Sheet(
        name="ff_broken_worms_star",
        title="Star of worm-like arms (Koyama statistics)",
        summary="""
Star of $f$ semiflexible arms (contour length $L$, Kuhn length $l_b$) hinged at the centre (Huber & Burchard 1989),
with the arms described by Koyama's approximation for the worm-like chain. It interpolates between the Benoit star
($l_b \\ll L$) and the star of rods ($l_b \\gg L$).
""",
        params={0: I0, 1: P("contour length L of one arm", "nm", "(0, ∞)"),
                2: P("Kuhn length l_b of the arms (2 × persistence length)", "nm", "(0, ∞)"),
                3: P("not used", "–"), 4: F_ARMS},
        math=COMB + r"""
Koyama replaces the distance distribution of two points a contour length $s$ apart by a shifted Gaussian that has
the exact second and fourth moments of the worm-like chain. With $x = 2s/l_b$, $X = 2L/l_b$ and $\sigma = ql_b/2$:

$$
\phi(x) = \exp\!\Big(-\frac{\sigma^2}{3}\,x f(x)\Big)\; j_0\big(\sigma\,x g(x)\big),\qquad
P_\mathrm{arm} = \frac{2}{X^2}\int_0^X (X - x)\,\phi(x)\,\mathrm dx, \qquad
A = \frac1X\int_0^X \phi(x)\,\mathrm dx ,
$$

$$
x^2g^2 = \frac{2\langle r^2\rangle}{l_b^2}\sqrt{10\Big(1 - \frac{3K}{5}\Big)},\qquad
xf = \frac{2\langle r^2\rangle}{l_b^2} - \frac{x^2g^2}{2},\qquad K = \frac{\langle r^4\rangle}{\langle r^2\rangle^2},
$$

$$
\langle r^2\rangle = \frac{l_b^2}{2}\big(x - 1 + e^{-x}\big),\qquad
\langle r^4\rangle = \frac{l_b^4}{4}\Big[\frac53x^2 - \frac{52}{9}x - \frac{2}{27}\big(1 - e^{-3x}\big)
 + 8\big(1 - e^{-x}\big) - 2xe^{-x}\Big] .
$$

($a = l_b\,xg/2$ is the shift and $l_b^2 xf/2$ the variance of the Gaussian, so that
$\langle \sin qr/qr\rangle = e^{-q^2\sigma_r^2/6}\,j_0(qa)$.)
""",
        plot=Plot(kind="ff", q=(1e-3, 10.0), vary=(2, [2.0, 100.0])),
        sketch=lambda fig, p: sketches.polymer_star(fig, p, f=p[4], kind="worm"),
        extra_plots=[("seb", "The same star built with pySEBpolymers from WormLikeChain arms (Kholodenko's worm): "
                      "the arm models differ by up to 15–20 % around q l_b ≈ 4.",
                      _seb_check("WormLikeChain", lambda p: {"beta_arm": 1.0, "L_arm": p[1], "b_arm": p[2]},
                                 "pySEB (Kholodenko)"), (5.2, 4.0))],
        references=[HUBER89, KHOLODENKO93, SVANEBORG12, SASFIT],
        notes=[
            ("Accuracy of the arm model: against a Monte Carlo simulation of a discrete worm-like chain (single arm, "
             "l_b = 20 nm) Koyama's P_arm is within 1 % for q l_b < 1 and q l_b > 10 but 9 % (L/l_b = 5) to 13 % "
             "(L/l_b = 20) too low around q l_b ≈ 4; Kholodenko's worm (pySEBpolymers WormLikeChain) is within "
             "4–5 % there (check of 2026-12-13)."),
            "The integrals are done numerically for every q (slower than the closed-form stars).",
            "No amplitude and no volume function (`_f`, `_v` return 0)."],
        history=["2026-12-13: the integration wrote into the caller's parameters (p[MAXPAR−1], moreparam): now on a "
                 "local copy (reentrant), integration errors are passed on."],
        see_also=["ff_broken_rods_star", "ff_benoitstar", "ff_koyama_worm", "ff_kholodenko_worm"],
        keywords=["star polymer", "worm-like", "semiflexible", "Koyama", "Kuhn length"],
    ),
]
