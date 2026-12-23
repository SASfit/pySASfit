"""Sheets of the structure factors in the menu group "fractal obj.": mass fractals with different cut-off functions
(plugin fractal_obj), fractal clusters with a nearest-neighbour shell (mass_fractal_w_nn_pertub,
oneyukawafractalwith_nn), random flights (random_flight), the power-law structure factor (powerlawsq) and the
extended cluster structure factor (extended_cluster_structure_factor)."""

import math
from functools import partial

import numpy as np
from scipy import special

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import SASFIT

TEIXEIRA88 = Ref("Teixeira, J. (1988). Small-angle scattering by fractal systems. J. Appl. Cryst. 21, 781–785.",
                 doi="10.1107/S0021889888000263")
SORENSEN01 = Ref("Sorensen, C. M. (2001). Light scattering by fractal aggregates: a review. Aerosol Sci. Technol. 35, "
                 "648–687.", doi="10.1080/02786820117868")
DIMON86 = Ref("Dimon, P., Sinha, S. K., Weitz, D. A., Safinya, C. R., Smith, G. S., Varady, W. A. & Lindsay, H. M. "
              "(1986). Structure of aggregated gold colloids. Phys. Rev. Lett. 57, 595–598.",
              doi="10.1103/PhysRevLett.57.595")
LATTUADA03 = Ref("Lattuada, M., Wu, H. & Morbidelli, M. (2003). A simple model for the structure of fractal "
                 "aggregates. J. Colloid Interface Sci. 268, 106–120.", doi="10.1016/j.jcis.2003.07.027")
LARSEN20 = Ref("Larsen, A. H., Pedersen, J. S. & Arleth, L. (2020). Assessment of structure factors for analysis of "
               "small-angle scattering data from desired or undesired aggregates. J. Appl. Cryst. 53.",
               doi="10.1107/S1600576720006500")
SORENSEN_WANG99 = Ref("Sorensen, C. M. & Wang, G. M. (1999). Size distribution effect on the power law regime of the "
                      "structure factor of fractal aggregates. Phys. Rev. E 60, 7143–7148.",
                      doi="10.1103/PhysRevE.60.7143")
BESSELINK14 = Ref("Besselink, R. & ten Elshof, J. E. (2014). Mass-fractal growth in niobia/silsesquioxane mixtures: a "
                  "small-angle X-ray scattering study. J. Appl. Cryst. 47.", doi="10.1107/S1600576714017105")
BURCHARD70 = Ref("Burchard, W. & Kajiwara, K. (1970). The statistics of stiff chain molecules. I. The particle "
                 "scattering factor. Proc. R. Soc. London Ser. A 316, 185–199.", doi="10.1098/rspa.1970.0073")
SINHA89 = Ref("Sinha, S. K. (1989). Scattering from fractal structures. Physica D 38, 310–314.",
              doi="10.1016/0167-2789(89)90212-1")

_R0 = P("radius r₀ of the building blocks (monomers)", "nm", "(0, ∞)")
_XI = P("cut-off length ξ of the fractal correlations", "nm", "ξ ≥ r₀")
_D = P("mass fractal dimension D", "–", "(1, 3]")


# ============================================================================== shared text and extra figures
FRACTAL = r"""
**Mass fractal.** Inside a fractal aggregate of building blocks of radius $r_0$ the mean number of particles within
a distance $r$ grows as $(r/r_0)^D$. The pair correlation function of the particle centres then decays as
$n\,g(r) \propto r^{D-3}$ up to the size of the aggregate, where a cut-off function $h(r/\xi)$ ends the correlations.
With the normalisation of Teixeira (1988),

$$
S(q) = 1 + \frac{D}{r_0^D}\int_0^\infty r^{D-1}\,h(r/\xi)\,\frac{\sin qr}{qr}\,dr .
$$

$S(q)$ is the structure factor of the building blocks inside one aggregate; the intensity of aggregates of spheres is
$I(q) \propto P_{\mathrm{sphere}}(q; r_0)\,S(q)$. In the fractal range $1/\xi \ll q \ll 1/r_0$, $S(q) - 1 \propto
(q r_0)^{-D}$ for every cut-off function; at $q \to 0$, $S(0) = 1 + \frac{D}{r_0^D}\int_0^\infty r^{D-1}h\,dr$ is the
mean number of particles correlated with a given one.
"""


def _cutoffs(fig, spec, p):
    """The four cut-off functions h(r/xi) of the mass-fractal structure factors."""
    ax = fig.add_subplot(111)
    x = np.linspace(0, 3.0, 600)
    curves = [("exponential exp(−x)", np.exp(-x)), ("Gaussian exp(−x²)", np.exp(-x * x)),
              ("stretched exp(−x^α), α = 3", np.exp(-x ** 3)),
              ("overlap sphere (1 + x/4)(1 − x/2)²", np.where(x < 2, (1 + x / 4) * (1 - x / 2) ** 2, 0.0))]
    for (lab, y), c in zip(curves, ("#191919", "#1f77d0", "#e8743b", "#2b8a3e")):
        ax.plot(x, y, color=c, lw=1.5, label=lab)
    ax.set_xlabel(r"$x = r/\xi$")
    ax.set_ylabel(r"$h(x)$")
    ax.set_xlim(0, 3)
    ax.legend(fontsize=8)


_CUTOFF_PLOT = [("cutoffs", "The cut-off functions h(r/ξ) of the four mass-fractal structure factors.", _cutoffs,
                 (5.2, 2.8))]


def _aggregate_sketch(r0=0, xi=1, df=2, n=None, contact=False):
    return partial(sketches.aggregate, r0=lambda p: p[r0], xi=lambda p: p[xi], df=lambda p: p[df],
                   n=(lambda p: p[n]) if n is not None else None, contact_ring=contact)  # fmt: skip


def _mf_sheet(name, title, summary, math_text, cut_text, notes, history, vary, refs, params=None, keywords=()):
    return Sheet(
        name=name, title=title, summary=summary,
        params=params or {0: _R0, 1: _XI, 2: _D},
        math=FRACTAL + math_text,
        plot=Plot(kind="sq", q=(1e-4, 2.0), vary=vary, loglog=True),
        sketch=_aggregate_sketch(),
        extra_plots=_CUTOFF_PLOT,
        references=refs + [SASFIT],
        notes=notes, history=history,
        see_also=[n for n in ("sq_mass_fractal__exp_cut_off_", "sq_mass_fractal__gaussian_cut_off_",
                              "sq_mass_fractal__exp__x_a__cut_off_", "sq_mass_fractal__overapsph_cut_off_",
                              "sq_mass_fractal_incl__nn_pertubation") if n != name],
        keywords=["mass fractal", "aggregate", "cut-off", "structure factor", *keywords],
    )  # fmt: skip


_HIST_SCRATCH = ("2026-12-13 (C): q is kept in a local copy of the parameters; it was written into "
                 "p[MAXPAR−1] of the caller's parameter block (a race when threads share it). Errors of the "
                 "numerical integration are passed on.")
_HIST_PANELS = ("2026-12-23 (C and port): integrated at all q by panels; before, the power law (qξ)^−D was "
                "extrapolated beyond qξ = %d, which dropped the cut-off corrections (up to 2 %% in S − 1).")


# ================================================================================= nearest-neighbour clusters
def _nn_density(fig, spec, p):
    """Radial distribution of neighbours: z1 at 2R plus zA r^(D-1) exp(-r/xi)."""
    R, z1, xi, D, N = p[:5]
    zA = (N - z1 - 1) / (xi ** D * special.gamma(D) * special.gammaincc(D, 2 * R / xi))
    r = np.linspace(2 * R, 6 * xi, 800)
    ax = fig.add_subplot(111)
    ax.plot(r, zA * r ** (D - 1) * np.exp(-r / xi), color="#191919", lw=1.5, label=r"$z_A r^{D-1} e^{-r/\xi}$")
    top = ax.get_ylim()[1]
    ax.annotate("", xy=(2 * R, top * 0.95), xytext=(2 * R, 0), arrowprops={"arrowstyle": "-|>", "color": "#2b8a3e",
                "lw": 1.6})  # fmt: skip
    ax.text(2 * R + 0.02 * r[-1], 0.85 * top, f"$z_1\\,\\delta(r-2R)$, $z_1$ = {z1:g}", color="#2b8a3e", fontsize=8)
    ax.set_xlabel(r"$r$ [nm]")
    ax.set_ylabel("neighbours per unit r")
    ax.set_xlim(0, r[-1])
    ax.set_ylim(0, top)
    ax.legend(fontsize=8, loc="upper right")


def _lca_density(kind):
    def draw(fig, spec, p):
        from pysasfit.studio.ports.sqother import _lca_pars

        ax = fig.add_subplot(111)
        R = p[0]
        for N, c in ((p[1], "#191919"), (10.0, "#1f77d0"), (1000.0, "#e8743b")):
            Nnn, a, b, cc, xi, gam, Df = _lca_pars(R, N, kind)
            r = np.linspace(2 * R, 4 * R + 8 * xi, 1500)
            g = np.where(r <= 4 * R, a / R ** (b + 3) * r ** b, cc / R ** Df * r ** (Df - 3) * np.exp(-((r / xi) ** gam)))
            ax.plot(r / (2 * R), 4 * math.pi * r * r * g * 2 * R, color=c, lw=1.4,
                    label=f"N = {N:g} (N_nn = {Nnn:.2f})")  # fmt: skip
        ax.set_xscale("log")
        ax.set_xlabel(r"$r/2R$")
        ax.set_ylabel(r"$4\pi r^2 g(r)\cdot 2R$")
        ax.legend(fontsize=8)

    return draw


def _lca_sheet(kind):
    dl = kind == "dlca"
    name = f"sq_{kind}_incl_nn_pertubation"
    Df = "1.85" if dl else "2.05"
    pars = ("h = 0.957, k_f = 0.46, D_f = 1.85" if dl else "h = 0.91, k_f = 0.33, D_f = 2.05")
    nmin = 4 if dl else 3
    return Sheet(
        name=name,
        title=f"{'DLCA' if dl else 'RLCA'} cluster with nearest-neighbour shell (Lattuada et al.)",
        summary=f"""
Structure factor of a single {'diffusion' if dl else 'reaction'}-limited cluster ({'DLCA' if dl else 'RLCA'}) of
$N$ spheres of radius $R$, from a model of the pair correlation function by Lattuada, Wu & Morbidelli (2003): a
contact peak of $N_{{nn}}$ nearest neighbours at $2R$, a power-law shell up to $4R$ and a fractal tail with
$D_f = {Df}$ and a stretched-exponential cut-off. All shape parameters are fitted functions of $N$, so that the
function has only $R$ and $N$ as parameters.
""",
        params={0: P("radius R of the primary spheres", "nm", "[0, ∞)"),
                1: P("number N of primary particles in the cluster", "–", f"N ≥ 1, physical for N ≳ {nmin + 1}")},
        math=r"""
$$
S(q) = 1 + N_{nn}\,\frac{\sin 2qR}{2qR} + \int_{2R}^{\infty} 4\pi r^2\,g(r)\,\frac{\sin qr}{qr}\,dr,
$$

$$
g(r) = \begin{cases}
\dfrac{a}{R^{b+3}}\,r^{b} & 2R \le r \le 4R, \\[6pt]
\dfrac{c}{R^{D_f}}\,r^{D_f-3}\,\exp\!\big[-(r/\xi)^{\gamma}\big] & r > 4R,
\end{cases}
\qquad \xi = h\,R\,(N/k_f)^{1/D_f},
$$

(Lattuada et al. 2003, Eqs. 13–19) with """ + pars + r""". The number of nearest neighbours, the shell parameters and the cut-off exponent are
rational functions of $N$,

$$
F(N; d, e, f, m) = d\,\frac{(N-e)^m}{(N-e)^m + f},
$$

""" + (r"""$N_{nn} = F(N; 2.0342, 1.1477, 0.9997, 1)$, $a = F(N; 0.0095, 4.1292, 0.1997, 2)$,
$b = F(N; 0.6425, 6.2352, 5.1747, 1)$ for $N \ge 7$ (else 0), $\gamma = F(N; 2.1976, 3.8377, -0.1784, 1)$ for
$N \ge 4.505$ (else 3).""" if dl else r"""$N_{nn} = F(N; 2.0415, 1.1511, 1.0086, 1)$, $a = F(N; 0.0138, 2.7544, 4.1792, 2)$,
$b = F(N; 0.4857, 9.6836, 11.6665, 1)$ for $N \ge 10$ (else 0), $\gamma = F(N; 2.16, 0.1966, -3.5926, 2)$ for
$N \ge 3.7786$ (else 3).""") + r"""
The amplitude $c$ of the tail follows from the normalisation $S(0) = 1 + N_{nn} + \int 4\pi r^2 g\,dr = N$:

$$
c = \frac{\gamma\big[(3+b)(N-1-N_{nn}) + 2^{5+b}\pi a - 4^{4+b}\pi a\big]}
{4\pi(3+b)\,(\xi/R)^{D_f}\,\Gamma\!\big(D_f/\gamma,\;(4R/\xi)^{\gamma}\big)} .
$$

The shell integral (2R…4R) is done by adaptive quadrature and the smooth tail by a double-exponential
oscillatory quadrature (the jump of $g$ at $4R$ is not integrated over).
""",
        plot=Plot(kind="sq", q=(1e-4, 2.0), vary=(1, [10.0, 1000.0]), loglog=True),
        sketch=partial(sketches.aggregate, r0=lambda p: p[0], xi=lambda p: _lca_xi(p, kind),
                       df=lambda p: float(Df), n=lambda p: p[1], contact_ring=True,
                       labels=("R", "ξ")),  # fmt: skip
        extra_plots=[("density", "Radial distribution 4πr²g(r) of the model for the default N and two other "
                      "cluster sizes (the contact peak N_nn δ(r − 2R) is not drawn).", _lca_density(kind), (5.2, 2.9))],
        references=[LATTUADA03, SASFIT],
        notes=[
            f"The fitted functions are meant for clusters of more than a few particles: for N < {nmin} they give a "
            f"negative tail amplitude c (g(r) < 0) and for N → 1 a negative N_nn. S(0) = N holds for all N.",
            "Monodisperse primary particles; the intensity of the clusters is I(q) ∝ N P_sphere(q; R) S(q).",
            "Coefficients checked against the paper (2026-12-13): Table 2 (d, e, f, m of N_nn, a, b, γ, including "
            "b = 0 below N = 7 / 10), h = 0.957 / 0.91 and k_f = 0.46 / 0.33 (prefactor of the scaling of the "
            "encompassing-sphere radius R_s, Eq. 17), D_f = 1.85 / 2.05; c is their Eq. (18).",
        ],
        history=["2026-11-27 (C): the shell 2R…4R and the tail are integrated separately (the jump of g(r) at 4R "
                 "gave errors of about 1e-3).",
                 "2026-12-13 (C): q in a local copy of the parameters (was written into p[MAXPAR−1] of the caller); "
                 "q = 0 returns S(0) = N (was NaN); errors of the quadrature are passed on."],
        see_also=[f"sq_{'rlca' if dl else 'dlca'}_incl_nn_pertubation", "sq_mass_fractal_incl__nn_pertubation",
                  "sq_mass_fractal__exp__x_a__cut_off_"],
        keywords=["DLCA" if dl else "RLCA", "fractal aggregate", "cluster", "pair correlation function",
                  "structure factor"],
    )


def _lca_xi(p, kind):
    h, kf, Df = (0.957, 0.46, 1.85) if kind == "dlca" else (0.91, 0.33, 2.05)
    return h * p[0] * (p[1] / kf) ** (1.0 / Df)


SHEETS = [
    _mf_sheet(
        "sq_mass_fractal__exp_cut_off_", "Mass fractal, exponential cut-off (Teixeira)",
        """
Structure factor of the building blocks (radius $r_0$) inside a mass-fractal aggregate of fractal dimension $D$ whose
correlations die out exponentially beyond the cut-off length $\\xi$ (Teixeira 1988). The standard analytic model for
the small-angle scattering of fractal aggregates, e.g. silica, carbon black or protein aggregates.
""",
        r"""
**Exponential cut-off** $h(x) = e^{-x}$:

$$
S(q) = 1 + \frac{D\,\Gamma(D-1)}{(q r_0)^D}\;
\frac{\sin\big[(D-1)\arctan(q\xi)\big]}{\big[1 + 1/(q\xi)^2\big]^{(D-1)/2}},
\qquad S(0) = 1 + \Gamma(D+1)\Big(\frac{\xi}{r_0}\Big)^{D}.
$$

The radius of gyration of the aggregate is $R_g^2 = D(D+1)\xi^2/2$. For $q\xi \gg 1$,
$S - 1 \to D\,\Gamma(D-1)\sin\big[(D-1)\pi/2\big]\,(q r_0)^{-D}$.
""", "", [
            "The C check requires ξ ≥ r₀. For D ≤ 2 the factor Γ(D − 1) diverges at D → 1.",
            "Below qξ = 10⁻⁶ the limit S(0) is returned.",
            "Larsen, Pedersen & Arleth (2020, Eq. 15) use the same function rescaled to S(0) = N for aggregates of N "
            "particles: S = 1 + (N − 1)[S_T(q) − 1]/[S_T(0) − 1].",
        ], ["2026-12-13 (C): S(q = 0) was NaN (0/0 in the closed form); the limit is used below qξ = 10⁻⁶."],
        (2, [1.5, 2.5]), [TEIXEIRA88, SINHA89, LARSEN20], keywords=["Teixeira"]),
    _mf_sheet(
        "sq_mass_fractal__gaussian_cut_off_", "Mass fractal, Gaussian cut-off",
        """
Structure factor of the building blocks inside a mass-fractal aggregate whose correlations end with a Gaussian
cut-off $\\exp[-(r/\\xi)^2]$. Compared with the exponential cut-off the crossover from the Guinier region to the
fractal power law is sharper.
""",
        r"""
**Gaussian cut-off** $h(x) = e^{-x^2}$:

$$
S(q) = 1 + \frac{D}{2}\,\Gamma\Big(\frac D2\Big)\Big(\frac{\xi}{r_0}\Big)^{D}\;
{}_1F_1\Big(\frac D2;\ \frac32;\ -\frac{q^2\xi^2}{4}\Big),
\qquad S(0) = 1 + \Gamma\Big(\frac D2 + 1\Big)\Big(\frac{\xi}{r_0}\Big)^{D}.
$$

The radius of gyration of the aggregate is $R_g^2 = D\xi^2/4$. For $q\xi \ge 10$ where GSL's ${}_1F_1$ fails, the
leading asymptotic term ${}_1F_1 \approx \Gamma(3/2)/\Gamma(3/2 - D/2)\,(q\xi/2)^{-D}$ is used.
""", "", ["The C check requires ξ ≥ r₀."],
        ["2026-11-27 (C): the asymptotic branch returned the prefactor without ₁F₁ and was NaN (power of a "
         "negative number); now 1 + prefactor · leading term."],
        (2, [1.5, 2.5]), [SORENSEN01, SORENSEN_WANG99, TEIXEIRA88]),
    _mf_sheet(
        "sq_mass_fractal__exp__x_a__cut_off_", "Mass fractal, stretched-exponential cut-off",
        """
Structure factor of a mass fractal with the cut-off $\\exp[-(r/\\xi)^\\alpha]$, computed by numerical integration.
The exponent $\\alpha$ controls how sharply the aggregate ends: $\\alpha = 1$ is the Teixeira model, $\\alpha = 2$ the
Gaussian cut-off, and larger $\\alpha$ approach a sharp edge.
""",
        r"""
**Stretched-exponential cut-off** $h(x) = e^{-x^\alpha}$:

$$
S(q) = 1 + \frac{D}{r_0^D}\int_0^\infty r^{D-1}\,e^{-(r/\xi)^\alpha}\,\frac{\sin qr}{qr}\,dr,
\qquad S(0) = 1 + \frac{D}{\alpha}\,\Gamma\Big(\frac D\alpha\Big)\Big(\frac{\xi}{r_0}\Big)^{D}.
$$

The integral is evaluated at all $q$ with a Gauss–Jacobi panel at $r = 0$ (weight $r^{D-1}$) and Gauss–Legendre
panels that resolve $\sin qr$ beyond (until 2026-12-23 C continued it beyond $q\xi = 100$ with the power law
$(q\xi)^{-D}$, up to 2 % off in $S - 1$). The port reproduces the Teixeira and Gaussian closed forms for $\alpha = 1, 2$ to $10^{-11}$.
""", "",
        ["α ≤ 0 is refused (α = 0 makes the integral diverge).",
         "Unlike the closed forms this function does not require ξ ≥ r₀.",
         "A sharper cut-off than the exponential often fits a narrow Guinier-to-power-law crossover better; "
         "Besselink & ten Elshof (2014) relate the sharpness to the polydispersity of the aggregates (Schulz-type "
         "cut-off, not in SASfit)."],
        [_HIST_SCRATCH + " α = 0 is refused (the check was α < 0).", _HIST_PANELS % 100],
        (3, [1.0, 4.0]), [SORENSEN01, SORENSEN_WANG99, TEIXEIRA88, BESSELINK14],
        params={0: _R0, 1: P("cut-off length ξ", "nm", "(0, ∞)"), 2: _D,
                3: P("exponent α of the cut-off exp(−(r/ξ)^α)", "–", "(0, ∞)")}),
    _mf_sheet(
        "sq_mass_fractal__overapsph_cut_off_", "Mass fractal, overlap-sphere cut-off",
        """
Structure factor of a mass fractal whose correlations are cut off by the overlap volume of two spheres of radius
$\\xi$, i.e. the aggregate is modelled as a sphere of radius $\\xi$ and the correlations vanish beyond $2\\xi$.
""",
        r"""
**Overlap-sphere cut-off** (normalised overlap volume of two spheres of radius $\xi$ at distance $r$):

$$
h(x) = \Big(1 + \frac{x}{4}\Big)\Big(1 - \frac{x}{2}\Big)^2 \ \ (x = r/\xi \le 2), \qquad h = 0 \ \ (x > 2),
$$

$$
S(q) = 1 + \frac{D}{r_0^D}\int_0^{2\xi} r^{D-1}\,h(r/\xi)\,\frac{\sin qr}{qr}\,dr,
$$

$$
S(0) = 1 + \frac{D}{r_0^D}\int_0^{2\xi} r^{D-1}h\,dr = 1 + \frac{3}{(D+1)(D+3)}\Big(\frac{2\xi}{r_0}\Big)^{D}.
$$

The integral is evaluated at all $q$ by panels as above (until 2026-12-23 C continued it beyond $q\xi = 50$ with
$(q\xi)^{-D}$).
""", "", ["The sharp end of the correlations at 2ξ produces weak oscillations of S(q) around qξ ≈ π."],
        [_HIST_SCRATCH, _HIST_PANELS % 50], (2, [1.5, 2.5]), [SORENSEN01, SORENSEN_WANG99],
        params={0: _R0, 1: P("radius ξ of the aggregate; the correlations end at 2ξ", "nm", "(0, ∞)"), 2: _D}),
    Sheet(
        name="sq_mass_fractal_incl__nn_pertubation",
        title="Mass fractal with nearest-neighbour shell (Dimon et al.)",
        summary="""
Structure factor of an aggregate of $N$ spheres of radius $R$: $z_1$ nearest neighbours in contact at $2R$ (a
$\\delta$ shell) plus a fractal correlation tail $r^{D-1}e^{-r/\\xi}$ beyond $2R$, normalised so that $S(0) = N$
(Dimon et al. 1986). Compared with the pure mass fractal it describes the contact peak of dense aggregates at
$q \\approx \\pi/2R$. In this form (first shell only, tail from contact) it is the structure factor $S_3$ of
Larsen, Pedersen & Arleth (2020).
""",
        params={0: P("radius R of the spheres; nearest neighbours at 2R", "nm", "[0, ∞)"),
                1: P("number z₁ of nearest neighbours in contact", "–", "[0, N − 1]"),
                2: P("cut-off length ξ of the fractal tail", "nm", "(0, ∞)"), 3: _D,
                4: P("number N of particles in the aggregate; S(0) = N", "–", "(0, ∞)")},
        math=r"""
$$
S(q) = 1 + z_1\,\frac{\sin 2qR}{2qR} + z_A\int_{2R}^{\infty} r^{D-1}\,e^{-r/\xi}\,\frac{\sin qr}{qr}\,dr,
\qquad
z_A = \frac{N - z_1 - 1}{\xi^D\,\Gamma(D, 2R/\xi)},
$$

with the upper incomplete gamma function $\Gamma(D, x)$, so that $S(0) = 1 + z_1 + (N - z_1 - 1) = N$ (Larsen,
Pedersen & Arleth 2020, Eqs. 19–20). The tail integral is done by a double-exponential quadrature for oscillatory
integrands (port: QUADPACK QAWF).

**Relation to Dimon et al. (1986).** Their correlation function (Eq. 1 there, $\sigma = 2R$ the ball diameter) has,
besides the first shell $z_1$ at $\sigma$, a second shell $z_2 g_2(r)$ for $\sigma < r < 2\sigma$ (a polynomial fit to
hard-sphere simulations, which they found "not essential") and the fractal term $A_f B\,r^{D-3}e^{-r/\xi}$ only for
$r > 2\sigma$, with $B$ fixed by continuity at $2\sigma$. Here the second shell is left out, the fractal term starts at
contact ($2R$) and its amplitude follows from $S(0) = N$.
""",
        plot=Plot(kind="sq", q=(1e-4, 2.0), vary=(4, [20.0, 500.0]), loglog=True),
        sketch=partial(sketches.aggregate, r0=lambda p: p[0], xi=lambda p: p[2], df=lambda p: p[3],
                       n=lambda p: min(p[4], 160), contact_ring=True, labels=("R", "ξ")),  # fmt: skip
        extra_plots=[("density", "Number of neighbours per unit distance: the contact shell z₁ δ(r − 2R) (arrow) and "
                      "the fractal tail.", _nn_density, (5.2, 2.8))],
        references=[DIMON86, LARSEN20, TEIXEIRA88, SASFIT],
        notes=["N < z₁ + 1 gives a negative tail amplitude z_A (unphysical).",
               "Large D, N or z₁ give a deep correlation hole and S(q) < 0 is possible (Larsen et al. 2020): check S ≥ 0 "
               "for the fitted parameters.",
               "The intensity of the aggregates is I(q) ∝ N P_sphere(q; R) S(q)."],
        history=["2026-12-13 (C): q in a local copy of the parameters (was written into p[MAXPAR−1] of the "
                 "caller); q = 0 returns N (was NaN); errors of the quadrature are passed on."],
        see_also=["sq_dlca_incl_nn_pertubation", "sq_rlca_incl_nn_pertubation", "sq_oneyukawa_on_fractal_incl_nn",
                  "sq_mass_fractal__exp_cut_off_"],
        keywords=["mass fractal", "nearest neighbours", "aggregate", "gold colloids", "structure factor"],
    ),
    _lca_sheet("dlca"),
    _lca_sheet("rlca"),
    Sheet(
        name="sq_oneyukawa_on_fractal_incl_nn",
        title="Yukawa fluid of fractal clusters",
        summary="""
Phenomenological structure factor of a fluid of fractal clusters: the one-Yukawa MSA structure factor
(`sq_one_yukawa`) describes the interaction between clusters of radius $R_{cluster}$, the mass-fractal structure factor
with nearest-neighbour shell (`sq_mass_fractal_incl__nn_pertubation`) the arrangement of the $N$ particles inside a
cluster.
""",
        params={0: P("radius of the clusters (hard core of the Yukawa fluid)", "nm", "[0, ∞)"),
                1: P("Yukawa strength K in k_BT between clusters (K > 0 attraction, K < 0 repulsion)", "k_BT"),
                2: P("Yukawa range λ in units of 2R_cluster", "2R_cluster", "(0, ∞)"),
                3: P("volume fraction of the clusters", "–", "[0, 1)"),
                4: P("cluster concentration; if > 0 it replaces φ", "mol/l", "[0, ∞)"),
                5: P("radius R of the particles in a cluster", "nm", "[0, ∞)"),
                6: P("number z₁ of nearest neighbours", "–", "[0, N − 1]"),
                7: P("cut-off length ξ of the fractal", "nm", "(0, ∞)"), 8: _D,
                9: P("number N of particles per cluster", "–", "(0, ∞)")},
        math=r"""
$$
S(q) = S_{1Y}(q;\ R_{cluster}, K, \lambda, \phi)\ \cdot\ S_{nn}(q;\ R, z_1, \xi, D, N),
$$

see the sheets of the two factors for their definitions. $S(0) = N\,S_{1Y}(0)$. The product is a decoupling
approximation (clusters treated as spheres for their mutual interaction); it is meant as a fit function.
""",
        plot=Plot(kind="sq", q=(1e-4, 2.0), vary=(1, [-3.0, 0.5]), loglog=True),
        sketch=partial(sketches.aggregate, r0=lambda p: p[5], xi=lambda p: p[7], df=lambda p: p[8],
                       n=lambda p: min(p[9], 160), contact_ring=True, labels=("R", "ξ"),
                       note="one cluster; the clusters interact by the Yukawa potential"),  # fmt: skip
        references=[DIMON86, SASFIT],
        notes=["Errors of the two factors (e.g. no MSA solution) are reported by this function since 2026-12-13."],
        history=["2026-12-13 (C): errors of the sub-functions were lost (S = 0 without an error); q = 0 gave NaN "
                 "(from the fractal factor). Menu group devel plugins → fractal obj."],
        see_also=["sq_one_yukawa", "sq_mass_fractal_incl__nn_pertubation", "sq_clusteryukawa"],
        keywords=["Yukawa", "fractal", "clusters", "structure factor"],
    ),
    Sheet(
        name="sq_random_flight",
        title="Random flight of n points",
        summary="""
Interference function of $n$ point scatterers connected by a random flight (freely jointed chain) with fixed step
length $D$ and no excluded volume. Describes e.g. short chains of beads or particles.
""",
        params={0: P("step length D between neighbouring points", "nm", "[0, ∞)"),
                1: P("number n of points (non-integer: linear interpolation)", "–", "[1, ∞)")},
        math=r"""
For a random flight the bond vectors are independent and uniformly oriented, so
$\langle \exp(i\mathbf q\cdot\mathbf r_{jk})\rangle = a^{|j-k|}$ with $a = \sin(qD)/(qD)$:

$$
S_n(q) = \frac1n\sum_{j,k=1}^{n} a^{|j-k|} = 1 + \frac{2}{n}\sum_{k=1}^{n-1}(n-k)\,a^k
= \frac{1+a}{1-a} - \frac{2a\,(1-a^n)}{n\,(1-a)^2}.
$$

$S_n(0) = n$; for large $q$, $S_n \to 1$. A non-integer $n$ interpolates linearly between $\lfloor n\rfloor$ and
$\lfloor n\rfloor + 1$. Where $1 - a < 0.1$ the closed form cancels and the direct sum is used, for $qD < 10^{-3}$ a
Taylor series. The same closed form and interpolation are used by Larsen, Pedersen & Arleth (2020, Eqs. 23–24)
for aggregates of $N$ particles with step $2R$.
""",
        plot=Plot(kind="sq", q=(1e-3, 1.0), vary=(1, [3.0, 30.0]), loglog=True),
        sketch=partial(sketches.random_chain, step=lambda p: p[0], n=lambda p: p[1]),
        references=[BURCHARD70, LARSEN20, SASFIT],
        notes=["The radius of gyration of the chain is R_g² = D²(n² − 1)/(6n) (from the Taylor series of S_n)."],
        history=["2026-11-27 (C): direct sum where the closed form cancels (small qD).",
                 "2026-12-13 (C): qD in a local copy of the parameters (was written into p[MAXPAR−1] of the caller)."],
        see_also=["sq_pc_random_flight", "sq_cluster__linear_chain_"],
        keywords=["random flight", "freely jointed chain", "beads", "structure factor"],
    ),
    Sheet(
        name="sq_pc_random_flight",
        title="Random flight with fluctuating step length",
        summary="""
Random flight of $n$ points as `sq_random_flight`, with step lengths that scatter around $D$ with a Gaussian width
$\\Delta$; the factor $e^{-q^2\\Delta^2/2}$ damps every step and smooths the oscillations of $S(q)$.
""",
        params={0: P("mean step length D", "nm", "[0, ∞)"),
                1: P("number n of points (non-integer: linear interpolation)", "–", "[1, ∞)"),
                2: P("standard deviation Δ of the step length", "nm", "(0, ∞)")},
        math=r"""
$$
S_n(q) = 1 + \frac{2}{n}\sum_{k=1}^{n-1}(n-k)\,a^k, \qquad a = \frac{\sin qD}{qD}\;e^{-q^2\Delta^2/2},
$$

with the same closed form as for `sq_random_flight`. The damping factor is the Debye–Waller-like average of a
Gaussian spread of the step; averaging $\sin(qb)/(qb)$ exactly over $b$ would also change the $1/(qb)$ factor
(negligible for $\Delta \ll D$). $S_n(0) = n$; for $qD < 10^{-3}$ a Taylor series with
$\langle b^2\rangle = D^2 + 3\Delta^2$ is used.
""",
        plot=Plot(kind="sq", q=(1e-3, 1.0), vary=(2, [1.0, 15.0]), loglog=True),
        sketch=partial(sketches.random_chain, step=lambda p: p[0], n=lambda p: p[1], spread=lambda p: p[2],
                       note="dashed: step-length spread D ± Δ"),  # fmt: skip
        references=[BURCHARD70, LARSEN20, SASFIT],
        notes=["Δ = 0 is refused; use sq_random_flight."],
        history=["2026-11-27 (C): the small-q series used the parameter n instead of the integer part; direct sum "
                 "where the closed form cancels.",
                 "2026-12-13 (C): q, qD and qΔ in a local copy of the parameters (were written into "
                 "p[MAXPAR−1…3] of the caller)."],
        see_also=["sq_random_flight"],
        keywords=["random flight", "freely jointed chain", "structure factor"],
    ),
    Sheet(
        name="sq_simple_sq_power_law",
        title="Power-law structure factor",
        summary="""
Phenomenological structure factor $S(q) = 1 + A\\,q^{-\\alpha}$, e.g. for an upturn at small q caused by large
aggregates or fractal clusters of the particles.
""",
        params={0: P("amplitude A", "nm^−α", "[0, ∞)"), 1: P("exponent α", "–", "[0, ∞)")},
        math=r"""
$$
S(q) = 1 + A\,q^{-\alpha}.
$$

For a mass-fractal arrangement of the particles $\alpha$ is the fractal dimension, for surface-fractal clusters
$\alpha = 6 - D_s$. $S$ diverges for $q \to 0$ when $\alpha > 0$ (at $q = 0$ the function returns $\infty$).
""",
        plot=Plot(kind="sq", q=(1e-3, 1.0), vary=(1, [1.0, 3.0]), loglog=True),
        references=[SASFIT],
        notes=["The unit of A depends on α (nm^−α for q in nm⁻¹): A changes when the q unit is changed."],
        see_also=["sq_mass_fractal__exp_cut_off_"],
        keywords=["power law", "structure factor"],
    ),
    Sheet(
        name="sq_extended_cluster_sq",
        title="Hard spheres plus clusters (extended cluster structure factor)",
        summary="""
Structure factor of hard spheres (Percus–Yevick) of which a part is collected in clusters with a Debye–Anderson–
Brumberger-like density profile: $S = S_{HS} + (N - S_{HS})\\,P_c(q)$, where $P_c$ is the normalised form factor of a
cluster and $N$ the number of particles it contains. Adds a cluster contribution at small q to a liquid-like
structure factor.
""",
        params={0: P("hard-sphere radius R of the particles", "nm", "(0, ∞)"),
                1: P("volume fraction φ of the particles", "–", "[0, 1]"),
                2: P("correlation length ξ of the clusters (ξ = 0: no clusters)", "nm", "[0, ∞)"),
                3: P("anisotropy ε of the DAB clusters", "–", "(0, ∞)")},
        math=r"""
$$
S(q) = S_{HS}(q; R, \phi) + \big[N - S_{HS}(q; R, \phi)\big]\,P_c(q), \qquad
N = \frac{V_c}{\tfrac{4\pi}{3}R^3}, \quad V_c = 8\pi\varepsilon\,\xi^3,
$$

with the Percus–Yevick hard-sphere structure factor $S_{HS}$ (`sq_hard_sphere__py_`) and the normalised form factor
$P_c(q) = I_{DAB}(q; \xi, \varepsilon)/V_c^2$ of `ff_dab_epsilon` (for $\varepsilon = 1$:
$P_c = 1/(1 + q^2\xi^2)^2$). At $q = 0$, $P_c = 1$ and $S(0) = N$; at large $q$, $P_c \to 0$ and $S \to S_{HS}$.
""",
        plot=Plot(kind="sq", q=(1e-4, 1.0), vary=(2, [50.0, 200.0]), loglog=True),
        sketch=partial(sketches.hs_liquid, r_index=0, phi_index=1),
        references=[SASFIT],
        notes=["The particles in the clusters are not removed from the liquid: S_HS is evaluated at the full φ.",
               "ξ = 0 returns S_HS (was NaN before 2026-12-13); R = 0 is refused."],
        history=["2026-12-13 (C): errors of the sub-functions are passed on; ξ = 0 gives S_HS (was 0/0); R > 0 "
                 "required (R = 0 gave N = ∞)."],
        see_also=["sq_hard_sphere__py_", "sq_mass_fractal__exp_cut_off_"],
        keywords=["clusters", "hard spheres", "DAB", "structure factor"],
    ),
]
