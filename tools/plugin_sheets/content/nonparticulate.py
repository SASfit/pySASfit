"""Sheets of the plugins non_particulate (12 functions), dab_epsilon, test_hankel_gdab (2) and stochastic_models
(18). Ports: pysasfit.studio.ports.nonparticulate, aniso and stochastic."""

import numpy as np

from ..model import Plot, Ref
from .common import curves, mk
from .fuzzy_cs import DAB57

BEAUCAGE95 = Ref("Beaucage, G. (1995). Approximations leading to a unified exponential/power-law approach to "
                 "small-angle scattering. J. Appl. Cryst. 28, 717–728.", doi="10.1107/S0021889895005292")
BEAUCAGE96 = Ref("Beaucage, G. (1996). Small-angle scattering from polymeric mass fractals of arbitrary "
                 "mass-fractal dimension. J. Appl. Cryst. 29, 134–146.", doi="10.1107/S0021889895011605")
HAMMOUDA10 = Ref("Hammouda, B. (2010). A new Guinier–Porod model. J. Appl. Cryst. 43, 716–719.",
                 doi="10.1107/S0021889810015773")
TS87 = Ref("Teubner, M. & Strey, R. (1987). Origin of the scattering peak in microemulsions. J. Chem. Phys. 87, "
           "3195–3200.", doi="10.1063/1.453006")
OZ14 = Ref("Ornstein, L. S. & Zernike, F. (1914). Accidental deviations of density and opalescence at the critical "
           "point of a single substance. Proc. Akad. Sci. Amsterdam 17, 793–806.")
FURUKAWA84 = Ref("Furukawa, H. (1984). Dynamics-scaling theory for phase-separating unmixing mixtures: growth rates "
                 "of droplets and scaling properties of autocorrelation functions. Physica A 123, 497–515.",
                 doi="10.1016/0378-4371(84)90167-8")
BERK87 = Ref("Berk, N. F. (1987). Scattering properties of a model bicontinuous structure with a well defined length "
             "scale. Phys. Rev. Lett. 58, 2718–2721.", doi="10.1103/PhysRevLett.58.2718")
BERK91 = Ref("Berk, N. F. (1991). Scattering properties of the leveled-wave model of random morphologies. Phys. "
             "Rev. A 44, 5069–5079.", doi="10.1103/PhysRevA.44.5069")
TEUBNER91 = Ref("Teubner, M. (1991). Level surfaces of Gaussian random fields and microemulsions. Europhys. Lett. "
                "14, 403–408.")
ROBERTS97 = Ref("Roberts, A. P. (1997). Statistical reconstruction of three-dimensional porous media from "
                "two-dimensional images. Phys. Rev. E 56, 3203–3212.", doi="10.1103/PhysRevE.56.3203")
GOMMES18 = Ref("Gommes, C. J. (2018). Stochastic models of disordered mesoporous materials for small-angle "
               "scattering analysis and more. Microporous Mesoporous Mater. 257, 62–78.",
               doi="10.1016/j.micromeso.2017.08.009")
SERRA82 = Ref("Serra, J. (1982). Image Analysis and Mathematical Morphology. London: Academic Press.")

SHEETS = []

# ------------------------------------------------------------------------------------------ Beaucage
SHEETS.append(mk(
    "ff_beaucage_exppowlaw", "Beaucage unified exponential / power law",
    "Beaucage's unified equation for a structural level (Guinier regime and power law joined by the erf cut-off), "
    "with an optional substructure level; for hierarchical structures such as aggregates of primary particles.",
    {0: ("G: Guinier prefactor of the large structure", "–", "[0, ∞)"),
     1: ("B: power-law prefactor of the large structure", "–", "[0, ∞)"),
     2: ("G_s: Guinier prefactor of the substructure", "–", "[0, ∞)"),
     3: ("B_s: power-law prefactor of the substructure", "–", "[0, ∞)"),
     4: ("R_g: radius of gyration of the large structure", "nm", "[0, ∞)"),
     5: ("R_sub: cut-off radius of the power law of the large structure (usually R_s)", "nm", "[0, ∞)"),
     6: ("R_s: radius of gyration of the substructure", "nm", "[0, ∞)"),
     7: ("P: power-law exponent of the large structure", "–", "[0, ∞)"),
     8: ("P_s: power-law exponent of the substructure", "–", "[0, ∞)")},
    r"""
$$
I(q) = G\,e^{-q^2R_g^2/3} + B\,e^{-q^2R_{\rm sub}^2/3}\Big(\frac{\mathrm{erf}^3(qR_g/\sqrt6)}{q}\Big)^P
 + G_s\,e^{-q^2R_s^2/3} + B_s\Big(\frac{\mathrm{erf}^3(qR_s/\sqrt6)}{q}\Big)^{P_s}.
$$

The erf³ term makes the power law vanish at small q, so that each level is a Guinier law at $q \ll 1/R_g$ and a
power law $q^{-P}$ beyond; the factor $e^{-q^2R_{\rm sub}^2/3}$ cuts the power law of the large structure off at the
size of the substructure. `ff_beaucage_exppowlaw_2` is one level with a free factor k in the cut-off,

$$
I(q) = G\,e^{-q^2R_{g,i}^2/3} + B\,e^{-q^2R_{g,i+1}^2/3}\Big(\frac{\mathrm{erf}^3(kqR_{g,i}/\sqrt6)}{q}\Big)^P
$$

(Beaucage 1996 recommends $k \approx 1.06$ for mass fractals with $P < 3$).
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(7, [2.0, 3.0])),
    variants={"ff_beaucage_exppowlaw_2": "Beaucage unified law, one level with cut-off factor k"},
    notes=["The limit 0 of erf³(qR/√6)/q at q = 0 is used (it was 0/0 = NaN in the C code before 2026-11-18)."],
    refs=[BEAUCAGE95, BEAUCAGE96], kw=["form factor", "non-particulate", "unified fit", "fractal"],
    see=["ff_generalized_guinier_porod_law", "ff_extended_guinier_law"]))

SHEETS.append(mk(
    "ff_generalized_guinier_porod_law", "Generalised Guinier–Porod law",
    "Hammouda's Guinier–Porod model with two Guinier regimes of different dimensionality (e.g. a rod at intermediate "
    "and a sphere-like object at small q) and a Porod law, with continuous value and slope at the transitions.",
    {0: ("G₂: Guinier prefactor of the low-q regime", "–", "[0, ∞)"),
     1: ("s₂: dimensionality parameter of the low-q regime", "–", "[0, s₁]"),
     2: ("R_g2: radius of gyration of the low-q regime", "nm", "[0, ∞)"),
     3: ("s₁: dimensionality parameter of the intermediate regime (0 sphere, 1 rod, 2 platelet)", "–", "[0, 3)"),
     4: ("R_g1: radius of gyration of the intermediate regime (cross section)", "nm", "[0, ∞)"),
     5: ("m: Porod exponent", "–", "[s₁, ∞)")},
    r"""
$$
I(q) = \begin{cases} G_2\,q^{-s_2}\,e^{-q^2R_{g2}^2/(3-s_2)}, & q \le Q_2,\\
G_1\,q^{-s_1}\,e^{-q^2R_{g1}^2/(3-s_1)}, & Q_2 < q < Q_1,\\ D\,q^{-m}, & q \ge Q_1, \end{cases}
$$

with

$$
Q_2 = \sqrt{\frac{s_1-s_2}{\frac{2R_{g2}^2}{3-s_2} - \frac{2R_{g1}^2}{3-s_1}}},\qquad
Q_1 = \frac{1}{R_{g1}}\sqrt{\frac{(m-s_1)(3-s_1)}{2}},
$$

$G_1 = G_2\exp\big(Q_2^2(\frac{R_{g1}^2}{3-s_1} - \frac{R_{g2}^2}{3-s_2})\big)Q_2^{s_1-s_2}$ and
$D = G_1\exp(-Q_1^2R_{g1}^2/(3-s_1))Q_1^{m-s_1}$, so that the law and its logarithmic slope are continuous.
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(3, [1.0, 2.0])),
    notes=["Requires s₂ ≤ s₁ < 3, m ≥ s₁ and R_g2²/(3−s₂) > R_g1²/(3−s₁) for s₂ < s₁ (domain error otherwise; the C "
           "code returned NaN before 2026-11-18)."],
    refs=[HAMMOUDA10], kw=["form factor", "non-particulate", "Guinier", "Porod"],
    see=["ff_extended_guinier_law", "ff_beaucage_exppowlaw"]))

SHEETS.append(mk(
    "ff_extended_guinier_law", "Extended Guinier law (spheres, rods, lamellae)",
    "Guinier approximation for objects of dimensionality a: compact particles (a = 0), the cross section of rods "
    "(a = 1) or the thickness of lamellae (a = 2).",
    {0: ("I₀: forward intensity (cross section factor)", "–", "ℝ"),
     1: ("a: dimensionality, 0 compact, 1 rod, 2 lamella", "–", "[0, 3)"),
     2: ("R_a: radius of gyration of the object (a = 0), of the cross section (1) or of the thickness (2)", "nm",
         "[0, ∞)")},
    r"""
$$
I(q) = \begin{cases} I_0\,e^{-q^2R_a^2/3}, & a = 0,\\ a\pi\,q^{-a}\,I_0\,e^{-q^2R_a^2/(3-a)}, & 0 < a < 3. \end{cases}
$$

For a rod, $q\,I(q) = \pi I_0e^{-q^2R_c^2/2}$ (cross-section Guinier plot), for a lamella
$q^2I(q) = 2\pi I_0e^{-q^2R_t^2}$ with $R_t = T/\sqrt{12}$.
""",
    Plot(kind="ff", q=(1e-2, 2.0), vary=(1, [0.0, 2.0])),
    refs=[], kw=["form factor", "non-particulate", "Guinier"], see=["ff_generalized_guinier_porod_law"]))

# ------------------------------------------------------------------------------------------ correlation-length laws
SHEETS.append(mk(
    "ff_ornstein_zernike", "Ornstein–Zernike (Lorentzian)",
    "Lorentzian scattering of concentration fluctuations with correlation length ξ: semidilute polymer solutions, "
    "gels and fluids near a critical point.",
    {0: ("I₀: forward intensity", "–", "ℝ"), 1: ("ξ: correlation length", "nm", "[0, ∞)")},
    r"""
$$
I(q) = \frac{I_0}{1 + q^2\xi^2},
$$

the Fourier transform of the correlation function $\gamma(r) \propto e^{-r/\xi}/r$; at high q, $I \propto q^{-2}$
(Gaussian chains).
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(1, [2.0, 50.0])),
    refs=[OZ14], kw=["form factor", "non-particulate", "correlation length"],
    see=["ff_g_dab", "ff_broad_peak"]))

SHEETS.append(mk(
    "ff_g_dab", "Generalised Debye–Anderson–Brumberger model",
    "Scattering of a random two-phase medium whose correlation function is a Matérn function, e^{−r/ξ} for H = 1/2 "
    "(DAB, sharp interfaces, Porod q⁻⁴), with the Hurst exponent H controlling the high-q slope q^{−(3+2H)}.",
    {0: ("ξ: correlation length", "nm", "[0, ∞)"),
     1: ("H: Hurst exponent (H = 1/2: DAB model)", "–", "(−3/2, ∞)"),
     2: ("unused (def_g_dab: affine stretch ε)", "–", ""),
     3: ("η: contrast", "nm⁻²", "ℝ")},
    r"""
$$
I(q) = \pi^3\Big[(2\xi)^3\,\frac{\Gamma(H+3/2)}{\Gamma(H)}\,\eta\Big]^2\frac{1}{(1 + q^2\xi^2)^{3/2+H}},
$$

the Fourier transform of $\gamma(r) \propto (r/\xi)^H K_H(r/\xi)$. For H = 1/2 it is the DAB law
`ff_debye_anderson_brumberger`,

$$
I(q) = \frac{\big(\pi\eta(2\xi)^3\big)^2}{(1 + q^2\xi^2)^2},\qquad \gamma(r) = e^{-r/\xi}.
$$

**Deformed.** `ff_def_g_dab` (p[2] = ε) averages the generalised DAB law of a medium stretched affinely along one
axis by ε over random orientations, $I = \int_0^1 I_{\rm gDAB}\big(q\sqrt{1 + (\varepsilon^2-1)u^2}\big)\,\mathrm du$.

**Hankel tests.** `ff_hankel_gdab_` returns $(G(r) - G(0))/2\pi$ with the 2D Hankel transform
$G(r) = \int_0^\infty J_0(qr)\,I_{\rm gDAB}(q)\,q\,\mathrm dq$ (closed form
$\propto (r/\xi)^{H+1/2}K_{H+1/2}(r/\xi)$; abscissa r); `ff_hankel2_gdab` transforms back and returns $I_{\rm gDAB}(q)$
itself. Both test SASfit's numerical Hankel transform.
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(1, [0.1, 1.5])),
    variants={"ff_debye_anderson_brumberger": "Debye–Anderson–Brumberger model",
              "ff_def_g_dab": "Generalised DAB model, affinely deformed, random orientation",
              "ff_hankel_gdab_": "Hankel transform of the generalised DAB model (test)",
              "ff_hankel2_gdab": "Double Hankel transform of the generalised DAB model (test)"},
    refs=[DAB57], kw=["form factor", "non-particulate", "two-phase", "Matérn"],
    extra_plots=[("eps", "ff_def_g_dab for stretch ratios ε = 0.5, 1, 3 (default ξ, H, η).",
                  curves([("ff_def_g_dab", f"ε = {e:g}", (lambda e: lambda p: [p[0], p[1], e, p[3]])(e))
                          for e in (1.0, 0.5, 3.0)], np.logspace(-3, np.log10(5.0), 300), r"$q$ [nm$^{-1}$]",
                         r"$I(q)$"), (5.2, 3.2))],
    see=["ff_dab_epsilon", "ff_gz_generalized_dab", "ff_ornstein_zernike"]))

SHEETS.append(mk(
    "ff_dab_epsilon", "DAB model of a spheroidally deformed structure",
    "Debye–Anderson–Brumberger correlation function exp(−r/ξ) of a two-phase medium deformed into spheroidal "
    "symmetry (axis ratio ε), averaged over random orientations; closed form.",
    {0: ("ξ: correlation length (equatorial)", "nm", "[0, ∞)"),
     1: ("ε: axis ratio of the deformation", "–", "(0, ∞)"),
     2: ("unused", "–", ""), 3: ("η: contrast", "nm⁻²", "ℝ")},
    r"""
With $u^2 = 1 + q^2\xi^2$ and the prefactor $\big(\eta\,\varepsilon\,(2\xi)^3\pi\big)^2$ the orientation average of
the deformed DAB law is

$$
P = \frac{1}{4}\Big[\frac{\ln(p/m)}{g\,u^2} + \frac{2}{mp}\Big],\quad g = \sqrt{(1-\varepsilon^2)u^2(u^2-1)},\
m, p = u^2 \mp g\qquad(\varepsilon < 1),
$$

$P = u^{-4}$ for ε = 1, and for ε > 1, with $\alpha = \sqrt{(\varepsilon^2-1)(u^2-1)}/u$,
$\beta = \sqrt{1 + \varepsilon^2(u^2-1)}/u$:

$$
P = \frac{\alpha + 2\beta^2\arctan\alpha - \beta^2\big(\arctan(\alpha-\beta) + \arctan(\alpha+\beta)\big)}
{2u^2\alpha\,(1 + \varepsilon^2(u^2-1))}.
$$

$I = (\eta\varepsilon(2\xi)^3\pi)^2\,P$ (series $1 - \frac23 q^2\xi^2(2+\varepsilon^2)$ at small q).
""",
    Plot(kind="ff", q=(1e-3, 5.0), vary=(1, [0.5, 3.0])),
    history=["2026-11-25: a negative η is allowed (the C check was removed)."],
    refs=[DAB57], kw=["form factor", "non-particulate", "two-phase", "deformed"], see=["ff_g_dab"]))

SHEETS.append(mk(
    "ff_teubner_strey", "Teubner–Strey model",
    "Scattering of bicontinuous microemulsions and other disordered structures with a characteristic repeat "
    "distance d and correlation length ξ: a broad peak followed by q⁻⁴.",
    {0: ("η: contrast", "nm⁻²", "[0, ∞)"), 1: ("ξ: correlation length", "nm", "[0, ∞)"),
     2: ("d: periodicity", "nm", "(0, ∞)")},
    r"""
$$
I(q) = \frac{8\pi\eta^2/\xi}{a^2 - 2bq^2 + q^4},\qquad a = k^2 + \xi^{-2},\quad b = k^2 - \xi^{-2},\quad k = \frac{2\pi}{d},
$$

the Fourier transform of $\gamma(r) = \frac{\sin kr}{kr}e^{-r/\xi}$. A peak exists for $k\xi > 1$, at
$q_{\max} = \sqrt b$; the amphiphilicity factor is $f_a = -b/a$ ($f_a = -1$ lamellar, $f_a = 1$ disordered).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [3.0, 30.0])),
    refs=[TS87], kw=["form factor", "non-particulate", "microemulsion", "bicontinuous"],
    see=["ff_spinodal", "ff_broad_peak", "ff_clipped_random_waves_1"]))

SHEETS.append(mk(
    "ff_broad_peak", "Broad peak",
    "Empirical peak of a structure with a characteristic distance (e.g. ionomers, block copolymer melts, "
    "microphase-separated systems), a generalised Lorentzian centred at q₀.",
    {0: ("I₀: peak intensity", "–", "ℝ"), 1: ("ξ: correlation length (inverse width)", "nm", "(0, ∞)"),
     2: ("q₀: peak position", "nm⁻¹", "[0, ∞)"), 3: ("m: exponent of the Lorentzian", "–", "(0, ∞)"),
     4: ("p: outer exponent (high-q slope m·p)", "–", "(0, ∞)")},
    r"""
$$
I(q) = \frac{I_0}{\big(1 + (|q - q_0|\,\xi)^m\big)^p},
$$

$m = 2$, $p = 1$ is a Lorentzian of half width $1/\xi$; the high-q slope is $q^{-mp}$. Combine with a low-q power law
for the usual "broad peak" model.
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(1, [5.0, 50.0]), params={2: 0.5}),
    refs=[], kw=["form factor", "non-particulate", "peak"], see=["ff_teubner_strey"]))

SHEETS.append(mk(
    "ff_spinodal", "Spinodal decomposition (Furukawa)",
    "Scaling function of the structure factor during the late stage of spinodal decomposition (Furukawa); "
    "ff_spinodal2 is a variant with a controlled peak width and several γ(φ) relations.",
    {0: ("I_max: peak intensity", "–", "[0, ∞)"), 1: ("Q_max: peak position", "nm⁻¹", "[0, ∞)"),
     2: ("γ: exponent of the high-q decay q^{−(2+γ)} (γ = 2: Porod for d = 3, γ = 4 off-critical...)", "–", "ℝ")},
    r"""
With $x = q/Q_{\max}$:

$$
I(q) = I_{\max}\,\frac{(1+\gamma/2)\,x^2}{\gamma/2 + x^{2+\gamma}},
$$

$I \propto q^2$ at small q (conserved order parameter) and $q^{-\gamma}$ at large q, maximum $I_{\max}$ at $x = 1$.

**Spinodal2** (`ff_spinodal2`, parameters $I_{\max}$, $Q_{\max}$, φ/γ, d, model):

$$
I = I_{\max}\,a\,\frac{x^4}{x^4 + c}\,\frac{b}{b + (x^2 - 1 + d)^2},\qquad
b = \Big(\frac{2g(1-d)}{1-g^2}\Big)^2,\ c = \frac{d}{b - d(1-d)},\ a = (1+c)\Big(1 + \frac{d^2}{b}\Big),
$$

with $g = \gamma$ (model 0) or $g(\varphi)$: $1/(4\pi\varphi(1-\varphi))$ (model 1), $1/(4\sqrt{\pi\varphi}(1-\varphi))$
(model 2), $1/(2(4\pi/3)^{2/3}\varphi^{1/3}(1-\varphi))$ (model 3).
""",
    Plot(kind="ff", q=(1e-2, 5.0), vary=(2, [2.0, 6.0]), params={1: 0.3}),
    variants={"ff_spinodal2": "Spinodal decomposition, variant with peak width"},
    notes=["spinodal2 raises an error if the combination gives I < 0 (choose g closer to 1); g = 1 returns I_max."],
    history=["2026-11-18: spinodal2 printed a, b, c on every call (removed)."],
    refs=[FURUKAWA84], kw=["form factor", "non-particulate", "phase separation"], see=["ff_teubner_strey"]))

# ------------------------------------------------------------------------------------------ stochastic models
_G = r"""
| suffix | field correlation $g(r)$, $k = 2\pi/d$ |
|---|---|
| `_1` | $\mathrm{sech}(r/\xi)\,j_0(kr)$ |
| `_2` | $\dfrac{e^{-r/\xi} - (r_c/\xi)e^{-r/r_c}}{1 - r_c/\xi}\,j_0(kr)$ |
| `_3` | $\dfrac{a(a+1)}{(a-1)^2}\Big[e^{-r/\xi} + \dfrac{e^{-ar/\xi}}{a} - \dfrac{4\xi\,(e^{-r/\xi} - e^{-ar/\xi})}{(a^2-1)\,r}\Big]j_0(kr)$, $a = \xi/r_c$ |
| `_4` | spectral form of Berk with cut-off $r_c$, normalised to $g(0) = 1$ |
| `_5` | $\dfrac{(k^2 + r_c^{-2} - \xi^{-2})\,j_0(kr)\,e^{-r/\xi} + \frac{2}{\xi}\,(e^{-r/r_c} - e^{-r/\xi}\cos kr)/r}{k^2 + (r_c^{-1} - \xi^{-1})^2}$ |

($j_0(x) = \sin x/x$.)
"""
_crw = {}
for _k in range(1, 6):
    for _pre, _lab in (("ff_clipped_random_waves_", "one cut"), ("ff_clipped_random_waves_twocut_", "two cuts"),
                       ("ff_clipped_random_waves_twocut_intersection_", "intersection of two two-cut fields")):
        n = f"{_pre}{_k}"
        if n != "ff_clipped_random_waves_1":
            _crw[n] = f"Clipped random waves, g{_k}, {_lab}"
SHEETS.append(mk(
    "ff_clipped_random_waves_1", "Clipped Gaussian random fields (clipped random waves)",
    "Two-phase random media obtained by level-cutting a Gaussian random field (Berk, Teubner): bicontinuous "
    "structures such as microemulsions, porous glasses and spinodal morphologies. Five field correlation functions, "
    "one or two cuts, and the intersection of two two-cut fields.",
    {0: ("scale: prefactor (Δη² per volume)", "–", "[0, ∞)"),
     1: ("φ₁: volume fraction of the selected phase", "–", "(0, 1)"),
     2: ("d: periodicity of the field", "nm", "(0, ∞)"),
     3: ("ξ: correlation length", "nm", "(0, ∞)"),
     4: ("r_c: cut-off length (g2–g5; g1 has only four parameters)", "nm", "(0, ∞)")},
    r"""
$$
I(q) = {\rm scale}\int_0^\infty 4\pi r^2\,\gamma(r)\,\frac{\sin qr}{qr}\,\mathrm dr,
$$

with the normalised two-point correlation function γ of the phase indicator ($\gamma(0) = 1$, $\gamma(\infty) = 0$),
obtained from the correlation $g(r)$ of the Gaussian field $y$:

* **one cut** (phase $y > \alpha$, $\alpha = \sqrt2\,\mathrm{erf}^{-1}(1-2\varphi)$):
  $\gamma = \frac{1}{2\pi\varphi(1-\varphi)}\int_0^{\arcsin g}\exp\big(-\frac{\alpha^2}{1+\sin\theta}\big)\mathrm d\theta$;
* **two cuts** (phase $|y| < \alpha$, $\alpha = \sqrt2\,\mathrm{erf}^{-1}(\varphi)$):
  $\gamma = \frac{1}{\pi\varphi(1-\varphi)}\int_0^{\arcsin g}\big[e^{-\alpha^2/(1+\sin\theta)} - e^{-\alpha^2/(1-\sin\theta)}\big]\mathrm d\theta$;
* **intersection** of two independent two-cut fields with $\varphi_s = \sqrt\varphi$:
  $\gamma = (2\varphi_s^2X_s + X_s^2)/(\varphi(1-\varphi))$, $X_s = \varphi_s(1-\varphi_s)\gamma_s$.

The field correlation functions are
""" + _G,
    Plot(kind="ff", q=(1e-3, 3.0), vary=(1, [0.1, 0.3])),
    variants=_crw,
    notes=["The port integrates with Gauss–Legendre panels (≤ 2 rad of phase, range to γ < 1e-17); the C code uses "
           "Ooura's DE rule, accurate to ≈ 1e-3 for long correlation lengths."],
    history=["2026-11-23: one cut subtracted φ² (γ(∞) ≠ 0), two cuts used the sum of the exponentials with 1/(2π), "
             "the intersection C11²/(2π) − φ², integer abs() of asin g, gy4 not normalised (C fixed)."],
    refs=[BERK87, BERK91, TEUBNER91, ROBERTS97, GOMMES18],
    kw=["form factor", "stochastic model", "Gaussian random field", "bicontinuous"],
    extra_plots=[("kinds", "One cut, two cuts and intersection for g1 (default parameters, φ₁ = 0.3).",
                  curves([(n, lab, lambda p: [p[0], 0.3, p[2], p[3]]) for n, lab in
                          (("ff_clipped_random_waves_1", "one cut"), ("ff_clipped_random_waves_twocut_1", "two cuts"),
                           ("ff_clipped_random_waves_twocut_intersection_1", "intersection"))],
                         np.logspace(-3, np.log10(3.0), 250), r"$q$ [nm$^{-1}$]", r"$I(q)$"), (5.2, 3.2))],
    see=["ff_teubner_strey", "ff_boolean_union_model"]))

SHEETS.append(mk(
    "ff_boolean_union_model", "Boolean model of overlapping spheres; dead-leaves model",
    "Two-phase media made of randomly placed, overlapping spheres with log-normal radii (Boolean model: the union "
    "of the spheres, or the intersection of two such phases), and the dead-leaves model of sequentially "
    "deposited spheres.",
    {0: ("Scale: prefactor (Δη² per volume)", "–", "[0, ∞)"),
     1: ("φ: volume fraction of the matrix (uncovered space; intersection: φ₀ of the solid; dead leaves: unused)",
         "–", "(0, 1)"),
     2: ("μ: median radius of the spheres", "nm", "(0, ∞)"),
     3: ("σ: width of the log-normal radius distribution", "–", "[0, ∞)")},
    r"""
$I(q) = {\rm Scale}\int_0^\infty 4\pi r^2\gamma(r)\frac{\sin qr}{qr}\mathrm dr$ with

$$
K(r) = -\ln\varphi\,\frac{\langle V\,k(r/R)\rangle}{\langle V\rangle},\qquad k(x) = 1 - \tfrac34x + \tfrac{1}{16}x^3\ (x < 2),
$$

the sphere covariogram averaged over the log-normal radii (closed form with erfc). Then

* **union** (`ff_boolean_union_model`): $\gamma = (e^{K(r)} - 1)/(1/\varphi - 1)$;
* **intersection** (`ff_boolean_intersection_model`): the solid is the intersection of the sphere phases of two
  independent Boolean models with uncovered fraction $\varphi_1 = 1 - \sqrt{1-\varphi_0}$;
  $S_c = 1 - 2\varphi_1 + \varphi_1^2e^{K_1(r)}$, $\gamma = (S_c^2 - (1-\varphi_0)^2)/(\varphi_0(1-\varphi_0))$;
* **dead leaves** (`ff_dead_leaves_model`): $\kappa = K(r)/K(0)$, $\gamma = \kappa/(2-\kappa)$.
""",
    Plot(kind="ff", q=(1e-3, 3.0), vary=(1, [0.2, 0.8])),
    variants={"ff_boolean_intersection_model": "Boolean model, intersection of two sphere phases",
              "ff_dead_leaves_model": "Dead-leaves model of spheres"},
    history=["2026-11-23: the union used e^{K−1} instead of e^K − 1 (C fixed).",
             "2026-12-11: the intersection model was a stub in C (implemented)."],
    refs=[SERRA82, GOMMES18], kw=["form factor", "stochastic model", "Boolean model", "porous"],
    extra_plots=[("kinds", "Union, intersection and dead leaves with the default parameters.",
                  curves([("ff_boolean_union_model", "union", None),
                          ("ff_boolean_intersection_model", "intersection", None),
                          ("ff_dead_leaves_model", "dead leaves", None)],
                         np.logspace(-3, np.log10(3.0), 250), r"$q$ [nm$^{-1}$]", r"$I(q)$"), (5.2, 3.2))],
    see=["ff_clipped_random_waves_1", "ff_g_dab"]))
