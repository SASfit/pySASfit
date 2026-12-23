"""Sheets of the peak functions (plugins peak, peak_trapezoidal, q_distribution, kappa_generalized_distribution,
generalized_distributions). One sheet per peak shape; the area version (f = backgr + A p(x), p normalised) is the
sheet's function and the amplitude version (f = backgr + A p(x)/p(x_mode)) a variant on the same page."""

import math

import numpy as np

from ..model import P, Plot, Ref, Sheet
from .common import SASFIT

JOHNSON = Ref("Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, "
              "Vols. 1 and 2, 2nd ed. New York: Wiley.")
PEAKFIT = Ref("Systat Software (2002). PeakFit 4.12 User's Manual, Appendix: peak functions (the source of most "
              "formulas of the SASfit peak plugin).")
HVL = Ref("Haarhoff, P. C. & Van der Linde, H. J. (1966). Concentration dependence of elution curves in non-ideal "
          "gas chromatography. Anal. Chem. 38, 573–582.", doi="10.1021/ac60236a011")
GIDDINGS = Ref("Giddings, J. C. & Eyring, H. (1955). A molecular dynamic theory of chromatography. J. Phys. Chem. 59, "
               "416–421.", doi="10.1021/j150527a009")
TSALLIS = Ref("Tsallis, C. (2009). Introduction to Nonextensive Statistical Mechanics. New York: Springer. (q-exponential, "
              "q-Gaussian, q-Weibull.)")
KANIADAKIS = Ref("Kaniadakis, G. (2001). Non-linear kinetics underlying generalized statistics. Physica A 296, 405–425.",
                 doi="10.1016/S0378-4371(01)00184-4")
HOSKING = Ref("Hosking, J. R. M. & Wallis, J. R. (1997). Regional Frequency Analysis: an Approach Based on L-Moments. "
              "Cambridge University Press. (Generalized normal, generalized extreme value.)")
BARNDORFF = Ref("Barndorff-Nielsen, O. (1977). Exponentially decreasing distributions for the logarithm of particle "
                "size. Proc. R. Soc. Lond. A 353, 401–419.", doi="10.1098/rspa.1977.0041")
KUMARASWAMY = Ref("Kumaraswamy, P. (1980). A generalized probability density function for double-bounded random "
                  "processes. J. Hydrol. 46, 79–88.", doi="10.1016/0022-1694(80)90036-0")

COMMON = r"""
**Area and amplitude versions.** Every peak shape is a normalised density $p(x)$ ($\int p\,\mathrm dx = 1$). The
*area* version is

$$
f(x) = y_0 + A\,p(x),
$$

so that $A$ is the area above the background $y_0$ (`backgr`, `c0` or `y0`); the *amplitude* version is
$f(x) = y_0 + A\,p(x)/p(x_m)$ with the mode $x_m$, so that $A$ is the height of the maximum above the background.
The two versions are documented on this page; where the C plugin has only one of them, only that one exists.

**Statistics.** The statistics function `_v(u, p, dist)` of the ports returns, for the selectors of SASfit's
`sasfit_dist`, the type (1 quantile- or 3 density-defined), the quantile $Q(y)$, the quantile density, $p(x)$,
the cumulative $F(x)$, mode, mean, variance, median, Bowley skewness and Moors kurtosis of the normalised shape
(without $A$ and $y_0$; the C plugins return 0 for most of them). The values for the default parameters are listed
under *Characteristic values*.
"""

_A = P("A: area (area version) or height above the background (amplitude version)", "[f]·[x] or [f]")
_BG = P("background y₀", "[f]")
_D = P("not used", "–")


def _pp(**kw):
    """Parameter dict from index -> (text, unit, domain) shorthand."""
    out = {}
    for k, v in kw.items():
        i = int(k[1:])
        out[i] = v if isinstance(v, P) else P(*v)
    return out


# (base name of the area function, name of the amplitude function or None, title, formula, params, vary, notes,
#  history, refs, keywords)
H15A = "2026-11-24 (patch 15a_peaks): "
SHAPES = [
    ("peak_beta_area", "peak_beta_amplitude", "Beta peak",
     r"p(x) = \frac{z^{\alpha-1}(1-z)^{\beta-1}}{B(\alpha,\beta)\,(x_{\max}-x_{\min})},\quad z = \frac{x-x_{\min}}{x_{\max}-x_{\min}}\in(0,1),"
     r"\qquad x_m = x_{\min} + \frac{\alpha-1}{\alpha+\beta-2}(x_{\max}-x_{\min})",
     _pp(p0=_A, p1=("x_min: lower end of the support", "[x]"), p2=("x_max: upper end of the support", "[x]"),
         p3=("α: shape parameter", "–", "(0, ∞)"), p4=("β: shape parameter", "–", "(0, ∞)"), p5=_BG),
     (3, [1.5, 2.0, 4.0]), ["x_min and x_max are swapped if x_min > x_max.",
                            "The amplitude version needs α > 1 and β > 1 (interior maximum)."],
     [H15A + "the area version divided twice by the width."], [JOHNSON], ["bounded", "beta"]),
    ("peak_chi_squared_area", "peak_chi_squared_amplitude", "Chi-squared peak",
     r"p(x) = \frac{y^{k/2-1}e^{-y/2}}{W\,2^{k/2}\Gamma(k/2)},\quad y = \frac{x-x_m}{W} + k - 2 \ge 0,\quad x_m = \mathrm{mode} + X_0",
     _pp(p0=_A, p1=("mode: position of the maximum (with X0)", "[x]"), p2=("X₀: additional shift", "[x]"),
         p3=("W: width (scale)", "[x]", "(0, ∞)"), p4=("k: degrees of freedom (shape, > 2 for a maximum)", "–", "(0, ∞)"),
         p5=_BG),
     (4, [3.0, 5.0, 10.0]), ["The maximum lies at mode + X₀ for k ≥ 2; the lower end of the support is "
                             "mode + X₀ − (k − 2)W."], [], [JOHNSON, PEAKFIT], ["chi-squared", "skewed"]),
    ("peak_erfc_area", "peak_erfc_amplitude", "Erfc peak",
     r"p(x) = \frac{\sqrt\pi}{2W\,\Gamma(3/4)}\,\mathrm{erfc}\!\Big(\Big(\frac{x-x_c}{W}\Big)^2\Big)",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=_D, p3=("W: width", "[x]", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [0.5, 1.0, 2.0]), ["A flat-topped symmetric peak with Gaussian-like flanks; ∫ erfc(t²) dt = Γ(3/4)/√π over "
                            "t > 0."], [], [PEAKFIT], ["symmetric", "flat top"]),
    ("peak_error_area", "peak_error_amplitude", "Error-function peak (exponential power)",
     r"p(x) = \frac{\exp\!\big(-\tfrac12|x-x_c|^{2/s}/W\big)}{W^{s/2}\,2^{s/2+1}\,\Gamma(s/2+1)}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=_D, p3=("W: width parameter", "[x]^(2/s)", "(0, ∞)"),
         p4=("s: shape (1 Gaussian, 2 Laplace, → 0 box)", "–", "(0, ∞)"), p5=_BG),
     (4, [0.5, 1.0, 2.0]), ["The generalised normal (exponential power) distribution with exponent 2/s; s = 1 is a "
                            "Gaussian with variance W."], [], [PEAKFIT], ["symmetric", "generalised normal"]),
    ("peak_exponentially_modified_gaussian_area", "peak_exponentially_modified_gaussian_amplitude",
     "Exponentially modified Gaussian peak",
     r"p(x) = \frac{1}{2|\tau|}\exp\!\Big(\frac{W^2}{2\tau^2} - \frac{x-x_c}{\tau}\Big)\,"
     r"\mathrm{erfc}\!\Big(\frac{1}{\sqrt2}\Big(\frac{W}{|\tau|} - \frac{x-x_c}{W}\operatorname{sgn}\tau\Big)\Big)",
     _pp(p0=_A, p1=("x_c: centre of the Gaussian", "[x]"), p2=_D, p3=("W: standard deviation of the Gaussian", "[x]", "(0, ∞)"),
         p4=("τ: distortion (decay length of the exponential; sign: tail to the right or left)", "[x]"), p5=_BG),
     (4, [0.3, 1.0, 2.0]), ["Convolution of a Gaussian with an exponential decay (chromatography, detector response). "
                            "The maximum is not at x_c; it is found numerically for the amplitude version."],
     ["2026-11-27: the C code evaluated exp(…)·(erf(z) ± 1), which cancels on the flank (errors up to 0.4 %); "
      "now exp(argument + log erfc)."], [PEAKFIT], ["skewed", "EMG", "chromatography"]),
    ("peak_extreme_value_area", "peak_extreme_value_amplitude", "Extreme value (Gumbel) peak",
     r"p(x) = \frac1W\exp\!\big(-e^{-z} - z\big),\quad z = \frac{x-x_c}{W},\qquad x_m = x_c",
     _pp(p0=_A, p1=("x_c: mode", "[x]"), p2=_D, p3=("W: width (scale)", "[x]", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [0.5, 1.0, 2.0]), ["Skewed to the right; mean x_c + γ_E W, variance π²W²/6."], [], [JOHNSON, PEAKFIT],
     ["Gumbel", "skewed"]),
    ("peak_fatique_life_area", "peak_fatique_life_amplitude", "Fatigue-life (Birnbaum–Saunders) peak",
     r"p(x) = \frac{\sqrt z + 1/\sqrt z}{2\gamma\,\beta z}\;\varphi\!\Big(\frac{\sqrt z - 1/\sqrt z}{\gamma}\Big),\quad z = \frac{x-X_0}{\beta} > 0",
     _pp(p0=_A, p1=("X₀: lower end of the support", "[x]"), p2=_D, p3=("β: scale", "[x]", "(0, ∞)"),
         p4=("γ: shape", "–", "(0, ∞)"), p5=_BG),
     (4, [0.3, 0.6, 1.2]), ["φ the standard normal density; the mode is the closed-form root of the C code (else "
                            "found numerically)."], [H15A + "sign error in the Birnbaum–Saunders density of the area "
                                                            "version."], [JOHNSON, PEAKFIT], ["skewed", "Birnbaum-Saunders"]),
    ("peak_f_variance_area", "peak_f_variance_amplitude", "F-variance peak",
     r"p(x) = \frac{1}{W\,B(d_1/2, d_2/2)}\,\frac1z\Big(\frac{d_1z}{d_1z+d_2}\Big)^{d_1/2}\Big(\frac{d_2}{d_1z+d_2}\Big)^{d_2/2},"
     r"\quad z = \frac{x-x_c}{W} + \frac{d_2}{d_1}\,\frac{d_1-2}{d_2+2}",
     _pp(p0=_A, p1=("x_c: mode", "[x]"), p2=("W: width (scale)", "[x]", "(0, ∞)"),
         p3=("d₁: shape 1 (> 2 for a maximum)", "–", "(0, ∞)"), p4=("d₂: shape 2", "–", "(0, ∞)"), p5=_BG),
     (3, [3.0, 6.0, 20.0]), ["The F (variance-ratio) distribution shifted so that its maximum lies at x_c."], [],
     [JOHNSON, PEAKFIT], ["F distribution", "skewed"]),
    ("peak_gamma_area", "peak_gamma_amplitude", "Gamma peak",
     r"p(x) = \frac{z^{k-1}e^{-z}}{W\,\Gamma(k)},\quad z = \frac{x-x_c}{W} + k - 1 \ge 0,\qquad x_m = x_c",
     _pp(p0=_A, p1=("x_c: mode", "[x]"), p2=("W: width (scale)", "[x]", "(0, ∞)"),
         p3=("k: shape (> 1 for a maximum)", "–", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [1.5, 3.0, 8.0]), ["Skewed to the right; tends to a Gaussian for large k."], [], [JOHNSON, PEAKFIT],
     ["gamma", "skewed"]),
    ("peak_gaussian_area", "peak_gaussian_amplitude", "Gaussian peak",
     r"p(x) = \frac{1}{\sqrt{2\pi}\,W}\exp\!\Big(-\frac{(x-x_c)^2}{2W^2}\Big)",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("W: standard deviation (FWHM = 2.3548 W)", "[x]", "(0, ∞)"),
         p3=_D, p4=_D, p5=_BG),
     (2, [0.5, 1.0, 2.0]), [], [], [JOHNSON], ["normal", "symmetric"]),
    ("peak_gaussian_lorentzian_cross_product_area", "peak_gaussian_lorentzian_cross_product_amplitude",
     "Gaussian–Lorentzian cross-product peak",
     r"p(x) = \frac{1}{N}\,\frac{1}{(1+sz^2)\,\exp\!\big((1-s)z^2/2\big)},\quad z = \frac{x-x_c}{W},"
     r"\quad N = \frac{\pi W}{\sqrt s}\,\mathrm{erfcx}\sqrt{\frac{1-s}{2s}}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("W: width", "[x]", "(0, ∞)"),
         p3=("s: shape, 0 Gaussian … 1 Lorentzian", "–", "[0, 1]"), p4=_D, p5=_BG),
     (3, [0.0, 0.5, 1.0]), ["s = 0: Gaussian with standard deviation W (N = √(2π) W); s = 1: Lorentzian with HWHM W."],
     [H15A + "the background was missing."], [PEAKFIT], ["pseudo-Voigt", "symmetric"]),
    ("peak_gaussian_lorentzian_sum_area", "peak_gaussian_lorentzian_sum_amplitude",
     "Gaussian–Lorentzian sum (pseudo-Voigt) peak",
     r"p(x) = s\,\frac{2\sqrt{\ln2}}{\sqrt\pi\,W}e^{-4\ln2\,z^2} + (1-s)\,\frac{2}{\pi W}\,\frac{1}{1+4z^2},\quad z = \frac{x-x_c}{W}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("W: full width at half maximum of both parts", "[x]", "(0, ∞)"),
         p3=("s: Gaussian fraction (1 Gaussian, 0 Lorentzian)", "–", "[0, 1]"), p4=_D, p5=_BG),
     (3, [0.0, 0.5, 1.0]), ["Both parts have the same FWHM W, so the sum has FWHM W as well."], [], [PEAKFIT],
     ["pseudo-Voigt", "symmetric"]),
    ("peak_generalized_gaussian1_area", "peak_generalized_gaussian1_amplitude", "Generalized Gaussian 1 (exponential power) peak",
     r"p(x) = \frac{b}{2a\,\Gamma(1/b)}\exp\!\Big(-\Big(\frac{|x-L|}{a}\Big)^b\Big)",
     _pp(p0=_A, p1=("L: location", "[x]"), p2=("a: scale", "[x]", "(0, ∞)"),
         p3=("b: shape (2 Gaussian, 1 Laplace, ∞ box)", "–", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [1.0, 2.0, 8.0]), [], [], [JOHNSON], ["generalised normal", "symmetric"]),
    ("peak_generalized_gaussian2_area", "peak_generalized_gaussian2_amplitude", "Generalized Gaussian 2 (skewed) peak",
     r"p(x) = \frac{\varphi(y)}{a - k(x-\xi)},\quad y = -\frac1k\ln\!\Big(1 - \frac{k(x-\xi)}{a}\Big)\ (k \ne 0),\quad y = \frac{x-\xi}{a}\ (k = 0)",
     _pp(p0=_A, p1=("ξ: location (median)", "[x]"), p2=("a: scale", "[x]", "(0, ∞)"),
         p3=("k: shape (skewness; 0 Gaussian)", "–"), p4=_D, p5=_BG),
     (3, [-0.5, 0.0, 0.5]), ["Hosking's generalized normal: y ~ N(0, 1); bounded above for k > 0 (x < ξ + a/k), below "
                             "for k < 0; mode ξ + a(1 − e^(−k²))/k."], [], [HOSKING], ["skewed", "generalised normal"]),
    ("peak_generalized_maxwell_area", "peak_generalized_maxwell_amplitude", "Generalized Maxwell peak",
     r"p(x) = \frac{|n|\,y^m e^{-\frac12(y/W)^n}}{2^{(1+m)/n}W^{1+m}\Gamma\big((1+m)/n\big)},\quad y = x - x_0 > 0,"
     r"\qquad x_m = x_0 + (2m/n)^{1/n}W",
     _pp(p0=_A, p1=("x₀: offset (lower end of the support)", "[x]"), p2=("W: width", "[x]", "(0, ∞)"),
         p3=("m: power of the rising flank", "–"), p4=("n: power of the exponential", "–"), p5=_BG),
     (3, [1.0, 2.0, 4.0]), ["m = 2, n = 2 is the Maxwell distribution; a generalized gamma distribution."], [],
     [JOHNSON], ["Maxwell", "generalised gamma"]),
    ("peak_gex_area", "peak_gex_amplitude", "GEX (generalized exponential) peak",
     r"p(x) = \frac{|\beta|}{\gamma\,\Gamma\big(\frac{\lambda+2}{\beta}\big)}\Big(\frac{x-X_0}{\gamma}\Big)^{\lambda+1}"
     r"e^{-((x-X_0)/\gamma)^\beta},\quad \gamma = (x_m-X_0)\Big(\frac{\lambda+1}{\beta}\Big)^{-1/\beta}",
     _pp(p0=_A, p1=("x_m: mode", "[x]"), p2=("X₀: lower end of the support", "[x]"),
         p3=("β: exponent", "–"), p4=("λ: power of the rising flank", "–"), p5=_BG),
     (3, [1.0, 2.0, 3.0]), ["The chromatographic GEX function = generalized gamma distribution, parametrised by its "
                            "mode."], [], [PEAKFIT], ["generalised gamma", "chromatography"]),
    ("peak_giddings_area", "peak_giddings_amplitude", "Giddings peak",
     r"p(x) = \frac{1}{1-e^{-x_c/W}}\;\frac1W\sqrt{\frac{x_c}{x}}\,I_1\!\Big(\frac{2\sqrt{x_cx}}{W}\Big)\,e^{-(x+x_c)/W},\quad x > 0",
     _pp(p0=_A, p1=("x_c: centre", "[x]", "(0, ∞)"), p2=("W: width", "[x]", "(0, ∞)"), p3=_D, p4=_D, p5=_BG),
     (2, [0.3, 0.7, 1.5]), ["Chromatographic peak of the Giddings–Eyring theory; I₁ the modified Bessel function. The "
                            "part x > 0 of the original density has the weight 1 − e^(−x_c/W), by which it is "
                            "normalised."], [H15A + "the background was read from p[3], the height normalised at x = 0."],
     [GIDDINGS, PEAKFIT], ["chromatography", "skewed"]),
    ("peak_haarhoff_vander_linde_area", None, "Haarhoff–Van der Linde peak",
     r"p(x) = \frac{e^{-z^2}}{k\sqrt{2\pi}\,W\,\big[1/(e^k-1) + \tfrac12\mathrm{erfc}(-z)\big]},\quad z = \frac{x-x_c}{\sqrt2W},\quad k = \frac{x_cD}{W^2}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("W: width", "[x]", "(0, ∞)"),
         p3=("D: distortion (sign gives the side of the tail)", "[x]"), p4=_D, p5=_BG),
     (3, [-0.3, 0.0, 0.3]), ["Non-ideal chromatography peak; D = 0 is a Gaussian. Closed cumulative function "
                             "F = ln(1 + (e^k − 1)Φ)/k. Only the area version exists."], [], [HVL, PEAKFIT],
     ["chromatography", "skewed"]),
    ("peak_half_gaussian_modified_gaussian_area", None, "Half-Gaussian modified Gaussian (skew normal) peak",
     r"p(x) = \frac{1}{\sqrt{2\pi}\,\omega}e^{-(x-x_c)^2/2\omega^2}\Big[1 + \mathrm{erf}\Big(\frac{D(x-x_c)}{\sqrt2W\omega}\Big)\Big],\quad \omega = \sqrt{W^2+D^2}",
     _pp(p0=_A, p1=("x_c: location", "[x]"), p2=("W: width of the Gaussian", "[x]", "(0, ∞)"),
         p3=("D: width of the half-Gaussian (distortion)", "[x]"), p4=_D, p5=_BG),
     (3, [-1.0, 0.0, 1.0]), ["Convolution of a Gaussian with a half-Gaussian = skew-normal distribution with shape D/W. "
                             "Only the area version exists."], [], [PEAKFIT], ["skew normal", "skewed"]),
    ("peak_inverted_gamma_area", "peak_inverted_gamma_amplitude", "Inverted gamma peak",
     r"p(x) = \frac{s+1}{u\,\Gamma(s)}\Big(\frac{W(s+1)}{u}\Big)^s e^{-W(s+1)/u},\quad u = (s+1)(x-x_c) + W > 0,\qquad x_m = x_c",
     _pp(p0=_A, p1=("x_c: mode", "[x]"), p2=("W: width (scale)", "[x]", "(0, ∞)"), p3=("s: shape", "–", "(0, ∞)"),
         p4=_D, p5=_BG),
     (3, [1.0, 3.0, 8.0]), ["Heavy right tail (mean exists for s > 1, variance for s > 2)."], [], [JOHNSON, PEAKFIT],
     ["inverse gamma", "skewed"]),
    ("peak_kumaraswamy_area", "peak_kumaraswamy_amplitude", "Kumaraswamy peak",
     r"p(x) = \frac{ab}{D}\,z^{a-1}(1-z^a)^{b-1},\quad z = \frac{x-x_{\min}}{D},\ D = x_{\max}-x_{\min},"
     r"\qquad x_m = x_{\min} + D\Big(\frac{a-1}{ab-1}\Big)^{1/a}",
     _pp(p0=_A, p1=("x_min: lower end", "[x]"), p2=("x_max: upper end", "[x]"), p3=("a: shape", "–", "(0, ∞)"),
         p4=("b: shape", "–", "(0, ∞)"), p5=_BG),
     (3, [1.5, 2.0, 4.0]), ["Like the beta distribution but with closed cumulative F = 1 − (1 − z^a)^b and quantile."],
     [H15A + "the area version divided twice by the width."], [KUMARASWAMY], ["bounded", "Kumaraswamy"]),
    ("peak_laplace_area", "peak_laplace_amplitude", "Laplace peak",
     r"p(x) = \frac{1}{2W}e^{-|x-x_c|/W}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("W: width (scale)", "[x]", "(0, ∞)"), p3=_D, p4=_D, p5=_BG),
     (2, [0.5, 1.0, 2.0]), [], [], [JOHNSON], ["double exponential", "symmetric"]),
    ("peak_logistic_area", "peak_logistic_amplitude", "Logistic peak",
     r"p(x) = \frac{e^{-|z|}}{W\,(1+e^{-|z|})^2},\quad z = \frac{x-x_c}{W}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("W: width (scale)", "[x]", "(0, ∞)"), p3=_D, p4=_D, p5=_BG),
     (2, [0.5, 1.0, 2.0]), ["Variance π²W²/3."], [], [JOHNSON], ["logistic", "symmetric"]),
    ("peak_logit_area", "peak_logit_amplitude", "Logit-normal peak",
     r"p(x) = \frac{1}{\sigma\sqrt{2\pi}\,D}\,\frac{1}{z(1-z)}\exp\!\Big(-\frac{(\mathrm{logit}\,z-\mu)^2}{2\sigma^2}\Big),"
     r"\quad z = \frac{x-x_{\min}}{D}",
     _pp(p0=_A, p1=("x_min: lower end", "[x]"), p2=("x_max: upper end", "[x]"), p3=("μ: location of logit z", "–"),
         p4=("σ: width of logit z", "–", "(0, ∞)"), p5=_BG),
     (4, [0.4, 0.8, 1.6]), ["logit z = ln(z/(1 − z)) is normally distributed; bimodal for σ² > 2. The mode of the "
                            "amplitude version is the root of logit z − μ − σ²(2z − 1) (σ² ≤ 2)."],
     [H15A + "the amplitude version failed for μ = 0."], [JOHNSON], ["bounded", "logit-normal"]),
    ("peak_loglogistic_area", "peak_loglogistic_amplitude", "Log-logistic (Fisk) peak",
     r"p(x) = \frac{e^{-|z|}}{\sigma\,(x-x_0)\,(1+e^{-|z|})^2},\quad z = \frac{\ln((x-x_0)/\mu)}{\sigma},"
     r"\qquad x_m = x_0 + \mu\Big(\frac{1-\sigma}{1+\sigma}\Big)^\sigma",
     _pp(p0=_A, p1=("x₀: lower end of the support", "[x]"), p2=("μ: scale (median above x₀)", "[x]", "(0, ∞)"),
         p3=("σ: shape (< 1 for a maximum)", "–", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [0.2, 0.4, 0.7]), [], [H15A + "the mode of the amplitude version ignored the location x₀."], [JOHNSON],
     ["Fisk", "skewed"]),
    ("peak_lognormal4parameter_area", "peak_lognormal4parameter_amplitude", "Log-normal 4-parameter peak",
     r"p(x) \propto \exp\!\Big(-\frac{\ln2}{\ln^2 s}\,\ln^2\!\Big(\frac{(x-x_c)(s^2-1)}{sW} + 1\Big)\Big),"
     r"\quad \text{normalised by } \frac{\sqrt{\ln2}\,(s^2-1)}{W s\ln s\sqrt\pi\;e^{\ln^2s/(4\ln2)}}",
     _pp(p0=_A, p1=("x_c: mode", "[x]"), p2=("W: full width at half maximum", "[x]", "(0, ∞)"),
         p3=("s: asymmetry (ratio of the half widths; 1 Gaussian)", "–", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [0.6, 1.0, 1.6]), ["The chromatographic log-normal of PeakFit, parametrised by mode, FWHM and the ratio of the "
                            "right to the left half width; s = 1 is a Gaussian with FWHM W."], [], [PEAKFIT],
     ["log-normal", "skewed"]),
    ("peak_lognormal_area", "peak_lognormal_amplitude", "Log-normal peak",
     r"p(x) = \frac{1}{\sqrt{2\pi}\,\sigma\,(x-x_0)}\exp\!\Big(-\frac{\ln^2((x-x_0)/\mu)}{2\sigma^2}\Big),\qquad x_m = x_0 + \mu e^{-\sigma^2}",
     _pp(p0=_A, p1=("μ: median above x₀", "[x]", "(0, ∞)"), p2=("σ: width of ln x", "–", "(0, ∞)"),
         p3=("x₀: lower end of the support", "[x]"), p4=_D, p5=_BG),
     (2, [0.2, 0.5, 1.0]), [], [], [JOHNSON], ["log-normal", "skewed"]),
    ("peak_lorentzian_area", "peak_lorentzian_amplitude", "Lorentzian (Cauchy) peak",
     r"p(x) = \frac{1}{\pi W}\,\frac{1}{1+((x-x_c)/W)^2}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("W: half width at half maximum", "[x]", "(0, ∞)"), p3=_D, p4=_D, p5=_BG),
     (2, [0.5, 1.0, 2.0]), ["Mean and variance do not exist."], [], [JOHNSON], ["Cauchy", "symmetric"]),
    ("peak_maxwell_area", "peak_maxwell_amplitude", "Maxwell peak",
     r"p(x) = \sqrt{\frac2\pi}\,\frac{(x-x_0)^2}{W^3}e^{-(x-x_0)^2/2W^2},\quad x > x_0,\qquad x_m = x_0 + \sqrt2W",
     _pp(p0=_A, p1=("x₀: lower end of the support", "[x]"), p2=("W: width (scale)", "[x]", "(0, ∞)"), p3=_D, p4=_D,
         p5=_BG),
     (2, [0.5, 1.0, 2.0]), [], [], [JOHNSON], ["Maxwell-Boltzmann", "skewed"]),
    ("peak_pearsonIV_area", "peak_pearsonIV_amplitude", "Pearson IV peak",
     r"p(x) = k\,(1+z^2)^{-m}e^{-\nu\arctan z},\quad z = \frac{x-x_c}{W} - \frac{\nu}{2m},"
     r"\quad k = \frac{|\Gamma(m+i\nu/2)/\Gamma(m)|^2}{W\,B(m-\frac12,\frac12)}",
     _pp(p0=_A, p1=("x_c: mode", "[x]"), p2=("W: width (scale)", "[x]", "(0, ∞)"),
         p3=("m: shape 1 (tail exponent, > 1/2)", "–", "(1/2, ∞)"), p4=("ν: shape 2 (skewness)", "–"), p5=_BG),
     (4, [-1.0, 0.0, 1.0]), ["ν = 0 is the Pearson VII / Student-t shape; moments of order < 2m − 1 exist."], [],
     [JOHNSON], ["Pearson", "skewed"]),
    ("peak_pearsonVII_area", "peak_pearsonVII_amplitude", "Pearson VII peak",
     r"p(x) = \frac{2\,\Gamma(m)\sqrt{2^{1/m}-1}}{\sqrt\pi\,\Gamma(m-\frac12)\,W}\Big(1 + 4z^2(2^{1/m}-1)\Big)^{-m},\quad z = \frac{x-x_c}{W}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("W: full width at half maximum", "[x]", "(0, ∞)"),
         p3=("m: shape (1 Lorentzian, ∞ Gaussian)", "–", "(1/2, ∞)"), p4=_D, p5=_BG),
     (3, [1.0, 2.0, 10.0]), ["A Student t distribution with 2m − 1 degrees of freedom, parametrised by its FWHM."],
     [H15A + "the area version was off by a factor 2."], [JOHNSON], ["Student t", "symmetric"]),
    ("peak_powerlognormal_area", None, "Power log-normal peak",
     r"p(x) = \frac{p}{z\,\sigma s}\,\varphi\!\Big(\frac{\ln z}{s}\Big)\,\Phi\!\Big(-\frac{\ln z}{s}\Big)^{p-1},\quad z = \frac{x-X_0}{\sigma} > 0",
     _pp(p0=_A, p1=("X₀: lower end of the support", "[x]"), p2=("σ: scale", "[x]", "(0, ∞)"),
         p3=("s: shape of the log-normal", "–", "(0, ∞)"), p4=("p: power", "–", "(0, ∞)"), p5=_BG),
     (4, [0.5, 1.0, 3.0]), ["p = 1 is the log-normal. Only the area version exists."], [], [JOHNSON],
     ["log-normal", "skewed"]),
    ("peak_powernormal_area", None, "Power normal peak",
     r"p(x) = \frac{p}{\sigma}\,\varphi(z)\,\Phi(-z)^{p-1},\quad z = \frac{x-X_0}{\sigma}",
     _pp(p0=_A, p1=("X₀: location", "[x]"), p2=("σ: scale", "[x]", "(0, ∞)"), p3=_D, p4=("p: power", "–", "(0, ∞)"),
         p5=_BG),
     (4, [0.5, 1.0, 3.0]), ["p = 1 is a Gaussian; Φ the normal cumulative. Only the area version exists."], [],
     [JOHNSON], ["skewed", "normal"]),
    ("peak_pulse_area", "peak_pulse_amplitude", "Pulse peak",
     r"p(x) = \frac2W\,e^{-z}(1-e^{-z}),\quad z = \frac{x-x_c}{W} \ge 0,\qquad x_m = x_c + W\ln2",
     _pp(p0=_A, p1=("x_c: start of the pulse", "[x]"), p2=("W: width", "[x]", "(0, ∞)"), p3=_D, p4=_D, p5=_BG),
     (2, [0.5, 1.0, 2.0]), ["Rise and decay with the same time constant; cumulative (1 − e^(−z))²."], [], [PEAKFIT],
     ["pulse", "skewed"]),
    ("peak_pulse_with_power_term_area", "peak_pulse_with_power_term_amplitude", "Pulse peak with power term",
     r"p(x) = \frac{s+1}{W}\,e^{-z}(1-e^{-z})^s,\quad z = \frac{x-x_c}{W} \ge 0,\qquad x_m = x_c + W\ln(s+1)",
     _pp(p0=_A, p1=("x_c: start of the pulse", "[x]"), p2=("W: width", "[x]", "(0, ∞)"),
         p3=("s: power of the rising term", "–", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [0.5, 1.0, 4.0]), ["Cumulative (1 − e^(−z))^(s+1); s = 1 is the pulse peak."],
     [H15A + "the background was read from p[4]."], [PEAKFIT], ["pulse", "skewed"]),
    ("peak_pulse_with_2nd_width_area", "peak_pulse_with_2nd_width_amplitude", "Pulse peak with second width",
     r"p(x) = \frac{w_1+w_2}{w_2^2}\,e^{-y/w_2}\big(1-e^{-y/w_1}\big),\quad y = x - x_c \ge 0,"
     r"\qquad x_m = x_c + w_1\ln\frac{w_1+w_2}{w_1}",
     _pp(p0=_A, p1=("x_c: start of the pulse", "[x]"), p2=("w₁: rise width", "[x]", "(0, ∞)"),
         p3=("w₂: decay width", "[x]", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [0.5, 1.0, 3.0]), [], [H15A + "the background was read from p[4]."], [PEAKFIT], ["pulse", "skewed"]),
    ("peak_student_t_area", "peak_student_t_amplitude", "Student t peak",
     r"p(x) = \frac{\Gamma\big(\frac{\nu+1}2\big)}{W\sqrt{\pi\nu}\,\Gamma\big(\frac\nu2\big)}\Big(1 + \frac{(x-x_c)^2}{\nu W^2}\Big)^{-(\nu+1)/2}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("W: scale", "[x]", "(0, ∞)"),
         p3=("ν: degrees of freedom (1 Lorentzian, ∞ Gaussian)", "–", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [1.0, 3.0, 30.0]), [], [H15A + "the background was read from p[4]."], [JOHNSON], ["Student t", "symmetric"]),
    ("peak_voigt_area", "peak_voigt_amplitude", "Voigt peak",
     r"p(x) = \frac{\mathrm{Re}\,w(z)}{s\sqrt{2\pi}},\quad z = \frac{x-\mu+i\gamma}{s\sqrt2},"
     r"\quad s = \frac{\sigma}{2\sqrt{2\ln2}}\ \text{(area version)},\quad s = \sigma\ \text{(amplitude version)}",
     _pp(p0=_A, p1=("μ: centre", "[x]"),
         p2=("σ: Gaussian width (area version: FWHM; amplitude version: standard deviation)", "[x]", "(0, ∞)"),
         p3=("γ: half width at half maximum of the Lorentzian part", "[x]", "[0, ∞)"), p4=_D, p5=_BG),
     (3, [0.0, 0.3, 1.0]), ["Convolution of a Gaussian and a Lorentzian; w the Faddeeva function.",
                            "σ has a different meaning in the two versions of the C code (FWHM in the area, standard "
                            "deviation in the amplitude version); kept as in SASfit, listed as an open question."],
     [H15A + "the area version was off by a factor π."], [JOHNSON], ["Voigt", "symmetric"]),
    ("peak_weibull_area", "peak_weibull_amplitude", "Weibull peak",
     r"p(x) = \frac sW\,z^{s-1}e^{-z^s},\quad z = \frac{x-x_c}{W} + \Big(\frac{s-1}{s}\Big)^{1/s} \ge 0,\qquad x_m = x_c",
     _pp(p0=_A, p1=("x_c: mode", "[x]"), p2=("W: width (scale)", "[x]", "(0, ∞)"),
         p3=("s: shape (> 1 for a maximum)", "–", "(0, ∞)"), p4=_D, p5=_BG),
     (3, [1.5, 2.5, 5.0]), [], [], [JOHNSON], ["Weibull", "skewed"]),
    # ---------------------------------------------------------------- peak_trapezoidal
    ("ff_trapez__area", "ff_trapez__ampl_", "Trapezoidal peak",
     r"p(x) = u\cdot\begin{cases}(x-\alpha)/(\beta-\alpha) & \alpha \le x < \beta\\ 1 & \beta \le x < \gamma\\"
     r" (\delta-x)/(\delta-\gamma) & \gamma \le x < \delta\end{cases},\quad u = \frac{2}{\delta+\gamma-\beta-\alpha}",
     _pp(p0=_A, p1=("α: start of the rising edge", "[x]"), p2=("β: start of the plateau", "[x]"),
         p3=("γ: end of the plateau", "[x]"), p4=("δ: end of the falling edge", "[x]"), p5=P("c₀: background", "[f]")),
     (2, [0.15, 0.3, 0.5]), ["α < β < γ < δ."], [], [], ["trapezoid", "bounded"]),
    ("ff_symm__trapez__area", "ff_symm__trapez__ampl_", "Symmetric trapezoidal peak",
     r"\text{trapezoid with } \beta,\gamma = x_c \mp \tfrac{w_p}2,\ \alpha,\delta = x_c \mp \tfrac{w_p+w_e}{2}",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("w_p: width of the plateau", "[x]", "[0, ∞)"),
         p3=("w_e: total width of the two edges", "[x]", "[0, ∞)"), p4=_D, p5=P("c₀: background", "[f]")),
     (3, [0.5, 1.5, 3.0]), ["Mean = median = mode = x_c; FWHM = w_p + w_e/2."], [], [], ["trapezoid", "symmetric"]),
    ("ff_general__trapez__area", "ff_general__trapez__ampl_", "General trapezoidal peak",
     r"p(x) = u\cdot\begin{cases}\varphi\,|(x-\alpha)/(\beta-\alpha)|^{n_1-1} & \alpha < x < \beta\\"
     r" (\varphi-1)\frac{\gamma-x}{\gamma-\beta}+1 & \beta \le x < \gamma\\ |(\delta-x)/(\delta-\gamma)|^{n_3-1} & \gamma \le x < \delta\end{cases},"
     r"\quad u = \frac{2n_1n_3}{2\varphi(\beta-\alpha)n_3 + (\varphi+1)(\gamma-\beta)n_1n_3 + 2(\delta-\gamma)n_1}",
     _pp(p0=_A, p1=("α: start of the rising edge", "[x]"), p2=("β: end of the rising edge", "[x]"),
         p3=("γ: start of the falling edge", "[x]"), p4=("δ: end of the falling edge", "[x]"),
         p5=("φ: height at β relative to the height at γ (sloped top)", "–", "(0, ∞)"),
         p6=("n₁: power of the rising edge (2: linear)", "–", "(0, ∞)"),
         p7=("n₃: power of the falling edge (2: linear)", "–", "(0, ∞)"), p8=P("c₀: background", "[f]")),
     (6, [1.0, 2.0, 4.0]), ["φ = 1, n₁ = n₃ = 2 is the trapezoid; n < 1 gives an integrable divergence at the end; the "
                            "amplitude version is normalised by max(u·φ, u)."], [], [], ["trapezoid", "bounded"]),
    ("ff_symm__general__trapez__area", "ff_symm__general__trapez__ampl_", "Symmetric general trapezoidal peak",
     r"\text{general trapezoid with } \varphi = 1,\ n_1 = n_3,\ \beta,\gamma = x_c \mp \tfrac{w_p}2,\ \alpha,\delta = x_c \mp \tfrac{w_p+w_e}2",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("w_p: width of the plateau", "[x]", "[0, ∞)"),
         p3=("w_e: total width of the two edges", "[x]", "[0, ∞)"), p4=_D, p5=_D,
         p6=("n₁: power of both edges (2: linear)", "–", "(0, ∞)"), p7=_D, p8=P("c₀: background", "[f]")),
     (6, [1.0, 2.0, 4.0]), [], [], [], ["trapezoid", "symmetric"]),
    ("ff_smoothed_symm_trapez_area", "ff_smoothed_symm_trapez_ampl", "Smoothed symmetric trapezoidal peak",
     r"p = \mathrm{box}(w_1) \ast \mathrm{box}(w_2) \ast N(0,\sigma^2):\quad "
     r"p(x) = \frac{\Psi(u+a+b)-\Psi(u+a-b)-\Psi(u-a+b)+\Psi(u-a-b)}{w_1w_2},\ u = x-x_c,\ a = \tfrac{w_1}2,\ b = \tfrac{w_2}2",
     _pp(p0=_A, p1=("x_c: centre", "[x]"), p2=("w₁: width of the first box", "[x]", "(0, ∞)"),
         p3=("w₂: width of the second box", "[x]", "(0, ∞)"), p4=("σ: Gaussian smoothing", "[x]", "[0, ∞)"),
         p5=P("c₀: background", "[f]")),
     (4, [0.02, 0.1, 0.2]), ["Ψ(t) = tΦ(t/σ) + σφ(t/σ), the second antiderivative of the Gaussian. The convolution of "
                             "two boxes is a trapezoid with plateau |w₁ − w₂| and edges min(w₁, w₂); variance "
                             "(w₁² + w₂²)/12 + σ²."], [], [], ["trapezoid", "smooth", "symmetric"]),
    # ---------------------------------------------------------------- q_distribution
    ("ff_q_exponential__area_", "ff_q_exponential__ampl_", "q-exponential peak",
     r"p(x) = (2-q)\lambda\,e_q\!\big(-\lambda(x-x_s)\big),\quad x \ge x_s,\qquad e_q(t) = [1+(1-q)t]_+^{1/(1-q)}",
     _pp(p0=_A, p1=("q: entropic index (1 exponential, < 2)", "–", "(-∞, 2)"), p2=("λ: rate", "[x]⁻¹", "(0, ∞)"),
         p3=_D, p4=("x_s: shift (start of the support)", "[x]"), p5=_BG),
     (1, [0.5, 1.0, 1.5]), ["Tsallis q-exponential distribution; bounded above for q < 1, power-law tail for q > 1."],
     [], [TSALLIS], ["Tsallis", "q-exponential"]),
    ("ff_q_gaussian__area_", "ff_q_gaussian__ampl_", "q-Gaussian peak",
     r"p(x) = \frac{\sqrt\beta}{C_q}\,e_q\!\big(-\beta(x-x_s)^2\big)",
     _pp(p0=_A, p1=("q: entropic index (1 Gaussian, < 3)", "–", "(-∞, 3)"), p2=("β: inverse width²", "[x]⁻²", "(0, ∞)"),
         p3=_D, p4=("x_s: centre", "[x]"), p5=_BG),
     (1, [0.5, 1.0, 2.0]), ["C_q the normalisation (√π for q = 1); compact support for q < 1 (symmetric beta), a "
                            "Student t for 1 < q < 3."], [], [TSALLIS], ["Tsallis", "q-Gaussian", "symmetric"]),
    ("ff_q_weibull__area_", "ff_q_weibull__ampl_", "q-Weibull peak",
     r"p(x) = (2-q)\frac\kappa\lambda\Big(\frac{x-x_s}{\lambda}\Big)^{\kappa-1}e_q\!\Big(-\Big(\frac{x-x_s}{\lambda}\Big)^\kappa\Big),\quad x > x_s",
     _pp(p0=_A, p1=("q: entropic index (1 Weibull)", "–", "(-∞, 2)"), p2=("λ: scale", "[x]", "(0, ∞)"),
         p3=("κ: shape", "–", "(0, ∞)"), p4=("x_s: shift", "[x]"), p5=_BG),
     (1, [0.5, 1.0, 1.5]), [], [], [TSALLIS], ["Tsallis", "Weibull"]),
    # ---------------------------------------------------------------- kappa_generalized_distribution
    ("ff_kappa_generalized_gamma_distribution__area_", "ff_kappa_generalized_gamma_distribution__ampl_",
     "κ-generalized gamma peak",
     r"p(x) = \frac{N_\kappa}{\sigma}\,z^{\alpha\nu-1}\exp_\kappa(-\beta z^\alpha),\quad z = \frac{x-\xi}{\sigma} > 0,"
     r"\qquad \exp_\kappa(t) = \big(\sqrt{1+\kappa^2t^2}+\kappa t\big)^{1/\kappa}",
     _pp(p0=_A, p1=("σ: scale", "[x]", "(0, ∞)"), p2=("ξ: lower end of the support", "[x]"),
         p3=("κ: deformation (0: generalized gamma)", "–", "[0, 1)"), p4=("α: exponent", "–", "(0, ∞)"),
         p5=("β: rate", "–", "(0, ∞)"), p6=("ν: shape", "–", "(0, ∞)")),
     (3, [0.0, 0.3, 0.6]), ["Kaniadakis' κ-deformed generalized gamma; power-law tail z^(−α/κ) for κ > 0. N_κ "
                            "contains Γ(1/2κ ± ν/2); this function has no background parameter."], [], [KANIADAKIS],
     ["Kaniadakis", "kappa", "generalised gamma"]),
    ("ff_kappa_logistic_distribution__area_", "ff_kappa_logistic_distribution__ampl_", "κ-logistic peak",
     r"F(x) = \frac{1-\exp_\kappa(-\beta z^\alpha)}{1+(\lambda-1)\exp_\kappa(-\beta z^\alpha)},\quad z = \frac{x-\xi}{\sigma} > 0,\qquad p = F'",
     _pp(p0=_A, p1=("σ: scale", "[x]", "(0, ∞)"), p2=("ξ: lower end of the support", "[x]"),
         p3=("κ: deformation", "–", "[0, 1)"), p4=("α: exponent", "–", "(0, ∞)"), p5=("β: rate", "–", "(0, ∞)"),
         p6=("λ: logistic parameter (1: κ-Weibull)", "–", "(0, ∞)")),
     (6, [0.5, 1.0, 3.0]), ["Closed cumulative and quantile. No background parameter. The maximum of the amplitude "
                            "version is found by a scan of ln z and a golden-section search."],
     ["2026-11-24 (patch 15a): the amplitude version was normalised by the density at the mode of the κ-generalized "
      "gamma distribution (a wrong point)."],
     [KANIADAKIS], ["Kaniadakis", "kappa", "logistic"]),
    # ---------------------------------------------------------------- generalized_distributions
    ("ff_exponentiated_generalized_pareto__area_", "ff_exponentiated_generalized_pareto__ampl_",
     "Exponentiated generalized Pareto peak",
     r"p(x) = \frac{e^x}{\sigma}\Big(1 + \frac\xi\sigma e^x\Big)^{-1/\xi-1}\quad(\text{the distribution of } \ln X,\ X\ \text{generalized Pareto})",
     _pp(p0=_A, p1=("σ: scale", "–", "(0, ∞)"), p2=("ξ: shape", "–"), p3=_D, p4=_D, p5=P("y₀: background", "[f]")),
     (2, [-0.3, 0.0, 0.5]), [("Mode ln σ (ξ > −1); ξ = 0: p = e^(x − e^(x/σ))/σ. The amplitude version refuses "
                              "ξ < −1 (no finite maximum).")],
     [("2026-12-23 (C): the amplitude version was a stub that returned 0; now the area version normalised to the "
      "height A at the mode, as the port (agreement 10⁻¹⁴).")], [JOHNSON],
     ["Pareto", "skewed"]),
    ("ff_generalized_extreme_value__area_", "ff_generalized_extreme_value__ampl_", "Generalized extreme value peak",
     r"p(x) = \frac1\sigma\,t^{\xi+1}e^{-t},\quad t = \Big(1 + \xi\frac{x-\mu}{\sigma}\Big)^{-1/\xi}\ (\xi \ne 0),\quad t = e^{-(x-\mu)/\sigma}\ (\xi = 0)",
     _pp(p0=_A, p1=("σ: scale", "[x]", "(0, ∞)"), p2=("ξ: shape (0 Gumbel, > 0 Fréchet, < 0 Weibull type)", "–"),
         p3=("μ: location", "[x]"), p4=_D, p5=P("y₀: background", "[f]")),
     (2, [-0.3, 0.0, 0.3]), [("Mode μ + σ((1 + ξ)^(−ξ) − 1)/ξ. The amplitude version refuses ξ < −1 (no finite "
                              "maximum).")],
     [("2026-12-23 (C): the amplitude version was a stub that returned 0; now the area version normalised to the "
      "height A at the mode, as the port (agreement 10⁻¹⁴).")], [HOSKING, JOHNSON], ["extreme value", "skewed"]),
    ("ff_generalized_hyperbolic__area_", "ff_generalized_hyperbolic__ampl_", "Generalized hyperbolic peak",
     r"p(x) \propto e^{\beta(x-\mu)}\,\frac{K_{\lambda-1/2}\big(\alpha\sqrt{\delta^2+(x-\mu)^2}\big)}{\big(\sqrt{\delta^2+(x-\mu)^2}/\alpha\big)^{1/2-\lambda}}",
     _pp(p0=_A, p1=("λ: index", "–"), p2=("α: tail steepness", "[x]⁻¹", "(|β|, ∞)"), p3=("β: asymmetry", "[x]⁻¹"),
         p4=("δ: scale", "[x]", "(0, ∞)"), p5=("μ: location", "[x]"), p6=P("y₀: background", "[f]")),
     (3, [-0.8, 0.0, 0.8]), ["Barndorff-Nielsen's family; λ = 1 hyperbolic, λ = −1/2 normal inverse Gaussian. "
                             "K the modified Bessel function of the second kind."],
     [("2026-12-23 (C): the amplitude version was a stub that returned 0; now the area version normalised to the "
      "height A at the maximum (scan and golden section), as the port (agreement 10⁻¹⁴).")], [BARNDORFF],
     ["hyperbolic", "heavy tail"]),
    ("ff_generalized_inverse_gaussian__area_", "ff_generalized_inverse_gaussian__ampl_",
     "Generalized inverse Gaussian peak",
     r"p(x) = \frac{(x/\eta)^{p-1}}{2\eta K_p(\theta)}\exp\!\Big(-\frac\theta2\Big(\frac x\eta + \frac\eta x\Big)\Big),\quad x > 0",
     _pp(p0=_A, p1=("θ: concentration", "–", "(0, ∞)"), p2=("η: scale", "[x]", "(0, ∞)"), p3=("p: index", "–"),
         p4=_D, p5=P("y₀: background", "[f]")),
     (3, [-1.0, 1.0, 3.0]), ["Mode η((p − 1) + √((p − 1)² + θ²))/θ."],
     [("2026-12-23 (C): the amplitude version was a stub that returned 0; now the area version normalised to the "
      "height A at the mode, as the port (agreement 10⁻¹⁴).")], [JOHNSON], ["inverse Gaussian", "skewed"]),
    ("ff_generalized_normal__area_", "ff_generalized_normal__ampl_", "Generalized normal (skewed) peak",
     r"p(x) = \frac{\varphi(y)}{\alpha - \kappa(x-\xi)},\quad y = -\frac1\kappa\ln\!\Big(1 - \frac{\kappa(x-\xi)}{\alpha}\Big)",
     _pp(p0=_A, p1=("α: scale", "[x]", "(0, ∞)"), p2=("κ: shape (skewness; 0 Gaussian)", "–"),
         p3=("ξ: location (median)", "[x]"), p4=_D, p5=P("y₀: background", "[f]")),
     (2, [-0.4, 0.0, 0.4]), ["The same shape as the generalized Gaussian 2 peak, with another parameter order."],
     [("2026-12-23 (C): the amplitude version was a stub that returned 0; now the area version normalised to the "
      "height A at the mode, as the port (agreement 10⁻¹⁴).")],
     [HOSKING], ["generalised normal", "skewed"]),
]


def _xrange(name, p_default):
    """x range of the plot from the quantiles of the default shape (fallback ±5)."""
    try:
        from pysasfit.studio import ports

        spec = ports.get(name)
        p = np.asarray(p_default, float)
        lo, q1, med, q3, hi = (float(np.asarray(spec.volume(np.array([u]), p, 1)).ravel()[0])
                               for u in (0.003, 0.25, 0.5, 0.75, 0.997))
        if math.isfinite(lo) and math.isfinite(hi) and hi > lo:
            iqr = q3 - q1  # heavy tails: at most 6 interquartile ranges from the median
            if math.isfinite(iqr) and iqr > 0:
                lo, hi = max(lo, med - 6 * iqr), min(hi, med + 6 * iqr)
            pad = 0.15 * (hi - lo)
            return (lo - pad, hi + pad)
    except Exception:  # noqa: BLE001 -- fall back
        pass
    return (-5.0, 5.0)


def _defaults(name):
    try:
        from pysasfit.studio import ports

        return list(ports.get(name).defaults())
    except Exception:  # noqa: BLE001
        return []


def _sheet(entry):
    area, ampl, title, formula, params, vary, notes, history, refs, kw = entry
    math_ = COMMON + "\n**Shape.**\n\n$$\n" + formula + "\n$$\n"
    if ampl is None:
        math_ += "\nOnly the area version exists in the C plugin.\n"
    variants = {ampl: title + ", amplitude version (A = height above the background)"} if ampl else {}
    q = _xrange(area, _defaults(area))
    return Sheet(
        name=area, title=title,
        summary=(f"{title}: a peak (or distribution-type) function for fitting peaks on a background. "
                 + ("Area version (A = area) and amplitude version (A = height) on one page." if ampl else
                    "Area version (A = area).")),
        params=params, math=math_, plot=Plot(kind="peak", q=q, vary=vary), variants=variants,
        references=list(refs) + [SASFIT], notes=list(notes), history=list(history),
        keywords=["peak", "distribution", *kw],
    )


SHEETS = [_sheet(e) for e in SHAPES]
