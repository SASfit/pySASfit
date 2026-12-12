"""Sheets of the plugin lognorm_fp (pilot: std LogNorm)."""

import numpy as np
from scipy import stats

from .. import sketches
from ..model import P, Plot, Ref, Sheet
from .common import SASFIT

AITCHISON = Ref("Aitchison, J. & Brown, J. A. C. (1957). The Lognormal Distribution. Cambridge University Press.")
LIMPERT = Ref("Limpert, E., Stahel, W. A. & Abbt, M. (2001). Log-normal distributions across the sciences: keys and "
              "clues. BioScience 51, 341–352.", doi="10.1641/0006-3568(2001)051[0341:LNDATS]2.0.CO;2")


def _ensemble(fig, p):
    s, pp, mu = p[1], p[2], p[3]
    d = stats.lognorm(abs(s), scale=mu * np.exp((1 - pp) * s * s))
    radii = d.ppf(np.linspace(0.08, 0.92, 7))
    return sketches.ensemble(fig, radii, label="x", note="radii at the 8 %, 22 %, …, 92 % quantiles of f(x)")


def _weightings(fig, spec, p):
    """Number (p = 1), volume (p = 1 - 3) and intensity (p = 1 - 6) weighted log-normal of the same s and mu."""
    from .. import figures

    ax = fig.add_subplot(111)
    x = np.linspace(0.0, 30.0, 800)
    for (pp, lab), col in zip(((1.0, "p = 1: number, N(x)"), (-2.0, "p = −2: volume, ∝ x³ N(x)"),
                               (-5.0, "p = −5: intensity, ∝ x⁶ N(x)")), (figures.INK, *figures.SERIES)):
        pv = np.array(p, float).copy()
        pv[2] = pp
        ax.plot(x, figures.evaluate(spec, x, pv), color=col, lw=1.6 if pp == 1.0 else 1.2, label=lab)
    ax.set_xlabel(r"$x$ (e.g. radius [nm])")
    ax.set_ylabel(r"$f(x)$, normalised to $N$")
    ax.set_xlim(x[0], x[-1])
    ax.legend(fontsize=8)


WEIGHT_CAPTION = (
    "Weightings of one log-normal population (s = 0.3, μ = 10): with p = 1 the function is the number "
    "distribution N(x); p = 1 − 3 = −2 gives the volume-weighted distribution ∝ x³ N(x) and p = 1 − 6 = −5 the "
    "intensity-weighted one ∝ x⁶ N(x) (spheres, V² ∝ x⁶), each normalised to N. Checked numerically against the "
    "port to 1e-10."
)

SHEETS = [
    Sheet(
        name="sd_std_lognorm",
        title="LogNorm (standard, with shape parameter p)",
        summary="""
Log-normal number distribution of a size parameter $x$ (usually a radius), extended by a power-law factor
$x^{-p}$. With $p = 1$ it is the ordinary log-normal distribution with median $\\mu$; other values of $p$ shift the
distribution without changing its shape, so the same function can describe number, area or volume weighted
log-normal distributions. This is SASfit's most used size distribution.
""",
        params={0: P("number density (integral of f over x)", "[N]"),
                1: P("width: standard deviation of ln x", "–", "(0, ∞)"),
                2: P("power-law exponent; p = 1: standard log-normal (see Mathematics for p = −2, −5)", "–"),
                3: P("location parameter: median of x for p = 1", "nm", "(0, ∞)")},
        math=r"""
$$
f(x) = \frac{N}{c}\; x^{-p}\, \exp\!\left[-\frac{\ln^2(x/\mu)}{2s^2}\right], \qquad
c = \sqrt{2\pi}\; s\; \mu^{1-p}\, e^{(1-p)^2 s^2/2},
$$

so that $\int_0^\infty f(x)\,\mathrm dx = N$. Completing the square shows that $f$ is an ordinary log-normal
distribution with the same width $s$ and the median

$$
x_{\mathrm{med}} = \mu\, e^{(1-p)s^2}.
$$

Further characteristic values: mode $x_{\mathrm{mode}} = \mu\, e^{-p s^2}$, mean
$\langle x\rangle = \mu\, e^{(1-p)s^2 + s^2/2}$, moments
$\langle x^k\rangle = \mu^k e^{k(1-p)s^2 + k^2 s^2/2}$, relative standard deviation $\sqrt{e^{s^2}-1}$.

**Meaning of $p$.** $p = 1$ is the standard log-normal distribution (median $\mu$, width $s$). Multiplying by
$x^k$ only lowers $p$ by $k$: $x^k f_p \propto f_{p-k}$ with the same $s$ and $\mu$. If the standard log-normal
($p = 1$) is read as the number distribution $N(x)$ of spheres of radius $x$, then

- $p = 1 - 3 = -2$ is the **volume-weighted** distribution $\propto x^3 N(x)$, and
- $p = 1 - 6 = -5$ is the **intensity-weighted** distribution $\propto x^6 N(x)$ (scattering power $\propto V^2$),

each normalised to $N$ (second figure under *Plots*). Note that SASfit always uses $f$ as the number density of
the integral $\int f(x)\,F^2(q,x)\,\mathrm dx$: a fit with $p = -2$ describes a population whose *number*
distribution has that shape. If instead the **volume** distribution is to be the standard log-normal with
median $\mu$ and width $s$, use $p = 4$: the number distribution is then $f_4$ and its volume weighting
$x^3 f_4 \propto f_1$ (likewise $p = 7$ for a standard log-normal intensity distribution).

The statistics function `_v(u, param, dist)` (C and Python, see [Statistics of size distributions](../statistics_v.md))
returns, among others, the quantile $x(y) = \mu\, e^{(1-p)s^2 - \sqrt2\, s\, \mathrm{erf}^{-1}(1-2y)}$, the mode
$\mu\, e^{-p s^2}$, the mean $\mu\, e^{(3/2 - p) s^2}$ and the variance
$\mu^2 e^{(3-2p) s^2}\,(e^{s^2}-1)$ of $f_p$ (closed forms; a log-normal with median $\mu\, e^{(1-p)s^2}$).
""",
        plot=Plot(kind="sd", q=(0.0, 30.0), vary=(1, [0.1, 0.6])),
        extra_plots=[("weights", WEIGHT_CAPTION, _weightings, (5.6, 3.5))],
        sketch=_ensemble,
        references=[AITCHISON, LIMPERT, SASFIT],
        notes=[
            "s is dimensionless; μ has the unit of x. With x a radius in nm and q in nm⁻¹ the length units match.",
            ("Before 2026-12-12 the C `_v` returned the quantile divided by N for every selector; it now gives "
            "all statistics (see [Statistics of size distributions](../statistics_v.md))."),
            ("SASfit integrates the form factor over x between the quantiles of f; very wide distributions "
            "(s ≳ 1) need a large integration range."),
        ],
        see_also=["sd_lognorm_fp", "sd_shifted_lognorm", "sd_bilognorm", "ff_sphere"],
        keywords=["log-normal", "size distribution", "polydispersity"],
    ),
]
