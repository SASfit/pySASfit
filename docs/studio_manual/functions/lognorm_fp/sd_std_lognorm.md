```{raw} latex
\clearpage
```

(sd_std_lognorm)=
# LogNorm (standard, with shape parameter p)

`sd_std_lognorm` · size distribution · plugin `lognorm_fp`

| | |
|---|---|
| **Function** | `sasfit_sd_std_lognorm`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | size distribution |
| **Plugin** | `lognorm_fp` |
| **SASfit menu** | std LogNorm (group `sd_plugins_lognormal`, header `sasfit_lognorm_fp.h`) |
| **C source** | `src/plugins/lognorm_fp/sasfit_sd_std_lognorm.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Log-normal number distribution of a size parameter $x$ (usually a radius), extended by a power-law factor
$x^{-p}$. With $p = 1$ it is the ordinary log-normal distribution with median $\mu$; other values of $p$ shift the
distribution without changing its shape, so the same function can describe number, area or volume weighted
log-normal distributions. This is SASfit's most used size distribution.

## Sketch

:::{image} fig/sd_std_lognorm_sketch.svg
:alt: sketch of LogNorm (standard, with shape parameter p)
:width: 360px
:::

## Mathematics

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

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | number density (integral of f over x) | [N] | 1 | [0, ∞) |
| 1 | `s` | width: standard deviation of ln x | – | 0.3 | (0, ∞) |
| 2 | `p` | power-law exponent; p = 1: standard log-normal (see Mathematics for p = −2, −5) | – | 1 | (-∞, ∞) |
| 3 | `mu` | location parameter: median of x for p = 1 | nm | 10 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sd_std_lognorm_plot.svg
:alt: plot of sd_std_lognorm
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `s`.

:::{figure} fig/sd_std_lognorm_weights.svg
:alt: Weightings of one log-normal population (s = 0.3, μ = 10)
:width: 560px

Weightings of one log-normal population (s = 0.3, μ = 10): with p = 1 the function is the number distribution N(x); p = 1 − 3 = −2 gives the volume-weighted distribution ∝ x³ N(x) and p = 1 − 6 = −5 the intensity-weighted one ∝ x⁶ N(x) (spheres, V² ∝ x⁶), each normalised to N. Checked numerically against the port to 1e-10.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| ∫ f(x) dx (= N) | 1 | over the plotted range × 4 |
| mean ⟨x⟩ | 10.46 |  |
| standard deviation | 3.21 |  |
| median | 9.999 |  |
| mode | 9.138 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sd_std_lognorm")
p = f.defaults()[:4]  # [N, s, p, mu] = [1, 0.3, 1, 10]
x = np.linspace(0, 30, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- s is dimensionless; μ has the unit of x. With x a radius in nm and q in nm⁻¹ the length units match.
- Before 2026-12-12 the C `_v` returned the quantile divided by N for every selector; it now gives all statistics (see [Statistics of size distributions](../statistics_v.md)).
- SASfit integrates the form factor over x between the quantiles of f; very wide distributions (s ≳ 1) need a large integration range.
- Port notes: N c x^-p exp(-ln(x/mu)^2/(2 s^2)): lognormal with scale mu exp((1-p) s^2)

## References

1. Aitchison, J. & Brown, J. A. C. (1957). The Lognormal Distribution. Cambridge University Press.
2. Limpert, E., Stahel, W. A. & Abbt, M. (2001). Log-normal distributions across the sciences: keys and clues. BioScience 51, 341–352. [doi:10.1641/0006-3568(2001)051[0341:LNDATS]2.0.CO;2](https://doi.org/10.1641/0006-3568(2001)051[0341:LNDATS]2.0.CO;2)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sd_lognorm_fp`, {ref}`sd_shifted_lognorm`, {ref}`sd_bilognorm`, {ref}`ff_sphere`
