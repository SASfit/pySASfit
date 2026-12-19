```{raw} latex
\clearpage
```

(peak_fatique_life_amplitude)=
(peak_fatique_life_area)=
# Fatigue-life (Birnbaum–Saunders) peak

`peak_fatique_life_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_fatique_life_area`, `sasfit_peak_fatique_life_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | Fatique Life Area Area (group `ff_peak_area_a_m`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_fatique_life_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Fatigue-life (Birnbaum–Saunders) peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

## Mathematics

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

**Shape.**

$$
p(x) = \frac{\sqrt z + 1/\sqrt z}{2\gamma\,\beta z}\;\varphi\!\Big(\frac{\sqrt z - 1/\sqrt z}{\gamma}\Big),\quad z = \frac{x-X_0}{\beta} > 0
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `X0` | X₀: lower end of the support | [x] | 0 | (-∞, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `beta` | β: scale | [x] | 0.775 | (0, ∞) |
| 4 | `gamma` | γ: shape | – | 0.632 | (0, ∞) |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_fatique_life_area_plot.svg
:alt: plot of peak_fatique_life_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `gamma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0.505 | position of the maximum |
| mean | 0.9298 | nan: does not exist |
| variance | 0.3597 | nan / inf: does not exist |
| median | 0.775 |  |
| Bowley skewness | 0.2085 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.31 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 1.013 | at x = 0.5049 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_fatique_life_area")
p = f.defaults()[:6]  # [A, X0, dummy, beta, gamma, backgr] = [1, 0, 0, 0.775, 0.632, 0]
x = np.linspace(-0.3735, 4.261, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- φ the standard normal density; the mode is the closed-form root of the C code (else found numerically).

## History

- 2026-11-24 (patch 15a_peaks): sign error in the Birnbaum–Saunders density of the area version.

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. Systat Software (2002). PeakFit 4.12 User's Manual, Appendix: peak functions (the source of most formulas of the SASfit peak plugin).
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
