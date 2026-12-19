```{raw} latex
\clearpage
```

(peak_giddings_amplitude)=
(peak_giddings_area)=
# Giddings peak

`peak_giddings_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_giddings_area`, `sasfit_peak_giddings_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | Giddings Area (group `ff_peak_area_a_m`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_giddings_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Giddings peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac{1}{1-e^{-x_c/W}}\;\frac1W\sqrt{\frac{x_c}{x}}\,I_1\!\Big(\frac{2\sqrt{x_cx}}{W}\Big)\,e^{-(x+x_c)/W},\quad x > 0
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | x_c: centre | [x] | 1.75 | (0, ∞) |
| 2 | `width` | W: width | [x] | 0.548 | (0, ∞) |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_giddings_area_plot.svg
:alt: plot of peak_giddings_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `width`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0.8159 | position of the maximum |
| mean | 1.825 | nan: does not exist |
| variance | 1.863 | nan / inf: does not exist |
| median | 1.537 |  |
| Bowley skewness | 0.1504 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.229 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.3497 | at x = 0.816 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_giddings_area")
p = f.defaults()[:6]  # [A, center, width, dummy, dummy, backgr] = [1, 1.75, 0.548, 0, 0, 0]
x = np.linspace(-1.077, 8.359, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Chromatographic peak of the Giddings–Eyring theory; I₁ the modified Bessel function. The part x > 0 of the original density has the weight 1 − e^(−x_c/W), by which it is normalised.

## History

- 2026-11-24 (patch 15a_peaks): the background was read from p[3], the height normalised at x = 0.

## References

1. Giddings, J. C. & Eyring, H. (1955). A molecular dynamic theory of chromatography. J. Phys. Chem. 59, 416–421. [doi:10.1021/j150527a009](https://doi.org/10.1021/j150527a009)
2. Systat Software (2002). PeakFit 4.12 User's Manual, Appendix: peak functions (the source of most formulas of the SASfit peak plugin).
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
