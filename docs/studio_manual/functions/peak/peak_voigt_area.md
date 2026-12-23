```{raw} latex
\clearpage
```

(peak_voigt_amplitude)=
(peak_voigt_area)=
# Voigt peak

`peak_voigt_area` · peak · plugin `peak`

| | |
|---|---|
| **Function** | `sasfit_peak_voigt_area`, `sasfit_peak_voigt_amplitude`, `_v` ([statistics](../statistics_v.md)) |
| **Type** | peak |
| **Plugin** | `peak` |
| **SASfit menu** | Voigt Area (group `ff_peak_area_n_z`, header `sasfit_peak.h`) |
| **C source** | `src/plugins/peak/sasfit_peak_voigt_area.c` |
| **Python port** | `pysasfit.studio.ports.peaks` |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Voigt peak: a peak (or distribution-type) function for fitting peaks on a background. Area version (A = area) and amplitude version (A = height) on one page.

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
p(x) = \frac{\mathrm{Re}\,w(z)}{s\sqrt{2\pi}},\quad z = \frac{x-\mu+i\gamma}{s\sqrt2},\quad s = \frac{\sigma}{2\sqrt{2\ln2}}\ \text{(area version)},\quad s = \sigma\ \text{(amplitude version)}
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: area (area version) or height above the background (amplitude version) | [f]·[x] or [f] | 1 | (-∞, ∞) |
| 1 | `center` | μ: centre | [x] | 0 | (-∞, ∞) |
| 2 | `sigma` | σ: Gaussian width (area version: FWHM; amplitude version: standard deviation) | [x] | 0.775 | (0, ∞) |
| 3 | `gamma` | γ: half width at half maximum of the Lorentzian part | [x] | 0.75 | [0, ∞) |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `backgr` | background y₀ | [f] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/peak_voigt_area_plot.svg
:alt: plot of peak_voigt_area
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `gamma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| mode | 0 | position of the maximum |
| mean | inf | nan: does not exist |
| variance | nan | nan / inf: does not exist |
| median | -8.882e-16 |  |
| Bowley skewness | -7.466e-16 | (Q₃ + Q₁ − 2 Q₂)/(Q₃ − Q₁) |
| Moors kurtosis | 1.846 | octile measure, 1.2331 for a Gaussian |
| maximum of f(x) in the plotted range | 0.3688 | at x = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("peak_voigt_area")
p = f.defaults()[:6]  # [A, center, sigma, gamma, dummy, backgr] = [1, 0, 0.775, 0.75, 0, 0]
x = np.linspace(-12.76, 12.76, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Convolution of a Gaussian and a Lorentzian; w the Faddeeva function.
- σ has a different meaning in the two versions of the C code (FWHM in the area, standard deviation in the amplitude version); kept as in SASfit, listed as an open question.

## History

- 2026-11-24 (patch 15a_peaks): the area version was off by a factor π.

## References

1. Johnson, N. L., Kotz, S. & Balakrishnan, N. (1994, 1995). Continuous Univariate Distributions, Vols. 1 and 2, 2nd ed. New York: Wiley.
2. David, W. I. F. (1986). Powder diffraction peak shapes. Parameterization of the pseudo-Voigt as a Voigt function. Journal of Applied Crystallography 19, 63–64. [doi:10.1107/s0021889886089999](https://doi.org/10.1107/s0021889886089999)
3. Ida, T., Ando, M. & Toraya, H. (2000). Extended pseudo-Voigt function for approximating the Voigt profile. Journal of Applied Crystallography 33, 1311–1316. [doi:10.1107/s0021889800010219](https://doi.org/10.1107/s0021889800010219)
4. Liu, Y., Lin, J., Huang, G., Guo, Y. & Duan, C. (2001). Simple empirical analytical approximation to the Voigt profile. Journal of the Optical Society of America B 18, 666. [doi:10.1364/josab.18.000666](https://doi.org/10.1364/josab.18.000666)
5. Olivero, J. J. & Longbothum, R. L. (1977). Empirical fits to the Voigt line width: A brief review. Journal of Quantitative Spectroscopy and Radiative Transfer 17, 233–236. [doi:10.1016/0022-4073(77)90161-3](https://doi.org/10.1016/0022-4073(77)90161-3)
6. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
