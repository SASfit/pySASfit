```{raw} latex
\clearpage
```

(ff_dab_2d)=
# Generalized DAB cross section (2D)

`ff_dab_2d` · form factor · plugin `dab_1d_2d`

| | |
|---|---|
| **Function** | `sasfit_ff_dab_2d` |
| **Type** | form factor |
| **Plugin** | `dab_1d_2d` |
| **SASfit menu** | DAB_2D (group `ff_plugins_pcslocalcylindrical`, header `sasfit_dab_1d_2d.h`) |
| **C source** | `src/plugins/dab_1d_2d/sasfit_ff_dab_2d.c` |
| **Python port** | `pysasfit.studio.ports.aniso` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Cross-section term of a random two-phase structure in the cross section of a long object, with a generalized Debye–Anderson–Brumberger (Matérn) correlation function.

## Sketch

:::{image} fig/ff_dab_2d_sketch.svg
:alt: sketch of Generalized DAB cross section (2D)
:width: 360px
:::

## Mathematics

**Generalized DAB correlation in two dimensions.** For a random two-phase structure in the cross section with the
correlation function of the Matérn class (exponential for $H = 1/2$, Debye–Anderson–Brumberger), the two-dimensional
Fourier transform is

$$
P_{cs}(q) = \frac{\eta^2}{(1+q^2\xi^2)^{1+H}} ,
$$

$\xi$ the correlation length and $H$ the smoothness (Hurst) exponent; at large $q$, $P_{cs} \propto q^{-2-2H}$
($q^{-3}$ for the DAB case). The normalisation is $P_{cs}(0) = \eta^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `xi` | ξ: correlation length | nm | 10 | [0, ∞) |
| 1 | `H` | H: smoothness (Hurst) exponent (1/2: DAB) | – | 0.5 | [-1, ∞) |
| 2 | `eta` | η: amplitude (P_cs(0) = η²) | [η] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_dab_2d_plot.svg
:alt: plot of ff_dab_2d
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `H`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 21.21 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.98 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_dab_2d")
p = f.defaults()[:3]  # [xi, H, eta] = [10, 0.5, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Debye, P., Anderson, H. R. & Brumberger, H. (1957). Scattering by an inhomogeneous solid. II. The correlation function and its application. J. Appl. Phys. 28, 679–683. [doi:10.1063/1.1722830](https://doi.org/10.1063/1.1722830)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_dab_1d`, {ref}`ff_dab_epsilon`
