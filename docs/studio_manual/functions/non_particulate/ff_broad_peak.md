```{raw} latex
\clearpage
```

(ff_broad_peak)=
# Broad peak

`ff_broad_peak` · form factor · plugin `non_particulate`

| | |
|---|---|
| **Function** | `sasfit_ff_broad_peak` |
| **Type** | form factor |
| **Plugin** | `non_particulate` |
| **SASfit menu** | Broad-Peak (group `ff_non-particulate`, header `sasfit_non_particulate.h`) |
| **C source** | `src/plugins/non_particulate/sasfit_ff_broad_peak.c` |
| **Python port** | `pysasfit.studio.ports.nonparticulate` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Empirical peak of a structure with a characteristic distance (e.g. ionomers, block copolymer melts, microphase-separated systems), a generalised Lorentzian centred at q₀.

## Sketch

:::{image} fig/ff_broad_peak_sketch.svg
:alt: sketch of Broad peak
:width: 360px
:::

## Mathematics

$$
I(q) = \frac{I_0}{\big(1 + (|q - q_0|\,\xi)^m\big)^p},
$$

$m = 2$, $p = 1$ is a Lorentzian of half width $1/\xi$; the high-q slope is $q^{-mp}$. Combine with a low-q power law
for the usual "broad peak" model.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | I₀: peak intensity | – | 1 | ℝ |
| 1 | `xi` | ξ: correlation length (inverse width) | nm | 10 | (0, ∞) |
| 2 | `q0` | q₀: peak position | nm⁻¹ | 0.3 | [0, ∞) |
| 3 | `m` | m: exponent of the Lorentzian | – | 2 | (0, ∞) |
| 4 | `p` | p: outer exponent (high-q slope m·p) | – | 1 | (0, ∞) |

The plots and numbers below use the defaults with `q0` = 0.5.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_broad_peak_plot.svg
:alt: plot of ff_broad_peak
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `xi`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 0.03846 | evaluated at q = 1.000e-05 |
| R_g² (Guinier) | -2.134e+05 | negative: I(q) rises at small q (contrast changes sign) |
| high-q slope d ln I / d ln q | -3.251 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_broad_peak")
p = f.defaults()[:5]  # [I0, xi, q0, m, p] = [1, 10, 0.3, 2, 1]
p[2] = 0.5  # q0, as in the plots
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_teubner_strey`

The same model in other packages:

- SasView `broad_peak`: same (peak part)
- SasView marketplace `sasfit_broad_peak`: same model
