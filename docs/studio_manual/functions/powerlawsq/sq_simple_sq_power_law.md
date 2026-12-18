```{raw} latex
\clearpage
```

(sq_simple_sq_power_law)=
# Power-law structure factor

`sq_simple_sq_power_law` · structure factor · plugin `powerlawsq`

| | |
|---|---|
| **Function** | `sasfit_sq_simple_sq_power_law` |
| **Type** | structure factor |
| **Plugin** | `powerlawsq` |
| **SASfit menu** | simple SQ power-law (group `sq_plugins_fractal_objects`, header `sasfit_powerlawsq.h`) |
| **C source** | `src/plugins/powerlawsq/sasfit_sq_simple_sq_power_law.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-14. |

## Description

Phenomenological structure factor $S(q) = 1 + A\,q^{-\alpha}$, e.g. for an upturn at small q caused by large
aggregates or fractal clusters of the particles.

## Mathematics

$$
S(q) = 1 + A\,q^{-\alpha}.
$$

For a mass-fractal arrangement of the particles $\alpha$ is the fractal dimension, for surface-fractal clusters
$\alpha = 6 - D_s$. $S$ diverges for $q \to 0$ when $\alpha > 0$ (at $q = 0$ the function returns $\infty$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | amplitude A | nm^−α | 0.001 | [0, ∞) |
| 1 | `alpha` | exponent α | – | 2 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_simple_sq_power_law_plot.svg
:alt: plot of sq_simple_sq_power_law
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | inf | evaluated at q = 0 |
| slope d ln(S − 1) / d ln q | -2 | for q = 0.04471 … 0.1778 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_simple_sq_power_law")
p = f.defaults()[:2]  # [A, alpha] = [0.001, 2]
q = np.logspace(-3, 0, 200)
S = f.intensity(q, p)
```

## Notes

- The unit of A depends on α (nm^−α for q in nm⁻¹): A changes when the q unit is changed.

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_mass_fractal__exp_cut_off_`
