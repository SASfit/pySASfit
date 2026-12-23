```{raw} latex
\clearpage
```

(ff_dab_epsilon)=
# DAB model of a spheroidally deformed structure

`ff_dab_epsilon` · form factor · plugin `dab_epsilon`

| | |
|---|---|
| **Function** | `sasfit_ff_dab_epsilon` |
| **Type** | form factor |
| **Plugin** | `dab_epsilon` |
| **SASfit menu** | epsilonDAB (group `ff_non-particulate`, header `sasfit_dab_epsilon.h`) |
| **C source** | `src/plugins/dab_epsilon/sasfit_ff_dab_epsilon.c` |
| **Python port** | `pysasfit.studio.ports.aniso` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Debye–Anderson–Brumberger correlation function exp(−r/ξ) of a two-phase medium deformed into spheroidal symmetry (axis ratio ε), averaged over random orientations; closed form.

## Sketch

:::{image} fig/ff_dab_epsilon_sketch.svg
:alt: sketch of DAB model of a spheroidally deformed structure
:width: 360px
:::

## Mathematics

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

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `xi` | ξ: correlation length (equatorial) | nm | 10 | [0, ∞) |
| 1 | `epsilon` | ε: axis ratio of the deformation | – | 1 | (0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `eta` | η: contrast | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_dab_epsilon_plot.svg
:alt: plot of ff_dab_epsilon
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsilon`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6.317e+08 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 24.49 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.974 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_dab_epsilon")
p = f.defaults()[:4]  # [xi, epsilon, dummy, eta] = [10, 1, 0, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- Port notes: eta may be negative (C check removed 2026-11-25)

## History

- 2026-11-25: a negative η is allowed (the C check was removed).

## References

1. Debye, P., Anderson, H. R. & Brumberger, H. (1957). Scattering by an inhomogeneous solid. II. The correlation function and its application. J. Appl. Phys. 28, 679–683. [doi:10.1063/1.1722830](https://doi.org/10.1063/1.1722830)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_g_dab`
