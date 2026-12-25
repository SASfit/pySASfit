```{raw} latex
\clearpage
```

(ff_disc)=
# Infinitely thin disc

`ff_disc` · form factor · plugin `cylinders`

| | |
|---|---|
| **Function** | `sasfit_ff_disc`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `cylinders` |
| **SASfit menu** | Disc (group `ff_plugins_cylindrical_obj`, header `sasfit_cylinders.h`) |
| **C source** | `src/plugins/cylinders/sasfit_ff_disc.c` |
| **Python port** | `pysasfit.studio.ports.cylinders` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Form factor of a randomly oriented, infinitely thin disc of radius R (the thickness enters only through the contrast per area η): the limit of a flat cylinder for q t ≪ 1.

## Sketch

:::{figure} fig/sasfit_manual_thin_disc.png
:alt: Disc of radius R; ff_disc is the limit of zero thickness t (the thickness enters only through the contrast per area η)
:width: 300px

Disc of radius R; ff_disc is the limit of zero thickness t (the thickness enters only through the contrast per area η). (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = (\pi R^2\eta)^2\,\frac{2}{(qR)^2}\Big[1 - \frac{J_1(2qR)}{qR}\Big],
$$

$I \propto q^{-2}$ for $qR \gg 1$ (series below $qR = 0.25$). The amplitude function returns
$\eta\pi R^2\,\mathrm{sinc}^2(qR/2)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: disc radius | nm | 20 | [0, ∞) |
| 1 | `dummy` | unused | – |  | unused |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `eta` | η: scattering length per area (contrast × thickness) | nm⁻¹ | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_disc_plot.svg
:alt: plot of ff_disc
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.579e+06 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 1257 |  |
| R_g (Guinier, from I(q) at small q) | 14.14 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.999 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_disc")
p = f.defaults()[:4]  # [R, dummy, dummy, eta] = [20, 0, 0, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## History

- 2026-11-24: the C disc lost digits for 1e-6 < qR < 1e-2 (fixed).

## References

1. Guinier, A. & Fournet, G. (1955). Small-Angle Scattering of X-Rays. New York: Wiley.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_rod`, {ref}`ff_flatcylinder`, {ref}`sq_p__q___thin_disc`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_p__q___thin_disc` with σ = 0 is {ref}`ff_disc` with η = 1.
