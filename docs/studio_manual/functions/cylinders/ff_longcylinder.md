```{raw} latex
\clearpage
```

(ff_flatcylinder)=
(ff_porodcylinder)=
(ff_porodcylinder_v2)=
(ff_longcylinder)=
# Porod approximations for long and flat cylinders

`ff_longcylinder` · form factor · plugin `cylinders`

| | |
|---|---|
| **Function** | `sasfit_ff_longcylinder`, `sasfit_ff_flatcylinder`, `sasfit_ff_porodcylinder`, `sasfit_ff_porodcylinder_v2`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `cylinders` |
| **SASfit menu** | LongCylinder (group `ff_plugins_cylindrical_obj`, header `sasfit_cylinders.h`) |
| **C source** | `src/plugins/cylinders/sasfit_ff_longcylinder.c` |
| **Python port** | `pysasfit.studio.ports.cylinders` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Porod's closed-form approximations of the randomly oriented cylinder for long (L ≫ R) and flat (L ≪ R) cylinders, and ff_porodcylinder which switches between them by the aspect ratio.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_long_cylinder.png
:alt: Long cylinder (L ≫ R)
:width: 300px

Long cylinder (L ≫ R). (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_cylindrical_obj_flat_cylinder.png
:alt: Flat cylinder (L ≪ R)
:width: 300px

Flat cylinder (L ≪ R). (Figure from the SASfit manual.)
:::

## Mathematics

With $V = \pi R^2L$:

**Long cylinder** (`ff_longcylinder`, $\mu = qL$, $\sigma = 2qR$):

$$
I = (\eta V)^2\,\frac{2}{\mu}\Big[\Pi(\mu)\,\Lambda^2(\sigma/2) - \frac{\Omega(\sigma)}{\mu} - \frac{\sin\mu}{\mu^2}\Big],\quad
\Pi(\mu) = \mathrm{Si}(\mu) + \frac{\cos\mu}{\mu} + \frac{\sin\mu}{\mu^2},\quad
\Omega(\sigma) = \frac{8}{\sigma^2}\big(3J_2(\sigma) + J_0(\sigma) - 1\big),
$$

$\Lambda(x) = 2J_1(x)/x$.

**Flat cylinder** (`ff_flatcylinder`, $\sigma = qL$, $\mu = 2qR$):
$I = (\eta V)^2\,\frac{8}{\mu^2}\big[\xi(\sigma) + I_1(\mu)\Omega_s(\sigma)/\mu - \Lambda(\mu)\big]$ with
$\xi = (\sin(\sigma/2)/(\sigma/2))^2$ and Struve-function terms
$I_1(x) = 2xJ_0 - 2J_1 - \pi x(J_0H_1 - J_1H_0)$; valid for $qL \lesssim 1$ (it becomes negative beyond).

**Porod cylinder** (`ff_porodcylinder`): long for $2R/L < 0.75$, flat for $2R/L > 1.25$, linear blend between;
`ff_porodcylinder_v2` takes $L = \nu R$.

Below $q\max(L, 2R) <$ a small threshold both use their Taylor series.

**Accuracy** against the exact orientation average (`ff_cylinder`): the long-cylinder form is better than
$7\cdot10^{-4}$ ($L/R = 10$) and $1.3\cdot10^{-4}$ ($L/R = 20$) for $qR < 3$; up to $qR = 30$ it deviates by up to 8 %
($L/R = 20$), 0.8 % ($L/R = 50$) and 0.1 % ($L/R = 100$) in the minima. The flat form is better than $3\cdot10^{-5}$ for
$qL < 1$ and $R/L \ge 5$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: radius | nm | 2 | [0, ∞) |
| 1 | `dummy` | unused | – |  | unused |
| 2 | `L` | L: length (porodcylinder_v2: ν = L/R) | nm | 100 | [0, ∞) |
| 3 | `eta` | η: contrast | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_longcylinder_plot.svg
:alt: plot of ff_longcylinder
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `L`.

:::{figure} fig/ff_longcylinder_cmp.svg
:alt: Long-cylinder approximation and exact cylinder (ff_cylinder), R = 2, L = 100 nm.
:width: 560px

Long-cylinder approximation and exact cylinder (ff_cylinder), R = 2, L = 100 nm.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.579e+06 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 1257 |  |
| R_g (Guinier, from I(q) at small q) | 28.9 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.407 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_longcylinder")
p = f.defaults()[:4]  # [R, dummy, L, eta] = [2, 0, 100, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## History

- 2026-11-24: flatcylinder had _f and _v swapped (the amplitude returned the volume) (C fixed).

## References

1. Porod, G. (1948). Die Abhängigkeit der Röntgen-Kleinwinkelstreuung von Form und Größe der kolloiden Teilchen in verdünnten Systemen IV. Acta Phys. Austriaca 2, 255–292.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder`, {ref}`ff_rod`, {ref}`ff_disc`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_longcylinder` is Porod's approximation of {ref}`ff_cylinder` for L ≫ R: better than $1.3\cdot10^{-4}$ for qR < 3 at L/R = 20; up to 8 % (L/R = 20), 0.8 % (50), 0.1 % (100) in the minima up to qR = 30.
