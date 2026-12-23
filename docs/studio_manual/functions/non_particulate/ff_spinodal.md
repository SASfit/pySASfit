```{raw} latex
\clearpage
```

(ff_spinodal2)=
(ff_spinodal)=
# Spinodal decomposition (Furukawa)

`ff_spinodal` · form factor · plugin `non_particulate`

| | |
|---|---|
| **Function** | `sasfit_ff_spinodal`, `sasfit_ff_spinodal2` |
| **Type** | form factor |
| **Plugin** | `non_particulate` |
| **SASfit menu** | Spinodal (group `ff_non-particulate`, header `sasfit_non_particulate.h`) |
| **C source** | `src/plugins/non_particulate/sasfit_ff_spinodal.c` |
| **Python port** | `pysasfit.studio.ports.nonparticulate` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Scaling function of the structure factor during the late stage of spinodal decomposition (Furukawa); ff_spinodal2 is a variant with a controlled peak width and several γ(φ) relations.

## Sketch

:::{figure} fig/sasfit_manual_spinodal2.png
:alt: Spinodal decomposition and nucleation of a homogeneous mixture
:width: 480px

Spinodal decomposition and nucleation of a homogeneous mixture. (Figure from the SASfit manual.)
:::

## Mathematics

With $x = q/Q_{\max}$:

$$
I(q) = I_{\max}\,\frac{(1+\gamma/2)\,x^2}{\gamma/2 + x^{2+\gamma}},
$$

$I \propto q^2$ at small q (conserved order parameter) and $q^{-\gamma}$ at large q, maximum $I_{\max}$ at $x = 1$.

**Spinodal2** (`ff_spinodal2`, parameters $I_{\max}$, $Q_{\max}$, φ/γ, d, model):

$$
I = I_{\max}\,a\,\frac{x^4}{x^4 + c}\,\frac{b}{b + (x^2 - 1 + d)^2},\qquad
b = \Big(\frac{2g(1-d)}{1-g^2}\Big)^2,\ c = \frac{d}{b - d(1-d)},\ a = (1+c)\Big(1 + \frac{d^2}{b}\Big),
$$

with $g = \gamma$ (model 0) or $g(\varphi)$: $1/(4\pi\varphi(1-\varphi))$ (model 1), $1/(4\sqrt{\pi\varphi}(1-\varphi))$
(model 2), $1/(2(4\pi/3)^{2/3}\varphi^{1/3}(1-\varphi))$ (model 3).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Imax` | I_max: peak intensity | – | 1 | [0, ∞) |
| 1 | `Qmax` | Q_max: peak position | nm⁻¹ | 0.3 | [0, ∞) |
| 2 | `gamma` | γ: exponent of the high-q decay q^{−(2+γ)} (γ = 2: Porod for d = 3, γ = 4 off-critical...) | – | 2 | ℝ |

The plots and numbers below use the defaults with `Qmax` = 0.3.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_spinodal_plot.svg
:alt: plot of ff_spinodal
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `gamma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.222e-09 | evaluated at q = 1.000e-05 |
| R_g² (Guinier) | -2.749e+51 | negative: I(q) rises at small q (contrast changes sign) |
| high-q slope d ln I / d ln q | -1.972 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_spinodal")
p = f.defaults()[:3]  # [Imax, Qmax, gamma] = [1, 0.3, 2]
p[1] = 0.3  # Qmax, as in the plots
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- spinodal2 raises an error if the combination gives I < 0 (choose g closer to 1); g = 1 returns I_max.

## History

- 2026-11-18: spinodal2 printed a, b, c on every call (removed).

## References

1. Furukawa, H. (1984). Dynamics-scaling theory for phase-separating unmixing mixtures: growth rates of droplets and scaling properties of autocorrelation functions. Physica A 123, 497–515. [doi:10.1016/0378-4371(84)90167-8](https://doi.org/10.1016/0378-4371(84)90167-8)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_teubner_strey`

The same model in other packages:

- SasView `spinodal`: same up to the scale
