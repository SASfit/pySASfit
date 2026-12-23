```{raw} latex
\clearpage
```

(ff_superhelices_coiled)=
(ff_superhelices_straight)=
# Thin helical line and coiled superhelix

`ff_superhelices_straight` · form factor · plugin `helix`

| | |
|---|---|
| **Function** | `sasfit_ff_superhelices_straight`, `sasfit_ff_superhelices_coiled`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `helix` |
| **SASfit menu** | straight superhelix (group `ff_plugins_helix`, header `sasfit_helix.h`) |
| **C source** | `src/plugins/helix/sasfit_ff_superhelices_straight.c` |
| **Python port** | `pysasfit.studio.ports.helix` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Form factor of an infinitely thin helical line (straight helix of radius R₁, pitch P and height H), and of a thin helix wound around a larger helix (coiled superhelix), from the Debye integral over the contour.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_straightSuperhelix.png
:alt: Thin helical line of radius R₁ and pitch P = 2πa
:width: 300px

Thin helical line of radius R₁ and pitch P = 2πa. (Figure from the SASfit manual.)
:::

## Mathematics

**Straight** (`ff_superhelices_straight`): with the contour length L and the distance Ψ(w) of two points a contour
length w apart,

$$
I(q) = \int_0^L 2(L-w)\,\frac{\sin q\Psi(w)}{q\Psi(w)}\,\mathrm dw,\qquad I(0) = L^2 .
$$

**Coiled** (`ff_superhelices_coiled`: R₁, R₂, –, N, –, P, turns): a thin helix of radius R₁ with N turns per turn of
the big helix (radius R₂, pitch P), for `turns` turns of the big helix:
$I = \iint|\mathbf r'(\gamma_1)||\mathbf r'(\gamma_2)|\,\mathrm{sinc}(q|\mathbf r(\gamma_1) - \mathbf r(\gamma_2)|)\,
\mathrm d\gamma_1\mathrm d\gamma_2$ with the explicit positions in the Frenet frame of the big helix.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R1` | R₁: helix radius | nm | 1.5 | [0, ∞) |
| 1 | `dummy` | unused | – |  | unused |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `dummy` | unused | – |  | unused |
| 4 | `dummy` | unused | – |  | unused |
| 5 | `P` | P: pitch | nm | 5 | (0, ∞) |
| 6 | `H` | H: height | nm | 50 | (0, ∞) |
| 7 | `dummy` | unused | – |  | unused |
| 8 | `dummy` | unused | – |  | unused |
| 9 | `dummy` | unused | – |  | unused |

Conditions between parameters (checked before evaluation):

- error if `P > 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_superhelices_straight_plot.svg
:alt: plot of ff_superhelices_straight
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R1`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.138e+04 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 106.7 |  |
| R_g (Guinier, from I(q) at small q) | 14.51 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.015 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_superhelices_straight")
p = f.defaults()[:10]  # [R1, dummy, dummy, dummy, dummy, P, H, dummy, dummy, dummy] = [1.5, 0, 0, 0, 0, 5, 50, 0, 0, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for R1 = p[0]
```

## History

- 2026-11-24: superhelices_coiled used the pitch angle atan(R₂/(2πP)) instead of atan(2πR₂/P) and sin(γ₁ − γ₂) instead of sin(N(γ₁ − γ₂)) (C fixed).

## References

1. Pringle, O. A. & Schmidt, P. W. (1971). Small-angle X-ray scattering from helical macromolecules. J. Appl. Cryst. 4, 290–293. [doi:10.1107/S002188987100699X](https://doi.org/10.1107/S002188987100699X)
2. Benham, C. J., Brady, G. W. & Fein, D. B. (1980). X-ray scattering from randomly oriented superhelices. Circular superhelical DNA. Biophysical Journal 29, 351–366. [doi:10.1016/S0006-3495(80)85139-3](https://doi.org/10.1016/S0006-3495(80)85139-3)
3. Crick, F. H. C. (1953). The Fourier transform of a coiled-coil. Acta Crystallographica 6, 685–689. [doi:10.1107/s0365110x53001952](https://doi.org/10.1107/s0365110x53001952)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_round_helix`, {ref}`ff_rod`
