```{raw} latex
\clearpage
```

(ff_polydispersestar)=
# Star of polydisperse Gaussian arms (Burchard)

`ff_polydispersestar` · form factor · plugin `polymer_stars`

| | |
|---|---|
| **Function** | `sasfit_ff_polydispersestar` |
| **Type** | form factor |
| **Plugin** | `polymer_stars` |
| **SASfit menu** | PolydisperseStar (group `ff_polymer_stars`, header `sasfit_polymer_stars.h`) |
| **C source** | `src/plugins/polymer_stars/sasfit_ff_polydispersestar.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Star of $f$ Gaussian arms whose lengths follow independent most-probable (Schulz–Flory) distributions (Burchard
1974): the polydispersity of the arms smears the Kratky maximum of the monodisperse star.

## Sketch

:::{image} fig/ff_polydispersestar_sketch.svg
:alt: sketch of Star of polydisperse Gaussian arms (Burchard)
:width: 360px
:::

## Mathematics

Averaging the combinatorial star of Gaussian arms over a most-probable distribution of every arm length
($M_w/M_n = 2$ per arm) gives (Burchard 1974)

$$
I(q) = I_0\,\frac{1 + \dfrac{u}{3f}}{\Big(1 + \dfrac{(1+f)\,u}{6f}\Big)^{2}}, \qquad u = q^2R_g^2 ,
$$

with the z-average radius of gyration $R_g$ of the star: $I \simeq I_0(1 - u/3)$ for small $q$ and
$I \simeq 12 f I_0/((1+f)^2u)$ at large $q$. $f = 1$ is a linear chain with a most-probable length distribution,
$f = 2$ the same for chains whose two halves are independent.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |
| 1 | `Rg` | z-average radius of gyration R_g of the star | nm | 10 | [0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `dummy` | not used | – |  | unused |
| 4 | `f` | number of arms f | – | 6 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_polydispersestar_plot.svg
:alt: plot of ff_polydispersestar
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `f`.

:::{figure} fig/ff_polydispersestar_kratky.svg
:alt: Kratky plot for f = 2, 6, 20
:width: 560px

Kratky plot for f = 2, 6, 20: compare with `ff_benoitstar` (monodisperse arms).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.023 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_polydispersestar")
p = f.defaults()[:5]  # [I0, Rg, dummy, dummy, f] = [1, 10, 0, 0, 6]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-12-13: f = 0 (division by zero) is rejected.

## References

1. Burchard, W. (1974). Statistics of star-shaped molecules. I. Stars with polydisperse side chains. Macromolecules 7, 835. [doi:10.1021/ma60042a027](https://doi.org/10.1021/ma60042a027)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_benoitstar`, {ref}`ff_gauspoly`, {ref}`ff_gauss_exvol_star`
