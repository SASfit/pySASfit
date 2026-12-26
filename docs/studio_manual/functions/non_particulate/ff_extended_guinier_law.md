```{raw} latex
\clearpage
```

(ff_extended_guinier_law)=
# Extended Guinier law (spheres, rods, lamellae)

`ff_extended_guinier_law` · form factor · plugin `non_particulate`

| | |
|---|---|
| **Function** | `sasfit_ff_extended_guinier_law` |
| **Type** | form factor |
| **Plugin** | `non_particulate` |
| **SASfit menu** | extended Guinier law (group `ff_non-particulate`, header `sasfit_non_particulate.h`) |
| **C source** | `src/plugins/non_particulate/sasfit_ff_extended_guinier_law.c` |
| **Python port** | `pysasfit.studio.ports.nonparticulate` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Guinier approximation for objects of dimensionality a: compact particles (a = 0), the cross section of rods (a = 1) or the thickness of lamellae (a = 2).

## Sketch

:::{figure} fig/sasfit_manual_generalizedGuinier.png
:alt: Guinier laws of a compact object, a rod (R = √2 R_c) and a sheet (t = √12 R_t)
:width: 520px

Guinier laws of a compact object, a rod (R = √2 R_c) and a sheet (t = √12 R_t). (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = \begin{cases} I_0\,e^{-q^2R_a^2/3}, & a = 0,\\ a\pi\,q^{-a}\,I_0\,e^{-q^2R_a^2/(3-a)}, & 0 < a < 3. \end{cases}
$$

For a rod, $q\,I(q) = \pi I_0e^{-q^2R_c^2/2}$ (cross-section Guinier plot), for a lamella
$q^2I(q) = 2\pi I_0e^{-q^2R_t^2}$ with $R_t = T/\sqrt{12}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | I₀: forward intensity (cross section factor) | – | 1 | ℝ |
| 1 | `a` | a: dimensionality, 0 compact, 1 rod, 2 lamella | – | 1 | [0, 3) |
| 2 | `Ra` | R_a: radius of gyration of the object (a = 0), of the cross section (1) or of the thickness (2) | nm | 2 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_extended_guinier_law_plot.svg
:alt: plot of ff_extended_guinier_law
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `a`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.142e+05 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 1.638e+24 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.638 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_extended_guinier_law")
p = f.defaults()[:3]  # [I0, a, Ra] = [1, 1, 2]
q = np.logspace(-2, 0.301, 200)
I = f.intensity(q, p)
```

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_generalized_guinier_porod_law`, {ref}`ff_gen__gauss__sphere`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_gen__gauss__sphere` with α = 0 is {ref}`ff_extended_guinier_law` with a = 0, $R_a = R_g$ and $I_0 = (4\pi R_g^3 \Delta \eta)^2$.

The same model in other packages:

- Jscatter `ff.genGuinier`: same (α = a)
