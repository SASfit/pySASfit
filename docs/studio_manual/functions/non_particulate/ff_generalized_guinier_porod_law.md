```{raw} latex
\clearpage
```

(ff_generalized_guinier_porod_law)=
# Generalised Guinier–Porod law

`ff_generalized_guinier_porod_law` · form factor · plugin `non_particulate`

| | |
|---|---|
| **Function** | `sasfit_ff_generalized_guinier_porod_law` |
| **Type** | form factor |
| **Plugin** | `non_particulate` |
| **SASfit menu** | generalized Guinier-Porod Law (group `ff_non-particulate`, header `sasfit_non_particulate.h`) |
| **C source** | `src/plugins/non_particulate/sasfit_ff_generalized_guinier_porod_law.c` |
| **Python port** | `pysasfit.studio.ports.nonparticulate` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Hammouda's Guinier–Porod model with two Guinier regimes of different dimensionality (e.g. a rod at intermediate and a sphere-like object at small q) and a Porod law, with continuous value and slope at the transitions.

## Sketch

:::{figure} fig/sasfit_manual_generalizedGuinier.png
:alt: Guinier laws of a compact object, a rod (R = √2 R_c) and a sheet (t = √12 R_t)
:width: 520px

Guinier laws of a compact object, a rod (R = √2 R_c) and a sheet (t = √12 R_t). (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = \begin{cases} G_2\,q^{-s_2}\,e^{-q^2R_{g2}^2/(3-s_2)}, & q \le Q_2,\\
G_1\,q^{-s_1}\,e^{-q^2R_{g1}^2/(3-s_1)}, & Q_2 < q < Q_1,\\ D\,q^{-m}, & q \ge Q_1, \end{cases}
$$

with

$$
Q_2 = \sqrt{\frac{s_1-s_2}{\frac{2R_{g2}^2}{3-s_2} - \frac{2R_{g1}^2}{3-s_1}}},\qquad
Q_1 = \frac{1}{R_{g1}}\sqrt{\frac{(m-s_1)(3-s_1)}{2}},
$$

$G_1 = G_2\exp\big(Q_2^2(\frac{R_{g1}^2}{3-s_1} - \frac{R_{g2}^2}{3-s_2})\big)Q_2^{s_1-s_2}$ and
$D = G_1\exp(-Q_1^2R_{g1}^2/(3-s_1))Q_1^{m-s_1}$, so that the law and its logarithmic slope are continuous.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `G2` | G₂: Guinier prefactor of the low-q regime | – | 1 | [0, ∞) |
| 1 | `s2` | s₂: dimensionality parameter of the low-q regime | – | 0.5 | [0, s₁] |
| 2 | `Rg2` | R_g2: radius of gyration of the low-q regime | nm | 20 | [0, ∞) |
| 3 | `s1` | s₁: dimensionality parameter of the intermediate regime (0 sphere, 1 rod, 2 platelet) | – | 1.5 | [0, 3) |
| 4 | `Rg1` | R_g1: radius of gyration of the intermediate regime (cross section) | nm | 3 | [0, ∞) |
| 5 | `m` | m: Porod exponent | – | 4 | [s₁, ∞) |

Conditions between parameters (checked before evaluation):

- error if `3<=s1`
- error if `3<=s2`
- error if `s2>s1`
- error if `m<s1`
- error if `Rg2^2/(3-s2) <= Rg1^2/(3-s1) (needed for s2 < s1)`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_generalized_guinier_porod_law_plot.svg
:alt: plot of ff_generalized_guinier_porod_law
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `s1`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1000 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 5.120e+23 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_generalized_guinier_porod_law")
p = f.defaults()[:6]  # [G2, s2, Rg2, s1, Rg1, m] = [1, 0.5, 20, 1.5, 3, 4]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- Requires s₂ ≤ s₁ < 3, m ≥ s₁ and R_g2²/(3−s₂) > R_g1²/(3−s₁) for s₂ < s₁ (domain error otherwise; the C code returned NaN before 2026-11-18).

## References

1. Hammouda, B. (2010). A new Guinier–Porod model. J. Appl. Cryst. 43, 716–719. [doi:10.1107/S0021889810015773](https://doi.org/10.1107/S0021889810015773)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_extended_guinier_law`, {ref}`ff_beaucage_exppowlaw`

The same model in other packages:

- SasView `guinier_porod`: same with one Guinier regime
- SasView marketplace `general_guinier_porod`: same model
- Jscatter `ff.guinierPorod`: same with one Guinier regime
