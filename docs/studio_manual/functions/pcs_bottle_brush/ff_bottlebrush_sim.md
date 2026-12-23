```{raw} latex
\clearpage
```

(ff_bottlebrush_profile_sim)=
(ff_bottlebrush_sim)=
# Bottle-brush cross section (profile from simulations)

`ff_bottlebrush_sim` · form factor · plugin `pcs_bottle_brush`

| | |
|---|---|
| **Function** | `sasfit_ff_bottlebrush_sim`, `sasfit_ff_bottlebrush_profile_sim`, `_f` (amplitude) |
| **Type** | form factor |
| **Plugin** | `pcs_bottle_brush` |
| **SASfit menu** | BottleBrush (sim) (group `ff_plugins_fuzzy_cyl`, header `sasfit_pcs_bottle_brush.h`) |
| **C source** | `src/plugins/pcs_bottle_brush/sasfit_ff_bottlebrush_sim.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Cross-section term of a cylindrical bottle-brush polymer with a radial density fitted to simulations: plateau, power-law decay and stretched-exponential cut-off.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_bottlebrush_sim_sketch.svg
:alt: sketch of Bottle-brush cross section (profile from simulations)
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_bottlebrush_sim_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

**Cross-section term.** For a long cylinder (or a large flat object) the form factor factorises into a term of the
long dimension(s) and the cross-section term $P_{cs}(q)$ (Pedersen 1997). For a cylinder with the radial
scattering length density profile $\Delta\eta(r)$,

$$
F_{cs}(q) = 2\pi\int_0^\infty\Delta\eta(r)\,r\,J_0(qr)\,\mathrm dr,\qquad P_{cs}(q) = F_{cs}^2(q),
$$

so that $I(q) \approx P_{\rm rod}(q)\,P_{cs}(q)$ (e.g. as $P_{cs}$ in the *local cylindrical* combinations of
pySASstudio, or multiplied by $\pi/(qL)$ for long rods). $F_{cs}(0) = 2\pi\int\Delta\eta\,r\,\mathrm dr$ is the excess
scattering length per unit length.

**Bottle brush, profile fitted to simulations.**

$$
\eta(r) = \frac{\sigma_\eta}{1 + (r/r_1)^{x_1}}\;e^{-(r/r_2)^{x_2}},
$$

a plateau of height $\sigma_\eta$ up to $r_1$, a power-law decay $r^{-x_1}$ and a stretched-exponential cut-off at
$r_2$. $F_{cs}$ by Gauss–Legendre up to $r_2\,45^{1/x_2}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `sigma_eta` | σ_η: scattering length density contrast at the axis | [η] | 1 | [0, ∞) |
| 1 | `r1` | r₁: extent of the plateau | nm | 10 | (0, ∞) |
| 2 | `x1` | x₁: exponent of the power-law decay | – | 2 | [0, ∞) |
| 3 | `r2` | r₂: radius of the cut-off | nm | 40 | (0, ∞) |
| 4 | `x2` | x₂: exponent of the cut-off | – | 2 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_bottlebrush_sim_plot.svg
:alt: plot of ff_bottlebrush_sim
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `x1`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5.697e+05 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 29.14 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -34.15 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_bottlebrush_sim")
p = f.defaults()[:5]  # [sigma_eta, r1, x1, r2, x2] = [1, 10, 2, 40, 2]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## History

- 2026-11-28: ported (no change of the C code).

## References

1. Bottle-brush polymers, J. Chem. Phys. 122 (2005); the reference given in the SASfit header. [doi:10.1063/1.1860531](https://doi.org/10.1063/1.1860531)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_bottlebrush_emp`
