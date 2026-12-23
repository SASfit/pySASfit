```{raw} latex
\clearpage
```

(ff_boolean_intersection_model)=
(ff_dead_leaves_model)=
(ff_boolean_union_model)=
# Boolean model of overlapping spheres; dead-leaves model

`ff_boolean_union_model` · form factor · plugin `stochastic_models`

| | |
|---|---|
| **Function** | `sasfit_ff_boolean_union_model`, `sasfit_ff_boolean_intersection_model`, `sasfit_ff_dead_leaves_model` |
| **Type** | form factor |
| **Plugin** | `stochastic_models` |
| **SASfit menu** | boolean (union model) (group `ff_stochastic`, header `sasfit_stochastic_models.h`) |
| **C source** | `src/plugins/stochastic_models/sasfit_ff_boolean_union_model.c` |
| **Python port** | `pysasfit.studio.ports.stochastic` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 0.002. |

## Description

Two-phase media made of randomly placed, overlapping spheres with log-normal radii (Boolean model: the union of the spheres, or the intersection of two such phases), and the dead-leaves model of sequentially deposited spheres.

## Sketch

:::{figure} fig/sasfit_nonparticular_boolean_union_3D.png
:alt: Boolean model
:width: 520px

Boolean model: overlapping spheres at increasing volume fraction. (Figure from the SASfit manual.)
:::

## Mathematics

$I(q) = {\rm Scale}\int_0^\infty 4\pi r^2\gamma(r)\frac{\sin qr}{qr}\mathrm dr$ with

$$
K(r) = -\ln\varphi\,\frac{\langle V\,k(r/R)\rangle}{\langle V\rangle},\qquad k(x) = 1 - \tfrac34x + \tfrac{1}{16}x^3\ (x < 2),
$$

the sphere covariogram averaged over the log-normal radii (closed form with erfc). Then

* **union** (`ff_boolean_union_model`): $\gamma = (e^{K(r)} - 1)/(1/\varphi - 1)$;
* **intersection** (`ff_boolean_intersection_model`): the solid is the intersection of the sphere phases of two
  independent Boolean models with uncovered fraction $\varphi_1 = 1 - \sqrt{1-\varphi_0}$;
  $S_c = 1 - 2\varphi_1 + \varphi_1^2e^{K_1(r)}$, $\gamma = (S_c^2 - (1-\varphi_0)^2)/(\varphi_0(1-\varphi_0))$;
* **dead leaves** (`ff_dead_leaves_model`): $\kappa = K(r)/K(0)$, $\gamma = \kappa/(2-\kappa)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Scale` | Scale: prefactor (Δη² per volume) | – | 1 | [0, ∞) |
| 1 | `phi_1` | φ: volume fraction of the matrix (uncovered space; intersection: φ₀ of the solid; dead leaves: unused) | – | 0.5 | (0, 1) |
| 2 | `mu` | μ: median radius of the spheres | nm | 10 | (0, ∞) |
| 3 | `sigma` | σ: width of the log-normal radius distribution | – | 0.2 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_boolean_union_model_plot.svg
:alt: plot of ff_boolean_union_model
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `phi_1`.

:::{figure} fig/ff_boolean_union_model_kinds.svg
:alt: Union, intersection and dead leaves with the default parameters.
:width: 560px

Union, intersection and dead leaves with the default parameters.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5514 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 9.987 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.005 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_boolean_union_model")
p = f.defaults()[:4]  # [Scale, phi_1, mu, sigma] = [1, 0.5, 10, 0.2]
q = np.logspace(-3, 0.477, 200)
I = f.intensity(q, p)
```

## Notes

- Port notes: C before 2026-11-23: exp(K-1) instead of exp(K)-1; C quadrature (intdeo) ~1e-4

## History

- 2026-11-23: the union used e^{K−1} instead of e^K − 1 (C fixed).
- 2026-12-11: the intersection model was a stub in C (implemented).

## References

1. Serra, J. (1982). Image Analysis and Mathematical Morphology. London: Academic Press.
2. Gommes, C. J. (2018). Stochastic models of disordered mesoporous materials for small-angle scattering analysis and more. Microporous Mesoporous Mater. 257, 62–78. [doi:10.1016/j.micromeso.2017.08.009](https://doi.org/10.1016/j.micromeso.2017.08.009)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_clipped_random_waves_1`, {ref}`ff_g_dab`
