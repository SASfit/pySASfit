```{raw} latex
\clearpage
```

(ff_rnd_multilamellar_vesicle_2)=
(ff_rnd_multilamellar_vesicle)=
# Multilamellar vesicle with random shell displacements

`ff_rnd_multilamellar_vesicle` · form factor · plugin `sphericalshells`

| | |
|---|---|
| **Function** | `sasfit_ff_rnd_multilamellar_vesicle`, `sasfit_ff_rnd_multilamellar_vesicle_2`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `sphericalshells` |
| **SASfit menu** | rnd multilamellar vesicle (group `ff_plugins_spheres_shells`, header `sasfit_sphericalshells.h`) |
| **C source** | `src/plugins/sphericalshells/sasfit_ff_rnd_multilamellar_vesicle.c` |
| **Python port** | `pysasfit.studio.ports.vesicles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Multilamellar vesicle whose shell centres are displaced by a random walk (non-concentric onion), averaged exactly over the displacements, with distributions of the core radius and the solvent layer thickness.

## Sketch

:::{figure} fig/sasfit_spheres_random_multilamellar_vesicle.png
:alt: Multilamellar vesicle with randomly displaced shells
:width: 360px

Multilamellar vesicle with randomly displaced shells. (Figure from the SASfit manual.)
:::

## Mathematics

With the amplitudes $F_i$ of the N concentric shells (as {ref}`ff_multilamellar_vesicle`), random displacements of
the centres with steps uniform in $[0, |\Delta t_{sol}|t_{sol}]$ give

$$
I = \sum_{i,j}F_iF_j\,D^{|i-j|},\qquad D = \frac{\mathrm{Si}(qa)}{qa},\ a = |\Delta t_{sol}|t_{sol},
$$

averaged over R_c and t_sol (Gauss–Hermite).

**Version 2** (`ff_rnd_multilamellar_vesicle_2`: t_sh, σ_tsh, R_c, σ_Rc, n, σ_n, t_sol, σ_tsol, Δt_sol, Δη):
log-normal N and R_c, Gaussian shell and solvent thicknesses; deterministic for σ_tsh = σ_tsol = 0, otherwise a
Monte-Carlo average over configurations (port: PCG64 with fixed seed; C: mt19937, so they agree statistically).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_c` | R_c: core radius | nm | 50 | [0, ∞) |
| 1 | `t_sh` | t_sh: shell thickness | nm | 4 | [0, ∞) |
| 2 | `t_sol` | t_sol: thickness of the solvent layers | nm | 6 | [0, ∞) |
| 3 | `Dt_sol` | Δt_sol: maximal displacement step relative to t_sol | – | 0.5 | [0, ∞) |
| 4 | `eta_sh` | η_sh | nm⁻² | 1 | ℝ |
| 5 | `eta_sol` | η_sol | nm⁻² | 0 | ℝ |
| 6 | `n` | n: number of shells (integer part) | – | 5 | [1, ∞) |
| 7 | `sigma_Rc` | σ_Rc: width of the distribution of R_c | – | 0 | [0, ∞) |
| 8 | `sigma_tsol` | σ_tsol: width of the distribution of t_sol | – | 0 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `|Dt_sol| > 1`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_rnd_multilamellar_vesicle_plot.svg
:alt: plot of ff_rnd_multilamellar_vesicle
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Dt_sol`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.832e+12 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 3.479e+06 |  |
| R_g (Guinier, from I(q) at small q) | 78.54 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.64 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_rnd_multilamellar_vesicle")
p = f.defaults()[:9]  # [R_c, t_sh, t_sol, Dt_sol, eta_sh, eta_sol, n, sigma_Rc, sigma_tsol] = [50, 4, 6, 0.5, 1, 0, 5, 0, 0]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_c = p[0]
```

## History

- 2026-12-11: plugin versions of the libsasfit functions RNDMultiLamellarVesicle(2) implemented.

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_multilamellar_vesicle`, {ref}`ff_mlv_frielinghaus`
