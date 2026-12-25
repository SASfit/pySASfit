```{raw} latex
\clearpage
```

(ff_gen__gauss__sphere)=
(ff_profile__gen__exp__sphere)=
(ff_profile__gen__gauss__sphere)=
(ff_gen__exp__sphere)=
# Generalised exponential and Gaussian spheres

`ff_gen__exp__sphere` · form factor · plugin `gen_exp_sphere`

| | |
|---|---|
| **Function** | `sasfit_ff_gen__exp__sphere`, `sasfit_ff_gen__gauss__sphere`, `sasfit_ff_profile__gen__exp__sphere`, `sasfit_ff_profile__gen__gauss__sphere`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `gen_exp_sphere` |
| **SASfit menu** | Gen. Exp. Sphere (group `ff_plugins_fuzzy_sph`, header `sasfit_gen_exp_sphere.h`) |
| **C source** | `src/plugins/gen_exp_sphere/sasfit_ff_gen__exp__sphere.c` |
| **Python port** | `pysasfit.studio.ports.genexp` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Diffuse spherical particles with the radial profiles r^α e^{−√β r/R_g} (generalised exponential) or r^α e^{−β r²/2R_g²} (generalised Gaussian), parametrised by their radius of gyration; e.g. for star-like or dendritic particles and soft colloids.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_gen__exp__sphere_sketch.svg
:alt: sketch of Generalised exponential and Gaussian spheres
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_gen__exp__sphere_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

Both profiles are normalised to $\int\rho\,\mathrm dV = \Delta\eta\,V$ with $V = 4\pi R_g^3$, and β is fixed by the
condition that $R_g$ is the radius of gyration. With $u = qR_g$:

**Generalised exponential** ($\beta = (3+\alpha)(4+\alpha)$):

$$
F(q) = \Delta\eta V\,\beta^{(3+\alpha)/2}\,(\beta+u^2)^{-(1+\alpha/2)}\,\frac{\sin\big((2+\alpha)\theta\big)}{(2+\alpha)\,u},
\qquad \theta = \arctan\frac{u}{\sqrt\beta}
$$

(α = 0 is the exponential sphere $e^{-\sqrt{12}\,r/R_g}$ with $F \propto (1+u^2/12)^{-2}$).

**Generalised Gaussian** ($\beta = 3+\alpha$): $F(q) = \Delta\eta V\,{}_1F_1\big(\beta/2; 3/2; -u^2/(2\beta)\big)$
(α = 0: Gaussian $e^{-q^2R_g^2/6}$).

$I = F^2$; the `ff_profile__*` functions return the profiles (abscissa r).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | R_g: radius of gyration of the profile | nm | 10 | [0, ∞) |
| 1 | `alpha` | α: exponent of the power-law prefactor r^α | – | 0 | (−3, ∞) |
| 2 | `Delta eta` | Δη: contrast (∫Δη(r) dV = Δη·4πR_g³) | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_gen__exp__sphere_plot.svg
:alt: plot of ff_gen__exp__sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.579e+08 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1.257e+04 |  |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -7.451 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_gen__exp__sphere")
p = f.defaults()[:3]  # [Rg, alpha, Delta eta] = [10, 0, 1]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for Rg = p[0]
```

## Notes

- The C code replaced failed GSL hypergeometric calls by an incorrect expression; the port uses scipy's hyp1f1 (agrees with mpmath to 6e-15 for α in [−2.5, 8]).

## References

1. Hofstadter, R. (1956). Electron Scattering and Nuclear Structure. Reviews of Modern Physics 28, 214–254. [doi:10.1103/revmodphys.28.214](https://doi.org/10.1103/revmodphys.28.214)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_boucher_sphere`, {ref}`ff_power_law`, {ref}`ff_extended_guinier_law`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_gen__gauss__sphere` with α = 0 is {ref}`ff_extended_guinier_law` with a = 0, $R_a = R_g$ and $I_0 = (4\pi R_g^3 \Delta \eta)^2$.
