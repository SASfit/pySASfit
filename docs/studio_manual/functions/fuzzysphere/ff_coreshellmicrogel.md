```{raw} latex
\clearpage
```

(ff_radial_profile_of_coreshellmicrogel)=
(ff_coreshellmicrogel)=
# Core-shell microgel

`ff_coreshellmicrogel` · form factor · plugin `fuzzysphere`

| | |
|---|---|
| **Function** | `sasfit_ff_coreshellmicrogel`, `sasfit_ff_radial_profile_of_coreshellmicrogel`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `fuzzysphere` |
| **SASfit menu** | CoreShellMicrogel (group `ff_plugins_fuzzy_sph`, header `sasfit_fuzzysphere.h`) |
| **C source** | `src/plugins/fuzzysphere/sasfit_ff_coreshellmicrogel.c` |
| **Python port** | `pysasfit.studio.ports.fuzzy` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Core-shell microgel with parabolic (smooth) transitions at the core surface, the inner and the outer shell surface (Berndt, Pedersen & Richtering). The radial profile function returns η(r).

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_coreshellmicrogel_sketch.svg
:alt: sketch of Core-shell microgel
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_coreshellmicrogel_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

Each surface at radius $R$ with half width σ has the profile $h(r) = 1$ for $r \le R-\sigma$,
$1 - \frac12\big(\frac{r-R+\sigma}{\sigma}\big)^2$ for $R-\sigma < r \le R$, $\frac12\big(\frac{R-r+\sigma}{\sigma}\big)^2$
for $R < r \le R+\sigma$ and 0 beyond. With $R_c = W_c + \sigma_c$, $R_{\rm in} = R_c + D$ and
$R_{\rm out} = R_{\rm in} + \sigma_{\rm sh,in} + W_{\rm sh} + \sigma_{\rm out}$,

$$
\eta(r) - \eta_{\rm sol} = (\eta_{\rm sh}-\eta_{\rm sol})\big[h_{\rm out}(r) - h_{\rm in}(r)\big] + (\eta_{\rm core}-\eta_{\rm sol})\,h_c(r),
$$

and $F(q)$ is its 3D Fourier transform (homogeneous parts in closed form, the transitions by Gauss–Legendre),
$I = F^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `W_core` | W_core: radius of the homogeneous part of the core | nm | 15 | [0, ∞) |
| 1 | `sigma_core` | σ_core: half width of the core surface | nm | 2 | [0, ∞) |
| 2 | `W_sh` | W_sh: thickness of the homogeneous part of the shell | nm | 10 | [0, ∞) |
| 3 | `sigma_sh,in` | σ_sh,in: half width of the inner shell surface | nm | 2 | [0, ∞) |
| 4 | `D` | D: gap between core surface and inner shell surface | nm | 2 | ℝ |
| 5 | `sigma_out` | σ_out: half width of the outer surface | nm | 3 | [0, ∞) |
| 6 | `eta_core` | η_core: scattering length density of the core | nm⁻² | 1 | ℝ |
| 7 | `eta_shell` | η_shell: scattering length density of the shell | nm⁻² | 0.5 | ℝ |
| 8 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_coreshellmicrogel_plot.svg
:alt: plot of ff_coreshellmicrogel
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `D`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 7.906e+09 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 2.122e+05 |  |
| R_g (Guinier, from I(q) at small q) | 25.61 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.312 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_coreshellmicrogel")
p = f.defaults()[:9]  # [W_core, sigma_core, W_sh, sigma_sh,in, D, sigma_out, eta_core, eta_shell, eta_sol] = [15, 2, 10, 2, 2, 3, 1, 0.5, 0]
q = np.logspace(-2, 0.301, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for W_core = p[0]
```

## History

- 2026-11-23: stable small-q evaluation in the C code.

## References

1. Berndt, I., Pedersen, J. S. & Richtering, W. (2006). Temperature-sensitive core-shell microgel particles with dense shell. Angew. Chem. Int. Ed. 45, 1737–1741. [doi:10.1002/anie.200503888](https://doi.org/10.1002/anie.200503888)
2. Stieger, M., Richtering, W., Pedersen, J. S. & Lindner, P. (2004). Small-angle neutron scattering study of structural changes in temperature sensitive microgel colloids. J. Chem. Phys. 120, 6197–6206. [doi:10.1063/1.1665752](https://doi.org/10.1063/1.1665752)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_fuzzysphere`, {ref}`ff_sphere_with_3_shells`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_coreshellmicrogel` with $\sigma_{core} = \sigma_{sh,in} = \sigma_{out} = 0$ is {ref}`ff_sphere_with_3_shells` with $R_{core} = W_{core}$, $t_1 = D$ ($\eta_{sh1} = \eta_{sol}$), $t_2 = W_{sh}$ ($\eta_{sh2} = \eta_{shell}$), $t_3 = 0$.

The same model in other packages:

- SasView marketplace `sasfit_coreshellmicrogel`: same model
