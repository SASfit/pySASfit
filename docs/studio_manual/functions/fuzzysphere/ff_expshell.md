```{raw} latex
\clearpage
```

(ff_radial_profile_of_expshell)=
(ff_expshell)=
# Core with an exponential shell profile

`ff_expshell` · form factor · plugin `fuzzysphere`

| | |
|---|---|
| **Function** | `sasfit_ff_expshell`, `sasfit_ff_radial_profile_of_expshell`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `fuzzysphere` |
| **SASfit menu** | ExpShell (group `ff_plugins_fuzzy_sph`, header `sasfit_fuzzysphere.h`) |
| **C source** | `src/plugins/fuzzysphere/sasfit_ff_ExpShell.c` |
| **Python port** | `pysasfit.studio.ports.fuzzy` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Homogeneous core with a shell whose solvent fraction changes exponentially between x_in and x_out; α sets the curvature of the transition.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_expshell_sketch.svg
:alt: sketch of Core with an exponential shell profile
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_expshell_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

With $x = (r - R_c)/\Delta R \in [0, 1]$ and $\eta_{\rm in}$, $\eta_{\rm out}$ as for {ref}`ff_linshell`:

$$
\eta(x) = \begin{cases} \eta_{\rm in} + (\eta_{\rm out}-\eta_{\rm in})\,x\,e^{(1-x)\alpha}, & \alpha < 0,\\
\eta_{\rm out} + (\eta_{\rm in}-\eta_{\rm out})(1-x)\,e^{-x\alpha}, & \alpha \ge 0, \end{cases}
$$

$F = (\eta_{\rm core}-\eta_{\rm solv})V(R_c)\Phi(qR_c) + 4\pi\int_{R_c}^{R_c+\Delta R}(\eta(r)-\eta_{\rm solv})\,r^2\,
\frac{\sin qr}{qr}\,\mathrm dr$ (Gauss–Legendre), $I = F^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | R_core: core radius (linshell2: total radius R_tot) | nm | 20 | [0, ∞) |
| 1 | `dR` | ΔR: shell thickness | nm | 10 | [0, ∞) |
| 2 | `eta_core` | η_core: scattering length density of the core | nm⁻² | 1 | ℝ |
| 3 | `eta_sh` | η_sh: scattering length density of the dry shell material | nm⁻² | 1 | ℝ |
| 4 | `x_in_solv` | x_in: solvent fraction in the shell at its inner surface | – | 0 | [0, 1] |
| 5 | `x_out_solv` | x_out: solvent fraction in the shell at its outer surface | – | 1 | [0, 1] |
| 6 | `alpha` | α: shape of the profile (0: linear, > 0 steep near the core, < 0 steep at the outside) | – | 2 | ℝ |
| 7 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_expshell_plot.svg
:alt: plot of ff_expshell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.654e+09 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 5.152e+04 |  |
| R_g (Guinier, from I(q) at small q) | 18.4 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -5.801 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_expshell")
p = f.defaults()[:8]  # [R_core, dR, eta_core, eta_sh, x_in_solv, x_out_solv, alpha, eta_solv] = [20, 10, 1, 1, 0, 1, 2, 0]
q = np.logspace(-2, 0.301, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_core = p[0]
```

## Notes

- The volume function counts the core, the shell and the dry shell material from the integrated solvent profile, as the C code.

## History

- 2026-11-23: the closed form of the C code lost digits at small q (now Gauss–Legendre).

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_linshell`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_expshell` with α = 0 is {ref}`ff_linshell`.
