```{raw} latex
\clearpage
```

(ff_metalog_clipped_profile)=
(ff_metalog_clipped_profile_PcsCyl)=
(ff_metalog_clipped_profile_PcsPlanar)=
(ff_metalog_log_profile)=
(ff_metalog_log_profile_sphere)=
(ff_metalog_log_profile_PcsCyl)=
(ff_metalog_log_profile_PcsPlanar)=
(ff_metalog_logit_profile)=
(ff_metalog_logit_profile_sphere)=
(ff_metalog_logit_profile_PcsCyl)=
(ff_metalog_logit_profile_PcsPlanar)=
(ff_metalog_clipped_profile_sphere)=
# Radial metalog profiles: sphere, cylinder and planar cross sections

`ff_metalog_clipped_profile_sphere` · form factor · plugin `metalog`

| | |
|---|---|
| **Function** | `sasfit_ff_metalog_clipped_profile_sphere`, `sasfit_ff_metalog_clipped_profile`, `sasfit_ff_metalog_clipped_profile_PcsCyl`, `sasfit_ff_metalog_clipped_profile_PcsPlanar`, `sasfit_ff_metalog_log_profile`, `sasfit_ff_metalog_log_profile_sphere`, `sasfit_ff_metalog_log_profile_PcsCyl`, `sasfit_ff_metalog_log_profile_PcsPlanar`, `sasfit_ff_metalog_logit_profile`, `sasfit_ff_metalog_logit_profile_sphere`, `sasfit_ff_metalog_logit_profile_PcsCyl`, `sasfit_ff_metalog_logit_profile_PcsPlanar`, `_f` (amplitude) |
| **Type** | form factor |
| **Plugin** | `metalog` |
| **SASfit menu** | metalog (clipped) sph-xs (group `ff_plugins_fuzzy_sph`, header `sasfit_metalog.h`) |
| **C source** | `src/plugins/metalog/sasfit_ff_metalog_clipped_profile_sphere.c` |
| **Python port** | `pysasfit.studio.ports.profiles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Scattering of radial density profiles N (1 − F(x)) whose shape is given by a metalog distribution (clipped, log or logit form), for spheres and the cross sections of cylinders and planar layers.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_metalog_clipped_profile_sphere_sketch.svg
:alt: sketch of Radial metalog profiles: sphere, cylinder and planar cross sections
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_metalog_clipped_profile_sphere_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

The distribution is the metalog distribution of {ref}`sd_metalog_clipped` with $b_l = 0$ (C sets p[1] = 0):
`clipped` $Q = M$, `log` $Q = e^M$, `logit` $Q = b_ue^M/(1+e^M)$. For the log and logit forms the profile is $N$
below $x = 0$.

**Radial profiles.** The profile is the complementary distribution function,
$\rho(x) = N\,(1 - F(x))$ for $x < b_u$ and 0 beyond. The transforms return $|A(q)|^2$ with

$$
A(q) = r^d\int\rho(x)\,K(q\,r\,x)\,\mathrm dx,\qquad
K = 4\pi x^2\frac{\sin qx}{qx}\ (\text{sphere}),\quad 2\pi x J_0(qx)\ (\text{PcsCyl}),\quad 2\cos qx\ (\text{PcsPlanar}),
$$

($d$ = 3, 2, 1), computed in the quantile variable, $\mathrm dx = Q'(y)\,\mathrm dy$.

with $r = 1$. `ff_metalog_*_profile` return ρ(x).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: density at the centre | – | 1 | ℝ |
| 1 | `dummy` | unused (lower bound: 0) | – |  | unused |
| 2 | `bu` | b_u: the profile is cut at x = b_u | nm | 30 | (0, ∞) |
| 3 | `dummy` | unused | – |  | unused |
| 4 | `a1` | a1: metalog coefficient 1 | – | 10 | ℝ |
| 5 | `a2` | a2: metalog coefficient 2 | – | 1 | ℝ |
| 6 | `a3` | a3: metalog coefficient 3 | – | 1 | ℝ |
| 7 | `a4` | a4: metalog coefficient 4 | – | 1 | ℝ |
| 8 | `a5` | a5: metalog coefficient 5 | – | 1 | ℝ |
| 9 | `a6` | a6: metalog coefficient 6 | – | 1 | ℝ |
| 10 | `a7` | a7: metalog coefficient 7 | – | 1 | ℝ |
| 11 | `a8` | a8: metalog coefficient 8 | – | 1 | ℝ |
| 12 | `a9` | a9: metalog coefficient 9 | – | 1 | ℝ |
| 13 | `a10` | a10: metalog coefficient 10 | – | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_metalog_clipped_profile_sphere_plot.svg
:alt: plot of ff_metalog_clipped_profile_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `a2`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.814e+07 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 10.63 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -7.027 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_metalog_clipped_profile_sphere")
p = f.defaults()[:14]  # [N, dummy, bu, dummy, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10] = [1, 0, 30, 0, 10, 1, 1, 1, 1, 1, 1, 1, 1, 1]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## History

- 2026-11-28: the metalog profile transforms multiplied by the density 1/Q' instead of the Jacobian Q'; the log/logit profiles used F = CDF instead of CDF/N (C fixed).

## References

1. Keelin, T. W. (2016). The metalog distributions. Decision Analysis 13, 243–277. [doi:10.1287/deca.2016.0338](https://doi.org/10.1287/deca.2016.0338)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_metalog_sphere`, {ref}`ff_guwelop_sphere`, {ref}`ff_fgld_profile_sphere`
