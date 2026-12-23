```{raw} latex
\clearpage
```

(ff_metaloglog_sphere)=
(ff_metaloglogit_sphere)=
(ff_metalog_sphere)=
# Spheres with metalog-distributed radii

`ff_metalog_sphere` · form factor · plugin `metalog`

| | |
|---|---|
| **Function** | `sasfit_ff_metalog_sphere`, `sasfit_ff_metaloglog_sphere`, `sasfit_ff_metaloglogit_sphere` |
| **Type** | form factor |
| **Plugin** | `metalog` |
| **SASfit menu** | metalog (clipped) sd of sph (group `ff_plugins_sd_spheres`, header `sasfit_metalog.h`) |
| **C source** | `src/plugins/metalog/sasfit_ff_metalog_sphere.c` |
| **Python port** | `pysasfit.studio.ports.profiles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Polydisperse spheres whose radius follows Keelin's metalog distribution (unbounded, log or logit form), defined by its quantile function, with an additional weight R^(−α).

## Sketch

:::{image} fig/ff_metalog_sphere_sketch.svg
:alt: sketch of Spheres with metalog-distributed radii
:width: 360px
:::

## Mathematics

**Metalog quantile.** With $L = \ln\frac{y}{1-y}$ and $c = y - \frac12$,
$M(y) = a_1 + a_2L + a_3cL + a_4c + a_5c^2 + a_6c^2L + a_7c^3 + a_8c^3L + a_9c^4 + a_{10}c^4L$, and
$Q = M$ (`metalog`, clipped to $[b_l, b_u]$), $Q = b_l + e^{M}$ (`metaloglog`) or
$Q = (b_l + b_ue^M)/(1+e^M)$ (`metaloglogit`), see {ref}`sd_metalog_clipped`.

**Size-distributed spheres.** The radius is distributed with the quantile function $R(y) = Q(y)$, and each sphere is
weighted with $R^{-\alpha}$:

$$
I(q) = N\int_{y_0}^{y_1} R(y)^{6-\alpha}\Big(\frac{4\pi}{3}\Phi\big(qR(y)\big)\Big)^2\mathrm dy,\qquad y_0 = F(b_l),\ y_1 = F(b_u),
$$

i.e. the size average in the probability variable $y$, which needs no density. The integrals run on panels
equidistant in $R$ (half a period π/q of the kernel) with tanh-sinh nodes in y (end-point singularities of Q').

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: scale (density at the centre) | – | 1 | ℝ |
| 1 | `bl` | b_l: lower bound of the radius | nm | 0 | [0, ∞) |
| 2 | `bu` | b_u: upper bound of the radius | nm | 30 | (0, ∞) |
| 3 | `alpha` | α: exponent of the weight R^(−α) | – | 0 | ℝ |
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

:::{image} fig/ff_metalog_sphere_plot.svg
:alt: plot of ff_metalog_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `a2`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 7.543e+07 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 13.54 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.02 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_metalog_sphere")
p = f.defaults()[:14]  # [N, bl, bu, alpha, a1, a2, a3, a4, a5, a6, a7, a8, a9, a10] = [1, 0, 30, 0, 10, 1, 1, 1, 1, 1, 1, 1, 1, 1]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
```

## Notes

- Q must increase for the coefficients chosen (see the metalog size distribution).
- metaloglog_sphere has no upper bound (p[2] unused); metaloglogit_sphere integrates over all y.

## History

- 2026-11-28: metaloglog_sphere never stored q (stale q) (C fixed).

## References

1. Keelin, T. W. (2016). The metalog distributions. Decision Analysis 13, 243–277. [doi:10.1287/deca.2016.0338](https://doi.org/10.1287/deca.2016.0338)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sd_metalog_clipped`, {ref}`ff_metalog_clipped_profile_sphere`
