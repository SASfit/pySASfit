```{raw} latex
\clearpage
```

(ff_egu_w_l_sphere)=
(ff_w_l_e_sphere)=
(ff_n_l_c_sphere)=
(ff_fgld_sphere)=
# Spheres with T-R{Y}-distributed radii

`ff_fgld_sphere` · form factor · plugin `t_r_y`

| | |
|---|---|
| **Function** | `sasfit_ff_fgld_sphere`, `sasfit_ff_egu_w_l_sphere`, `sasfit_ff_w_l_e_sphere`, `sasfit_ff_n_l_c_sphere` |
| **Type** | form factor |
| **Plugin** | `t_r_y` |
| **SASfit menu** | FGLD-sd of sph. (group `ff_plugins_sd_spheres`, header `sasfit_t_r_y.h`) |
| **C source** | `src/plugins/t_r_y/sasfit_ff_fgld_sphere.c` |
| **Python port** | `pysasfit.studio.ports.profiles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Polydisperse spheres whose radius follows one of the T-R{Y} type distributions of SASfit (FGLD, EGu-W{L}, W-L{E}, N-L{C}), clipped to [b_l, b_u].

## Sketch

:::{image} fig/ff_fgld_sphere_sketch.svg
:alt: sketch of Spheres with T-R{Y}-distributed radii
:width: 360px
:::

## Mathematics

| distribution | parameters p[4..8] | see |
|---|---|---|
| `fgld` | κ, α, β, –, δ' | {ref}`sd_fgld_` |
| `egu_w_l` | k, α, β, c, λ | {ref}`sd_egu_w_l` |
| `w_l_e` | θ, α, β | {ref}`sd_w_l_e_` |
| `n_l_c` | θ, –, –, μ, σ | {ref}`sd_n_l_c_` |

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
| 0 | `N` | N: scale | – | 1 | ℝ |
| 1 | `bl` | b_l: lower bound (egu_w_l: unused) | nm | 0 | [0, ∞) |
| 2 | `bu` | b_u: upper bound | nm | 30 | (0, ∞) |
| 3 | `dim` | dim: exponent of the weight R^(−dim) (fgld, egu_w_l; unused for w_l_e and n_l_c) | – | 0 | ℝ |
| 4 | `kappa` | first distribution parameter (see the table) | – | 1 | ℝ |
| 5 | `alpha` | second distribution parameter | – | 10 | ℝ |
| 6 | `beta` | third distribution parameter | – | 1 | ℝ |
| 7 | `dummy` | fourth distribution parameter | – |  | ℝ |
| 8 | `delta` | fifth distribution parameter | – | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_fgld_sphere_plot.svg
:alt: plot of ff_fgld_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `delta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.820e+07 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 8.772 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.915 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_fgld_sphere")
p = f.defaults()[:9]  # [N, bl, bu, dim, kappa, alpha, beta, dummy, delta] = [1, 0, 30, 0, 1, 10, 1, 0, 0]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
```

## History

- 2026-11-28: egu_w_l_sphere used the upper limit CDF(b_u) instead of CDF(b_u)/N; w_l_e_sphere took its upper limit from the n_l_c quantile (C fixed).

## References

1. Alzaatreh, A., Lee, C. & Famoye, F. (2013). A new method for generating families of continuous distributions. Metron 71, 63–79. (The T-X / T-R{Y} construction.) [doi:10.1007/s40300-013-0007-y](https://doi.org/10.1007/s40300-013-0007-y)
2. Flattened generalized logistic distribution (as cited in the SASfit header). [doi:10.1007/s40745-021-00322-3](https://doi.org/10.1007/s40745-021-00322-3)
3. Exponentiated Gumbel–Weibull{logistic} distribution (as cited in the SASfit header). [doi:10.1007/s40745-022-00373-0](https://doi.org/10.1007/s40745-022-00373-0)
4. T-Lindley{Y} distributions: W-L{E}, N-L{C}, E-L{LL} (as cited in the SASfit header). [doi:10.1186/s40488-021-00127-y](https://doi.org/10.1186/s40488-021-00127-y)
5. Ghitany, M. E., Atieh, B. & Nadarajah, S. (2008). Lindley distribution and its application. Math. Comput. Simul. 78, 493–506. [doi:10.1016/j.matcom.2007.06.007](https://doi.org/10.1016/j.matcom.2007.06.007)
6. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_fgld_profile_sphere`, {ref}`sd_fgld_`
