```{raw} latex
\clearpage
```

(ff_fgld_profile)=
(ff_fgld_profile_PcsCyl)=
(ff_fgld_profile_PcsPlanar)=
(ff_egu_w_l_profile)=
(ff_egu_w_l_profile_sphere)=
(ff_egu_w_l_profile_PcsCyl)=
(ff_egu_w_l_profile_PcsPlanar)=
(ff_w_l_e_profile)=
(ff_w_l_e_profile_sphere)=
(ff_w_l_e_profile_PcsCyl)=
(ff_w_l_e_profile_PcsPlanar)=
(ff_n_l_c_profile)=
(ff_n_l_c_profile_sphere)=
(ff_n_l_c_profile_PcsCyl)=
(ff_n_l_c_profile_PcsPlanar)=
(ff_fgld_profile_sphere)=
# Radial T-R{Y} profiles: sphere, cylinder and planar cross sections

`ff_fgld_profile_sphere` · form factor · plugin `t_r_y`

| | |
|---|---|
| **Function** | `sasfit_ff_fgld_profile_sphere`, `sasfit_ff_fgld_profile`, `sasfit_ff_fgld_profile_PcsCyl`, `sasfit_ff_fgld_profile_PcsPlanar`, `sasfit_ff_egu_w_l_profile`, `sasfit_ff_egu_w_l_profile_sphere`, `sasfit_ff_egu_w_l_profile_PcsCyl`, `sasfit_ff_egu_w_l_profile_PcsPlanar`, `sasfit_ff_w_l_e_profile`, `sasfit_ff_w_l_e_profile_sphere`, `sasfit_ff_w_l_e_profile_PcsCyl`, `sasfit_ff_w_l_e_profile_PcsPlanar`, `sasfit_ff_n_l_c_profile`, `sasfit_ff_n_l_c_profile_sphere`, `sasfit_ff_n_l_c_profile_PcsCyl`, `sasfit_ff_n_l_c_profile_PcsPlanar`, `_f` (amplitude) |
| **Type** | form factor |
| **Plugin** | `t_r_y` |
| **SASfit menu** | FGLD sph-xs (group `ff_plugins_fuzzy_sph`, header `sasfit_t_r_y.h`) |
| **C source** | `src/plugins/t_r_y/sasfit_ff_fgld_profile_sphere.c` |
| **Python port** | `pysasfit.studio.ports.profiles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Scattering of radial density profiles N (1 − F(x)) with F one of the T-R{Y} type distributions (FGLD, EGu-W{L}, W-L{E}, N-L{C}), for spheres and the cross sections of cylinders and planar layers; the lengths are scaled by r.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_fgld_profile_sphere_sketch.svg
:alt: sketch of Radial T-R{Y} profiles: sphere, cylinder and planar cross sections
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_fgld_profile_sphere_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

| distribution | parameters p[4..8] | see |
|---|---|---|
| `fgld` | κ, α, β, –, δ' | {ref}`sd_fgld_` |
| `egu_w_l` | k, α, β, c, λ | {ref}`sd_egu_w_l` |
| `w_l_e` | θ, α, β | {ref}`sd_w_l_e_` |
| `n_l_c` | θ, –, –, μ, σ | {ref}`sd_n_l_c_` |

**Radial profiles.** The profile is the complementary distribution function,
$\rho(x) = N\,(1 - F(x))$ for $x < b_u$ and 0 beyond. The transforms return $|A(q)|^2$ with

$$
A(q) = r^d\int\rho(x)\,K(q\,r\,x)\,\mathrm dx,\qquad
K = 4\pi x^2\frac{\sin qx}{qx}\ (\text{sphere}),\quad 2\pi x J_0(qx)\ (\text{PcsCyl}),\quad 2\cos qx\ (\text{PcsPlanar}),
$$

($d$ = 3, 2, 1), computed in the quantile variable, $\mathrm dx = Q'(y)\,\mathrm dy$.

with the scale factor $r$ = p[3]. Below $b_l$ the profile is the constant $N(1 - F(b_l))$ (FGLD: added as a
homogeneous plateau of radius $b_l r$); the PcsPlanar functions start at 0. `ff_*_profile` return ρ(x).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | N: scale | – | 1 | ℝ |
| 1 | `bl` | b_l: lower bound (egu_w_l: unused) | nm | 0 | [0, ∞) |
| 2 | `bu` | b_u: upper bound | nm | 30 | (0, ∞) |
| 3 | `r` | r: scale factor of the profile lengths, x → r x | – | 1 | (0, ∞) |
| 4 | `kappa` | first distribution parameter (see the table) | – | 1 | ℝ |
| 5 | `alpha` | second distribution parameter | – | 10 | ℝ |
| 6 | `beta` | third distribution parameter | – | 1 | ℝ |
| 7 | `dummy` | fourth distribution parameter | – |  | ℝ |
| 8 | `delta` | fifth distribution parameter | – | 0 | ℝ |

The plots and numbers below use the defaults with `bu` = 13.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_fgld_profile_sphere_plot.svg
:alt: plot of ff_fgld_profile_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `delta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.514e+07 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 8.459 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -7.855 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_fgld_profile_sphere")
p = f.defaults()[:9]  # [N, bl, bu, r, kappa, alpha, beta, dummy, delta] = [1, 0, 30, 1, 1, 10, 1, 0, 0]
p[2] = 13  # bu, as in the plots
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- The main plot uses b_u = 13 nm; with b_u deep in the tail of the FGLD (F(b_u) < 1 by rounding) the C code evaluates (1 − y) Q'(y) at y = 1.

## History

- 2026-11-28: egu_w_l / w_l_e / n_l_c transforms used N − CDF instead of N (1 − CDF); w_l_e / n_l_c PcsPlanar lacked the factor r; the fgld sphere plateau used (b_l r)² instead of 4π/3 (b_l r)³; w_l_e_profile_PcsCyl returned the pdf (C fixed).

## References

1. Alzaatreh, A., Lee, C. & Famoye, F. (2013). A new method for generating families of continuous distributions. Metron 71, 63–79. (The T-X / T-R{Y} construction.) [doi:10.1007/s40300-013-0007-y](https://doi.org/10.1007/s40300-013-0007-y)
2. Flattened generalized logistic distribution (as cited in the SASfit header). [doi:10.1007/s40745-021-00322-3](https://doi.org/10.1007/s40745-021-00322-3)
3. Exponentiated Gumbel–Weibull{logistic} distribution (as cited in the SASfit header). [doi:10.1007/s40745-022-00373-0](https://doi.org/10.1007/s40745-022-00373-0)
4. T-Lindley{Y} distributions: W-L{E}, N-L{C}, E-L{LL} (as cited in the SASfit header). [doi:10.1186/s40488-021-00127-y](https://doi.org/10.1186/s40488-021-00127-y)
5. Ghitany, M. E., Atieh, B. & Nadarajah, S. (2008). Lindley distribution and its application. Math. Comput. Simul. 78, 493–506. [doi:10.1016/j.matcom.2007.06.007](https://doi.org/10.1016/j.matcom.2007.06.007)
6. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_fgld_sphere`, {ref}`ff_metalog_clipped_profile_sphere`, {ref}`ff_guwelop_sphere`
