```{raw} latex
\clearpage
```

(ff_rod_exp_nagg)=
# Rod-like micelle with exponential corona (n_agg, V_core)

`ff_rod_exp_nagg` · form factor · plugin `local_cyl_micelle`

| | |
|---|---|
| **Function** | `sasfit_ff_rod_exp_nagg`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `local_cyl_micelle` |
| **SASfit menu** | rod_exp_nagg (group `ff_local_cyl_micelles`, header `sasfit_local_cyl_micelle.h`) |
| **C source** | `src/plugins/local_cyl_micelle/sasfit_ff_rod_exp_nagg.c` |
| **Python port** | `pysasfit.studio.ports.cyl_micelles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Rod-like micelle with exponential corona (block copolymer micelle with a long cylindrical core and an exponentially varying corona), parametrised by the chains per surface area and the molecular volume of the core block (the core radius follows). Absolute scale: I(0) is the squared excess scattering length of the micelle.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_rod_exp_nagg_sketch.svg
:alt: sketch of Rod-like micelle with exponential corona (n_agg, V_core)
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_rod_exp_nagg_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

**Cross section with a radial corona profile.** The corona has the normalised radial density $\varphi(r)$ between
$R$ and $r_{\max}$, with the amplitude

$$
F_{sh}(q) = \frac{\int_R^{r_{\max}}\varphi(r)\,J_0(qr)\,r\,\mathrm dr}{\int_R^{r_{\max}}\varphi(r)\,r\,\mathrm dr}
$$

(Gauss–Legendre on panels of at most 1.5 rad phase), and

$$
P_{cs} = N^2b_c^2\Big[\frac{2J_1(qR)}{qR}\Big]^2 + N(N-1)\,b_{sh}^2F_{sh}^2 + 2N^2b_cb_{sh}\frac{2J_1(qR)}{qR}F_{sh},
\qquad I = P_{\rm rod}(qH)\,P_{cs} + N b_{sh}^2P_{\rm self}(q).
$$

$P_{\rm rod}(x) = 2\,\mathrm{Si}(x)/x - \sin^2(x/2)/(x/2)^2$ is the thin-rod form factor of the micelle axis
(length $H \gg R$; series below $qH = 0.5$).

**Exponential profile.** With $s = (r-R)/t$, $\varphi(R) = 1$ and $\varphi(R+t) = r_o$:

$$
\varphi = r_o + (1-r_o)(1-s)\,e^{-\alpha s}\quad(\alpha \ge 0),\qquad
\varphi = 1 + (r_o-1)\,s\,e^{(1-s)\alpha}\quad(\alpha < 0),
$$

for $0 \le s \le 1$ ($\alpha > 0$ concave decay, $\alpha < 0$ a profile that increases towards the outer edge for
$r_o > 1$). The self term is the thin rod of length $t$, $P_{\rm self} = P_{\rm rod}(qt)$. This model has no solvent
fraction in the core.

**Parametrisation n_agg, V_core.** The chains per mantle area $n_{\rm agg}$ and the molecular volume of the core
block fix the core radius, $R = 2n_{\rm agg}V_{\rm core}/(1-x_{\rm solv})$, and $N = 2\pi RHn_{\rm agg}$.

**Forward scattering.** $I(0) = N^2(b_c + b_{sh})^2$ ($F_{sh}(0) = P_{\rm self}(0) = P_{\rm rod}(0) = 1$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `n_agg` | n_agg: chains per core (mantle) surface area | nm⁻² | 0.02 | [0, ∞) |
| 1 | `V_core` | V_core: molecular volume of the core block | nm³ | 300 | (0, ∞) |
| 2 | `V_brush` | V_brush: molecular volume of the corona block | nm³ | 800 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core block | [η] | 1.5 | (-∞, ∞) |
| 4 | `eta_brush` | η_brush: scattering length density of the corona block | [η] | 0.8 | (-∞, ∞) |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | [η] | 0.1 | (-∞, ∞) |
| 6 | `ro` | r_o: corona density at R + t relative to the one at R | – | 0.3 | [0, ∞) |
| 7 | `t` | t: corona thickness | nm | 10 | [0, ∞) |
| 8 | `alpha` | α: decay parameter of the profile (sign selects the form) | – | 1 | (-∞, ∞) |
| 9 | `H` | H: length of the rod | nm | 100 | (0, ∞) |

The plots and numbers below use the defaults with `eta_core` = 0.1.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_rod_exp_nagg_plot.svg
:alt: plot of ff_rod_exp_nagg
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 7.131e+09 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 4.524e+04 |  |
| R_g (Guinier, from I(q) at small q) | 35.28 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -0.9626 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_rod_exp_nagg")
p = f.defaults()[:10]  # [n_agg, V_core, V_brush, eta_core, eta_brush, eta_solv, ro, t, alpha, H] = [0.02, 300, 800, 1.5, 0.8, 0.1, 0.3, 10, 1, 100]
p[3] = 0.1  # eta_core, as in the plots
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for n_agg = p[0]
```

## Notes

- The intensity is that of one micelle (multiply by the number density).
- The plots use η_core = η_solv (core contrast-matched), so that the corona is visible.
- For the rods only the mantle carries chains; the caps are neglected (H ≫ R).

## History

- 2026-12-11: implemented as plugin (port of the libsasfit function of the same model).

## References

1. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
2. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_rod_exp`, {ref}`ff_rod_exp_rc`, {ref}`ff_sphere_chains_rw_`, {ref}`ff_cylinder`
