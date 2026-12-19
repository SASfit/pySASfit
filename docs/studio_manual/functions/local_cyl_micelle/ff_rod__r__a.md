```{raw} latex
\clearpage
```

(ff_rod__r__a)=
# Rod-like micelle with r^−α corona (R_core, n_agg)

`ff_rod__r__a` · form factor · plugin `local_cyl_micelle`

| | |
|---|---|
| **Function** | `sasfit_ff_rod__r__a`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `local_cyl_micelle` |
| **SASfit menu** | rod_+R^-a (group `ff_local_cyl_micelles`, header `sasfit_local_cyl_micelle.h`) |
| **C source** | `src/plugins/local_cyl_micelle/sasfit_ff_rod__r__a.c` |
| **Python port** | `pysasfit.studio.ports.cyl_micelles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Rod-like micelle with r^−α corona (block copolymer micelle with a long cylindrical core and an r^−α corona), parametrised by the core radius and the chains per surface area. Absolute scale: I(0) is the squared excess scattering length of the micelle.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_rod__r__a_sketch.svg
:alt: sketch of Rod-like micelle with r^−α corona (R_core, n_agg)
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_rod__r__a_profile.svg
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

**Profile r^−α.** $\varphi(r) = r^{-\alpha}$ for $R \le r \le R + t$. The self term of the corona is the form used in
libsasfit, $P_{\rm self} = \sin(\nu\arctan x)/\big(\nu x(1+x^2)^{\nu/2}\big)$ with $x = qt$, $\nu = 2(1-\alpha)$
($\arctan x/x$ for $\alpha = 1$). It is the average of $\sin(xu)/(xu)$ over the Gamma distribution
$u^\nu e^{-u}/\Gamma(\nu+1)$ and is therefore defined only for $\nu > -1$, i.e. $\alpha < 3/2$: for $\alpha \to 3/2$ it
tends to 1 at all $q$ (no decay), for $\alpha > 3/2$ it grows with $q$. Use $\alpha < 3/2$ (not checked by the code).

**Parametrisation R_core, n_agg.** $N = 2\pi RHn_{\rm agg}$ (chains per mantle area), $V_{\rm core} =
\pi R^2H(1-x_{\rm solv})/N$.

**Forward scattering.** $I(0) = N^2(b_c + b_{sh})^2$ ($F_{sh}(0) = P_{\rm self}(0) = P_{\rm rod}(0) = 1$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | R_core: core radius | nm | 5 | [0, ∞) |
| 1 | `n_agg` | n_agg: chains per core surface area | nm⁻² | 0.02 | [0, ∞) |
| 2 | `V_brush` | V_brush: molecular volume of the corona block | nm³ | 800 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core block | [η] | 1.5 | (-∞, ∞) |
| 4 | `eta_brush` | η_brush: scattering length density of the corona block | [η] | 0.8 | (-∞, ∞) |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | [η] | 0.1 | (-∞, ∞) |
| 6 | `xsolv_core` | xsolv_core: volume fraction of solvent in the core | – | 0 | [0, 1) |
| 7 | `alpha` | α: exponent of the corona profile r^−α | – | 1 | [0, ∞) |
| 8 | `t` | t: corona thickness | nm | 10 | [0, ∞) |
| 9 | `H` | H: length of the rod | nm | 100 | (0, ∞) |

The plots and numbers below use the defaults with `eta_core` = 0.1.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_rod__r__a_plot.svg
:alt: plot of ff_rod__r__a
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.238e+09 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 7854 |  |
| R_g (Guinier, from I(q) at small q) | 31.33 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -0.963 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_rod__r__a")
p = f.defaults()[:10]  # [R_core, n_agg, V_brush, eta_core, eta_brush, eta_solv, xsolv_core, alpha, t, H] = [5, 0.02, 800, 1.5, 0.8, 0.1, 0, 1, 10, 100]
p[3] = 0.1  # eta_core, as in the plots
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_core = p[0]
```

## Notes

- The intensity is that of one micelle (multiply by the number density).
- The plots use η_core = η_solv (core contrast-matched), so that the corona is visible.
- α ≥ 3/2 gives an unphysical self term that does not decay (see the mathematics).
- For the rods only the mantle carries chains; the caps are neglected (H ≫ R).

## History

- 2026-12-11: implemented as plugin (ports of the libsasfit functions of the same model; ROD+R^-a_nagg used the kernel selector of the plain variant in libsasfit, its corona capacity missed R_c^α and F_sh was normalised with the wrong α).

## References

1. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
2. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_rod__r__a_rc`, {ref}`ff_rod__r__a_nagg`, {ref}`ff_sphere_chains_rw_`, {ref}`ff_cylinder`
