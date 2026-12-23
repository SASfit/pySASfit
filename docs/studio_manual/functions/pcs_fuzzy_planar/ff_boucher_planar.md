```{raw} latex
\clearpage
```

(ff_profile_boucher_planar)=
(ff_boucher_planar)=
# Boucher profile of a planar layer

`ff_boucher_planar` · form factor · plugin `pcs_fuzzy_planar`

| | |
|---|---|
| **Function** | `sasfit_ff_boucher_planar`, `sasfit_ff_profile_boucher_planar`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `pcs_fuzzy_planar` |
| **SASfit menu** | Pcs:BoucherPlanar (group `ff_plugins_pcslocalplanar`, header `sasfit_pcs_fuzzy_planar.h`) |
| **C source** | `src/plugins/pcs_fuzzy_planar/sasfit_ff_boucher_planar.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10 (the C code integrates numerically with SASfit's precision setting). |

## Description

Cross-section term of a planar layer with a Boucher density profile across its thickness (homogeneous for α = 2).

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_boucher_planar_sketch.svg
:alt: sketch of Boucher profile of a planar layer
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_boucher_planar_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

**Boucher profile of a planar layer.** Across a layer of thickness $T$:
$\Delta\eta(x) = \Delta\eta\,(1-(2x/T)^2)^{\alpha/2-1}$ for $|x| \le T/2$ ($\alpha = 2$: homogeneous layer). Its
one-dimensional Fourier transform is

$$
F(q) = \Delta\eta\,\sqrt\pi\,\frac{\Gamma(\alpha/2)}{\Gamma((\alpha+1)/2)}\,\frac T2\;
{}_0F_1\!\Big(\frac{\alpha+1}{2};\,-\frac{q^2T^2}{16}\Big),\qquad P(q) = F^2 ,
$$

with $F(0) = \Delta\eta\int\!(1-(2x/T)^2)^{\alpha/2-1}\mathrm dx$; at large $q$, $P \propto q^{-\alpha}$. With
$\sigma_t > 0$ the half thickness is log-normally distributed (median $T/2$). The volume function returns $T$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `t` | T: layer thickness (median for σ_t > 0) | nm | 20 | [0, ∞) |
| 1 | `sigma_t` | σ_t: width of the log-normal thickness distribution | – | 0 | [0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `alpha` | α: profile exponent (> 0) | – | 2.5 | (0, ∞) |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `dummy` | not used | – |  | unused |
| 6 | `dummy` | not used | – |  | unused |
| 7 | `Deta` | Δη: scattering length density contrast at the centre | [η] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_boucher_planar_plot.svg
:alt: plot of ff_boucher_planar
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 305.6 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 20 |  |
| R_g (Guinier, from I(q) at small q) | 9.258 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.537 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_boucher_planar")
p = f.defaults()[:8]  # [t, sigma_t, dummy, alpha, dummy, dummy, dummy, Deta] = [20, 0, 0, 2.5, 0, 0, 0, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for t = p[0]
```

## Notes

- The profile function returns the shape (1 − (2x/T)²)^(α/2−1) without Δη.

## History

- 2026-11-28: boucher_planar_f used T instead of T/2 for σ_t = 0.

## References

1. Boucher, B., Chieux, P., Convert, P. & Tournarie, M. (1983). Small-angle neutron scattering determination of the structure of amorphous Ni63Nb37 and Cu60Ti40 alloys. J. Phys. F: Met. Phys. 13, 1339–1355. [doi:10.1088/0305-4608/13/7/007](https://doi.org/10.1088/0305-4608/13/7/007)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_boucher_cyl`, {ref}`ff_dab_1d`
