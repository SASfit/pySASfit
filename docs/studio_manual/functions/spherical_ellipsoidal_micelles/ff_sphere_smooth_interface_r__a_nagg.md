```{raw} latex
\clearpage
```

(ff_sphere_smooth_interface_r__a_nagg)=
# Spherical micelle with r^−α corona and smooth interface

`ff_sphere_smooth_interface_r__a_nagg` · form factor · plugin `spherical_ellipsoidal_micelles`

| | |
|---|---|
| **Function** | `sasfit_ff_sphere_smooth_interface_r__a_nagg` |
| **Type** | form factor |
| **Plugin** | `spherical_ellipsoidal_micelles` |
| **SASfit menu** | sphere_smooth_interface+R^-a_Nagg (group `ff_spherical_micelles`, header `sasfit_spherical_ellipsoidal_micelles.h`) |
| **C source** | `src/plugins/spherical_ellipsoidal_micelles/sasfit_ff_sphere_smooth_interface_r__a_nagg.c` |
| **Python port** | `pysasfit.studio.ports.micelles_worm` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09 (the C code integrates numerically with SASfit's precision setting). |

## Description

Spherical block copolymer micelle with a corona whose radial density decays as a power law r^−α, plus the self term of the chains. Parametrised by the aggregation number and the molecular volume of the core block. The core–corona interface is smeared by a Gaussian of width σ. Absolute scale: I(0) is the squared excess scattering length of the micelle.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_sphere_smooth_interface_r__a_nagg_sketch.svg
:alt: sketch of Spherical micelle with r^−α corona and smooth interface
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_sphere_smooth_interface_r__a_nagg_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

**Model.** $N$ diblock copolymers form a homogeneous core of radius $R$ and a corona whose radial density decays as
$r^{-\alpha}$ between $R$ and $R + t$. With the excess scattering lengths $b_c = V_{\rm core}(\eta_{\rm core}-\eta_{\rm
solv})$ and $b_{sh} = |V_{\rm brush}|(\eta_{\rm brush}-\eta_{\rm solv})$ per molecule:

$$
I(q) = N^2b_c^2\,\Phi^2(qR) + N(N-1)\,b_{sh}^2F_{sh}^2(q) + 2N^2b_cb_{sh}\,\Phi(qR)F_{sh}(q) + N b_{sh}^2P_{\rm ch}(q),
$$

$$
F_{sh}(q) = \frac{\int_R^{R+t} r^{2-\alpha}\,\frac{\sin qr}{qr}\,\mathrm dr}{\int_R^{R+t} r^{2-\alpha}\,\mathrm dr} .
$$

$\alpha = 0$ is a homogeneous shell (then $F_{sh}$ is the shell amplitude
$[(R+t)^3\Phi(q(R+t)) - R^3\Phi(qR)]/[(R+t)^3-R^3]$, checked to $4\cdot10^{-14}$), $\alpha = 4/3$ the profile of a star
polymer (Daoud–Cotton), $\alpha = 2$ a stretched polyelectrolyte brush. $F_{sh}$ is integrated by Gauss–Legendre on
panels of at most 1.5 rad phase (Gauss–Jacobi with the weight $r^{2-\alpha}$ near $r = 0$ when $R = 0$).

**Chain term.** The self term of the corona chains: exvol = 0 the worm-like chain of Pedersen & Schurtenberger
(contour length $L$, Kuhn length $b$) without, exvol = 1 with excluded volume; exvol ≥ 2 the generalized Gaussian coil,
then the two parameters are read as $R_g$ and the Flory exponent $\nu$. The chain term and the smooth density profile
are not coupled: the profile describes the corona as a whole, the chain term the fluctuations at high $q$.

**Special cases.** $V_{\rm brush} < 0$ returns only $N b_{sh}^2 P_{\rm ch}$; $N < 1$ drops the corona interference term;
$t = 0$ or $b_{sh} = 0$ leaves the core. $\alpha \ge 3$ requires $R > 0$.

**Forward scattering.** $I(0) = N^2(b_c + b_{sh})^2$ (checked numerically).

**Parametrisation N_agg, V_core.** $R = \big(3NV_{\rm core}/(4\pi(1-x_{\rm solv}))\big)^{1/3}$.

**Smooth interface.** The core and the corona amplitudes are multiplied by $\exp(-q^2\sigma^2/2)$, which smears the
radial profile with a Gaussian of width $\sigma$ (convolution in real space): $\Phi \to \Phi\,e^{-q^2\sigma^2/2}$,
$F_{sh} \to F_{sh}\,e^{-q^2\sigma^2/2}$; the chain term is unchanged. $\sigma = 0$ is sphere+R^-a_Nagg (checked).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N_agg` | N_agg: aggregation number (molecules per micelle) | – | 50 | [0, ∞) |
| 1 | `V_core` | V_core: molecular volume of the core block | nm³ | 400 | (0, ∞) |
| 2 | `V_brush` | V_brush: molecular volume of the corona block (< 0: only the chain term) | nm³ | 400 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core block | [η] | 6 | (-∞, ∞) |
| 4 | `eta_brush` | η_brush: scattering length density of the corona block | [η] | 1 | (-∞, ∞) |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | [η] | 0 | (-∞, ∞) |
| 6 | `alpha` | α: exponent of the corona profile r^−α (0 shell, 4/3 star, 2 polyelectrolyte) | – | 2 | [0, ∞) |
| 7 | `t` | t: thickness of the corona | nm | 5 | [0, ∞) |
| 8 | `L/Rg` | L: contour length of a chain (exvol ≥ 2: R_g of the chain) | nm | 40 | (0, ∞) |
| 9 | `b/nu` | b: Kuhn length (exvol ≥ 2: Flory exponent ν) | nm / – | 4 | [0, ∞) |
| 10 | `xsolv_core` | xsolv_core: volume fraction of solvent in the core | – | 0 | [0, 1) |
| 11 | `exvol` | exvol: chain term, 0 worm without, 1 with excluded volume, ≥ 2 generalized Gaussian coil | – | 0 | [0, ∞) |
| 12 | `sigma` | σ: width of the smooth core–corona interface | nm | 1 | [0, ∞) |

The plots and numbers below use the defaults with `eta_core` = 0, `t` = 15.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_sphere_smooth_interface_r__a_nagg_plot.svg
:alt: plot of ff_sphere_smooth_interface_r__a_nagg
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 4.000e+08 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 24.54 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.263 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_sphere_smooth_interface_r__a_nagg")
p = f.defaults()[:13]  # [N_agg, V_core, V_brush, eta_core, eta_brush, eta_solv, alpha, t, L/Rg, b/nu, xsolv_core, exvol, sigma] = [50, 400, 400, 6, 1, 0, 2, 5, 40, 4, 0, 0, 1]
p[3] = 0  # eta_core, as in the plots
p[7] = 15  # t, as in the plots
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- The intensity is that of one micelle (multiply by the number density).
- The plots use η_core = η_solv = 0 (core contrast-matched) and t = 15 nm, so that the corona is visible; with the default η_core = 6 the core dominates.
- The model is not covered by the scattering equations of pySEBpolymers: the corona is a smooth density profile, not a set of grafted chains (for Gaussian chains grafted on the core surface see sphere+chains(RW), which pySEB reproduces exactly).
- The chain term is not consistent with the profile (the chains in a power-law corona are stretched); it only adds the high-q blob scattering.

## History

- 2026-12-11: implemented (the C function was a stub).
- 2026-12-19: header documented.

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere_r__a`, {ref}`ff_sphere_r__a_rc`, {ref}`ff_sphere_r__a_nagg`, {ref}`ff_sphere_2nd_r__a_rc`, {ref}`ff_sphere_chains_rw_`
