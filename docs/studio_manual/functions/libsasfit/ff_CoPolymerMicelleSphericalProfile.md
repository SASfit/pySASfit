```{raw} latex
\clearpage
```

(ff_CoPolymerMicelleSphericalProfile)=
# Copolymer micelle with power-law corona profile

`ff_CoPolymerMicelleSphericalProfile` · form factor · plugin `libsasfit`

| | |
|---|---|
| **Function** | `sasfit_ff_CoPolymerMicelleSphericalProfile`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `libsasfit` |
| **SASfit menu** | CopolymerMicelleR^-a (group `libsasfit`) |
| **C source** | `src/libsasfit_ff/sasfit_ff_CoPolymerMicelleSphericalProfile.c` |
| **Python port** | `pysasfit.studio.ports.planar_micelles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Spherical block-copolymer micelle (core radius R_c) with a corona whose density decays as r^(−α), and semiflexible chains with excluded volume for the self-correlation of the corona chains (libsasfit function).

## Sketch

:::{figure} fig/sasfit_manual_R_ma.png
:alt: Volume fraction profile
:width: 340px

Volume fraction profile: compact core (R_core) and a corona decaying as r^(−α) up to R_core + t. (Figure from the SASfit manual.)
:::

## Mathematics

With $N_{\rm agg} = \frac{4\pi}{3}R_c^3/V_c$, $\beta_c = V_c(\rho_c-\rho_{solv})$, $\beta_{sh} = V_{sh}(\rho_{sh}-\rho_{solv})$,
the core amplitude $F_c = \Phi(qR_c)$, the normalised corona amplitude $F_{sh}$ of the profile $r^{-\alpha}$ between
$R_c$ and $R_c + t$ (as {ref}`ff_sphere_r__a_rc`) and the worm-like chain with excluded volume $P_{\rm wlc}(q; L, b)$:

$$
I = N_{\rm agg}^2\beta_c^2F_c^2 + N_{\rm agg}(N_{\rm agg}-1)\beta_{sh}^2F_{sh}^2 + 2N_{\rm agg}^2\beta_c\beta_{sh}F_cF_{sh}
 + N_{\rm agg}\beta_{sh}^2P_{\rm wlc}.
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rc` | R_c: core radius | nm | 8 | (0, ∞) |
| 1 | `Vc` | V_c: volume of one core block | nm³ | 200 | (0, ∞) |
| 2 | `Vsh` | V_sh: volume of one corona block | nm³ | 900 | [0, ∞) |
| 3 | `rho_c` | ρ_c: SLD of the core block | nm⁻² | 1.5 | ℝ |
| 4 | `rho_sh` | ρ_sh: SLD of the corona block | nm⁻² | 0.8 | ℝ |
| 5 | `rho_solv` | ρ_solv: SLD of the solvent | nm⁻² | 0.1 | ℝ |
| 6 | `alpha` | α: exponent of the corona profile r^(−α) | – | 2 | [0, ∞) |
| 7 | `t` | t: corona thickness | nm | 20 | [0, ∞) |
| 8 | `L` | L: contour length of a corona chain | nm | 80 | (0, ∞) |
| 9 | `b` | b: Kuhn length | nm | 8 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_CoPolymerMicelleSphericalProfile_plot.svg
:alt: plot of ff_CoPolymerMicelleSphericalProfile
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 9.522e+07 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 2145 |  |
| R_g (Guinier, from I(q) at small q) | 15.75 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.084 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_CoPolymerMicelleSphericalProfile")
p = f.defaults()[:10]  # [Rc, Vc, Vsh, rho_c, rho_sh, rho_solv, alpha, t, L, b] = [8, 200, 900, 1.5, 0.8, 0.1, 2, 20, 80, 8]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for Rc = p[0]
```

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere_r__a_rc`, {ref}`ff_sphere_chains_rw_`
