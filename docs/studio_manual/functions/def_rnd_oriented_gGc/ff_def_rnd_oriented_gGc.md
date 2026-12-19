```{raw} latex
\clearpage
```

(ff_def_rnd_oriented_gGc)=
# Randomly oriented stretched generalized Gaussian coil

`ff_def_rnd_oriented_gGc` · form factor · plugin `def_rnd_oriented_gGc`

| | |
|---|---|
| **Function** | `sasfit_ff_def_rnd_oriented_gGc` |
| **Type** | form factor |
| **Plugin** | `def_rnd_oriented_gGc` |
| **SASfit menu** | stretched random oriented generalized gaussian coil (group `ff_devel`, header `sasfit_def_rnd_oriented_gGc.h`) |
| **C source** | `src/plugins/def_rnd_oriented_gGc/sasfit_ff_def_rnd_oriented_gGc.c` |
| **Python port** | `pysasfit.studio.ports.aniso` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10 (the C code integrates numerically with SASfit's precision setting). |

## Description

Isotropic form factor of coils that are stretched uniaxially (affinely) but whose stretching axes are randomly
oriented, e.g. a stretched polydomain sample or the isotropic part of a deformed sample: the generalized Gaussian coil
with a direction-dependent radius of gyration, averaged over all orientations.

## Sketch

:::{image} fig/ff_def_rnd_oriented_gGc_sketch.svg
:alt: sketch of Randomly oriented stretched generalized Gaussian coil
:width: 360px
:::

## Mathematics

**Affinely deformed coil.** For a Gaussian coil deformed affinely along an axis that makes the angle $\arccos\mu$
with $\mathbf q$, the form factor is the one at rest with the projected radius of gyration

$$
R_g(\mu)^2 = R_{g,p}^2\mu^2 + R_{g,e}^2(1-\mu^2).
$$

Averaged over random orientations of the axis ($\mu$ uniform in $[0, 1]$):

$$
\frac{I}{I_0} = \int_0^1 P_{\rm gGc}\big(q;\,R_g(\mu),\,\nu\big)\,\mathrm d\mu,\qquad
P_{\rm gGc} = \frac1\nu\Big[u^{-\frac1{2\nu}}\gamma\big(\tfrac1{2\nu},u\big) - u^{-\frac1\nu}\gamma\big(\tfrac1\nu,u\big)\Big],
\quad u = \frac{(2\nu+1)(2\nu+2)}{6}q^2R_g(\mu)^2,
$$

the generalized Gaussian coil (Hammouda 1993; $\nu = 1/2$: the Debye function).

**Limits.** $I(0) = I_0$; Guinier radius $R_{g,\rm eff}^2 = \langle R_g(\mu)^2\rangle = (R_{g,p}^2 + 2R_{g,e}^2)/3$; at
large $q$, $I \propto q^{-1/\nu}\,\langle R_g(\mu)^{-1/\nu}\rangle$. For $\nu \ne 1/2$ the affine substitution is a model
assumption.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg_p` | R_g,p: radius of gyration along the stretching axis | nm | 20 | [0, ∞) |
| 1 | `Rg_e` | R_g,e: radius of gyration perpendicular to it | nm | 10 | [0, ∞) |
| 2 | `nu` | Flory exponent ν (1/2 θ solvent) | – | 0.5 | (0, ∞) |
| 3 | `I0` | forward scattering I(0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_def_rnd_oriented_gGc_plot.svg
:alt: plot of ff_def_rnd_oriented_gGc
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Rg_p`.

:::{figure} fig/ff_def_rnd_oriented_gGc_scaled.svg
:alt: Scaled with the Guinier radius, the curves of stretched coils agree at small q and differ in the crossover region
:width: 560px

Scaled with the Guinier radius, the curves of stretched coils agree at small q and differ in the crossover region: the orientation average of stretched coils is broader than a Debye function (ν = 1/2).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 14.14 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.938 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_def_rnd_oriented_gGc")
p = f.defaults()[:4]  # [Rg_p, Rg_e, nu, I0] = [20, 10, 0.5, 1]
q = np.logspace(-3, 0.301, 200)
I = f.intensity(q, p)
```

## Notes

- Equal R_g,p and R_g,e give the generalized Gaussian coil.
- For a uniaxial stretch by λ at constant volume, R_g,p = λR_g and R_g,e = R_g/√λ.
- No amplitude and no volume function.

## History

- 2026-12-19: the parameters of the inner gGc call were uninitialised (its error flag undefined), q was a scratch value in p[MAXPAR−1] of the caller; ν = 0 is rejected; header documented.

## References

1. Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. 106, 87–133. [doi:10.1007/BFb0025862](https://doi.org/10.1007/BFb0025862)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_generalized_gaussian_coil`, {ref}`ff_deformed_generalized_gaussian_chain`
