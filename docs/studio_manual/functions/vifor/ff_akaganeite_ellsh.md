```{raw} latex
\clearpage
```

(ff_akaganeite_ellsh)=
# Akaganeite core-shell spheroid in H₂O/D₂O

`ff_akaganeite_ellsh` · form factor · plugin `vifor`

| | |
|---|---|
| **Function** | `sasfit_ff_akaganeite_ellsh` |
| **Type** | form factor |
| **Plugin** | `vifor` |
| **SASfit menu** | Akaganeite_ellsh (group `ff_user1`, header `sasfit_vifor.h`) |
| **C source** | `src/plugins/vifor/sasfit_ff_akaganeite_ellsh.c` |
| **Python port** | `pysasfit.studio.ports.aniso` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Contrast-variation model for akaganeite (β-FeOOH) nanoparticles: a core-shell spheroid whose core and shell SLDs follow from their H and D values and the D₂O content of the solvent, with exchangeable solvent fractions.

## Sketch

:::{figure} fig/sasfit_Ellipsoid_ellipsoidalShell.png
:alt: Core-shell spheroid in section
:width: 360px

Core-shell spheroid in section: core semi-axes R_p (polar) and R_e (equatorial), shell thickness t; rotation about the polar axis. (Figure from the SASfit manual.)
:::

## Mathematics

$\eta_{\rm solv} = (D\,\eta_{D_2O} + (100-D)\eta_{H_2O})/100$ with $\eta_{D_2O} = 6.3884\cdot10^{10}$,
$\eta_{H_2O} = -0.56096\cdot10^{10}$ cm⁻²; $\eta_{sh}$ and $\eta_{c}$ interpolate their H and D values in the same
way, and the core SLD is the mixture $\frac{x_{cc}}{x_{cc}+x_{csh}}\eta_c + \frac{x_{csh}}{x_{cc}+x_{csh}}\eta_{sh}$.
The intensity is {ref}`ff_ellipsoidal_shell_0` (`_2` version) with $R_p = rR_{\rm polar}$, $R_e = rR_{\rm equatorial}$,
shell t, the SLDs above and the solvent fractions $x_{c,solv}$, $x_{sh,solv}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_polar` | R_polar: polar radius relative to r | – | 3 | (0, ∞) |
| 1 | `R_equatorial` | R_equatorial: equatorial radius relative to r | – | 1 | (0, ∞) |
| 2 | `t` | t: shell thickness | nm | 5 | [0, ∞) |
| 3 | `r` | r: length scale (radii = r·R) | nm | 10 | (0, ∞) |
| 4 | `etacore_H` | η_core,H: core SLD in H₂O | cm⁻² | 3.000e+10 | ℝ |
| 5 | `etacore_D` | η_core,D: core SLD in D₂O | cm⁻² | 3.500e+10 | ℝ |
| 6 | `etash_H` | η_sh,H: shell SLD in H₂O | cm⁻² | 1.000e+10 | ℝ |
| 7 | `etash_D` | η_sh,D: shell SLD in D₂O | cm⁻² | 4.000e+10 | ℝ |
| 8 | `D2O` | D₂O: D₂O content of the solvent | % | 100 | [0, 100] |
| 9 | `xc_c` | x_c,c: core material fraction in the core | – | 1 | [0, ∞) |
| 10 | `xc_sh` | x_c,sh: shell material fraction in the core | – | 0 | [0, ∞) |
| 11 | `xc_solv` | x_c,solv: solvent fraction in the core | – | 0 | [0, 1] |
| 12 | `xsh_solv` | x_sh,solv: solvent fraction in the shell | – | 0.3 | [0, 1] |

Conditions between parameters (checked before evaluation):

- error if `xc_c + xc_sh > 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_akaganeite_ellsh_plot.svg
:alt: plot of ff_akaganeite_ellsh
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `D2O`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 4.961e+29 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 17.61 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.614 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_akaganeite_ellsh")
p = f.defaults()[:13]  # [R_polar, R_equatorial, t, r, etacore_H, etacore_D, etash_H, etash_D, D2O, xc_c, xc_sh, xc_solv, xsh_solv] = [3, 1, 5, 10, 3.000e+10, 3.500e+10, 1.000e+10, 4.000e+10, 100, 1, 0, 0, 0.3]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
```

## Notes

- The SLDs are in cm⁻² as in the C plugin; the intensity scale follows from these units.

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ellipsoidal_shell_0`
