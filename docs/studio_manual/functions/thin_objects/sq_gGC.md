```{raw} latex
\clearpage
```

(sq_gGC)=
# Generalized Gaussian coil (as structure factor)

`sq_gGC` · structure factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_sq_gGC` |
| **Type** | structure factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | P'(Q): gGC (group `sq_plugins_pprimelocalcylindrical`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_sq_gGC.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Normalised form factor P(q) of the generalized Gaussian coil (Flory exponent ν) with P(0) = 1, for the structure-factor slot.

## Sketch

:::{image} fig/sq_gGC_sketch.svg
:alt: sketch of Generalized Gaussian coil (as structure factor)
:width: 360px
:::

## Mathematics

$$
P(q) = \frac1\nu\Big[U^{-1/(2\nu)}\gamma\Big(\frac{1}{2\nu}, U\Big) - U^{-1/\nu}\gamma\Big(\frac1\nu, U\Big)\Big],
\qquad U = \frac{(2\nu+1)(2\nu+2)}{6}\,q^2R_g^2,
$$

$\gamma$ the lower incomplete gamma function. $\nu = 1/2$ is the Debye function; at large $q$,
$P \propto (qR_g)^{-1/\nu}$. Same function as `ff_generalized_gaussian_coil` with $I_0 = 1$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | R_g: radius of gyration | nm | 50 | (0, ∞) |
| 1 | `nu` | ν: Flory exponent (1/3 collapsed, 1/2 θ, 3/5 good solvent) | – | 0.5 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_gGC_plot.svg
:alt: plot of sq_gGC
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `nu`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 50 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.997 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_gGC")
p = f.defaults()[:2]  # [Rg, nu] = [50, 0.5]
q = np.logspace(-3, 0.301, 200)
I = f.intensity(q, p)
```

## References

1. Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. 106, 87–133.
2. Hammouda, B. (2016). The SANS Toolbox. NIST Center for Neutron Research. [link](http://www.ncnr.nist.gov/staff/hammouda/the_SANS_toolbox.pdf)
3. Hammouda, B. (2012). Small-Angle Scattering From Branched Polymers. Macromolecular Theory and Simulations 21, 372–381. [doi:10.1002/mats.201100111](https://doi.org/10.1002/mats.201100111)
4. Hammouda, B. (2016). Form Factors for Branched Polymers with Excluded Volume. Journal of Research of the National Institute of Standards and Technology 121, 139. [doi:10.6028/jres.121.006](https://doi.org/10.6028/jres.121.006)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_generalized_gaussian_coil`
