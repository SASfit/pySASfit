```{raw} latex
\clearpage
```

(ff_msas_polydisp_spheres)=
(ff_msas_gdab)=
(ff_msas_ggc)=
(ff_msas_spheres)=
# Multiple small-angle scattering (MSANS)

`ff_msas_spheres` · form factor · plugin `msans`

| | |
|---|---|
| **Function** | `sasfit_ff_msas_spheres`, `sasfit_ff_msas_polydisp_spheres`, `sasfit_ff_msas_gdab`, `sasfit_ff_msas_ggc` |
| **Type** | form factor |
| **Plugin** | `msans` |
| **SASfit menu** | MSAS Spheres (group `ff_msas`, header `sasfit_msans.h`) |
| **C source** | `src/plugins/msans/sasfit_ff_msas_spheres.c` |
| **Python port** | `pysasfit.studio.ports.magnetic_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Small-angle scattering including multiple scattering, for samples with a large scattering probability (e.g. large particles in very small-angle or USANS experiments): the measured distribution is the Hankel transform of the exponentiated projected correlation function. Models: monodisperse spheres (ff_msas_spheres), log-normally distributed spheres, the generalised DAB model and the generalised Gaussian coil.

## Sketch

:::{image} fig/ff_msas_spheres_sketch.svg
:alt: sketch of Multiple small-angle scattering (MSANS)
:width: 360px
:::

## Mathematics

With the normalised projected correlation function $g(z) = [G(z) - G(0)]/G(0)$ of the SESANS functions
({ref}`ff_gz_sphere`), $\tau = \Sigma_t t$ and $k_0 = 2\pi/\lambda$, the C code computes

$$
I(q) = \frac{1}{2\pi t}\int_0^{z_{\max}} k_0^2\Big[\exp\Big(\frac{\tau\,g(z)}{k_0^2}\Big) - \exp\Big(-\frac{\tau}{k_0^2}\Big)\Big]
J_0(qz)\,z\,\mathrm dz,
$$

the multiple-scattering distribution of Schelten & Schmatz minus the unscattered beam. $z_{\max} = 2R$ for spheres
(2 × the upper radius of the log-normal range for polydisperse spheres); for gDAB and gGC the integral runs until
$|g(z) + 1| < 10^{-17}$. For a small exponent the result is proportional to single scattering; with increasing τ
the distribution broadens and its shape changes.

| function | g(z) from |
|---|---|
| `ff_msas_spheres` | `ff_gz_sphere` |
| `ff_msas_polydisp_spheres` | number-weighted log-normal average of the sphere G(z) (range as find_LogNorm_int_range(4, μ, σ)) |
| `ff_msas_gdab` | `ff_gz_generalized_dab` |
| `ff_msas_ggc` | `ff_gz_ggc` |

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R (μ for the log-normal, ξ for gDAB, R_g for gGC): size parameter | nm | 500 | (0, ∞) |
| 1 | `dummy` | σ (log-normal width), H (gDAB) or ν (gGC); unused for monodisperse spheres | – |  | (0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `Sigma_t` | Σ_t: total scattering cross section per volume | 1/length | 0.01 | [0, ∞) |
| 4 | `t` | t: sample thickness | length | 1 | (0, ∞) |
| 5 | `lambda` | λ: neutron wavelength | nm | 0.6 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_msas_spheres_plot.svg
:alt: plot of ff_msas_spheres
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Sigma_t`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 176.8 | evaluated at q = 1.000e-07 |
| R_g (Guinier, from I(q) at small q) | 387.3 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.253 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_msas_spheres")
p = f.defaults()[:6]  # [R, dummy, dummy, Sigma_t, t, lambda] = [500, 0, 0, 0.01, 1, 0.6]
q = np.logspace(-4, -1, 200)
I = f.intensity(q, p)
```

## Notes

- The exponent τ g(z)/k₀² of the C code is not dimensionless (k₀² has the unit length⁻²); the textbook form is exp(τ g(z)). Σ_t must therefore be read in the units the C code implies (see sasfit_bugs.md, open decisions).
- The integrals are done in the port with Gauss–Legendre panels no wider than a quarter period of J₀.

## References

1. Schelten, J. & Schmatz, W. (1980). Multiple-scattering treatment for small-angle scattering problems. J. Appl. Cryst. 13, 385–390. [doi:10.1107/S0021889880012356](https://doi.org/10.1107/S0021889880012356)
2. Andersson, R., van Heijkamp, L. F., de Schepper, I. M. & Bouwman, W. G. (2008). Analysis of spin-echo small-angle neutron scattering measurements. J. Appl. Cryst. 41, 868–885. [doi:10.1107/S0021889808026770](https://doi.org/10.1107/S0021889808026770)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_gz_sphere`, {ref}`ff_sphere`
