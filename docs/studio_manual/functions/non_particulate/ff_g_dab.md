```{raw} latex
\clearpage
```

(ff_debye_anderson_brumberger)=
(ff_def_g_dab)=
(ff_hankel_gdab_)=
(ff_hankel2_gdab)=
(ff_g_dab)=
# Generalised Debye–Anderson–Brumberger model

`ff_g_dab` · form factor · plugin `non_particulate`

| | |
|---|---|
| **Function** | `sasfit_ff_g_dab`, `sasfit_ff_debye_anderson_brumberger`, `sasfit_ff_def_g_dab`, `sasfit_ff_hankel_gdab_`, `sasfit_ff_hankel2_gdab` |
| **Type** | form factor |
| **Plugin** | `non_particulate` |
| **SASfit menu** | gDAB (group `ff_non-particulate`, header `sasfit_non_particulate.h`) |
| **C source** | `src/plugins/non_particulate/sasfit_ff_g_dab.c` |
| **Python port** | `pysasfit.studio.ports.nonparticulate` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Scattering of a random two-phase medium whose correlation function is a Matérn function, e^{−r/ξ} for H = 1/2 (DAB, sharp interfaces, Porod q⁻⁴), with the Hurst exponent H controlling the high-q slope q^{−(3+2H)}.

## Sketch

:::{image} fig/ff_g_dab_sketch.svg
:alt: sketch of Generalised Debye–Anderson–Brumberger model
:width: 360px
:::

## Mathematics

$$
I(q) = \pi^3\Big[(2\xi)^3\,\frac{\Gamma(H+3/2)}{\Gamma(H)}\,\eta\Big]^2\frac{1}{(1 + q^2\xi^2)^{3/2+H}},
$$

the Fourier transform of $\gamma(r) \propto (r/\xi)^H K_H(r/\xi)$. For H = 1/2 it is the DAB law
`ff_debye_anderson_brumberger`,

$$
I(q) = \frac{\big(\pi\eta(2\xi)^3\big)^2}{(1 + q^2\xi^2)^2},\qquad \gamma(r) = e^{-r/\xi}.
$$

**Deformed.** `ff_def_g_dab` (p[2] = ε) averages the generalised DAB law of a medium stretched affinely along one
axis by ε over random orientations, $I = \int_0^1 I_{\rm gDAB}\big(q\sqrt{1 + (\varepsilon^2-1)u^2}\big)\,\mathrm du$.

**Hankel tests.** `ff_hankel_gdab_` returns $(G(r) - G(0))/2\pi$ with the 2D Hankel transform
$G(r) = \int_0^\infty J_0(qr)\,I_{\rm gDAB}(q)\,q\,\mathrm dq$ (closed form
$\propto (r/\xi)^{H+1/2}K_{H+1/2}(r/\xi)$; abscissa r); `ff_hankel2_gdab` transforms back and returns $I_{\rm gDAB}(q)$
itself. Both test SASfit's numerical Hankel transform.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `xi` | ξ: correlation length | nm | 5 | [0, ∞) |
| 1 | `H` | H: Hurst exponent (H = 1/2: DAB model) | – | 0.5 | (−3/2, ∞) |
| 2 | `dummy` | unused (def_g_dab: affine stretch ε) | – |  | unused |
| 3 | `eta` | η: contrast | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_g_dab_plot.svg
:alt: plot of ff_g_dab
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `H`.

:::{figure} fig/ff_g_dab_eps.svg
:alt: ff_def_g_dab for stretch ratios ε = 0.5, 1, 3 (default ξ, H, η).
:width: 560px

ff_def_g_dab for stretch ratios ε = 0.5, 1, 3 (default ξ, H, η).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 9.870e+06 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 12.25 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.9 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_g_dab")
p = f.defaults()[:4]  # [xi, H, dummy, eta] = [5, 0.5, 0, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Debye, P., Anderson, H. R. & Brumberger, H. (1957). Scattering by an inhomogeneous solid. II. The correlation function and its application. J. Appl. Phys. 28, 679–683. [doi:10.1063/1.1722830](https://doi.org/10.1063/1.1722830)
2. Andersson, R., van Heijkamp, L. F., de Schepper, I. M. & Bouwman, W. G. (2008). Analysis of spin-echo small-angle neutron scattering measurements. Journal of Applied Crystallography 41, 868–885. [doi:10.1107/s0021889808026770](https://doi.org/10.1107/s0021889808026770)
3. Hunter, M., Backman, V., Popescu, G., Kalashnikov, M., Boone, C. W., Wax, A. et al. (2006). Tissue Self-Affinity and Polarized Light Scattering in the Born Approximation: A New Model for Precancer Detection. Physical Review Letters 97, 138102. [doi:10.1103/physrevlett.97.138102](https://doi.org/10.1103/physrevlett.97.138102)
4. Klimeš, L. (2002). Correlation Functions of Random Media. Pure and Applied Geophysics 159, 1811–1831. [doi:10.1007/s00024-002-8710-2](https://doi.org/10.1007/s00024-002-8710-2)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_dab_epsilon`, {ref}`ff_gz_generalized_dab`, {ref}`ff_ornstein_zernike`

The same model in other packages:

- Jscatter `ff.DAB` (for `ff_debye_anderson_brumberger`): same up to the scale
