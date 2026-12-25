```{raw} latex
\clearpage
```

(sq_p__q___thin_disc)=
# P'(q) of a thin disc

`sq_p__q___thin_disc` · structure factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_sq_p__q___thin_disc` |
| **Type** | structure factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | P'(Q): Thin Disc (group `sq_plugins_pprimelocalplanar`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_sq_p__q___thin_disc.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Form factor factor P'(q) of an infinitely thin disc of radius R (log-normal R), for the decoupling with the cross-section of a plate.

## Sketch

:::{figure} fig/sasfit_anisotropic_ThinDisc.png
:alt: Thin disc
:width: 380px

Thin disc. (Figure from the SASfit manual.)
:::

## Mathematics

$$
P'(q) = \Big\langle (\pi R^2)^2\,\frac{2}{(qR)^2}\Big(1 - \frac{J_1(2qR)}{qR}\Big)\Big\rangle_R,
$$

$P'(0) = \langle(\pi R^2)^2\rangle$, $P' \propto q^{-2}$ for $qR \gg 1$.

**Use.** In SASfit this function sits in the *structure factor* slot: it is the factor $P'(q)$ that multiplies a
cross-section form factor (e.g. `ff_pcs_*` / $P_{cs}(q)$) in the decoupling approximation
$I(q) \approx P'(q)\,P_{cs}(q)$ for objects whose thickness is small compared with their size (Pedersen 1997). It is
not normalised: $P'(0)$ is the square of the length or area of the object.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: disc radius (median) | nm | 50 | [0, ∞) |
| 1 | `dummy` | not used | – |  | unused |
| 2 | `sigma` | σ: width of the log-normal of R | – | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_p__q___thin_disc_plot.svg
:alt: plot of sq_p__q___thin_disc
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 6.169e+07 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 35.36 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.999 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_p__q___thin_disc")
p = f.defaults()[:3]  # [R, dummy, sigma] = [50, 0, 0]
q = np.logspace(-3, 0.301, 200)
I = f.intensity(q, p)
```

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_disc`, {ref}`ff_disc_sd_homoxs`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_p__q___thin_disc` with σ = 0 is {ref}`ff_disc` with η = 1.
- {ref}`ff_disc_sd_homoxs` is {ref}`sq_p__q___thin_disc` (R₀, σ_R₀) times the plate cross section `ff_pcs_homogeneousplate` (t, σ_t, contrast), as coded (decoupling approximation).
