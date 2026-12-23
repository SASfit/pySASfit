```{raw} latex
\clearpage
```

(ff_beads_helix)=
(ff_fan_helix)=
(ff_round_helix)=
# Helices: two round strands, beads, fan blades

`ff_round_helix` · form factor · plugin `helix`

| | |
|---|---|
| **Function** | `sasfit_ff_round_helix`, `sasfit_ff_beads_helix`, `sasfit_ff_fan_helix`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `helix` |
| **SASfit menu** | helix with round XS (group `ff_plugins_helix`, header `sasfit_helix.h`) |
| **C source** | `src/plugins/helix/sasfit_ff_round_helix.c` |
| **Python port** | `pysasfit.studio.ports.helix` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Randomly oriented helical particles (Pringle & Schmidt): two helical strands with circular cross sections (round_helix), beads on a helix (beads_helix) and two wound blades (fan_helix); e.g. helical polymers, fibres and protein assemblies.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_roundhelices1.png
:alt: Cross section
:width: 300px

Cross section: two round strands (radii R₁, R₂, contrasts η₁, η₂) at the distances δ₁, δ₂ from the helix axis, at the angle α. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_cylindrical_obj_round_helices3D.png
:alt: Double helix of pitch P and height H
:width: 240px

Double helix of pitch P and height H. (Figure from the SASfit manual.)
:::

## Mathematics

**Round helix:**

$$
I \propto \sum_n\varepsilon_n\big|\beta_1J_n(\delta_1Q_n)\Lambda(r_1Q_n) + \beta_2J_n(\delta_2Q_n)\Lambda(r_2Q_n)e^{in\alpha}\big|^2
$$

($\beta_i = \pi r_i^2(\eta_i - \eta_{\rm solv})$ per length, $\Lambda(x) = 2J_1(x)/x$), times the thin-rod factor.

**Beads helix** (`ff_beads_helix`: R, D, n, –, –, P, H, η_b, –, η_solv): n beads of radius R per pitch on a helix
of diameter D: $\big(\frac nPV\Delta\eta\Phi(qR)\big)^2\sum_j\varepsilon_jJ_j^2\big(\frac{qD}{2}\sqrt{1-a_j^2}\big)$,
$a_j = 2\pi j/(qP)$.

**Fan helix** (`ff_fan_helix`: R, a, ω, φ, –, P, H, η_h, –, η_solv): two blades (annular sectors from aR to R of
opening ω, separated by φ) wound with pitch P; the radial Bessel integrals $\int_{aR}^R rJ_n(\kappa_nr)\,\mathrm dr$
by Gauss–Legendre.

All helices have pitch P and height H; the infinite-helix factor π/(qH) is replaced by the finite thin-rod factor
$H^2\big[2\,\mathrm{Si}(qH)/(qH) - \mathrm{sinc}^2(qH/2)\big]$. The layer-line sums run over
$n < qP/(2\pi)$ with $Q_n^2 = q^2 - (2\pi n/P)^2$ and $\varepsilon_0 = 1$, $\varepsilon_{n>0} = 2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `r1` | r₁: radius of strand 1 | nm | 0.5 | [0, ∞) |
| 1 | `delta_1` | δ₁: helix radius of strand 1 | nm | 1.5 | [0, ∞) |
| 2 | `r2` | r₂: radius of strand 2 | nm | 0.5 | [0, ∞) |
| 3 | `delta_2` | δ₂: helix radius of strand 2 | nm | 1.5 | [0, ∞) |
| 4 | `alpha` | α: phase shift of strand 2 | deg | 180 | ℝ |
| 5 | `P` | P: pitch | nm | 5 | (0, ∞) |
| 6 | `H` | H: height | nm | 50 | (0, ∞) |
| 7 | `eta_1` | η₁: contrast of strand 1 | nm⁻² | 1 | ℝ |
| 8 | `eta_2` | η₂: contrast of strand 2 | nm⁻² | 1 | ℝ |
| 9 | `eta_solv` | η_solv | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_round_helix_plot.svg
:alt: plot of ff_round_helix
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `P`.

:::{figure} fig/ff_round_helix_cmp.svg
:alt: Round, beads and fan helix with their default parameters.
:width: 560px

Round, beads and fan helix with their default parameters.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6169 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 78.54 |  |
| R_g (Guinier, from I(q) at small q) | 14.56 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.98 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_round_helix")
p = f.defaults()[:10]  # [r1, delta_1, r2, delta_2, alpha, P, H, eta_1, eta_2, eta_solv] = [0.5, 1.5, 0.5, 1.5, 180, 5, 50, 1, 1, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for r1 = p[0]
```

## History

- 2026-11-24: beads_helix and fan_helix carried an extra factor H²; round_helix dropped the n = 0 term at q = 0, fan_helix returned 0 and beads_helix NaN there (C fixed).

## References

1. Pringle, O. A. & Schmidt, P. W. (1971). Small-angle X-ray scattering from helical macromolecules. J. Appl. Cryst. 4, 290–293. [doi:10.1107/S002188987100699X](https://doi.org/10.1107/S002188987100699X)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_superhelices_straight`, {ref}`ff_supertoroid_helix_opo`, {ref}`ff_js_ideal_helix`

Cross-checked relations (regression tests of pySASfit):

- A long {ref}`ff_js_ideal_helix` (L = H, b = $\eta V_{bead}$) and {ref}`ff_beads_helix` agree to 1 % below the first layer line, q < 2π/P.
