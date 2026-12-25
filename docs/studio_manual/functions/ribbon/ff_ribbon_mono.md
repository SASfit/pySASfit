```{raw} latex
\clearpage
```

(ff_ribbon_w_sd)=
(ff_ribbon_mono)=
# Ribbon (thin rectangular strip)

`ff_ribbon_mono` · form factor · plugin `ribbon`

| | |
|---|---|
| **Function** | `sasfit_ff_ribbon_mono`, `sasfit_ff_ribbon_w_sd`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `ribbon` |
| **SASfit menu** | ribbon_mono (group `ff_plugins_polyhedra`, header `sasfit_ribbon.h`) |
| **C source** | `src/plugins/ribbon/sasfit_ff_ribbon_mono.c` |
| **Python port** | `pysasfit.studio.ports.ribbon` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Long ribbon of thickness A, width B and length C (A ≪ B ≪ C) in the decoupling approximation; the ff_ribbon_w_sd version averages over Schulz distributions of A and B.

## Sketch

:::{figure} fig/sasfit_anisotropic_ribbon.png
:alt: Ribbon with C ≫ B ≫ A
:width: 440px

Ribbon with C ≫ B ≫ A. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_anisotropic_ribbonXS.png
:alt: Cross sections of thickness A and width B
:width: 440px

Cross sections of thickness A and width B: rounded edges (left) and rectangular (right). (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = \eta^2C^2P_{\rm rod}(qC)\,(AB)^2j_0^2(qA/2)\,F(qB/2),\qquad
F(x) = {}_1F_2\big(\tfrac12; \tfrac32, 2; -x^2\big) = \frac{J_1(2x) + 2\sum_{k\ge1}J_{2k+1}(2x)}{x},
$$

$P_{\rm rod}(x) = 2\mathrm{Si}(x)/x - \mathrm{sinc}^2(x/2)$; F is the in-plane orientation average of
$\mathrm{sinc}^2(x\cos\varphi)$ (Miller recurrence for the Bessel sum). $I(0) = (\eta ABC)^2$.

**With size distributions** (`ff_ribbon_w_sd`: Schulz distributions of A and B with standard deviations σ_A,
σ_B): $\langle a^2j_0^2(qa/2)\rangle$ in closed form and $\langle b^2F(qb/2)\rangle$ by a non-oscillating integral;
$I(0) = \eta^2C^2(A^2+\sigma_A^2)(B^2+\sigma_B^2)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `A` | A: thickness | nm | 2 | [0, ∞) |
| 1 | `dummy` | unused (w_sd: σ_A) | nm |  | [0, ∞) |
| 2 | `B` | B: width | nm | 20 | [0, ∞) |
| 3 | `dummy` | unused (w_sd: σ_B) | nm |  | [0, ∞) |
| 4 | `C` | C: length | nm | 200 | [0, ∞) |
| 5 | `dummy` | unused | – |  | unused |
| 6 | `eta` | η: contrast | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ribbon_mono_plot.svg
:alt: plot of ff_ribbon_mono
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `B`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6.400e+07 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 8000 |  |
| R_g (Guinier, from I(q) at small q) | 58.18 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.356 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ribbon_mono")
p = f.defaults()[:7]  # [A, dummy, B, dummy, C, dummy, eta] = [2, 0, 20, 0, 200, 0, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for A = p[0]
```

## Notes

- Port notes: C rewritten 2026-11-18 (was sasfit_pfq and the asymptote 2/(qB) for qB/2 > 3); checked with mpmath

## History

- 2026-11-18: the C code used ₁F₂ for qB/2 ≤ 3 and the asymptote 2/(qB) above (errors up to 2.3 %).
- 2026-12-24 (C and Python): peaks_ribbon_w_sd renamed to ff_ribbon_w_sd; the prefix had filed this form factor among the peaks. Old projects with the old name still load.

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_parallelepiped_abc`, {ref}`ff_pcs_homogeneousplate`
