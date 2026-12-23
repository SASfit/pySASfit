```{raw} latex
\clearpage
```

(ff_vesicle_peg_piecew_const_thin_approx)=
(ff_vesicle_peg_gaussian_thin_approx)=
(ff_vesicle_peg_laplace)=
(ff_vesicle_peg_piecew_const)=
# PEGylated vesicle

`ff_vesicle_peg_piecew_const` · form factor · plugin `vesicle_peg`

| | |
|---|---|
| **Function** | `sasfit_ff_vesicle_peg_piecew_const`, `sasfit_ff_vesicle_peg_piecew_const_thin_approx`, `sasfit_ff_vesicle_peg_gaussian_thin_approx`, `sasfit_ff_vesicle_peg_laplace` |
| **Type** | form factor |
| **Plugin** | `vesicle_peg` |
| **SASfit menu** | vesicle (PEG, piecew. const.) (group `ff_devel`, header `sasfit_vesicle_peg.h`) |
| **C source** | `src/plugins/vesicle_peg/sasfit_ff_vesicle_peg_piecew_const.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Unilamellar lipid vesicle (inner heads, tails, outer heads) with PEG chains (Gaussian coils) grafted on both leaflets, log-normal radius and thickness; piecewise-constant SLD profile, or exponentially smeared interfaces in the Laplace version.

## Sketch

:::{figure} fig/sasfit_vesicles_vesiclePEGpiecewconst.png
:alt: PEGylated vesicle
:width: 360px

PEGylated vesicle: bilayer (heads, tails) with grafted PEG chains and the piecewise constant profile. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_vesicles_pegylated_liposome.png
:alt: PEG chains on the outer leaflet only (I) or on both (II)
:width: 420px

PEG chains on the outer leaflet only (I) or on both (II). (Figure from the SASfit manual.)
:::

## Mathematics

The tail layer of thickness T has the volume $V_t$; the number of lipids per leaflet is
$n = V_t/(2V_{\rm tail})$ and the head shells are as thick as needed to hold $nV_{\rm head}$. The amplitude is the
sum of the shell amplitudes (inner heads, tails, outer heads) with their contrasts, plus the PEG chains of both
leaflets ($n_iN = f_{PEG,i}n$, $n_oN = f_{PEG,o}n$) as random-walk brushes (Pedersen brush terms: self term with the
Debye function, chain–chain and chain–bilayer interference with $\psi = (1-e^{-q^2R_g^2})/(q^2R_g^2)$ and
$\mathrm{sinc}(q(R \pm T/2 \pm R_g))$). The intensity is averaged over the log-normal R (weight ∝ R⁴) and T.

* `ff_vesicle_peg_piecew_const_thin_approx` and `ff_vesicle_peg_gaussian_thin_approx` are copies of the
  piecewise-constant version in C (same result).
* `ff_vesicle_peg_laplace`: the three shells have exponentially smeared interfaces (widths σ_i, σ_o = p[4], p[5]);
  volumes and amplitudes are closed forms (Maple), the head thicknesses are found by a root search. The averages
  over R and T use 48-point Gauss–Hermite quadrature in ln R and ln T (C and port).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: vesicle radius (median) | Å | 500 | (0, ∞) |
| 1 | `sigma_R` | σ_R: width of the log-normal of R | – | 0.1 | [0, ∞) |
| 2 | `T` | T: bilayer thickness (median) | Å | 40 | (0, ∞) |
| 3 | `sigma_T` | σ_T: width of the log-normal of T | – | 0 | [0, ∞) |
| 4 | `dummy` | unused (Laplace version: σ_i, width of the inner interface) | – |  | unused |
| 5 | `dummy` | unused (Laplace version: σ_o, width of the outer interface) | – |  | unused |
| 6 | `Rg` | R_g: radius of gyration of a PEG chain | Å | 15 | (0, ∞) |
| 7 | `f_PEG_i` | f_PEG,i: PEG lipids per lipid in the inner leaflet | – | 0.05 | [0, 1] |
| 8 | `f_PEG_o` | f_PEG,o: PEG lipids per lipid in the outer leaflet | – | 0.05 | [0, 1] |
| 9 | `V_PEG` | V_PEG: volume of a PEG chain | Å³ | 3000 | [0, ∞) |
| 10 | `eta_PEG` | η_PEG: SLD of PEG | cm⁻² | 6.000e+10 | ℝ |
| 11 | `V_head` | V_head: volume of a head group | Å³ | 320 | (0, ∞) |
| 12 | `eta_head` | η_head: SLD of the heads | cm⁻² | 1.500e+11 | ℝ |
| 13 | `V_tail` | V_tail: volume of the tails of one lipid | Å³ | 900 | (0, ∞) |
| 14 | `eta_tail` | η_tail: SLD of the tails | cm⁻² | -3.000e+09 | ℝ |
| 15 | `eta_sol` | η_sol: SLD of the solvent | cm⁻² | 6.300e+10 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_vesicle_peg_piecew_const_plot.svg
:alt: plot of ff_vesicle_peg_piecew_const
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `f_PEG_o`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.166e+37 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 525.8 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.464 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_vesicle_peg_piecew_const")
p = f.defaults()[:16]  # [R, sigma_R, T, sigma_T, dummy, dummy, Rg, f_PEG_i, f_PEG_o, V_PEG, eta_PEG, V_head, eta_head, V_tail, eta_tail, eta_sol] = [500, 0.1, 40, 0, 0, 0, 15, 0.05, 0.05, 3000, 6.000e+10, 320, 1.500e+11, 900, -3.000e+09, 6.300e+10]
q = np.logspace(-3, -0.301, 200)
I = f.intensity(q, p)
```

## Notes

- The names _thin_approx and _gaussian_thin_approx promise approximations that the C code does not implement (they are copies of the piecewise-constant function).
- ff_vesicle_peg_laplace requires V_tail > 0.

## History

- 2026-12-23 (ff_vesicle_peg_laplace, C): the log-normal averages use Gauss–Hermite quadrature (were integrals over the truncated ranges of find_LogNorm_int_range); V_tail = 0 is refused (the root search of the head thickness looped forever).

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_bilayered_vesicle`, {ref}`ff_ellsh_sd_bilayergauss`
