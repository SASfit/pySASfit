```{raw} latex
\clearpage
```

(ff_beaucage_exppowlaw_2)=
(ff_beaucage_exppowlaw)=
# Beaucage unified exponential / power law

`ff_beaucage_exppowlaw` · form factor · plugin `non_particulate`

| | |
|---|---|
| **Function** | `sasfit_ff_beaucage_exppowlaw`, `sasfit_ff_beaucage_exppowlaw_2` |
| **Type** | form factor |
| **Plugin** | `non_particulate` |
| **SASfit menu** | Beaucage ExpPowLaw (group `ff_non-particulate`, header `sasfit_non_particulate.h`) |
| **C source** | `src/plugins/non_particulate/sasfit_ff_beaucage_exppowlaw.c` |
| **Python port** | `pysasfit.studio.ports.nonparticulate` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Beaucage's unified equation for a structural level (Guinier regime and power law joined by the erf cut-off), with an optional substructure level; for hierarchical structures such as aggregates of primary particles.

## Sketch

:::{figure} fig/sasfit_cluster_fractaldimension.png
:alt: Power laws of smooth and rough surfaces and of mass fractals
:width: 440px

Power laws of smooth and rough surfaces and of mass fractals: the exponents P and P_s of the structural levels. (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = G\,e^{-q^2R_g^2/3} + B\,e^{-q^2R_{\rm sub}^2/3}\Big(\frac{\mathrm{erf}^3(qR_g/\sqrt6)}{q}\Big)^P
 + G_s\,e^{-q^2R_s^2/3} + B_s\Big(\frac{\mathrm{erf}^3(qR_s/\sqrt6)}{q}\Big)^{P_s}.
$$

The erf³ term makes the power law vanish at small q, so that each level is a Guinier law at $q \ll 1/R_g$ and a
power law $q^{-P}$ beyond; the factor $e^{-q^2R_{\rm sub}^2/3}$ cuts the power law of the large structure off at the
size of the substructure. `ff_beaucage_exppowlaw_2` is one level with a free factor k in the cut-off,

$$
I(q) = G\,e^{-q^2R_{g,i}^2/3} + B\,e^{-q^2R_{g,i+1}^2/3}\Big(\frac{\mathrm{erf}^3(kqR_{g,i}/\sqrt6)}{q}\Big)^P
$$

(Beaucage 1996 recommends $k \approx 1.06$ for mass fractals with $P < 3$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `G` | G: Guinier prefactor of the large structure | – | 1 | [0, ∞) |
| 1 | `B` | B: power-law prefactor of the large structure | – | 0.001 | [0, ∞) |
| 2 | `Gs` | G_s: Guinier prefactor of the substructure | – | 0.1 | [0, ∞) |
| 3 | `Bs` | B_s: power-law prefactor of the substructure | – | 0.001 | [0, ∞) |
| 4 | `Rg` | R_g: radius of gyration of the large structure | nm | 10 | [0, ∞) |
| 5 | `Rsub` | R_sub: cut-off radius of the power law of the large structure (usually R_s) | nm | 1 | [0, ∞) |
| 6 | `Rs` | R_s: radius of gyration of the substructure | nm | 1 | [0, ∞) |
| 7 | `P` | P: power-law exponent of the large structure | – | 4 | [0, ∞) |
| 8 | `Ps` | P_s: power-law exponent of the substructure | – | 4 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_beaucage_exppowlaw_plot.svg
:alt: plot of ff_beaucage_exppowlaw
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `P`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 9.539 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.776 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_beaucage_exppowlaw")
p = f.defaults()[:9]  # [G, B, Gs, Bs, Rg, Rsub, Rs, P, Ps] = [1, 0.001, 0.1, 0.001, 10, 1, 1, 4, 4]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- The limit 0 of erf³(qR/√6)/q at q = 0 is used (it was 0/0 = NaN in the C code before 2026-11-18).

## References

1. Beaucage, G. (1995). Approximations leading to a unified exponential/power-law approach to small-angle scattering. J. Appl. Cryst. 28, 717–728. [doi:10.1107/S0021889895005292](https://doi.org/10.1107/S0021889895005292)
2. Beaucage, G. (1996). Small-angle scattering from polymeric mass fractals of arbitrary mass-fractal dimension. J. Appl. Cryst. 29, 134–146. [doi:10.1107/S0021889895011605](https://doi.org/10.1107/S0021889895011605)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_generalized_guinier_porod_law`, {ref}`ff_extended_guinier_law`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_beaucage_exppowlaw` without substructure and k = 1 is one level of {ref}`ff_beaucage_exppowlaw_2`.

The same model in other packages:

- SasView `unified_power_Rg` (for `ff_beaucage_exppowlaw_2`): same (one level, k = 1)
- Jscatter `ff.beaucage`: same with Gs = Bs = 0, Rsub = 0 and B from Hammouda's relation to G, R_g and P
