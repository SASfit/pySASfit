```{raw} latex
\clearpage
```

(ff_dozierstar2)=
# Star polymer after Dozier, blob term scaled by the arm number

`ff_dozierstar2` · form factor · plugin `polymer_stars`

| | |
|---|---|
| **Function** | `sasfit_ff_dozierstar2` |
| **Type** | form factor |
| **Plugin** | `polymer_stars` |
| **SASfit menu** | DozierStar2 (group `ff_polymer_stars`, header `sasfit_polymer_stars.h`) |
| **C source** | `src/plugins/polymer_stars/sasfit_ff_dozierstar2.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Re-parametrisation of `ff_dozierstar` in which the blob term is fixed relative to the star term by the number of
arms: the weights are $(f-1)/f$ and $1/f$, as for the intra- and inter-arm parts of a combinatorial star.

## Sketch

:::{image} fig/ff_dozierstar2_sketch.svg
:alt: sketch of Star polymer after Dozier, blob term scaled by the arm number
:width: 360px
:::

## Mathematics

$$
I(q) = \frac{I_0}{f}\left[(f-1)\,e^{-q^2R_g^2/3}
     + \frac{\Gamma(\mu)}{q\xi}\,\frac{\sin\!\big(\mu\arctan(q\xi)\big)}{\big(1 + q^2\xi^2\big)^{\mu/2}}\right],
\qquad \mu = \frac1\nu - 1, \quad \xi = \frac{2R_g}{\sqrt f} .
$$

The forward scattering is $I(0) = I_0\,[f - 1 + \Gamma(1+\mu)]/f$: equal to $I_0$ only for $\nu = 1/2$ and $\nu = 1$,
otherwise slightly smaller ($\Gamma(1.70) = 0.909$ for $\nu = 0.588$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | scale I₀ | [I] | 1 | [0, ∞) |
| 1 | `Rg` | radius of gyration R_g of the star | nm | 10 | [0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `nu` | Flory exponent ν (1/2 θ-solvent, 0.588 good solvent) | – | 0.588 | (0, ∞) |
| 4 | `f` | number of arms f | – | 6 | [1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_dozierstar2_plot.svg
:alt: plot of ff_dozierstar2
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `f`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 0.9848 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 10.4 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.682 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_dozierstar2")
p = f.defaults()[:5]  # [I0, Rg, dummy, nu, f] = [1, 10, 0, 0.588, 6]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-12-13: q = 0 returned I₀ instead of the limit I₀[f − 1 + Γ(1+μ)]/f (a jump in the curve for ν ≠ 1/2, 1); ν = 0 is rejected.

## References

1. Dozier, W. D., Huang, J. S. & Fetters, L. J. (1991). Colloidal nature of star polymer dilute and semidilute solutions. Macromolecules 24, 2810–2814.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_dozierstar`, {ref}`ff_benoitstar`, {ref}`ff_gauss_exvol_star`
