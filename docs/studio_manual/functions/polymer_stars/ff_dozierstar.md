```{raw} latex
\clearpage
```

(ff_dozierstar)=
# Star polymer after Dozier (Guinier + blob term)

`ff_dozierstar` · form factor · plugin `polymer_stars`

| | |
|---|---|
| **Function** | `sasfit_ff_dozierstar` |
| **Type** | form factor |
| **Plugin** | `polymer_stars` |
| **SASfit menu** | DozierStar (group `ff_polymer_stars`, header `sasfit_polymer_stars.h`) |
| **C source** | `src/plugins/polymer_stars/sasfit_ff_dozierstar.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Phenomenological star form factor of Dozier, Huang & Fetters (1991): a Guinier term for the star as a whole plus
the scattering of the blobs of the Daoud–Cotton picture, a mass fractal of dimension $1/\nu$ with the cut-off length
$\xi = 2R_g/\sqrt f$. The two amplitudes are independent.

## Sketch

:::{image} fig/ff_dozierstar_sketch.svg
:alt: sketch of Star polymer after Dozier (Guinier + blob term)
:width: 360px
:::

## Mathematics

$$
I(q) = I_0\,e^{-q^2R_g^2/3}
     + \frac{4\pi\alpha}{q\xi}\,\Gamma(\mu)\,\frac{\sin\!\big(\mu\arctan(q\xi)\big)}{\big(1 + q^2\xi^2\big)^{\mu/2}},
\qquad \mu = \frac1\nu - 1, \quad \xi = \frac{2R_g}{\sqrt f} .
$$

The blob term is the Fourier transform of the correlation function $r^{1/\nu - 3}e^{-r/\xi}$ of a mass fractal of
dimension $D = 1/\nu$; it tends to $4\pi\alpha\,\Gamma(1+\mu)$ for $q \to 0$ and decays as $q^{-1/\nu}$ for
$q\xi \gg 1$. For $\nu = 1$ ($\mu = 0$) it becomes $4\pi\alpha\arctan(q\xi)/(q\xi)$.
$I(0) = I_0 + 4\pi\alpha\,\Gamma(1+\mu)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | amplitude I₀ of the Guinier term | [I] | 1 | [0, ∞) |
| 1 | `Rg` | radius of gyration R_g of the star | nm | 10 | [0, ∞) |
| 2 | `alpha` | amplitude α of the blob term | [I] | 0.1 | [0, ∞) |
| 3 | `nu` | Flory exponent ν (1/2 θ-solvent, 0.588 good solvent) | – | 0.588 | (0, ∞) |
| 4 | `f` | number of arms f | – | 6 | [1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_dozierstar_plot.svg
:alt: plot of ff_dozierstar
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.142 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 11.33 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.682 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_dozierstar")
p = f.defaults()[:5]  # [I0, Rg, alpha, nu, f] = [1, 10, 0.1, 0.588, 6]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Usually fitted with I₀ and α free; f only sets the blob size ξ.
- No amplitude and no volume function (`_f`, `_v` return 0).
- Port notes: C before 2026-11-18: no exp(-q²Rg²/3) on I0 for nu = 1

## History

- 2026-11-18: for ν = 1 the Guinier term lost its factor exp(−q²R_g²/3).

## References

1. Dozier, W. D., Huang, J. S. & Fetters, L. J. (1991). Colloidal nature of star polymer dilute and semidilute solutions. Macromolecules 24, 2810–2814.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_dozierstar2`, {ref}`ff_benoitstar`, {ref}`ff_gauss_exvol_star`, {ref}`ff_blob__star_`
