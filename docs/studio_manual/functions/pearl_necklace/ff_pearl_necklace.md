```{raw} latex
\clearpage
```

(ff_pearl_necklace_ext)=
(ff_pearl_necklace_mod)=
(ff_pearl_necklace)=
# Pearl necklace

`ff_pearl_necklace` · form factor · plugin `pearl_necklace`

| | |
|---|---|
| **Function** | `sasfit_ff_pearl_necklace`, `sasfit_ff_pearl_necklace_ext`, `sasfit_ff_pearl_necklace_mod` |
| **Type** | form factor |
| **Plugin** | `pearl_necklace` |
| **SASfit menu** | Pearl Necklace (group `ff_devel`, header `sasfit_pearl_necklace.h`) |
| **C source** | `src/plugins/pearl_necklace/sasfit_ff_pearl_necklace_original.c` |
| **Python port** | `pysasfit.studio.ports.pearls` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Chain of N_p spheres (radius R) connected by N_p − 1 thin rods (length l) with free joints (Schweins & Huber), e.g. polyelectrolytes in poor solvent; the _ext version has g freely jointed rods between neighbouring pearls, the _mod version a real-valued N_p.

## Sketch

:::{image} fig/ff_pearl_necklace_sketch.svg
:alt: sketch of Pearl necklace
:width: 360px
:::

## Mathematics

With $A = l + 2R$, the sphere amplitude $\Phi(qR)$, the rod factors
$\Lambda = \mathrm{Si}(ql)/(ql)$, $\beta = (\mathrm{Si}(q(l+R)) - \mathrm{Si}(qR))/(ql)$ and $\gamma = \sin(qA)/(qA)$,

$$
I = N_p\beta_s^2\Phi^2 + 2\beta_s^2\Phi^2\sum_{k=1}^{N_p-1}(N_p-k)\gamma^k + (\text{rod–rod}) + (\text{rod–sphere}),
$$

the pair sums of freely jointed links (Schweins & Huber), evaluated as finite sums (no cancellation at q → 0).
$I(0) = ((N_p-1)\beta_r + N_p\beta_s)^2$. Non-integer N_p interpolates linearly; `_mod` continues the geometric sums
analytically ($|\gamma|^{N_p}$); `_ext` (p[7] = g) uses g freely jointed rods per link and reduces to the original
for g = 1.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: pearl radius | nm | 5 | [0, ∞) |
| 1 | `dummy` | unused | – |  | unused |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `l` | l: rod length between pearls (surface to surface) | nm | 10 | [0, ∞) |
| 4 | `beta_r` | β_r: scattering length of one rod | – | 1 | ℝ |
| 5 | `beta_s` | β_s: scattering length of one pearl | – | 1 | ℝ |
| 6 | `Np` | N_p: number of pearls | – | 5 | [1, ∞) |
| 7 | `dummy` | unused (ext: g, rods per link) | – |  | [1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_pearl_necklace_plot.svg
:alt: plot of ff_pearl_necklace
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Np`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 81 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 16.4 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.023 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_pearl_necklace")
p = f.defaults()[:8]  # [R, dummy, dummy, l, beta_r, beta_s, Np, dummy] = [5, 0, 0, 10, 1, 1, 5, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## History

- 2026-11-18: the C closed forms cancelled for q → 0 (NaN at q = 0); the C code was normalised to P(0) = 1; pearl_necklace_ext did not reduce to the original for g = 1 (C rewritten).

## References

1. Schweins, R. & Huber, K. (2004). Particle scattering factor of pearl necklace chains. Macromol. Symp. 211, 25–42. [doi:10.1002/masy.200450702](https://doi.org/10.1002/masy.200450702)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_linear_pearls`, {ref}`ff_doubleshellchain`

The same model in other packages:

- SasView `pearl_necklace`: β_r = (π/4) t² l Δη (`thick_string` t is a diameter); sasmodels' approximation of Si(x) limits the agreement to 0.7 %
