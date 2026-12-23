```{raw} latex
\clearpage
```

(ff_blob__dendrimer_)=
(ff_blob__star_)=
(ff_blob__beaucage_)=
# Blob scattering (Beaucage, dendrimer, star)

`ff_blob__beaucage_` · form factor · plugin `blob`

| | |
|---|---|
| **Function** | `sasfit_ff_blob__beaucage_`, `sasfit_ff_blob__dendrimer_`, `sasfit_ff_blob__star_` |
| **Type** | form factor |
| **Plugin** | `blob` |
| **SASfit menu** | blob (beaucage) (group `ff_non-particulate`, header `sasfit_blob.h`) |
| **C source** | `src/plugins/blob/sasfit_ff_blob__beaucage_.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Internal (blob) scattering terms that add the high-q power law of polymer segments to a particle form factor: Beaucage's erf-cut power law and the excluded-volume blob terms of dendrimers and stars.

## Sketch

:::{image} fig/ff_blob__beaucage__sketch.svg
:alt: sketch of Blob scattering (Beaucage, dendrimer, star)
:width: 360px
:::

## Mathematics

**Beaucage:** $I = c_P\big(\mathrm{erf}^3(qR_g/\sqrt6)/q\big)^P$ (0 at q = 0).

**Dendrimer / star:** with $\mu = 1/\nu - 1$ and the blob variable $q_b$,

$$
I = c_\nu\,\frac{4\pi\Gamma(\mu)}{C\,q_b}\,\frac{\sin(\mu\arctan q_b)}{(1+q_b^2)^{\mu/2}},
$$

$q_b = q\xi/\mathrm{erf}^3(qR_g/\sqrt6)$ (dendrimer) or $q_b = 2qR_g/\sqrt f$ (star), $C$ the normalisation of the
blob correlation function $r^{1/\nu-3}e^{-r/\xi}$; ν = 1 gives $\frac{2}{\pi q}\arctan q_b$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | R_g: radius of gyration of the object | nm | 10 | (0, ∞) |
| 1 | `P` | P: power-law exponent (dendrimer, star: Flory exponent ν, 1/3 < ν ≤ 1) | – | 2 | ℝ |
| 2 | `dummy` | unused (dendrimer: blob size ξ; star: number of arms f) | – |  | unused |
| 3 | `c_P` | c_P: amplitude | – | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_blob__beaucage__plot.svg
:alt: plot of ff_blob__beaucage_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `P`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 9.556e-17 | evaluated at q = 1.000e-05 |
| R_g² (Guinier) | -2.815e+54 | negative: I(q) rises at small q (contrast changes sign) |
| high-q slope d ln I / d ln q | -1.998 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_blob__beaucage_")
p = f.defaults()[:4]  # [Rg, P, dummy, c_P] = [10, 2, 0, 1]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Beaucage, G. (1996). Small-angle scattering from polymeric mass fractals of arbitrary mass-fractal dimension. J. Appl. Cryst. 29, 134–146. [doi:10.1107/S0021889895011605](https://doi.org/10.1107/S0021889895011605)
2. Beaucage, G. (1995). Approximations Leading to a Unified Exponential/Power-Law Approach to Small-Angle Scattering. Journal of Applied Crystallography 28, 717–728. [doi:10.1107/s0021889895005292](https://doi.org/10.1107/s0021889895005292)
3. Dozier, W. D., Huang, J. S. & Fetters, L. J. (1991). Colloidal nature of star polymer dilute and semidilute solutions. Macromolecules 24, 2810–2814. [doi:10.1021/ma00010a026](https://doi.org/10.1021/ma00010a026)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_beaucage_exppowlaw`
