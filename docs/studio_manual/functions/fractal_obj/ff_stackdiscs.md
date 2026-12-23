```{raw} latex
\clearpage
```

(ff_stackdiscs)=
# Stack of discs

`ff_stackdiscs` · form factor · plugin `fractal_obj`

| | |
|---|---|
| **Function** | `sasfit_ff_stackdiscs` |
| **Type** | form factor |
| **Plugin** | `fractal_obj` |
| **SASfit menu** | StackDiscs (group `ff_clusters`, header `sasfit_fractal_obj.h`) |
| **C source** | `src/plugins/fractal_obj/sasfit_ff_stackdiscs.c` |
| **Python port** | `pysasfit.studio.ports.fractals` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Randomly oriented stack of n coated discs (core thickness t, layers h on both faces, radius R) with mean spacing D and Gaussian stacking disorder σ; e.g. clay tactoids or stacked bilayer discs.

## Sketch

:::{image} fig/ff_stackdiscs_sketch.svg
:alt: sketch of Stack of discs
:width: 360px
:::

## Mathematics

For the angle θ between q and the stack axis ($c = \cos\theta$):

$$
A = \eta_l\big(V_tF_t - V_cF_c\big) + \eta_cV_cF_c,\quad F_t = \mathrm{sinc}\big(q(\tfrac t2 + h)c\big)\Lambda(qR\sin\theta),\
F_c = \mathrm{sinc}\big(\tfrac{qt}{2}c\big)\Lambda(qR\sin\theta),
$$

$V_t = \pi R^2(t+2h)$, $V_c = \pi R^2t$, and the 1D paracrystal factor of the stack

$$
S_n = 1 + \frac2n\sum_{k=1}^{n-1}(n-k)\cos(kDqc)\,e^{-k(qc\sigma)^2/2},
$$

$$
I(q) = \int_0^1A^2\,S_n\,\mathrm dc ,\qquad I(0) = nA(0)^2
$$

(non-integer n interpolates), i.e. the intensity of one stack of n discs; $S_n(0) = n$.

**Relation to SasView.** sasmodels' `stacked_disks` is the same model per disc, i.e. n times this intensity for the
same contrasts, and it multiplies its `sigma_d` by the spacing (its σ is relative to D despite the Å unit): with
`sigma_d` = σ/D the two agree to $10^{-10}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: disc radius | nm | 20 | [0, ∞) |
| 1 | `t` | t: core thickness | nm | 2 | [0, ∞) |
| 2 | `h` | h: thickness of the layer on each face | nm | 1 | [0, ∞) |
| 3 | `n` | n: number of discs | – | 5 | [1, ∞) |
| 4 | `eta_c` | η_c: contrast of the core | nm⁻² | 1 | ℝ |
| 5 | `eta_l` | η_l: contrast of the layers | nm⁻² | 2 | ℝ |
| 6 | `sigma` | σ: standard deviation of the spacing (≠ 0) | nm | 1 | (0, ∞) |
| 7 | `D` | D: mean spacing | nm | 8 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `sigma == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_stackdiscs_plot.svg
:alt: plot of ff_stackdiscs
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `n`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.842e+08 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 18.18 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.386 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_stackdiscs")
p = f.defaults()[:8]  # [R, t, h, n, eta_c, eta_l, sigma, D] = [20, 2, 1, 5, 1, 2, 1, 8]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Kratky, O. & Porod, G. (1949). Diffuse small-angle scattering of x-rays in colloid systems. Journal of Colloid Science 4, 35–70. [doi:10.1016/0095-8522(49)90032-x](https://doi.org/10.1016/0095-8522(49)90032-x)
2. Frielinghaus, H. & Pyckhout-Hintzen, W. (2017). Neutron Scattering on Different States of Polymer–Clay Compounds: From Solution to Dry States. Clay-Polymer Nanocomposites, 327–361. [doi:10.1016/b978-0-323-46153-5.00010-0](https://doi.org/10.1016/b978-0-323-46153-5.00010-0)
3. Vaia, R. A. & Liu, W. (2002). X-ray powder diffraction of polymer/layered silicate nanocomposites: Model and practice. Journal of Polymer Science Part B: Polymer Physics 40, 1590–1600. [doi:10.1002/polb.10214](https://doi.org/10.1002/polb.10214)
4. Hanley, H. J. M., Muzny, C. D., Ho, D. L. & Glinka, C. J. (2003). A Small-Angle Neutron Scattering Study of a Commercial Organoclay Dispersion. Langmuir 19, 5575–5580. [doi:10.1021/la026342v](https://doi.org/10.1021/la026342v)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_disc_sd_homoxs`, {ref}`sq_paracrystal_1d_random`

The same model in other packages:

- SasView `stacked_disks`: n × this intensity; sasmodels' `sigma_d` is relative to the spacing: `sigma_d` = σ/D
