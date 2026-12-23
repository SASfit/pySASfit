```{raw} latex
\clearpage
```

(ff_massfractgauss)=
(ff_fisher_burford)=
(ff_dlcaggregation)=
(ff_rlcaggregation)=
(ff_aggregate__overlapsph_cut_off_)=
(ff_aggregate__exp__x_a__cut_off_)=
(ff_massfractexp)=
# Mass-fractal aggregates with a cut-off function

`ff_massfractexp` · form factor · plugin `fractal_obj`

| | |
|---|---|
| **Function** | `sasfit_ff_massfractexp`, `sasfit_ff_massfractgauss`, `sasfit_ff_fisher_burford`, `sasfit_ff_dlcaggregation`, `sasfit_ff_rlcaggregation`, `sasfit_ff_aggregate__overlapsph_cut_off_`, `sasfit_ff_aggregate__exp__x_a__cut_off_` |
| **Type** | form factor |
| **Plugin** | `fractal_obj` |
| **SASfit menu** | MassFractExp (group `ff_clusters`, header `sasfit_fractal_obj.h`) |
| **C source** | `src/plugins/fractal_obj/sasfit_ff_massfractexp.c` |
| **Python port** | `pysasfit.studio.ports.fractals` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Form factors of mass-fractal aggregates with fractal dimension D and radius of gyration R_g, for several cut-off functions of the pair correlation (exponential, Gaussian, overlapping spheres, exp(−x^α)) and the Fisher–Burford, DLCA and RLCA approximants; the power law q^(−D) is reached for q R_g ≫ 1.

## Sketch

:::{image} fig/ff_massfractexp_sketch.svg
:alt: sketch of Mass-fractal aggregates with a cut-off function
:width: 360px
:::

## Mathematics

All functions have $I(0) = I_0$ and the Guinier radius $R_g$.

| function | I(q)/I₀ |
|---|---|
| `ff_massfractexp` | $\dfrac{\sin\big((D-1)\arctan q\xi\big)}{(D-1)\,q\xi\,(1+q^2\xi^2)^{(D-1)/2}}$, $\xi^2 = \dfrac{2R_g^2}{D(D+1)}$ (exponential cut-off, Teixeira) |
| `ff_massfractgauss` | ${}_1F_1\big(\tfrac D2; \tfrac32; -\tfrac{q^2R_g^2}{D}\big)$ (Gaussian cut-off) |
| `ff_fisher_burford` | $\big(1 + \frac{2}{3D}q^2R_g^2\big)^{-D/2}$ |
| `ff_dlcaggregation` | $\big(\sum_iC_i(qR_g)^{2i}\big)^{-D/8}$, $C = 1, \frac{8}{3D}, 2.5, -1.52, 1.02$ (DLCA) |
| `ff_rlcaggregation` | the same with $C = 1, \frac{8}{3D}, 3.13, -2.58, 0.95$ (RLCA) |
| `ff_aggregate__overlapsph_cut_off_` | $\int_0^{2\xi}V(x)\,x^{D-1}\frac{\sin qx}{qx}\mathrm dx$ normalised, $V$ the overlap volume of two spheres, $\xi^2 = \frac{(D+2)(D+5)}{2D(D+1)}R_g^2$ |
| `ff_aggregate__exp__x_a__cut_off_` | $\dfrac{\int_0^\infty Dx^{D-1}e^{-(x/\xi)^\alpha}\frac{\sin qx}{qx}\mathrm dx}{\xi^D\,\Gamma(D/\alpha)\,D/\alpha}$ (parameters ξ, D, I₀, α) |

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | R_g: radius of gyration of the aggregate | nm | 10 | (0, ∞) |
| 1 | `D` | D: fractal dimension | – | 2 | (1, 3] |
| 2 | `I0` | I₀: forward intensity | – | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_massfractexp_plot.svg
:alt: plot of ff_massfractexp
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `D`.

:::{figure} fig/ff_massfractexp_cmp.svg
:alt: The six (R_g, D, I₀) cut-off functions for R_g = 10 nm, D = 2.
:width: 560px

The six (R_g, D, I₀) cut-off functions for R_g = 10 nm, D = 2.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.99 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_massfractexp")
p = f.defaults()[:3]  # [Rg, D, I0] = [10, 2, 1]
q = np.logspace(-2, 1, 200)
I = f.intensity(q, p)
```

## Notes

- The two aggregate functions are integrated at all q (Gauss–Jacobi panel at 0, Gauss–Legendre panels resolving sin qx beyond), in C and in the port.

## History

- 2026-11-18: massfractgauss overflowed for large q R_g (Kummer transformation now) (C fixed).
- 2026-12-23: the two aggregate functions extrapolated the power law (qξ)^−D beyond qξ = 100 (exp^α) and 50 (overlapping spheres) in C, which lost the cut-off corrections; C now integrates at all q like the port (agreement 10⁻¹¹) and no longer writes q and ξ into the caller's parameters.

## References

1. Teixeira, J. (1988). Small-angle scattering by fractal systems. J. Appl. Cryst. 21, 781–785. [doi:10.1107/S0021889888000263](https://doi.org/10.1107/S0021889888000263)
2. Fisher, M. E. & Burford, R. J. (1967). Theory of critical-point scattering and correlations. I. The Ising model. Phys. Rev. 156, 583–622. [doi:10.1103/PhysRev.156.583](https://doi.org/10.1103/PhysRev.156.583)
3. Lin, M. Y., Klein, R., Lindsay, H. M., Weitz, D. A., Ball, R. C. & Meakin, P. (1990). The structure of fractal colloidal aggregates of finite extent. J. Colloid Interface Sci. 137, 263–280. [doi:10.1016/0021-9797(90)90061-R](https://doi.org/10.1016/0021-9797(90)90061-R)
4. Sorensen, C. M. (2001). Light scattering by fractal aggregates: a review. Aerosol Sci. Technol. 35, 648–687. [doi:10.1080/02786820117868](https://doi.org/10.1080/02786820117868)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_beaucage_exppowlaw`, {ref}`ff_fractal_series1`

The same model in other packages:

- SasView `mass_fractal`: same for point-like building blocks
