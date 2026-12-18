```{raw} latex
\clearpage
```

(sq_mass_fractal_incl__nn_pertubation)=
# Mass fractal with nearest-neighbour shell (Dimon et al.)

`sq_mass_fractal_incl__nn_pertubation` · structure factor · plugin `mass_fractal_w_nn_pertub`

| | |
|---|---|
| **Function** | `sasfit_sq_mass_fractal_incl__nn_pertubation` |
| **Type** | structure factor |
| **Plugin** | `mass_fractal_w_nn_pertub` |
| **SASfit menu** | mass fractal incl. nn pertubation (group `sq_plugins_fractal_objects`, header `sasfit_mass_fractal_w_nn_pertub.h`) |
| **C source** | `src/plugins/mass_fractal_w_nn_pertub/sasfit_sq_mass_fractal_incl__nn_pertubation.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-05 (the C code integrates numerically with SASfit's precision setting). |

## Description

Structure factor of an aggregate of $N$ spheres of radius $R$: $z_1$ nearest neighbours in contact at $2R$ (a
$\delta$ shell) plus a fractal correlation tail $r^{D-1}e^{-r/\xi}$ beyond $2R$, normalised so that $S(0) = N$
(Dimon et al. 1986). Compared with the pure mass fractal it describes the contact peak of dense aggregates at
$q \approx \pi/2R$. In this form (first shell only, tail from contact) it is the structure factor $S_3$ of
Larsen, Pedersen & Arleth (2020).

## Sketch

:::{image} fig/sq_mass_fractal_incl__nn_pertubation_sketch.svg
:alt: sketch of Mass fractal with nearest-neighbour shell (Dimon et al.)
:width: 360px
:::

## Mathematics

$$
S(q) = 1 + z_1\,\frac{\sin 2qR}{2qR} + z_A\int_{2R}^{\infty} r^{D-1}\,e^{-r/\xi}\,\frac{\sin qr}{qr}\,dr,
\qquad
z_A = \frac{N - z_1 - 1}{\xi^D\,\Gamma(D, 2R/\xi)},
$$

with the upper incomplete gamma function $\Gamma(D, x)$, so that $S(0) = 1 + z_1 + (N - z_1 - 1) = N$ (Larsen,
Pedersen & Arleth 2020, Eqs. 19–20). The tail integral is done by a double-exponential quadrature for oscillatory
integrands (port: QUADPACK QAWF).

**Relation to Dimon et al. (1986).** Their correlation function (Eq. 1 there, $\sigma = 2R$ the ball diameter) has,
besides the first shell $z_1$ at $\sigma$, a second shell $z_2 g_2(r)$ for $\sigma < r < 2\sigma$ (a polynomial fit to
hard-sphere simulations, which they found "not essential") and the fractal term $A_f B\,r^{D-3}e^{-r/\xi}$ only for
$r > 2\sigma$, with $B$ fixed by continuity at $2\sigma$. Here the second shell is left out, the fractal term starts at
contact ($2R$) and its amplitude follows from $S(0) = N$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | radius R of the spheres; nearest neighbours at 2R | nm | 5 | [0, ∞) |
| 1 | `z1` | number z₁ of nearest neighbours in contact | – | 3 | [0, N − 1] |
| 2 | `xi` | cut-off length ξ of the fractal tail | nm | 100 | (0, ∞) |
| 3 | `D` | mass fractal dimension D | – | 2 | (1, 3] |
| 4 | `N` | number N of particles in the aggregate; S(0) = N | – | 100 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_mass_fractal_incl__nn_pertubation_plot.svg
:alt: plot of sq_mass_fractal_incl__nn_pertubation
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `N`.

:::{figure} fig/sq_mass_fractal_incl__nn_pertubation_density.svg
:alt: Number of neighbours per unit distance
:width: 560px

Number of neighbours per unit distance: the contact shell z₁ δ(r − 2R) (arrow) and the fractal tail.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 100 | evaluated at q = 0 |
| slope d ln(S − 1) / d ln q | -1.115 | for q = 0.02324 … 0.1681 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_mass_fractal_incl__nn_pertubation")
p = f.defaults()[:5]  # [R, z1, xi, D, N] = [5, 3, 100, 2, 100]
q = np.logspace(-4, 0.301, 200)
S = f.intensity(q, p)
```

## Notes

- N < z₁ + 1 gives a negative tail amplitude z_A (unphysical).
- Large D, N or z₁ give a deep correlation hole and S(q) < 0 is possible (Larsen et al. 2020): check S ≥ 0 for the fitted parameters.
- The intensity of the aggregates is I(q) ∝ N P_sphere(q; R) S(q).

## History

- 2026-12-13 (C): q in a local copy of the parameters (was written into p[MAXPAR−1] of the caller); q = 0 returns N (was NaN); errors of the quadrature are passed on.

## References

1. Dimon, P., Sinha, S. K., Weitz, D. A., Safinya, C. R., Smith, G. S., Varady, W. A. & Lindsay, H. M. (1986). Structure of aggregated gold colloids. Phys. Rev. Lett. 57, 595–598. [doi:10.1103/PhysRevLett.57.595](https://doi.org/10.1103/PhysRevLett.57.595)
2. Larsen, A. H., Pedersen, J. S. & Arleth, L. (2020). Assessment of structure factors for analysis of small-angle scattering data from desired or undesired aggregates. J. Appl. Cryst. 53. [doi:10.1107/S1600576720006500](https://doi.org/10.1107/S1600576720006500)
3. Teixeira, J. (1988). Small-angle scattering by fractal systems. J. Appl. Cryst. 21, 781–785. [doi:10.1107/S0021889888000263](https://doi.org/10.1107/S0021889888000263)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_dlca_incl_nn_pertubation`, {ref}`sq_rlca_incl_nn_pertubation`, {ref}`sq_oneyukawa_on_fractal_incl_nn`, {ref}`sq_mass_fractal__exp_cut_off_`
