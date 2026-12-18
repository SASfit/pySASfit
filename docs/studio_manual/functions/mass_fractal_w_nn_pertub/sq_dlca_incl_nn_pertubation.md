```{raw} latex
\clearpage
```

(sq_dlca_incl_nn_pertubation)=
# DLCA cluster with nearest-neighbour shell (Lattuada et al.)

`sq_dlca_incl_nn_pertubation` · structure factor · plugin `mass_fractal_w_nn_pertub`

| | |
|---|---|
| **Function** | `sasfit_sq_dlca_incl_nn_pertubation` |
| **Type** | structure factor |
| **Plugin** | `mass_fractal_w_nn_pertub` |
| **SASfit menu** | DLCA incl. nn pertubation (group `sq_plugins_fractal_objects`, header `sasfit_mass_fractal_w_nn_pertub.h`) |
| **C source** | `src/plugins/mass_fractal_w_nn_pertub/sasfit_sq_dlca_incl_nn_pertubation.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-05 (the C code integrates numerically with SASfit's precision setting). |

## Description

Structure factor of a single diffusion-limited cluster (DLCA) of
$N$ spheres of radius $R$, from a model of the pair correlation function by Lattuada, Wu & Morbidelli (2003): a
contact peak of $N_{nn}$ nearest neighbours at $2R$, a power-law shell up to $4R$ and a fractal tail with
$D_f = 1.85$ and a stretched-exponential cut-off. All shape parameters are fitted functions of $N$, so that the
function has only $R$ and $N$ as parameters.

## Sketch

:::{image} fig/sq_dlca_incl_nn_pertubation_sketch.svg
:alt: sketch of DLCA cluster with nearest-neighbour shell (Lattuada et al.)
:width: 360px
:::

## Mathematics

$$
S(q) = 1 + N_{nn}\,\frac{\sin 2qR}{2qR} + \int_{2R}^{\infty} 4\pi r^2\,g(r)\,\frac{\sin qr}{qr}\,dr,
$$

$$
g(r) = \begin{cases}
\dfrac{a}{R^{b+3}}\,r^{b} & 2R \le r \le 4R, \\[6pt]
\dfrac{c}{R^{D_f}}\,r^{D_f-3}\,\exp\!\big[-(r/\xi)^{\gamma}\big] & r > 4R,
\end{cases}
\qquad \xi = h\,R\,(N/k_f)^{1/D_f},
$$

(Lattuada et al. 2003, Eqs. 13–19) with h = 0.957, k_f = 0.46, D_f = 1.85. The number of nearest neighbours, the shell parameters and the cut-off exponent are
rational functions of $N$,

$$
F(N; d, e, f, m) = d\,\frac{(N-e)^m}{(N-e)^m + f},
$$

$N_{nn} = F(N; 2.0342, 1.1477, 0.9997, 1)$, $a = F(N; 0.0095, 4.1292, 0.1997, 2)$,
$b = F(N; 0.6425, 6.2352, 5.1747, 1)$ for $N \ge 7$ (else 0), $\gamma = F(N; 2.1976, 3.8377, -0.1784, 1)$ for
$N \ge 4.505$ (else 3).
The amplitude $c$ of the tail follows from the normalisation $S(0) = 1 + N_{nn} + \int 4\pi r^2 g\,dr = N$:

$$
c = \frac{\gamma\big[(3+b)(N-1-N_{nn}) + 2^{5+b}\pi a - 4^{4+b}\pi a\big]}
{4\pi(3+b)\,(\xi/R)^{D_f}\,\Gamma\!\big(D_f/\gamma,\;(4R/\xi)^{\gamma}\big)} .
$$

The shell integral (2R…4R) is done by adaptive quadrature and the smooth tail by a double-exponential
oscillatory quadrature (the jump of $g$ at $4R$ is not integrated over).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | radius R of the primary spheres | nm | 5 | [0, ∞) |
| 1 | `N` | number N of primary particles in the cluster | – | 100 | N ≥ 1, physical for N ≳ 5 |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_dlca_incl_nn_pertubation_plot.svg
:alt: plot of sq_dlca_incl_nn_pertubation
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `N`.

:::{figure} fig/sq_dlca_incl_nn_pertubation_density.svg
:alt: Radial distribution 4πr²g(r) of the model for the default N and two other cluster sizes (the contact peak N_nn δ(r − 2R) is not drawn).
:width: 560px

Radial distribution 4πr²g(r) of the model for the default N and two other cluster sizes (the contact peak N_nn δ(r − 2R) is not drawn).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 100 | evaluated at q = 0 |
| slope d ln(S − 1) / d ln q | -2.144 | for q = 0.02324 … 0.1681 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_dlca_incl_nn_pertubation")
p = f.defaults()[:2]  # [R, N] = [5, 100]
q = np.logspace(-4, 0.301, 200)
S = f.intensity(q, p)
```

## Notes

- The fitted functions are meant for clusters of more than a few particles: for N < 4 they give a negative tail amplitude c (g(r) < 0) and for N → 1 a negative N_nn. S(0) = N holds for all N.
- Monodisperse primary particles; the intensity of the clusters is I(q) ∝ N P_sphere(q; R) S(q).
- Coefficients checked against the paper (2026-12-13): Table 2 (d, e, f, m of N_nn, a, b, γ, including b = 0 below N = 7 / 10), h = 0.957 / 0.91 and k_f = 0.46 / 0.33 (prefactor of the scaling of the encompassing-sphere radius R_s, Eq. 17), D_f = 1.85 / 2.05; c is their Eq. (18).

## History

- 2026-11-27 (C): the shell 2R…4R and the tail are integrated separately (the jump of g(r) at 4R gave errors of about 1e-3).
- 2026-12-13 (C): q in a local copy of the parameters (was written into p[MAXPAR−1] of the caller); q = 0 returns S(0) = N (was NaN); errors of the quadrature are passed on.

## References

1. Lattuada, M., Wu, H. & Morbidelli, M. (2003). A simple model for the structure of fractal aggregates. J. Colloid Interface Sci. 268, 106–120. [doi:10.1016/j.jcis.2003.07.027](https://doi.org/10.1016/j.jcis.2003.07.027)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_rlca_incl_nn_pertubation`, {ref}`sq_mass_fractal_incl__nn_pertubation`, {ref}`sq_mass_fractal__exp__x_a__cut_off_`
