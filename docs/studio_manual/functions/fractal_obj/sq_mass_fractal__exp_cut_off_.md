```{raw} latex
\clearpage
```

(sq_mass_fractal__exp_cut_off_)=
# Mass fractal, exponential cut-off (Teixeira)

`sq_mass_fractal__exp_cut_off_` · structure factor · plugin `fractal_obj`

| | |
|---|---|
| **Function** | `sasfit_sq_mass_fractal__exp_cut_off_` |
| **Type** | structure factor |
| **Plugin** | `fractal_obj` |
| **SASfit menu** | Mass Fractal (Exp Cut-Off) (group `sq_plugins_fractal_objects`, header `sasfit_fractal_obj.h`) |
| **C source** | `src/plugins/fractal_obj/sasfit_sq_mass_fractal__exp_cut_off_.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Structure factor of the building blocks (radius $r_0$) inside a mass-fractal aggregate of fractal dimension $D$ whose
correlations die out exponentially beyond the cut-off length $\xi$ (Teixeira 1988). The standard analytic model for
the small-angle scattering of fractal aggregates, e.g. silica, carbon black or protein aggregates.

## Sketch

:::{image} fig/sq_mass_fractal__exp_cut_off__sketch.svg
:alt: sketch of Mass fractal, exponential cut-off (Teixeira)
:width: 360px
:::

## Mathematics

**Mass fractal.** Inside a fractal aggregate of building blocks of radius $r_0$ the mean number of particles within
a distance $r$ grows as $(r/r_0)^D$. The pair correlation function of the particle centres then decays as
$n\,g(r) \propto r^{D-3}$ up to the size of the aggregate, where a cut-off function $h(r/\xi)$ ends the correlations.
With the normalisation of Teixeira (1988),

$$
S(q) = 1 + \frac{D}{r_0^D}\int_0^\infty r^{D-1}\,h(r/\xi)\,\frac{\sin qr}{qr}\,dr .
$$

$S(q)$ is the structure factor of the building blocks inside one aggregate; the intensity of aggregates of spheres is
$I(q) \propto P_{\mathrm{sphere}}(q; r_0)\,S(q)$. In the fractal range $1/\xi \ll q \ll 1/r_0$, $S(q) - 1 \propto
(q r_0)^{-D}$ for every cut-off function; at $q \to 0$, $S(0) = 1 + \frac{D}{r_0^D}\int_0^\infty r^{D-1}h\,dr$ is the
mean number of particles correlated with a given one.

**Exponential cut-off** $h(x) = e^{-x}$:

$$
S(q) = 1 + \frac{D\,\Gamma(D-1)}{(q r_0)^D}\;
\frac{\sin\big[(D-1)\arctan(q\xi)\big]}{\big[1 + 1/(q\xi)^2\big]^{(D-1)/2}},
\qquad S(0) = 1 + \Gamma(D+1)\Big(\frac{\xi}{r_0}\Big)^{D}.
$$

The radius of gyration of the aggregate is $R_g^2 = D(D+1)\xi^2/2$. For $q\xi \gg 1$,
$S - 1 \to D\,\Gamma(D-1)\sin\big[(D-1)\pi/2\big]\,(q r_0)^{-D}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `r0` | radius r₀ of the building blocks (monomers) | nm | 5 | (0, ∞) |
| 1 | `xi` | cut-off length ξ of the fractal correlations | nm | 100 | ξ ≥ r₀ |
| 2 | `D` | mass fractal dimension D | – | 2 | (1, 3] |

Conditions between parameters (checked before evaluation):

- error if `xi < R0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_mass_fractal__exp_cut_off__plot.svg
:alt: plot of sq_mass_fractal__exp_cut_off_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `D`.

:::{figure} fig/sq_mass_fractal__exp_cut_off__cutoffs.svg
:alt: The cut-off functions h(r/ξ) of the four mass-fractal structure factors.
:width: 560px

The cut-off functions h(r/ξ) of the four mass-fractal structure factors.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 801 | evaluated at q = 0 |
| slope d ln(S − 1) / d ln q | -1.93 | for q = 0.02324 … 0.1681 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_mass_fractal__exp_cut_off_")
p = f.defaults()[:3]  # [r0, xi, D] = [5, 100, 2]
q = np.logspace(-4, 0.301, 200)
S = f.intensity(q, p)
```

## Notes

- The C check requires ξ ≥ r₀. For D ≤ 2 the factor Γ(D − 1) diverges at D → 1.
- Below qξ = 10⁻⁶ the limit S(0) is returned.
- Larsen, Pedersen & Arleth (2020, Eq. 15) use the same function rescaled to S(0) = N for aggregates of N particles: S = 1 + (N − 1)[S_T(q) − 1]/[S_T(0) − 1].

## History

- 2026-12-13 (C): S(q = 0) was NaN (0/0 in the closed form); the limit is used below qξ = 10⁻⁶.

## References

1. Teixeira, J. (1988). Small-angle scattering by fractal systems. J. Appl. Cryst. 21, 781–785. [doi:10.1107/S0021889888000263](https://doi.org/10.1107/S0021889888000263)
2. Sinha, S. K. (1989). Scattering from fractal structures. Physica D 38, 310–314. [doi:10.1016/0167-2789(89)90212-1](https://doi.org/10.1016/0167-2789(89)90212-1)
3. Larsen, A. H., Pedersen, J. S. & Arleth, L. (2020). Assessment of structure factors for analysis of small-angle scattering data from desired or undesired aggregates. J. Appl. Cryst. 53. [doi:10.1107/S1600576720006500](https://doi.org/10.1107/S1600576720006500)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_mass_fractal__gaussian_cut_off_`, {ref}`sq_mass_fractal__exp__x_a__cut_off_`, {ref}`sq_mass_fractal__overapsph_cut_off_`, {ref}`sq_mass_fractal_incl__nn_pertubation`

The same model in other packages:

- SasView `fractal`: S(q) × sphere form factor is sasmodels' fractal
- Jscatter `sf.fractal`: same (the R_g formula in its docstring lacks the square)
