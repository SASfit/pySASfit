```{raw} latex
\clearpage
```

(sq_mass_fractal__exp__x_a__cut_off_)=
# Mass fractal, stretched-exponential cut-off

`sq_mass_fractal__exp__x_a__cut_off_` · structure factor · plugin `fractal_obj`

| | |
|---|---|
| **Function** | `sasfit_sq_mass_fractal__exp__x_a__cut_off_` |
| **Type** | structure factor |
| **Plugin** | `fractal_obj` |
| **SASfit menu** | Mass Fractal (Exp(-x^a) Cut-Off) (group `sq_plugins_fractal_objects`, header `sasfit_fractal_obj.h`) |
| **C source** | `src/plugins/fractal_obj/sasfit_sq_mass_fractal__exp__x_a__cut_off_.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Structure factor of a mass fractal with the cut-off $\exp[-(r/\xi)^\alpha]$, computed by numerical integration.
The exponent $\alpha$ controls how sharply the aggregate ends: $\alpha = 1$ is the Teixeira model, $\alpha = 2$ the
Gaussian cut-off, and larger $\alpha$ approach a sharp edge.

## Sketch

:::{image} fig/sq_mass_fractal__exp__x_a__cut_off__sketch.svg
:alt: sketch of Mass fractal, stretched-exponential cut-off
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

**Stretched-exponential cut-off** $h(x) = e^{-x^\alpha}$:

$$
S(q) = 1 + \frac{D}{r_0^D}\int_0^\infty r^{D-1}\,e^{-(r/\xi)^\alpha}\,\frac{\sin qr}{qr}\,dr,
\qquad S(0) = 1 + \frac{D}{\alpha}\,\Gamma\Big(\frac D\alpha\Big)\Big(\frac{\xi}{r_0}\Big)^{D}.
$$

The integral is evaluated at all $q$ with a Gauss–Jacobi panel at $r = 0$ (weight $r^{D-1}$) and Gauss–Legendre
panels that resolve $\sin qr$ beyond (until 2026-12-23 C continued it beyond $q\xi = 100$ with the power law
$(q\xi)^{-D}$, up to 2 % off in $S - 1$). The port reproduces the Teixeira and Gaussian closed forms for $\alpha = 1, 2$ to $10^{-11}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `r0` | radius r₀ of the building blocks (monomers) | nm | 5 | (0, ∞) |
| 1 | `xi` | cut-off length ξ | nm | 100 | (0, ∞) |
| 2 | `D` | mass fractal dimension D | – | 2 | (1, 3] |
| 3 | `alpha` | exponent α of the cut-off exp(−(r/ξ)^α) | – | 2 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_mass_fractal__exp__x_a__cut_off__plot.svg
:alt: plot of sq_mass_fractal__exp__x_a__cut_off_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

:::{figure} fig/sq_mass_fractal__exp__x_a__cut_off__cutoffs.svg
:alt: The cut-off functions h(r/ξ) of the four mass-fractal structure factors.
:width: 560px

The cut-off functions h(r/ξ) of the four mass-fractal structure factors.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 401 | evaluated at q = 0 |
| slope d ln(S − 1) / d ln q | -2.146 | for q = 0.02324 … 0.1681 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_mass_fractal__exp__x_a__cut_off_")
p = f.defaults()[:4]  # [r0, xi, D, alpha] = [5, 100, 2, 2]
q = np.logspace(-4, 0.301, 200)
S = f.intensity(q, p)
```

## Notes

- α ≤ 0 is refused (α = 0 makes the integral diverge).
- Unlike the closed forms this function does not require ξ ≥ r₀.
- A sharper cut-off than the exponential often fits a narrow Guinier-to-power-law crossover better; Besselink & ten Elshof (2014) relate the sharpness to the polydispersity of the aggregates (Schulz-type cut-off, not in SASfit).
- Port notes: C fixed 2026-12-23: integrates by panels at all q (extrapolated (q ξ)^-D beyond q ξ = 100)

## History

- 2026-12-13 (C): q is kept in a local copy of the parameters; it was written into p[MAXPAR−1] of the caller's parameter block (a race when threads share it). Errors of the numerical integration are passed on. α = 0 is refused (the check was α < 0).
- 2026-12-23 (C and port): integrated at all q by panels; before, the power law (qξ)^−D was extrapolated beyond qξ = 100, which dropped the cut-off corrections (up to 2 % in S − 1).

## References

1. Sorensen, C. M. (2001). Light scattering by fractal aggregates: a review. Aerosol Sci. Technol. 35, 648–687. [doi:10.1080/02786820117868](https://doi.org/10.1080/02786820117868)
2. Sorensen, C. M. & Wang, G. M. (1999). Size distribution effect on the power law regime of the structure factor of fractal aggregates. Phys. Rev. E 60, 7143–7148. [doi:10.1103/PhysRevE.60.7143](https://doi.org/10.1103/PhysRevE.60.7143)
3. Teixeira, J. (1988). Small-angle scattering by fractal systems. J. Appl. Cryst. 21, 781–785. [doi:10.1107/S0021889888000263](https://doi.org/10.1107/S0021889888000263)
4. Besselink, R. & ten Elshof, J. E. (2014). Mass-fractal growth in niobia/silsesquioxane mixtures: a small-angle X-ray scattering study. J. Appl. Cryst. 47. [doi:10.1107/S1600576714017105](https://doi.org/10.1107/S1600576714017105)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_mass_fractal__exp_cut_off_`, {ref}`sq_mass_fractal__gaussian_cut_off_`, {ref}`sq_mass_fractal__overapsph_cut_off_`, {ref}`sq_mass_fractal_incl__nn_pertubation`
