```{raw} latex
\clearpage
```

(sq_mass_fractal__gaussian_cut_off_)=
# Mass fractal, Gaussian cut-off

`sq_mass_fractal__gaussian_cut_off_` · structure factor · plugin `fractal_obj`

| | |
|---|---|
| **Function** | `sasfit_sq_mass_fractal__gaussian_cut_off_` |
| **Type** | structure factor |
| **Plugin** | `fractal_obj` |
| **SASfit menu** | Mass Fractal (Gaussian Cut-Off) (group `sq_plugins_fractal_objects`, header `sasfit_fractal_obj.h`) |
| **C source** | `src/plugins/fractal_obj/sasfit_sq_mass_fractal__gaussian_cut_off_.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Structure factor of the building blocks inside a mass-fractal aggregate whose correlations end with a Gaussian
cut-off $\exp[-(r/\xi)^2]$. Compared with the exponential cut-off the crossover from the Guinier region to the
fractal power law is sharper.

## Sketch

:::{image} fig/sq_mass_fractal__gaussian_cut_off__sketch.svg
:alt: sketch of Mass fractal, Gaussian cut-off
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

**Gaussian cut-off** $h(x) = e^{-x^2}$:

$$
S(q) = 1 + \frac{D}{2}\,\Gamma\Big(\frac D2\Big)\Big(\frac{\xi}{r_0}\Big)^{D}\;
{}_1F_1\Big(\frac D2;\ \frac32;\ -\frac{q^2\xi^2}{4}\Big),
\qquad S(0) = 1 + \Gamma\Big(\frac D2 + 1\Big)\Big(\frac{\xi}{r_0}\Big)^{D}.
$$

The radius of gyration of the aggregate is $R_g^2 = D\xi^2/4$. For $q\xi \ge 10$ where GSL's ${}_1F_1$ fails, the
leading asymptotic term ${}_1F_1 \approx \Gamma(3/2)/\Gamma(3/2 - D/2)\,(q\xi/2)^{-D}$ is used.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `r0` | radius r₀ of the building blocks (monomers) | nm | 5 | (0, ∞) |
| 1 | `xi` | cut-off length ξ of the fractal correlations | nm | 100 | ξ ≥ r₀ |
| 2 | `D` | mass fractal dimension D | – | 2 | (1, 3] |

Conditions between parameters (checked before evaluation):

- error if `xi < r0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_mass_fractal__gaussian_cut_off__plot.svg
:alt: plot of sq_mass_fractal__gaussian_cut_off_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `D`.

:::{figure} fig/sq_mass_fractal__gaussian_cut_off__cutoffs.svg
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

f = ports.get("sq_mass_fractal__gaussian_cut_off_")
p = f.defaults()[:3]  # [r0, xi, D] = [5, 100, 2]
q = np.logspace(-4, 0.301, 200)
S = f.intensity(q, p)
```

## Notes

- The C check requires ξ ≥ r₀.
- Port notes: C fixed: large q xi branch (returned P16 without the 1F1 factor; NaN asymptotic)

## History

- 2026-11-27 (C): the asymptotic branch returned the prefactor without ₁F₁ and was NaN (power of a negative number); now 1 + prefactor · leading term.

## References

1. Sorensen, C. M. (2001). Light scattering by fractal aggregates: a review. Aerosol Sci. Technol. 35, 648–687. [doi:10.1080/02786820117868](https://doi.org/10.1080/02786820117868)
2. Sorensen, C. M. & Wang, G. M. (1999). Size distribution effect on the power law regime of the structure factor of fractal aggregates. Phys. Rev. E 60, 7143–7148. [doi:10.1103/PhysRevE.60.7143](https://doi.org/10.1103/PhysRevE.60.7143)
3. Teixeira, J. (1988). Small-angle scattering by fractal systems. J. Appl. Cryst. 21, 781–785. [doi:10.1107/S0021889888000263](https://doi.org/10.1107/S0021889888000263)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_mass_fractal__exp_cut_off_`, {ref}`sq_mass_fractal__exp__x_a__cut_off_`, {ref}`sq_mass_fractal__overapsph_cut_off_`, {ref}`sq_mass_fractal_incl__nn_pertubation`
