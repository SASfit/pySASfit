```{raw} latex
\clearpage
```

(ff_cylinder)=
# Cylinder

`ff_cylinder` · form factor · plugin `cylinders`

| | |
|---|---|
| **Function** | `sasfit_ff_cylinder`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `cylinders` |
| **SASfit menu** | Cylinder (group `ff_plugins_cylindrical_obj`, header `sasfit_cylinders.h`) |
| **C source** | `src/plugins/cylinders/sasfit_ff_cylinder.c` |
| **Python port** | `pysasfit.studio.ports.cylinders` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Homogeneous right circular cylinder of radius $R$ and length $L$, averaged over all orientations (isotropic
solution). It covers the whole range from flat discs ($L \ll R$) to long rods ($L \gg R$); for very long
cylinders `ff_longcylinder` evaluates the same model faster with the rod approximation.

## Sketch

:::{image} fig/ff_cylinder_sketch.svg
:alt: sketch of Cylinder
:width: 360px
:::

## Mathematics

For a cylinder whose axis makes the angle $\alpha$ with $\mathbf q$ the amplitude is

$$
F(q,\alpha) = \eta\,\pi R^2 L\; \frac{2 J_1(qR\sin\alpha)}{qR\sin\alpha}\;
\frac{\sin(\tfrac12 qL\cos\alpha)}{\tfrac12 qL\cos\alpha},
$$

with the Bessel function $J_1$. The orientation average gives

$$
I(q) = \int_0^{\pi/2} F(q,\alpha)^2 \sin\alpha \,\mathrm d\alpha ,
\qquad
\bar F(q) = \int_0^{\pi/2} F(q,\alpha) \sin\alpha \,\mathrm d\alpha ,
$$

where $\bar F$ is what the amplitude function `_f` returns. The volume function `_v` returns $V = \pi R^2 L$.

Limits: $I(0) = \eta^2 V^2$ and $R_g^2 = R^2/2 + L^2/12$. For long cylinders ($L \gg R$) the intermediate range
$1/L \ll q \ll 1/R$ shows the rod behaviour $I(q) \simeq \eta^2 (\pi R^2)^2 L\,\pi/q$, for discs ($L \ll R$) the
$q^{-2}$ behaviour of a thin sheet. At large $q$, $\langle I\rangle \simeq 2\pi\eta^2 S q^{-4}$ with
$S = 2\pi R^2 + 2\pi R L$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | radius of the cross-section | nm | 5 | [0, ∞) |
| 1 | `dummy` | unused |  |  | unused |
| 2 | `L` | length of the cylinder | nm | 40 | [0, ∞) |
| 3 | `eta` | scattering length density contrast to the solvent | [η] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_cylinder_plot.svg
:alt: plot of ff_cylinder
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `L`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 9.870e+06 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 3142 |  |
| R_g (Guinier, from I(q) at small q) | 12.08 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.012 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_cylinder")
p = f.defaults()[:4]  # [R, dummy, L, eta] = [5, 0, 40, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## Notes

- The orientation average is a one-dimensional integral; the port uses Gauss–Legendre panels whose number grows with q·max(R, L/2), so that the oscillations of the integrand are resolved at every q.
- R and L can each carry a size distribution; the volume function then uses the distributed value.

## References

1. Fournet, G. (1951). Étude théorique et expérimentale de la diffusion des rayons X par les ensembles denses de particules. Bull. Soc. Fr. Minéral. Cristallogr. 74, 39–113.
2. Guinier, A. & Fournet, G. (1955). Small-Angle Scattering of X-Rays. New York: Wiley.
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_longcylinder`, {ref}`ff_disc`, {ref}`ff_rod`, {ref}`ff_cylshell1`, {ref}`ff_cylinder_opo`, {ref}`ff_cylinder_opo_random`, {ref}`ff_js_multishell_cylinder`, {ref}`ff_js_multishell_disc`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_cylshell1` with t = 0 is {ref}`ff_cylinder`.
- {ref}`ff_cylinder_opo_random` is {ref}`ff_cylinder` with R = a, L = 2νa.
- {ref}`ff_longcylinder` is Porod's approximation of {ref}`ff_cylinder` for L ≫ R: better than $1.3\cdot10^{-4}$ for qR < 3 at L/R = 20; up to 8 % (L/R = 20), 0.8 % (50), 0.1 % (100) in the minima up to qR = 30.
- {ref}`ff_js_multishell_cylinder` with n = 1 and flat ends is {ref}`ff_cylinder`.
- {ref}`ff_js_multishell_disc` with n = 1 is {ref}`ff_cylinder` with R = r1 and L = 2 t1.

The same model in other packages:

- SasView `cylinder`: same model
- SasView marketplace `long_cylinder`: same (501-point quadrature)
- pySCAtter `Cylinder`: same (L = 2νR)
- Jscatter `ff.cylinder`: same up to its orientation quadrature (3·10⁻⁵ with nalpha = 200)
