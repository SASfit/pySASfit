```{raw} latex
\clearpage
```

(ff_mieshell)=
(ff_miesphere)=
# Mie scattering of a sphere

`ff_miesphere` · form factor · plugin `mie`

| | |
|---|---|
| **Function** | `sasfit_ff_miesphere`, `sasfit_ff_mieshell` |
| **Type** | form factor |
| **Plugin** | `mie` |
| **SASfit menu** | MieSphere (group `ff_plugins_mie`, header `sasfit_mie.h`) |
| **C source** | `src/plugins/mie/sasfit_ff_miesphere.c` |
| **Python port** | `pysasfit.studio.ports.magnetic_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 0.0001. |

## Description

Exact light-scattering intensity of a homogeneous sphere of any size and refractive index (Mie theory), as a function of q; for static light scattering when the Rayleigh–Gans–Debye approximation (the ordinary sphere form factor) fails. ff_mieshell is the coated sphere.

## Sketch

:::{image} fig/ff_miesphere_sketch.svg
:alt: sketch of Mie scattering of a sphere
:width: 360px
:::

## Mathematics

With the size parameter $x = 2\pi R/\lambda$ and the relative index $m$, the amplitude functions are the series of
Bohren & Huffman

$$
S_1 = \sum_{n=1}^{n_{\max}} \frac{2n+1}{n(n+1)}\,(a_n\pi_n + b_n\tau_n),\qquad
S_2 = \sum_{n=1}^{n_{\max}} \frac{2n+1}{n(n+1)}\,(a_n\tau_n + b_n\pi_n),
$$

with the Mie coefficients $a_n$, $b_n$ (Riccati–Bessel functions of $x$ and $mx$), the angular functions $\pi_n$,
$\tau_n$ of $\cos\theta$ and $n_{\max} = x + 4x^{1/3} + 2$.

**Coated sphere.** `ff_mieshell` has a core (radius R, index $m_c$) and a shell (thickness ΔR, index $m_s$),
computed with the coated-sphere coefficients (BHCOAT); for R = 0 it is the homogeneous sphere of radius ΔR. Its
imaginary parts follow DMiLay's convention: negative values absorb.

**Polarisation.** With $a = (1+{\rm pol})\pi/4$ the intensity is
$I = \big(\cos a\,|S_2|^2 + \sin a\,|S_1|^2\big)/(\cos a + \sin a)$: pol = −1 gives $|S_2|^2$ (polarisation in the
scattering plane), pol = +1 $|S_1|^2$ (perpendicular), pol = 0 the unpolarised average. The scattering angle follows
from $q = \frac{4\pi}{\lambda}\sin\frac\theta2$ with the wavelength λ in the solvent, so $q \le 4\pi/\lambda$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: radius of the sphere | nm | 20 | (0, ∞) |
| 1 | `lam_sol` | λ_sol: wavelength of the light in the solvent (vacuum wavelength / n_solvent) | nm | 6 | (0, ∞) |
| 2 | `m_re` | m_re: real part of the refractive index relative to the solvent | – | 1.2 | (0, ∞) |
| 3 | `m_im` | m_im: imaginary part (absorption; its sign is ignored) | – | 0 | ℝ |
| 4 | `pol` | pol: polarisation, −1 parallel, +1 perpendicular to the scattering plane, 0 unpolarised | – | 0 | [−1, 1] |

The plots and numbers below use the defaults with `R` = 200, `lam_sol` = 500.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_miesphere_plot.svg
:alt: plot of ff_miesphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5.315 | evaluated at q = 1.000e-07 |
| R_g (Guinier, from I(q) at small q) | 182.8 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.393 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_miesphere")
p = f.defaults()[:5]  # [R, lam_sol, m_re, m_im, pol] = [20, 6, 1.2, 0, 0]
p[0] = 200  # R, as in the plots
p[1] = 500  # lam_sol, as in the plots
q = np.logspace(-4, -1.6, 200)
I = f.intensity(q, p)
```

## Notes

- The C code uses MIEV0 (Wiscombe) for the sphere and DMiLay (Toon & Ackerman) for the coated sphere in single precision (f2c); the port uses the Bohren–Huffman recurrences in double precision (agreement ≈ 1e-4).
- Units: R and λ in the same length unit, q in its inverse.
- Port notes: Mie (light) scattering |S1|², |S2|² (Bohren-Huffman); C single precision (MIEV0, f2c)

## References

1. Bohren, C. F. & Huffman, D. R. (1983). Absorption and Scattering of Light by Small Particles. New York: Wiley.
2. Wiscombe, W. J. (1980). Improved Mie scattering algorithms. Appl. Opt. 19, 1505–1509. [doi:10.1364/AO.19.001505](https://doi.org/10.1364/AO.19.001505)
3. Toon, O. B. & Ackerman, T. P. (1981). Algorithms for the calculation of scattering by stratified spheres. Appl. Opt. 20, 3657–3660. [doi:10.1364/AO.20.003657](https://doi.org/10.1364/AO.20.003657)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere`, {ref}`ff_spherical_shell_i`
