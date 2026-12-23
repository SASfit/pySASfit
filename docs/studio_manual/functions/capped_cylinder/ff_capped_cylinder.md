```{raw} latex
\clearpage
```

(ff_capped_cylinder)=
# Cylinder with spherical end caps

`ff_capped_cylinder` · form factor · plugin `capped_cylinder`

| | |
|---|---|
| **Function** | `sasfit_ff_capped_cylinder`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `capped_cylinder` |
| **SASfit menu** | capped_cylinder (group `ff_plugins_cylindrical_obj`, header `sasfit_capped_cylinder.h`) |
| **C source** | `src/plugins/capped_cylinder/sasfit_ff_capped_cylinder.c` |
| **Python port** | `pysasfit.studio.ports.opo` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07. |

## Description

Randomly oriented cylinder (radius R, length L) with spherical caps whose centres lie at the distance h beyond the ends (h = 0: hemispheres, h < 0: lens-shaped caps), with log-normal distributions of R and L; e.g. rod-like micelles or nanorods with rounded ends.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_capped_cylinder.png
:alt: Cylinder of radius r and length L with spherical caps of radius R = √(h² + r²) whose centres lie at h beyond the ends
:width: 440px

Cylinder of radius r and length L with spherical caps of radius R = √(h² + r²) whose centres lie at h beyond the ends: h > 0 (left), h < 0 (lens-shaped caps, middle), L = 0 (right). (Figure from the SASfit manual.)
:::

## Mathematics

With the cap radius $R_c = \sqrt{h^2 + r^2}$ and the angle α between q and the axis (Kaya 2004),

$$
A = \pi r^2L\,j_0\big(\tfrac{qL}{2}\cos\alpha\big)\Lambda(qr\sin\alpha)
 + 4\pi R_c^3\int_{-h/R_c}^{1}\cos\big[q\cos\alpha\,(R_ct + h + L/2)\big](1-t^2)\,
 \frac{J_1\big(qR_c\sin\alpha\sqrt{1-t^2}\big)}{qR_c\sin\alpha\sqrt{1-t^2}}\,\mathrm dt,
$$

$I = \eta^2\langle\int_0^1 A^2\,\mathrm d\cos\alpha\rangle_{r,L}$. As in the C code, only the cylinder radius is
distributed; the caps keep the radius $R_c$ of the median r. The log-normal averages use 48-point Gauss–Hermite
quadrature in ln r and ln L, the orientation and the cap integral Gauss–Legendre rules (C and port).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `r` | r: cylinder radius (median) | nm | 10 | (0, ∞) |
| 1 | `sigma_r` | σ_r: width of the log-normal of r | – | 0.1 | (0, ∞) |
| 2 | `h` | h: distance of the cap centres from the cylinder ends (cap radius √(h² + r²)) | nm | 0 | ℝ |
| 3 | `dummy` | unused | – |  | unused |
| 4 | `L` | L: cylinder length (median) | nm | 50 | [0, ∞) |
| 5 | `sigma_L` | σ_L: width of the log-normal of L | – | 0.1 | (0, ∞) |
| 6 | `eta` | η: contrast | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_capped_cylinder_plot.svg
:alt: plot of ff_capped_cylinder
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `h`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 4.252e+08 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1.99e+04 |  |
| R_g (Guinier, from I(q) at small q) | 19.99 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.032 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_capped_cylinder")
p = f.defaults()[:7]  # [r, sigma_r, h, dummy, L, sigma_L, eta] = [10, 0.1, 0, 0, 50, 0.1, 1]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for r = p[0]
```

## Notes

- The port requires σ_r, σ_L > 0 as the C code (log-normal integration).
- Port notes: log-normal of R and L by Gauss-Hermite (C fixed 2026-12-23: the same rules, before cubature over find_LogNorm_int_range; c_compat=True reproduces that range)

## History

- 2026-12-23 (C): Gauss–Hermite / Gauss–Legendre rules as in the port instead of sasfit_cubature over the truncated ranges of find_LogNorm_int_range (which took minutes per q); C and port agree to 10⁻⁹.

## References

1. Kaya, H. (2004). Scattering from cylinders with globular end-caps. J. Appl. Cryst. 37, 223–230. [doi:10.1107/S0021889804000020](https://doi.org/10.1107/S0021889804000020)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder`, {ref}`ff_rodlike_micelle_plusprism`, {ref}`ff_js_multishell_cylinder`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_multishell_cylinder` with n = 1 and caps is {ref}`ff_capped_cylinder` with $\sigma_r = \sigma_L = 0$, for every h (agreement $10^{-12}$).

The same model in other packages:

- SasView `capped_cylinder`: same for lens caps (h < 0), agreement 6·10⁻⁵
