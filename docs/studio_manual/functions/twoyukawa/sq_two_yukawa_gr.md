```{raw} latex
\clearpage
```

(sq_two_yukawa_gr)=
# Two-Yukawa pair correlation function g(r)

`sq_two_yukawa_gr` · structure factor · plugin `twoyukawa`

| | |
|---|---|
| **Function** | `sasfit_sq_two_yukawa_gr` |
| **Type** | structure factor |
| **Plugin** | `twoyukawa` |
| **SASfit menu** | 2-Yukawa g(r) (group `sq_plugins_yukawa`, header `sasfit_twoyukawa.h`) |
| **C source** | `src/plugins/twoyukawa/sasfit_sq_two_yukawa_gr.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06. |

## Description

The radial distribution function $g(r)$ of the two-Yukawa fluid in the MSA, as a function of the distance $r$ (the
argument that is called q for the other functions): the Fourier transform of $S(q)$ of `sq_two_yukawa`.
Useful to look at the local structure behind a fit, e.g. the contact peak of the attraction and the depletion
caused by the repulsion.

## Sketch

:::{image} fig/sq_two_yukawa_gr_sketch.svg
:alt: sketch of Two-Yukawa pair correlation function g(r)
:width: 360px
:::

## Mathematics

$$
g(r) = 1 + \frac{1}{2\pi^2 n r}\int_0^\infty q\,[S(q) - 1]\sin(qr)\,dq, \qquad n = \frac{\phi}{\tfrac{4\pi}{3}R^3},
$$

evaluated in reduced units ($\sigma = 1$) as a discrete sine transform of $S$ on 65 536 points
$q_i\sigma = 0.004\,i$ (up to $q\sigma \approx 262$, FFT of Numerical Recipes), which gives $g$ on the grid
$r_k = k\,\Delta r$, $\Delta r = 2\pi\sigma/(65\,536 \cdot 0.004) \approx 0.024\,\sigma$. Between the grid points $g$ is
interpolated (Steffen's monotone cubic); $g = 0$ for $r < \Delta r$ and $g = 1$ beyond the grid. The result is
cached for the last parameter set (per thread).

Inside the core the MSA gives $g \approx 0$ (exactly 0 in the exact solution; the truncated transform leaves small
oscillations); the contact value $g(\sigma^+)$ is large for a strong short-range attraction.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | radius of the hard core; contact distance σ = 2R | nm | 50 | (0, ∞) |
| 1 | `K1` | strength K₁ in k_BT of the first Yukawa term (K > 0 attraction, K < 0 repulsion) | k_BT | 6 | (-∞, ∞) |
| 2 | `lambda1` | range λ₁ of the first term in units of σ = 2R; Z₁ = 1/λ₁ | σ | 0.1 | (0, ∞) |
| 3 | `K2` | strength K₂ in k_BT of the second Yukawa term | k_BT | -1 | (-∞, ∞) |
| 4 | `lambda2` | range λ₂ of the second term in units of σ; Z₂ = 1/λ₂ | σ | 0.5 | (0, ∞), λ₂ ≠ λ₁ |
| 5 | `phi` | volume fraction of the particles (used if molarity = 0) | – | 0.2 | [0, 1) |
| 6 | `molarity` | particle concentration; if > 0 it replaces φ = (4π/3) R³ N_A·molarity·10⁻²⁴ (R in nm) | mol/l | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_two_yukawa_gr_plot.svg
:alt: plot of sq_two_yukawa_gr
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `K1`.

## Interaction potential and pair correlation

:::{image} fig/sq_two_yukawa_gr_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| main peak position r* | 100.7 |  |
| main peak height g(r*) | 5.468 |  |
| second virial coefficient B₂ | -1.414e+07 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_two_yukawa_gr")
p = f.defaults()[:7]  # [R, K1, lambda1, K2, lambda2, phi, molarity] = [50, 6, 0.1, -1, 0.5, 0.2, 0]
r = np.linspace(0, 400, 200)
y = f.intensity(r, p)  # g(r), argument r
```

## Notes

- The g(r) panel below is an independent transform of the S(q) of sq_two_yukawa (Lanczos-windowed quadrature) and agrees with this function up to the ringing of the transforms.
- Each new parameter set costs one solution of the MSA and 65 536 evaluations of S(q) plus an FFT.
- Port notes: argument r. C fixed 2026-11-27: the transform used the dimensional dq (g(r) ~ 1 inside the core) and shifted S(q) and g(r) by one grid point; R_old was never updated

## History

- 2026-11-27 (C): the transform used the dimensional q step (g ≈ 1 inside the core), S(q) and g(r) were shifted by one grid point, and the cache never recognised R.
- 2026-12-13 (C): parameters no longer written back (K₁/K₂ swapped in place for λ₁ > λ₂, φ and molarity, Z₁/Z₂ into p[MAXPAR−1/−2]); cache and spline per thread; the three work arrays of 65 536 doubles (1.5 MB) are allocated on the heap instead of the stack.
- 2026-12-23 (C): clamp |K| ≥ 10⁻⁴ and root selection for small K as in sq_two_yukawa.

## References

1. Liu, Y., Chen, W.-R. & Chen, S.-H. (2005). Cluster formation in two-Yukawa fluids. J. Chem. Phys. 122, 044507.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_two_yukawa`, {ref}`sq_two_yukawa_potential`
