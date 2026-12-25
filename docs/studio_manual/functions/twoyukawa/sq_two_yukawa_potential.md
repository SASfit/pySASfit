```{raw} latex
\clearpage
```

(sq_two_yukawa_potential)=
# Two-Yukawa pair potential

`sq_two_yukawa_potential` · structure factor · plugin `twoyukawa`

| | |
|---|---|
| **Function** | `sasfit_sq_two_yukawa_potential` |
| **Type** | structure factor |
| **Plugin** | `twoyukawa` |
| **SASfit menu** | 2-Yukawa potential (group `sq_plugins_yukawa`, header `sasfit_twoyukawa.h`) |
| **C source** | `src/plugins/twoyukawa/sasfit_sq_two_yukawa_potential.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

The pair potential $U(r)/k_BT$ for which `sq_two_yukawa` is solved, as a function of the distance $r$ (the
argument that is called q for the other functions). Useful to look at the potential behind a fit; it is not a
structure factor and is not used in an intensity.

## Sketch

:::{image} fig/sq_two_yukawa_potential_sketch.svg
:alt: sketch of Two-Yukawa pair potential
:width: 360px
:::

## Mathematics

With $x = r/(2R)$ and $Z_j = 1/\lambda_j$,

$$
\frac{U(r)}{k_BT} = -K_1\,\frac{e^{-Z_1(x-1)}}{x} - K_2\,\frac{e^{-Z_2(x-1)}}{x} \quad (x \ge 1), \qquad
\frac{U(r)}{k_BT} = 10^{42} \quad (x < 1).
$$

At contact $U(\sigma^+)/k_BT = -K_1 - K_2$. The Mayer function $f = e^{-U/k_BT} - 1$ gives the second virial
coefficient $B_2 = -2\pi\int_0^\infty f(r)\,r^2\,dr$ (below; the hard core contributes $2\pi\sigma^3/3$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | radius of the hard core; contact distance σ = 2R | nm | 50 | (0, ∞) |
| 1 | `K1` | strength K₁ in k_BT of the first Yukawa term (K > 0 attraction, K < 0 repulsion) | k_BT | 6 | (-∞, ∞) |
| 2 | `lambda1` | range λ₁ of the first term in units of σ = 2R; Z₁ = 1/λ₁ | σ | 0.1 | (0, ∞) |
| 3 | `K2` | strength K₂ in k_BT of the second Yukawa term | k_BT | -1 | (-∞, ∞) |
| 4 | `lambda2` | range λ₂ of the second term in units of σ; Z₂ = 1/λ₂ | σ | 0.5 | (0, ∞), λ₂ ≠ λ₁ |
| 5 | `phi` | not used | – | 0.2 | [0, 1] |
| 6 | `molarity` | not used | – | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_two_yukawa_potential_plot.svg
:alt: plot of sq_two_yukawa_potential
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `lambda2`.

## Interaction potential and pair correlation

:::{image} fig/sq_two_yukawa_potential_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| contact value U(100+)/k_BT | -4.992 | first r outside the core |
| minimum U/k_BT | -4.992 | at r = 100 |
| second virial coefficient B₂ | -1.414e+07 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_two_yukawa_potential")
p = f.defaults()[:7]  # [R, K1, lambda1, K2, lambda2, phi, molarity] = [50, 6, 0.1, -1, 0.5, 0.2, 0]
r = np.linspace(0, 400, 200)
y = f.intensity(r, p)  # U(r)/kT, argument r
```

## Notes

- The plot leaves out the hard core (U = 10⁴² for r < 2R).
- The g(r) panel belongs to the structure factor sq_two_yukawa with the same parameters.
- Port notes: argument: r (same length unit as R)

## History

- 2026-12-13 (C and port): the factor 1/x was missing, i.e. the function was not the potential of the MSA solution of sq_two_yukawa (it gave −K₁e^{−Z₁(x−1)} − K₂e^{−Z₂(x−1)}). Z₁, Z₂ are no longer written into p[MAXPAR−1], p[MAXPAR−2], and a small K is clipped to ±0.001 with its sign.
- 2026-12-23 (C and port): a small K is clipped to ±10⁻⁴ (as in sq_two_yukawa).

## References

1. Liu, Y., Chen, W.-R. & Chen, S.-H. (2005). Cluster formation in two-Yukawa fluids. J. Chem. Phys. 122, 044507.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_two_yukawa`, {ref}`sq_two_yukawa_gr`
