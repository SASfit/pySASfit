```{raw} latex
\clearpage
```

(sq_square_well_potential_2)=
# Narrow square well, first order in density

`sq_square_well_potential_2` · structure factor · plugin `hs_plus_shoulder_or_well`

| | |
|---|---|
| **Function** | `sasfit_sq_square_well_potential_2` |
| **Type** | structure factor |
| **Plugin** | `hs_plus_shoulder_or_well` |
| **SASfit menu** | Square Well Potential 2 (group `sq_plugins_sticky_hard_sphere`, header `sasfit_hs_plus_shoulder_or_well.h`) |
| **C source** | `src/plugins/hs_plus_shoulder_or_well/sasfit_sq_square_well_potential_2.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Structure factor of hard spheres with a narrow attractive square well of width $\Delta$ at contact, to first order
in the density: $S(q) = 1 + n\,\hat f(q)$ with the Mayer function of the potential. It is the low-density (second
virial) limit and is only meaningful for dilute systems ($\phi \lesssim 0.05$); at larger $\phi$ it becomes
negative at small $q$.

## Sketch

:::{image} fig/sq_square_well_potential_2_sketch.svg
:alt: sketch of Narrow square well, first order in density
:width: 360px
:::

## Mathematics

With $\sigma = 2R_{HS}$, $k = q\sigma$ and $n = 6\phi/(\pi\sigma^3)$,

$$
S(q) = 1 + n\,\hat f(q) = 1 - 4\pi n\sigma^3\,\frac{\sin k - k\cos k}{k^3}
+ 4\pi n\sigma^2\left(e^{\varepsilon/k_BT} - 1\right)\Delta\,\frac{\sin k}{k},
$$

the transform of the Mayer function $f = -1$ ($r < \sigma$), $e^{\varepsilon/k_BT} - 1$ ($\sigma < r < \sigma + \Delta$,
evaluated for $\Delta \ll \sigma$). At $q = 0$

$$
S(0) = 1 - 2nB_2 = 1 - 8\phi + 24\phi\left(e^{\varepsilon/k_BT} - 1\right)\frac{\Delta}{\sigma} .
$$

**Interaction.** $U = \infty$ ($r < \sigma$), $-\varepsilon$ ($\sigma < r < \sigma + \Delta$), 0 beyond;
$B_2 = \tfrac{2\pi\sigma^3}{3} - 2\pi\sigma^2\Delta\,(e^{\varepsilon/k_BT} - 1)$ (thin-well limit).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RHS` | hard-sphere radius; contact distance σ = 2·RHS | nm | 50 | [0, ∞) |
| 1 | `fp` | volume fraction of the hard spheres | – | 0.02 | [0, 1) |
| 2 | `epsi/kT` | well depth ε/k_BT (≥ 0, attractive) | – | 0.5 | [0, ∞) |
| 3 | `Delta` | width of the well (absolute, Δ ≪ 2RHS) | nm | 2 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_square_well_potential_2_plot.svg
:alt: plot of sq_square_well_potential_2
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsi/kT`.

## Interaction potential and pair correlation

:::{image} fig/sq_square_well_potential_2_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.8462 | isothermal compressibility |
| main peak position q* | 0.05841 |  |
| main peak height S(q*) | 1.013 |  |
| second virial coefficient B₂ | 2.011e+06 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_square_well_potential_2")
p = f.defaults()[:4]  # [RHS, fp, epsi/kT, Delta] = [50, 0.02, 0.5, 2]
q = np.linspace(0, 0.2, 200)
S = f.intensity(q, p)
```

## Notes

- Default volume fraction 0.02 (since 2026-12-13; the former default 0.2 lies far outside the validity of a first-order expansion and gives S(0) < 0).
- For concentrated systems use the sticky hard sphere or the square-well closures of this plugin.
- C fix 2026-11-27: the small-x series of (sin x − x cos x)/x³ used the integer 1/3 (= 0).
- Port notes: C fix 2026-11-27: 1/3 (integer 0) in the small-x series

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_sticky_hard_sphere_2`, {ref}`sq_square_well_potential`, {ref}`sq_thin_square_well_potential`
