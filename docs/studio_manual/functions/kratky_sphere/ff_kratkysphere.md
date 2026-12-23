```{raw} latex
\clearpage
```

(ff_kratkysphere)=
# Slit-smeared sphere with fractal aggregation

`ff_kratkysphere` · form factor · plugin `kratky_sphere`

| | |
|---|---|
| **Function** | `sasfit_ff_kratkysphere` |
| **Type** | form factor |
| **Plugin** | `kratky_sphere` |
| **SASfit menu** | KratkySphere (group `ff_devel`, header `sasfit_kratky_sphere.h`) |
| **C source** | `src/plugins/kratky_sphere/sasfit_ff_kratkysphere.c` |
| **Python port** | `pysasfit.studio.ports.spheres` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Sphere form factor, optionally multiplied by the fractal structure factor of Teixeira, and averaged over the perpendicular q component of a Kratky slit camera (slit smearing).

## Sketch

:::{image} fig/ff_kratkysphere_sketch.svg
:alt: sketch of Slit-smeared sphere with fractal aggregation
:width: 360px
:::

## Mathematics

$$
I_0(q) = \Big(\eta\frac{4\pi}{3}R^3\Phi(qR)\Big)^2\big[1 + P_{16}(q)\big],\qquad
P_{16} = {\rm scale}\,\frac{D\,\Gamma(D-1)\sin\big((D-1)\arctan q\xi\big)}{(qR_0)^D\,(1 + 1/(q\xi)^2)^{(D-1)/2}},
$$

and $I(q) = \frac{1}{\Delta q_\perp}\int_0^{\Delta q_\perp}I_0\big(\sqrt{q^2 + q_\perp^2}\big)\,\mathrm dq_\perp$
($\Delta q_\perp = 0$: no smearing).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: sphere radius | nm | 5 | [0, ∞) |
| 1 | `+-Delta_q_perp` | Δq⊥: half length of the slit in q | nm⁻¹ | 0.05 | [0, ∞) |
| 2 | `eta` | η: contrast | nm⁻² | 1 | [0, ∞) |
| 3 | `R0` | R₀: radius of the building blocks of the fractal | nm | 1 | [0, ∞) |
| 4 | `xi` | ξ: correlation length of the fractal (0: no fractal term) | nm | 0 | [0, ∞) |
| 5 | `D` | D: fractal dimension | – | 2 | (1, ∞) |
| 6 | `scale` | scale: amplitude of the fractal term | – | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_kratkysphere_plot.svg
:alt: plot of ff_kratkysphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `+-Delta_q_perp`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.730e+05 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 3.874 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.615 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_kratkysphere")
p = f.defaults()[:7]  # [R, +-Delta_q_perp, eta, R0, xi, D, scale] = [5, 0.05, 1, 1, 0, 2, 0]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
```

## Notes

- Port notes: C: 0/0 for Delta_q_perp = 0; the port returns the unsmeared limit

## History

- 2026-11-18: Δq⊥ = 0 gave 0/0 in C (now the unsmeared limit).

## References

1. Teixeira, J. (1988). Small-angle scattering by fractal systems. J. Appl. Cryst. 21, 781–785. [doi:10.1107/S0021889888000263](https://doi.org/10.1107/S0021889888000263)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere`, {ref}`sq_mass_fractal__exp__x_a__cut_off_`
