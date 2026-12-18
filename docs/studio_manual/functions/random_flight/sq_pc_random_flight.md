```{raw} latex
\clearpage
```

(sq_pc_random_flight)=
# Random flight with fluctuating step length

`sq_pc_random_flight` · structure factor · plugin `random_flight`

| | |
|---|---|
| **Function** | `sasfit_sq_pc_random_flight` |
| **Type** | structure factor |
| **Plugin** | `random_flight` |
| **SASfit menu** | PC random flight (group `sq_plugins_fractal_objects`, header `sasfit_random_flight.h`) |
| **C source** | `src/plugins/random_flight/sasfit_sq_pc_random_flight.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Random flight of $n$ points as `sq_random_flight`, with step lengths that scatter around $D$ with a Gaussian width
$\Delta$; the factor $e^{-q^2\Delta^2/2}$ damps every step and smooths the oscillations of $S(q)$.

## Sketch

:::{image} fig/sq_pc_random_flight_sketch.svg
:alt: sketch of Random flight with fluctuating step length
:width: 360px
:::

## Mathematics

$$
S_n(q) = 1 + \frac{2}{n}\sum_{k=1}^{n-1}(n-k)\,a^k, \qquad a = \frac{\sin qD}{qD}\;e^{-q^2\Delta^2/2},
$$

with the same closed form as for `sq_random_flight`. The damping factor is the Debye–Waller-like average of a
Gaussian spread of the step; averaging $\sin(qb)/(qb)$ exactly over $b$ would also change the $1/(qb)$ factor
(negligible for $\Delta \ll D$). $S_n(0) = n$; for $qD < 10^{-3}$ a Taylor series with
$\langle b^2\rangle = D^2 + 3\Delta^2$ is used.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `D` | mean step length D | nm | 50 | [0, ∞) |
| 1 | `n` | number n of points (non-integer: linear interpolation) | – | 10 | [1, ∞) |
| 2 | `Delta` | standard deviation Δ of the step length | nm | 5 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_pc_random_flight_plot.svg
:alt: plot of sq_pc_random_flight
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Delta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 10 | evaluated at q = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_pc_random_flight")
p = f.defaults()[:3]  # [D, n, Delta] = [50, 10, 5]
q = np.logspace(-3, 0, 200)
S = f.intensity(q, p)
```

## Notes

- Δ = 0 is refused; use sq_random_flight.
- Port notes: direct sum

## History

- 2026-11-27 (C): the small-q series used the parameter n instead of the integer part; direct sum where the closed form cancels.
- 2026-12-13 (C): q, qD and qΔ in a local copy of the parameters (were written into p[MAXPAR−1…3] of the caller).

## References

1. Burchard, W. & Kajiwara, K. (1970). The statistics of stiff chain molecules. I. The particle scattering factor. Proc. R. Soc. London Ser. A 316, 185–199. [doi:10.1098/rspa.1970.0073](https://doi.org/10.1098/rspa.1970.0073)
2. Larsen, A. H., Pedersen, J. S. & Arleth, L. (2020). Assessment of structure factors for analysis of small-angle scattering data from desired or undesired aggregates. J. Appl. Cryst. 53. [doi:10.1107/S1600576720006500](https://doi.org/10.1107/S1600576720006500)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_random_flight`
