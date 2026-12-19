```{raw} latex
\clearpage
```

(ff_cspline8)=
(ff_steffen8)=
(ff_akima8)=
# Spline through 8 points (Akima, cubic, Steffen)

`ff_akima8` · form factor · plugin `spline`

| | |
|---|---|
| **Function** | `sasfit_ff_akima8`, `sasfit_ff_cspline8`, `sasfit_ff_steffen8` |
| **Type** | form factor |
| **Plugin** | `spline` |
| **SASfit menu** | Akima8 (FF) (group `ff_user2`, header `sasfit_spline.h`) |
| **C source** | `src/plugins/spline/sasfit_ff_akima8.c` |
| **Python port** | `pysasfit.studio.ports.sdists` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Free-form curve through 8 equidistant nodes between x_min and x_max, interpolated by an Akima, a natural cubic or Steffen's monotonic spline; for model-free backgrounds or shapes. The size-distribution versions are the sd_*8 functions.

## Mathematics

The nodes are $x_k = x_{\min} + (k-1)(x_{\max} - x_{\min})/7$, $k = 1 \dots 8$, with values $y_k$; the function is
the interpolating spline through them and 0 outside $[x_{\min}, x_{\max}]$:

* `ff_akima8`: Akima spline (local, little overshoot);
* `ff_cspline8`: natural cubic spline;
* `ff_steffen8`: Steffen's monotonic spline (no overshoot between monotonic data).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `xmin` | x_min: position of the first node | nm⁻¹ | 0 | ℝ |
| 1 | `xmax` | x_max: position of the last node | nm⁻¹ | 100 | ℝ |
| 2 | `y1` | y1: value at node 1 | – | 0.3 | ℝ |
| 3 | `y2` | y2: value at node 2 | – | 0.8 | ℝ |
| 4 | `y3` | y3: value at node 3 | – | 1 | ℝ |
| 5 | `y4` | y4: value at node 4 | – | 0.8 | ℝ |
| 6 | `y5` | y5: value at node 5 | – | 0.5 | ℝ |
| 7 | `y6` | y6: value at node 6 | – | 0.3 | ℝ |
| 8 | `y7` | y7: value at node 7 | – | 0.15 | ℝ |
| 9 | `y8` | y8: value at node 8 | – | 0.05 | ℝ |

Conditions between parameters (checked before evaluation):

- error if `xmin < xmax`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_akima8_plot.svg
:alt: plot of ff_akima8
:width: 560px
:::

Computed with the Python port for the default parameters.

:::{figure} fig/ff_akima8_cmp.svg
:alt: The three interpolants through the default nodes.
:width: 560px

The three interpolants through the default nodes.
:::

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_akima8")
p = f.defaults()[:10]  # [xmin, xmax, y1, y2, y3, y4, y5, y6, y7, y8] = [0, 100, 0.3, 0.8, 1, 0.8, 0.5, 0.3, 0.15, 0.05]
x = np.linspace(-5, 105, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- Port notes: GSL akima interpolation through 8 equidistant nodes in (xmin, xmax), 0 at the ends

## References

1. Akima, H. (1970). A new method of interpolation and smooth curve fitting based on local procedures. J. ACM 17, 589–602. [doi:10.1145/321607.321609](https://doi.org/10.1145/321607.321609)
2. Steffen, M. (1990). A simple method for monotonic interpolation in one dimension. Astron. Astrophys. 239, 443–450.
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sd_akima8`, {ref}`ff_polynom`
