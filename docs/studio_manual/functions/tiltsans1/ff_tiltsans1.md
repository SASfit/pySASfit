```{raw} latex
\clearpage
```

(ff_tiltsans1)=
# Tilted velocity selector: wavelength calibration

`ff_tiltsans1` · form factor · plugin `tiltsans1`

| | |
|---|---|
| **Function** | `sasfit_ff_tiltsans1` |
| **Type** | form factor |
| **Plugin** | `tiltsans1` |
| **SASfit menu** | tiltSANS1 (group `ff_sans`, header `sasfit_tiltsans1.h`) |
| **C source** | `src/plugins/tiltsans1/sasfit_ff_tiltsans1.c` |
| **Python port** | `pysasfit.studio.ports.aniso` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Instrument helper: neutron wavelength of a tilted velocity selector as a function of its rotation speed, or the scattering angle of the d₀₀₁ reflection (silver behenate) at that wavelength, for calibration fits.

## Mathematics

With the rotation speed ω (rpm, the abscissa) and the tilt $\vartheta = -({\rm tilt}_0 + \Delta{\rm tilt})$:

$$
\lambda(\omega) = \frac{12721 - 611.74\vartheta - 12.444\vartheta^2 - 0.12411\vartheta^3 + 0.00583\vartheta^4}{\omega}
 + 0.0122 + 3.61\cdot10^{-4}\vartheta + 3.14\cdot10^{-4}\vartheta^2 + 3.05\cdot10^{-5}\vartheta^3 + 9.32\cdot10^{-7}\vartheta^4,
$$

(Å; calibration polynomial of the selector), and $2\theta = 2\arcsin(\lambda/2d_{001})$ in degrees.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `tilt0` | tilt₀: nominal tilt angle of the selector | deg | 0 | ℝ |
| 1 | `Delta_tilt` | Δtilt: tilt correction | deg | 0 | ℝ |
| 2 | `d001` | d₀₀₁: lattice spacing of the calibrant (AgBeh 58.38 Å) | Å | 58.38 | (0, ∞) |
| 3 | `TOForAgBeh` | TOForAgBeh: ≥ 1 returns λ (time-of-flight data), < 1 returns 2θ of the reflection | – | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_tiltsans1_plot.svg
:alt: plot of ff_tiltsans1
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `tilt0`.

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_tiltsans1")
p = f.defaults()[:4]  # [tilt0, Delta_tilt, d001, TOForAgBeh] = [0, 0, 58.38, 1]
x = np.linspace(1e+04, 2.8e+04, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The polynomial coefficients are specific to the selector for which the plugin was written.
- Port notes: argument: velocity selector rotation speed (rpm)

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
