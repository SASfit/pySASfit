```{raw} latex
\clearpage
```

(ff_profile__power_law)=
(ff_power_law)=
# Sphere with a power-law profile

`ff_power_law` · form factor · plugin `powerlaw`

| | |
|---|---|
| **Function** | `sasfit_ff_power_law`, `sasfit_ff_profile__power_law`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `powerlaw` |
| **SASfit menu** | power law Sphere (group `ff_plugins_fuzzy_sph`, header `sasfit_powerlaw.h`) |
| **C source** | `src/plugins/powerlaw/sasfit_ff_power_law.c` |
| **Python port** | `pysasfit.studio.ports.fractals` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | The C plugin is known to deviate; the port is not compared with it (see the notes). |

## Description

Sphere whose scattering length density decreases from the centre as Δη (1 − (r/R)^α); α → ∞ is the homogeneous sphere, small α a strongly graded particle. ff_profile__power_law returns the profile.

## Sketch

:::{image} fig/ff_power_law_profile.svg
:alt: sketch of Sphere with a power-law profile
:width: 360px
:::

## Mathematics

$$
F(q) = \Delta\eta\Big[\frac{4\pi}{3}R^3\Phi(qR) - 4\pi R^3\int_0^1 t^{\alpha+2}\,\frac{\sin qRt}{qRt}\,\mathrm dt\Big],
\qquad I = F^2,
$$

(Gauss–Jacobi quadrature for the weight $t^{\alpha+2}$). The volume function returns
$\int(1-(r/R)^\alpha)\,\mathrm dV = 4\pi R^3\alpha/(9+3\alpha)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: radius | nm | 10 | [0, ∞) |
| 1 | `alpha` | α: exponent of the profile | – | 2 | (−3, ∞) |
| 2 | `Deta` | Δη: contrast at the centre | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_power_law_plot.svg
:alt: plot of ff_power_law
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.807e+06 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1676 |  |
| R_g (Guinier, from I(q) at small q) | 6.547 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -5.766 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_power_law")
p = f.defaults()[:3]  # [R, alpha, Deta] = [10, 2, 1]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## Notes

- Port notes: C uses sasfit_pfq (not in the reference library); checked with mpmath

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_boucher_sphere`
