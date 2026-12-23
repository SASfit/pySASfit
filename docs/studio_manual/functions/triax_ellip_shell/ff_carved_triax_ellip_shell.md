```{raw} latex
\clearpage
```

(ff_carved_triax_ellip_shell)=
# Carved triaxial ellipsoidal shell (belt)

`ff_carved_triax_ellip_shell` · form factor · plugin `triax_ellip_shell`

| | |
|---|---|
| **Function** | `sasfit_ff_carved_triax_ellip_shell`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `triax_ellip_shell` |
| **SASfit menu** | carved triax ellip shell (group `ff_plugins_triax_ellshells`, header `sasfit_triax_ellip_shell.h`) |
| **C source** | `src/plugins/triax_ellip_shell/sasfit_ff_carved_triax_ellip_shell.c` |
| **Python port** | `pysasfit.studio.ports.triax_ellip_shell` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Shell of a triaxial ellipsoid between the relative radii r₀ and 1, cut to a belt around the equator (|latitude| ≤ α), randomly oriented; for band- or ring-like particles.

## Sketch

:::{figure} fig/sasfit_Ellipsoid_carved_triaxial_ellipsoid_1.png
:alt: Carved core-shell triaxial ellipsoids (two examples)
:width: 420px

Carved core-shell triaxial ellipsoids (two examples). (Figure from the SASfit manual.)
:::

## Mathematics

In the unit-sphere frame of the ellipsoid ($x/a, y/b, z/c$) the object is $r_0 \le r \le 1$,
$|\pi/2 - \vartheta| \le \alpha$. For the transformed scattering vector $q'$ (direction cosine $\mu$ with the polar
axis) the amplitude is the multipole sum

$$
F = (\eta_{sh}-\eta_{sol})\,abc\;2\pi\sum_{l\ \rm even}(-1)^{l/2}(2l+1)P_l(\mu)\,B_l(\alpha)\int_{r_0}^1 r^2j_l(q'r)\,\mathrm dr,
$$

$B_l$ the belt integrals of $P_l$ over $|\cos\vartheta| \le \sin\alpha$; $I = \langle F^2\rangle$ over the orientations
(octant, Gauss–Legendre). α = π/2 is the full ellipsoidal shell.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `a` | a: semi-axis | nm | 10 | (0, ∞) |
| 1 | `b` | b: semi-axis | nm | 8 | (0, ∞) |
| 2 | `c` | c: semi-axis (polar) | nm | 6 | (0, ∞) |
| 3 | `r0` | r₀: inner relative radius of the shell (0 ≤ r₀ < 1) | – | 0.5 | [0, 1) |
| 4 | `alpha` | α: half opening of the belt (latitude) | rad | 1 | [0, π/2] |
| 5 | `dummy` | unused | – |  | unused |
| 6 | `eta_sh` | η_sh: scattering length density of the shell | nm⁻² | 1 | ℝ |
| 7 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_carved_triax_ellip_shell_plot.svg
:alt: plot of ff_carved_triax_ellip_shell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.192e+06 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 1480 |  |
| R_g (Guinier, from I(q) at small q) | 6.875 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.466 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_carved_triax_ellip_shell")
p = f.defaults()[:8]  # [a, b, c, r0, alpha, dummy, eta_sh, eta_sol] = [10, 8, 6, 0.5, 1, 0, 1, 0]
q = np.logspace(-2, 0, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for a = p[0]
```

## History

- 2026-12-11: the C function (work in progress) was completed.

## References

1. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_triax_ellip_shell`
