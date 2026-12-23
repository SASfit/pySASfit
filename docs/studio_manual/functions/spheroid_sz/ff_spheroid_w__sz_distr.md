```{raw} latex
\clearpage
```

(ff_spheroid_w_dbl_sz_distr)=
(ff_spheroid_w__sz_distr)=
# Spheroid with Schulz–Zimm size distribution

`ff_spheroid_w__sz_distr` · form factor · plugin `spheroid_sz`

| | |
|---|---|
| **Function** | `sasfit_ff_spheroid_w__sz_distr`, `sasfit_ff_spheroid_w_dbl_sz_distr`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `spheroid_sz` |
| **SASfit menu** | spheroid w. g-size dist. (group `ff_spheroid_obj`, header `sasfit_spheroid_sz.h`) |
| **C source** | `src/plugins/spheroid_sz/sasfit_ff_spheroid_w__sz_distr.c` |
| **Python port** | `pysasfit.studio.ports.opo` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09 (the C code integrates numerically with SASfit's precision setting). |

## Description

Randomly oriented homogeneous spheroids with a Schulz–Zimm (gamma) distribution of the equatorial radius at fixed axis ratio ν, averaged analytically; the dbl version has independent gamma distributions of both axes.

## Sketch

:::{figure} fig/sasfit_Ellipsoid_OblateSpheroid.png
:alt: Oblate spheroid (polar radius smaller than the equatorial one)
:width: 260px

Oblate spheroid (polar radius smaller than the equatorial one). (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_Ellipsoid_ProlateSpheroid.png
:alt: Prolate spheroid (polar radius larger than the equatorial one)
:width: 200px

Prolate spheroid (polar radius larger than the equatorial one). (Figure from the SASfit manual.)
:::

## Mathematics

With $R \sim \Gamma(k, \theta)$, $\theta = R_e/(k-1)$ (mode $R_e$) and $T(y) = \sqrt{1 + (\nu^2-1)y^2}$:

$$
I(q) = \Delta\eta^2\Big(\frac{4\pi\nu}{3}\Big)^2\int_0^1\big\langle R^6\Phi^2(qTR)\big\rangle_R\,\mathrm dy,
$$

the gamma average in closed form (a series in $q\theta$ for small arguments, where the closed form cancels).

**Double distribution** (`ff_spheroid_w_dbl_sz_distr`: R_polar, k_polar, R_equatorial, k_equatorial, Δη):
independent gamma distributions of both semi-axes (modes R, shapes k > 1),
$I = \Delta\eta^2\big\langle\int_0^1[\frac{4\pi}{3}R_e^2R_p\Phi(qr(\mu))]^2\mathrm d\mu\big\rangle$,
$r^2 = R_e^2(1-\mu^2) + R_p^2\mu^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `nu` | ν: axis ratio R_p/R_e | – | 2 | (0, ∞) |
| 1 | `R_equatorial` | R_equatorial: mode of the equatorial radius | nm | 10 | (0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `dummy` | unused | – |  | unused |
| 4 | `k` | k: shape parameter of the gamma distribution (> 1) | – | 10 | (1, ∞) |
| 5 | `eta_core` | η_core | nm⁻² | 1 | ℝ |
| 6 | `dummy` | unused | – |  | unused |
| 7 | `eta_solv` | η_solv | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_spheroid_w__sz_distr_plot.svg
:alt: plot of ff_spheroid_w__sz_distr
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `k`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 4.759e+08 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 67.02 |  |
| R_g (Guinier, from I(q) at small q) | 20.07 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.012 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_spheroid_w__sz_distr")
p = f.defaults()[:8]  # [nu, R_equatorial, dummy, dummy, k, eta_core, dummy, eta_solv] = [2, 10, 0, 0, 10, 1, 0, 0]
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for nu = p[0]
```

## Notes

- Port notes: series in qθ for small arguments (the closed form cancels); amplitude: C fixed 2026-11-28

## History

- 2026-11-28: the amplitude of spheroid_w__sz_distr was fixed in C.
- 2026-12-11: spheroid_w_dbl_sz_distr was a C draft (completed).

## References

1. Aragón, S. R. (1976). Theory of dynamic light scattering from polydisperse systems. The Journal of Chemical Physics 64, 2395. [doi:10.1063/1.432528](https://doi.org/10.1063/1.432528)
2. Bartlett, P. & Ottewill, R. H. (1992). A neutron scattering study of the structure of a bimodal colloidal crystal. The Journal of Chemical Physics 96, 3306–3318. [doi:10.1063/1.461926](https://doi.org/10.1063/1.461926)
3. Förster, S., Timmann, A., Konrad, M., Schellbach, C., Meyer, A., Funari, S. S. et al. (2005). Scattering Curves of Ordered Mesoscopic Materials. The Journal of Physical Chemistry B 109, 1347–1360. [doi:10.1021/jp0467494](https://doi.org/10.1021/jp0467494)
4. Heinemann, A., Hermann, H., Wiedenmann, A., Mattern, N. & Wetzig, K. (2000). A small-angle neutron scattering model for polydisperse spherical particles with diffusion zones and application to soft magnetic metallic glass. Journal of Applied Crystallography 33, 1386–1392. [doi:10.1107/s0021889800013248](https://doi.org/10.1107/s0021889800013248)
5. Schmidt, P. W. (1958). The small angle X-ray scattering from polydisperse solutions of ellipsoidal particles. Acta Crystallographica 11, 674–676. [doi:10.1107/s0365110x5800181x](https://doi.org/10.1107/s0365110x5800181x)
6. Schmidt, P. W. & Kalliat, M. (1984). A simple approximation for calculating the small-angle X-ray and neutron scattering from polydisperse samples of independently scattering uniform spheres. Journal of Applied Crystallography 17, 27–32. [doi:10.1107/s0021889884010955](https://doi.org/10.1107/s0021889884010955)
7. Wagner, J. (2004). Small-angle scattering from spherical core–shell particles: an analytical scattering function for particles with Schulz–Flory size distribution. Journal of Applied Crystallography 37, 750–756. [doi:10.1107/s002188980401581x](https://doi.org/10.1107/s002188980401581x)
8. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_spheroid_R`, {ref}`ff_spheroid_nu`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_spheroid_w__sz_distr` is {ref}`ff_spheroid_nu` averaged over a Schulz–Zimm (gamma) distribution of $R_e$ with shape k and scale $R_e/(k-1)$ (closed form against the numerical average: $3\cdot10^{-9}$).

The same model in other packages:

- pySCAtter Ellipsoid(R, ν, σ), weighting 'volume': same with z = (1 − σ²)/σ², k = z + 1, $R_e = zR/(z+1)$
