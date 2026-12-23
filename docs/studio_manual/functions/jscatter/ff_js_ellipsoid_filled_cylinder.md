```{raw} latex
\clearpage
```

(ff_js_ellipsoid_filled_cylinder)=
# Cylinder filled with ellipsoids (Percus–Yevick)

`ff_js_ellipsoid_filled_cylinder` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_ellipsoid_filled_cylinder`, `ff_py_js_ellipsoid_filled_cylinder` (pySASstudio), `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Decorated and inhomogeneous ▸ Cylinder filled with ellipsoids (Percus-Yevick) |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Proteins or particles confined in cylindrical pores: a randomly oriented cylinder containing randomly oriented ellipsoids at volume fraction φ with hard-sphere correlations.

## Sketch

:::{image} fig/ff_js_ellipsoid_filled_cylinder_sketch.svg
:alt: sketch of Cylinder filled with ellipsoids (Percus–Yevick)
:width: 360px
:::

## Mathematics

$N = \phi V_{cyl}/V_{ell}$ ellipsoids, isotropic amplitude moments $\bar a = (\eta_{ell}-\eta_{cyl})V_{ell}
\langle\Phi\rangle$, $\overline{a^2} = (\eta_{ell}-\eta_{cyl})^2V_{ell}^2\langle\Phi^2\rangle$, normalised cylinder
amplitude $F_c$ ($\langle F_c^2\rangle$ over orientations); decoupling approximation (Kotlarchyk & Chen 1983) with
the Percus–Yevick $S_{PY}(q; R_{PY} = f_{PY}(R_aR_b^2)^{1/3}, \phi_{PY} = f_{PY}^3\phi)$:

$$
I = \big[(\eta_{cyl}-\eta_{matrix})V_{cyl} + N\bar a\big]^2\langle F_c^2\rangle
+ N\big(\overline{a^2} - \bar a^2\langle F_c^2\rangle\big) + N\bar a^2\big(S_{PY}-1\big).
$$

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | cylinder radius R | nm | 15 | (0, ∞) |
| 1 | `L` | cylinder length L | nm | 100 | (0, ∞) |
| 2 | `R_a` | ellipsoid semi-axis R_a of revolution | nm | 2 | (0, ∞) |
| 3 | `R_b` | ellipsoid equatorial semi-axis R_b | nm | 3 | (0, ∞) |
| 4 | `phi` | volume fraction φ of ellipsoids in the cylinder | – | 0.2 | [0, 1) |
| 5 | `eta_cyl` | SLD η_cyl | [η] | 1 | (-∞, ∞) |
| 6 | `eta_ell` | SLD η_ell | [η] | 2 | (-∞, ∞) |
| 7 | `eta_matrix` | SLD η_matrix outside the cylinder | [η] | 0 | (-∞, ∞) |
| 8 | `f_PY` | hard-sphere radius / volume-equivalent radius f_PY | – | 1 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_ellipsoid_filled_cylinder_plot.svg
:alt: plot of ff_js_ellipsoid_filled_cylinder
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `phi`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 7.194e+09 | evaluated at q = 1.000e-05 |
| V (volume function `_v`) | 7.069e+04 |  |
| R_g (Guinier, from I(q) at small q) | 30.77 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.005 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_ellipsoid_filled_cylinder")
p = f.defaults()[:9]  # [R, L, R_a, R_b, phi, eta_cyl, eta_ell, eta_matrix, f_PY] = [15, 100, 2, 3, 0.2, 1, 2, 0, 1]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R = p[0]
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `ellipsoidFilledCylinder` treats one cylinder orientation and convolves S_PY with the cylinder form factor numerically; its cylinder amplitude uses the Bessel function J₀ instead of sin(x)/x for the length factor. This model is the isotropic decoupling approximation instead.
- Port notes: Randomly oriented cylinder holding N = phi V_cyl/V_ell randomly oriented ellipsoids with hard-sphere PY correlations (radius f_PY (R_a R_b^2)^(1/3), volume fraction f_PY^3 phi) in the decoupling approximation. Jscatter ellipsoidFilledCylinder treats a single cylinder orientation and convolves the PY structure factor with the cylinder form factor numerically (different approximation).

## References

1. Siefker, J., Biehl, R., Kruteva, M., Feoktystov, A. & Coppens, M.-O. (2018). Confinement facilitated protein stabilization as investigated by small-angle neutron scattering. J. Am. Chem. Soc. 140, 12720–12723. [doi:10.1021/jacs.8b08454](https://doi.org/10.1021/jacs.8b08454)
2. Kotlarchyk, M. & Chen, S.-H. (1983). Analysis of small angle neutron scattering spectra from polydisperse interacting colloids. J. Chem. Phys. 79, 2461–2469. [doi:10.1063/1.446055](https://doi.org/10.1063/1.446055)
3. Wertheim, M. S. (1963). Exact solution of the Percus-Yevick integral equation for hard spheres. Phys. Rev. Lett. 10, 321–323. [doi:10.1103/PhysRevLett.10.321](https://doi.org/10.1103/PhysRevLett.10.321)
4. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder`, {ref}`sq_hard_sphere__py_`, {ref}`ff_js_inhomogeneous_cylinder`

The same model in other packages:

- Jscatter `ff.ellipsoidFilledCylinder`: different approximation (single orientation, numerical convolution)
