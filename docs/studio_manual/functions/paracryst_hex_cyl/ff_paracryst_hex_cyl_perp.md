```{raw} latex
\clearpage
```

(ff_paracryst_hex_cyl_rnd)=
(ff_paracryst_hex_cyl_perp)=
# 2D hexagonal paracrystal of cylinders

`ff_paracryst_hex_cyl_perp` · form factor · plugin `paracryst_hex_cyl`

| | |
|---|---|
| **Function** | `sasfit_ff_paracryst_hex_cyl_perp`, `sasfit_ff_paracryst_hex_cyl_rnd` |
| **Type** | form factor |
| **Plugin** | `paracryst_hex_cyl` |
| **SASfit menu** | paracryst_hex_cyl_perp (group `ff_plugins_cylindrical_obj`, header `sasfit_paracryst_hex_cyl.h`) |
| **C source** | `src/plugins/paracryst_hex_cyl/sasfit_ff_paracryst_hex_cyl_perp.c` |
| **Python port** | `pysasfit.studio.ports.lattice` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09 (the C code integrates numerically with SASfit's precision setting). |

## Description

Scattering of a bundle of parallel cylinders on a distorted 2D hexagonal lattice (paracrystal), with q perpendicular to the axes; the _rnd version approximates random orientation with the thin-rod factor.

## Sketch

:::{figure} fig/sasfit_cylindrical_obj_HEXcyl.png
:alt: Cylinders (here core-shell) packed in a hexagonal lattice; the function gives the scattering for q perpendicular to the axes
:width: 320px

Cylinders (here core-shell) packed in a hexagonal lattice; the function gives the scattering for q perpendicular to the axes. (Figure from the SASfit manual.)
:::

## Mathematics

$$
I_\perp(q) = \langle F^2\rangle + \langle F\rangle^2\big(Z(q) - 1\big),\qquad F = \pi R^2\,\frac{2J_1(qR)}{qR}
$$

averaged over a Gaussian distribution of R (σ = R·ΔR/R, truncated at 0), with the orientation-averaged lattice
factor of the 2D paracrystal

$$
Z(q) = \frac1\pi\int_0^\pi Z_1Z_2\,\mathrm d\psi,\qquad
Z_i = \frac{1 - F_d^2}{1 - 2F_d\cos x_i + F_d^2},\quad F_d = e^{-\frac12\Delta^2(x_1^2+x_2^2)},
$$

$x_1 = -aq\cos(\psi - \pi/6)$, $x_2 = aq\sin\psi$, Δ = Δa/a. For version ≤ 0 the C code evaluates Z at
$q_0 = 7.061\cdot10^{-5}a^2 - 0.007413a + 0.2465$ when $q < q_0$ (an empirical low-q cut).
`ff_paracryst_hex_cyl_rnd` (p[7] = L, p[8] = σ_L) returns $I_\perp(q)\,P'_{\rm rod}(q)$ with the log-normal thin-rod
factor.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: mean cylinder radius | nm | 5 | (0, ∞) |
| 1 | `dR_ratio` | ΔR/R: relative width of the Gaussian radius distribution | – | 0.1 | [0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `dummy` | unused | – |  | unused |
| 4 | `a` | a: lattice constant | nm | 15 | (0, ∞) |
| 5 | `da_ratio` | Δa/a: relative paracrystalline distortion | – | 0.1 | (0, ∞) |
| 6 | `version(SQ)` | version: ≤ 0 clamps q below q₀(a) (C behaviour), > 0 uses the actual q | – | 0 | (-∞, ∞) |

The plots and numbers below use the defaults with `version(SQ)` = 1.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_paracryst_hex_cyl_perp_plot.svg
:alt: plot of ff_paracryst_hex_cyl_perp
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `da_ratio`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.678e+06 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 5.544e+12 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.622 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_paracryst_hex_cyl_perp")
p = f.defaults()[:7]  # [R, dR_ratio, dummy, dummy, a, da_ratio, version(SQ)] = [5, 0.1, 0, 0, 15, 0.1, 0]
p[6] = 1  # version(SQ), as in the plots
q = np.logspace(-2, 0.477, 200)
I = f.intensity(q, p)
```

## Notes

- The main plot uses version = 1 (no low-q clamp).
- Without lattice order (Z = 1) I_⊥ is the cross-section factor ff_pcs_homogeneouscyl with unit contrast.
- The q₀(a) clamp of the C code is empirical (units of q in nm⁻¹ assumed by the polynomial).
- Port notes: Z of the paracrystal in the cancellation-free form (C changed 2026-11-28; before: ~1e-7 at small q)

## History

- 2026-12-24 (C and port): the cylinder amplitude was πR²J₁(qR)/(qR), half the cross-section amplitude πR²·2J₁(qR)/(qR), so the intensity was 4 times too small (also the SASfit manual gave this amplitude).

## References

1. Hosemann, R. & Bagchi, S. N. (1962). Direct Analysis of Diffraction by Matter. Amsterdam: North-Holland.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cylinder`, {ref}`sq_paracrystal_1d_random`, {ref}`ff_pcs_homogeneouscyl`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_paracryst_hex_cyl_perp` with ΔR = 0 and no lattice order (Δa/a ≫ 1, lattice factor Z = 1) is {ref}`ff_pcs_homogeneouscyl` with η_core − η_sol = 1 (before 2026-12-24 it was {ref}`ff_pcs_homogeneouscyl`/4: the code used the amplitude $\pi R^2 J_1(qR)/(qR)$).
