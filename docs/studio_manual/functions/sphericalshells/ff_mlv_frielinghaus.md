```{raw} latex
\clearpage
```

(ff_mlv_frielinghaus)=
# Multilamellar vesicle (Frielinghaus)

`ff_mlv_frielinghaus` · form factor · plugin `sphericalshells`

| | |
|---|---|
| **Function** | `sasfit_ff_mlv_frielinghaus` |
| **Type** | form factor |
| **Plugin** | `sphericalshells` |
| **SASfit menu** | MLV Frielinghaus (group `ff_plugins_spheres_shells`, header `sasfit_sphericalshells.h`) |
| **C source** | `src/plugins/sphericalshells/sasfit_ff_mlv_frielinghaus.c + sasfit_common/f2c_utils/sasfit_th36.c` |
| **Python port** | `pysasfit.studio.ports.last` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Frielinghaus' model of multilamellar vesicles: n bilayers with Gaussian-smeared head and tail profiles, shells of variable spacing and polydisperse radius, in absolute units for a fixed volume fraction scale.

## Sketch

:::{figure} fig/sasfit_spheres_multilamellar_vesicle.png
:alt: Multilamellar vesicle
:width: 360px

Multilamellar vesicle: core radius R_c, n shells of thickness t_sh separated by solvent layers t_sol. (Figure from the SASfit manual.)
:::

## Mathematics

The bilayer profile is built from Gaussian layers (widths σ₁, σ₂); the n shells with spacing $r_0 = R/N$ interfere
with the shell structure factor of Frielinghaus (2007, eq. 11)

$$
s_v = \frac{1}{(qr_0)^2}\sum_{i,j=1}^{n}a_ia_jK^{|i-j|},\qquad a_j = j\sin(jqr_0),\quad
K = \frac{3(\sin x - x\cos x)}{x^3},\ x = q\,\Delta R,
$$

evaluated by the recursion $G_1 = 0$, $G_j = K(G_{j-1} + a_{j-1})$, $s_v = (\sum a_j^2 + 2\sum a_jG_j)/(qr_0)^2$;
the radius is Schulz–Zimm distributed (parameter zz). The C function (theory 36 "vesicle4" of the old Fortran
code, double precision since 2026-12-23) fixes φ = 10²⁰ and the background to 0.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `n` | n: number of bilayers | – | 5 | [1, ∞) |
| 1 | `nw` | n_w: water parameter of the bilayer | – | 0 | [0, ∞) |
| 2 | `rhoW` | ρ_W: SLD of water | cm⁻² | 6.360e+10 | ℝ |
| 3 | `rho1` | ρ₁: SLD of the hydrophobic part | cm⁻² | -3.000e+09 | ℝ |
| 4 | `rho2` | ρ₂: SLD of the head groups | cm⁻² | 1.500e+10 | ℝ |
| 5 | `sig1` | σ₁: width of the hydrophobic layer | Å | 10 | (0, ∞) |
| 6 | `sig2` | σ₂: width of the head layer | Å | 5 | (0, ∞) |
| 7 | `Rmain` | R_main: mean vesicle radius | Å | 300 | (0, ∞) |
| 8 | `zz` | zz: Schulz–Zimm parameter of the radius distribution | – | 20 | (−1, ∞) |
| 9 | `Rshift` | R_shift: shell spacing parameter | Å | 150 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_mlv_frielinghaus_plot.svg
:alt: plot of ff_mlv_frielinghaus
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `n`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5.434e+28 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 1419 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -5.185 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_mlv_frielinghaus")
p = f.defaults()[:10]  # [n, nw, rhoW, rho1, rho2, sig1, sig2, Rmain, zz, Rshift] = [5, 0, 6.360e+10, -3.000e+09, 1.500e+10, 10, 5, 300, 20, 150]
q = np.logspace(-3, -0.523, 200)
I = f.intensity(q, p)
```

## Notes

- Port notes: theory 36 'vesicle4' (H. Frielinghaus, PRE 76, 051603 (2007); S(Q) from eq. 11, stable for all Rshift); phi = 1e20 and background 0 fixed as in C; C fixed 2026-12-23: double precision (was single: q, ln Gamma and the result; c_compat=True reproduces that rounding)

## History

- 2026-12-10: the 31-term closed form of the shell structure factor (which lost all digits for K near 1) was replaced by the recursion in C and port; the clamp R_shift ≥ R_main/2 was removed.
- 2026-12-23 (C, libsasfit): th36 computes in double precision; q, ln Γ and the result were rounded to single precision (errors ~10⁻⁶ … 5·10⁻⁵). C and port agree to 10⁻¹³.

## References

1. Frielinghaus, H. (2007). Small-angle scattering model for multilamellar vesicles. Phys. Rev. E 76, 051603. [doi:10.1103/PhysRevE.76.051603](https://doi.org/10.1103/PhysRevE.76.051603)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_multilamellar_vesicle`, {ref}`ff_rnd_multilamellar_vesicle`
