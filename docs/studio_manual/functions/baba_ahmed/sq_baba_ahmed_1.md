```{raw} latex
\clearpage
```

(sq_baba_ahmed_2)=
(sq_baba_ahmed_syl)=
(sq_baba_ahmed_1)=
# Baba-Ahmed structure factor of charged spheres

`sq_baba_ahmed_1` · structure factor · plugin `baba_ahmed`

| | |
|---|---|
| **Function** | `sasfit_sq_baba_ahmed_1`, `sasfit_sq_baba_ahmed_2`, `sasfit_sq_baba_ahmed_syl` |
| **Type** | structure factor |
| **Plugin** | `baba_ahmed` |
| **SASfit menu** | Baba Ahmed 1 (group `sq_plugins_user1`, header `sasfit_baba_ahmed.h`) |
| **C source** | `src/plugins/baba_ahmed/sasfit_sq_baba_ahmed_1.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Structure factor of charged colloidal spheres: Percus–Yevick hard spheres plus a screened Coulomb (Yukawa) tail of the direct correlation function, in the mean-spherical spirit of Hayter–Penfold but in a simple closed form. Version 1 takes the surface potential and the Debye length, version 2 the particle charge and the salt.

## Sketch

:::{image} fig/sq_baba_ahmed_1_sketch.svg
:alt: sketch of Baba-Ahmed structure factor of charged spheres
:width: 360px
:::

## Mathematics

$$
S(q) = \frac{1}{1 - nc(q)},\qquad nc(q) = nc_{\rm PY}(x;\eta) - 24\eta\gamma\,\frac{x\cos x + s\sin x}{x(x^2+s^2)},
$$

$x = qD$, $s = \kappa_DD$, $\gamma = \pi\varepsilon D\psi_0^2/(k_BT)$ and the Percus–Yevick hard-sphere term
$nc_{\rm PY}$ with the coefficients $a = -24\eta(1+2\eta)^2/(1-\eta)^4$, $b = 36\eta^2(2+\eta)^2/(1-\eta)^4$.

**Version 2** (`sq_baba_ahmed_2`: r_eff, z_p, ε_r, m_B, z_B, η, T): D = 2r_eff; the ionic strength
$I_m = \frac12(2m_Bz_B^2 + z_p\eta/(V_pN_A))$ (salt molality m_B with valence z_B plus the counter-ions), the Debye
length from $I_m$, and $\psi_0 = z_pe/(\pi\varepsilon D(2+s))$.

**Swelling** (`sq_baba_ahmed_syl`: r_ref, α, …, η_ref, T): version 2 with $r_{\rm eff} = \alpha r_{\rm ref}$ and
$\eta = \eta_{\rm ref}\alpha^3$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `D_eff` | D_eff: effective hard-sphere diameter | nm | 10 | (0, ∞) |
| 1 | `psi0_eff` | ψ₀,eff: surface potential | V | 0.02 | ℝ |
| 2 | `epsilon` | ε: permittivity of the solvent | F/m | 6.950e-10 | (0, ∞) |
| 3 | `eta` | η: volume fraction | – | 0.1 | [0, 1) |
| 4 | `kD` | κ_D: inverse Debye length | nm⁻¹ | 0.5 | [0, ∞) |
| 5 | `T` | T: temperature | K | 298.1 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_baba_ahmed_1_plot.svg
:alt: plot of sq_baba_ahmed_1
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | -4.746e-16 |  |
| main peak position q* | 0.4633 |  |
| main peak height S(q*) | 1.114 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_baba_ahmed_1")
p = f.defaults()[:6]  # [D_eff, psi0_eff, epsilon, eta, kD, T] = [10, 0.02, 6.950e-10, 0.1, 0.5, 298.1]
q = np.linspace(0.01, 2, 200)
S = f.intensity(q, p)
```

## Notes

- Lengths in nm and q in nm⁻¹ (the C code converts to SI internally).
- Port notes: D_eff in nm, q in 1/nm, kD in 1/nm, psi0 in V, epsilon in F/m

## References

1. Baba-Ahmed et al.: the plugin is named after this work; the SASfit header gives no reference. The direct correlation function is the Percus–Yevick hard-sphere term plus the Yukawa tail of the MSA.
2. Hayter, J. B. & Penfold, J. (1981). An analytic structure factor for macroion solutions. Mol. Phys. 42, 109–118. [doi:10.1080/00268978100100091](https://doi.org/10.1080/00268978100100091)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_RMSA`, {ref}`ff_triax_ellip_shell_syl`
