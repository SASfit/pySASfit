```{raw} latex
\clearpage
```

(ff_c_r__for_spin_misalignment)=
(ff_i_q__for_spin_misalignment)=
# Spin-misalignment scattering of a bulk ferromagnet

`ff_i_q__for_spin_misalignment` · form factor · plugin `magnetic_correlation`

| | |
|---|---|
| **Function** | `sasfit_ff_i_q__for_spin_misalignment`, `sasfit_ff_c_r__for_spin_misalignment` |
| **Type** | form factor |
| **Plugin** | `magnetic_correlation` |
| **SASfit menu** | I(q) for spin misalignment (group `ff_magnetic_spinmisalignment`, header `sasfit_magnetic_correlation.h`) |
| **C source** | `src/plugins/magnetic_correlation/sasfit_ff_i_q__for_spin_misalignment.c` |
| **Python port** | `pysasfit.studio.ports.magnetic_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Spin-misalignment SANS of a bulk ferromagnet with spherical regions (radius R) of uniform magnetic anisotropy: the transversal magnetisation fluctuations are filtered by the exchange length l_H of the internal field. The companion ff_c_r__for_spin_misalignment is the corresponding correlation function C(r).

## Mathematics

For an anisotropy field whose Fourier amplitude is that of a homogeneous sphere, the micromagnetic response of the
magnetisation in the approach to saturation gives (Michels & Weissmüller 2008)

$$
I(q) = \frac{K R^6}{H_i^2}\;2\pi^2\;\frac{\big[j_1(qR)/qR\big]^2}{\big(1 + l_H^2q^2\big)^2},\qquad
j_1(x) = \frac{\sin x}{x^2} - \frac{\cos x}{x},
$$

with $[j_1(x)/x]^2 \to 1/9$ for $x \to 0$. A larger field shortens $l_H$ and suppresses the scattering at
$q \gtrsim 1/l_H$.

**Correlation function.** `ff_c_r__for_spin_misalignment` (abscissa r) is the Fourier transform of this I(q),
$C(r) \propto \frac{1}{r}\int I(q)\sin(qr)\,q\,\mathrm dq$, in closed form; the C code distinguishes $r < 2R$,
$r = 2R$, $r > 2R$ and uses a series near $r = 0$ (Mettus & Michels 2015).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `K` | K: scale (anisotropy field strength and number density) | – | 1 | [0, ∞) |
| 1 | `Hi` | H_i: internal magnetic field | – | 1 | (0, ∞) |
| 2 | `l_H` | l_H: exchange length of the field, √(2A/(μ₀M_sH_i)) | nm | 5 | (0, ∞) |
| 3 | `R` | R: radius of the regions of uniform anisotropy | nm | 5 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_i_q__for_spin_misalignment_plot.svg
:alt: plot of ff_i_q__for_spin_misalignment
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `l_H`.

:::{figure} fig/ff_i_q__for_spin_misalignment_cr.svg
:alt: Correlation function C(r) (ff_c_r__for_spin_misalignment) with the default parameters.
:width: 560px

Correlation function C(r) (ff_c_r__for_spin_misalignment) with the default parameters.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 3.427e+04 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 12.85 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -8.206 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_i_q__for_spin_misalignment")
p = f.defaults()[:4]  # [K, Hi, l_H, R] = [1, 1, 5, 5]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Michels, A. & Weissmüller, J. (2008). Magnetic-field-dependent small-angle neutron scattering on random anisotropic ferromagnets. Rep. Prog. Phys. 71, 066501. [doi:10.1088/0034-4885/71/6/066501](https://doi.org/10.1088/0034-4885/71/6/066501)
2. Mettus, D. & Michels, A. (2015). Small-angle neutron scattering correlation functions of bulk magnetic materials. J. Appl. Cryst. 48, 1437–1450. [doi:10.1107/S1600576715013187](https://doi.org/10.1107/S1600576715013187)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_magnetic_shell_psi`, {ref}`ff_superparamagnetic_ff_psi`
