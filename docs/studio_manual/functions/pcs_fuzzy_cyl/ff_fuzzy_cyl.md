```{raw} latex
\clearpage
```

(ff_profile_fuzzy_cyl)=
(ff_fuzzy_cyl)=
# Fuzzy cylinder (cross section)

`ff_fuzzy_cyl` · form factor · plugin `pcs_fuzzy_cyl`

| | |
|---|---|
| **Function** | `sasfit_ff_fuzzy_cyl`, `sasfit_ff_profile_fuzzy_cyl`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `pcs_fuzzy_cyl` |
| **SASfit menu** | Pcs:fuzzy cyl. (group `ff_plugins_pcslocalcylindrical`, header `sasfit_pcs_fuzzy_cyl.h`) |
| **C source** | `src/plugins/pcs_fuzzy_cyl/sasfit_ff_fuzzy_cyl.c` |
| **Python port** | `pysasfit.studio.ports.fuzzy_cyl` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Cross-section term of a homogeneous cylinder whose surface is smeared by a Gaussian of width σ.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_fuzzy_cyl_sketch.svg
:alt: sketch of Fuzzy cylinder (cross section)
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_fuzzy_cyl_profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

**Cross-section term.** For a long cylinder (or a large flat object) the form factor factorises into a term of the
long dimension(s) and the cross-section term $P_{cs}(q)$ (Pedersen 1997). For a cylinder with the radial
scattering length density profile $\Delta\eta(r)$,

$$
F_{cs}(q) = 2\pi\int_0^\infty\Delta\eta(r)\,r\,J_0(qr)\,\mathrm dr,\qquad P_{cs}(q) = F_{cs}^2(q),
$$

so that $I(q) \approx P_{\rm rod}(q)\,P_{cs}(q)$ (e.g. as $P_{cs}$ in the *local cylindrical* combinations of
pySASstudio, or multiplied by $\pi/(qL)$ for long rods). $F_{cs}(0) = 2\pi\int\Delta\eta\,r\,\mathrm dr$ is the excess
scattering length per unit length.

**Fuzzy cylinder.** A homogeneous cross section of radius $R$ smeared by a two-dimensional Gaussian of width $\sigma$
(the analogue of the fuzzy sphere of Stieger et al.):

$$
F_{cs}(q) = (\eta_{\rm cyl}-\eta_{\rm sol})\,\pi R^2\,\frac{2J_1(qR)}{qR}\,e^{-q^2\sigma^2/2} .
$$

The profile is the exact convolution of the disc with the Gaussian,
$\eta(r) = \eta_{\rm sol} + (\eta_{\rm cyl}-\eta_{\rm sol})\int_0^R\frac{s}{\sigma^2}e^{-(r-s)^2/2\sigma^2}
\,\tilde I_0(rs/\sigma^2)\,\mathrm ds$ ($\tilde I_0$ the exponentially scaled Bessel function); it is 1/2 of the step at
$r \approx R$ only for $\sigma \ll R$.

**Polydispersity.** With $\sigma_{R} > 0$ the radius is log-normally distributed (median $R_0$, width $\sigma_R$), and
$\langle P_{cs}\rangle$ is averaged with the weight $R^4$, $\langle F_{cs}\rangle$ (amplitude, `_f`) with $R^2$
(Gauss–Legendre in $\ln R$ in the port; the C code truncates the range at $\pm 3.7\sigma$ around the peak).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R0` | R₀: median radius of the cross section | nm | 5 | [0, ∞) |
| 1 | `sigma_R0` | σ_R: width of the log-normal radius distribution (0: monodisperse) | – | 0 | [0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `sigma` | σ: width of the Gaussian smearing of the surface | nm | 0.5 | [0, ∞) |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `dummy` | not used | – |  | unused |
| 6 | `dummy` | not used | – |  | unused |
| 7 | `eta_cyl` | η_cyl: scattering length density of the cylinder | [η] | 1 | (-∞, ∞) |
| 8 | `eta_sol` | η_sol: scattering length density of the solvent | [η] | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_fuzzy_cyl_plot.svg
:alt: plot of ff_fuzzy_cyl
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6169 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 78.54 |  |
| R_g (Guinier, from I(q) at small q) | 4.416 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -5.045 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_fuzzy_cyl")
p = f.defaults()[:9]  # [R0, sigma_R0, dummy, sigma, dummy, dummy, dummy, eta_cyl, eta_sol] = [5, 0, 0, 0.5, 0, 0, 0, 1, 0]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R0 = p[0]
```

## History

- 2026-11-24: boucher_cyl_f used a stale q; the Boucher profiles truncated r to an integer (abs); profile_fuzzy_cyl read σ from p[2], dropped η_sol, multiplied by Δη twice and overwrote r; profile_linsh_cyl used the SLD indices p[3..6] instead of p[5..8]; linsh_cyl_v was 0; rc_exp_sh_cyl_v replaced the wrong parameter; rc_exp_sh_cyl_f integrated over the SLD step at R_c (10⁻⁵ error).

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_boucher_cyl`, {ref}`ff_linsh_cyl`, {ref}`ff_rc_exp_sh_cyl`

The same model in other packages:

- Jscatter `ff.fuzzyCylinder`: damps the amplitude with exp(−σ²q²), twice the exponent of this function and of its own sphereFuzzySurface: the same interface is σ/√2 there
