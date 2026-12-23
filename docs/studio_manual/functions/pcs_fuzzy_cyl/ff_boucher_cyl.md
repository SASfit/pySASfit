```{raw} latex
\clearpage
```

(ff_profile_boucher_cyl)=
(ff_boucher_cyl)=
# Boucher cross section of a cylinder

`ff_boucher_cyl` · form factor · plugin `pcs_fuzzy_cyl`

| | |
|---|---|
| **Function** | `sasfit_ff_boucher_cyl`, `sasfit_ff_profile_boucher_cyl`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `pcs_fuzzy_cyl` |
| **SASfit menu** | Pcs:Boucher cyl. (group `ff_plugins_pcslocalcylindrical`, header `sasfit_pcs_fuzzy_cyl.h`) |
| **C source** | `src/plugins/pcs_fuzzy_cyl/sasfit_ff_boucher_cyl.c` |
| **Python port** | `pysasfit.studio.ports.fuzzy_cyl` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Cross-section term of a cylinder with the Boucher density profile (1 − r²/R²)^(α/2−2): homogeneous for α = 4, with a diffuse boundary otherwise; the rod scatters as q^−α at large q.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_boucher_cyl_sketch.svg
:alt: sketch of Boucher cross section of a cylinder
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_boucher_cyl_profile.svg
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

**Boucher profile.** $\Delta\eta(r) = \Delta\eta\,(1 - r^2/R^2)^{\alpha/2-2}$ for $r < R$ (Boucher et al. 1983 for
spheres, here for the cross section of a cylinder). $\alpha = 4$ is a homogeneous cylinder; $2 < \alpha < 4$ a
profile that diverges (integrably) at $r = R$, $\alpha > 4$ a smooth decay to zero at $R$. The Hankel transform is
closed:

$$
F_{cs}(q) = \Delta\eta\,\frac{2\pi R^2}{\alpha-2}\;{}_0F_1\!\Big(\frac\alpha2;\,-\frac{q^2R^2}{4}\Big)
$$

(${}_0F_1$ the confluent hypergeometric limit function; $\alpha = 4$: $\pi R^2\,2J_1(qR)/(qR)$). At large $q$,
$P_{cs} \propto q^{1-\alpha}$ (the long rod adds a factor $1/q$, so the full $I(q) \propto q^{-\alpha}$; $\alpha = 4$:
Porod).

**Polydispersity.** With $\sigma_{R} > 0$ the radius is log-normally distributed (median $R_0$, width $\sigma_R$), and
$\langle P_{cs}\rangle$ is averaged with the weight $R^4$, $\langle F_{cs}\rangle$ (amplitude, `_f`) with $R^2$
(Gauss–Legendre in $\ln R$ in the port; the C code truncates the range at $\pm 3.7\sigma$ around the peak).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R0` | R₀: median radius of the cross section | nm | 5 | [0, ∞) |
| 1 | `sigma_R0` | σ_R: width of the log-normal radius distribution (0: monodisperse) | – | 0 | [0, ∞) |
| 2 | `dummy` | not used | – |  | unused |
| 3 | `alpha` | α: profile exponent (> 2) | – | 4 | (2, ∞) |
| 4 | `dummy` | not used | – |  | unused |
| 5 | `dummy` | not used | – |  | unused |
| 6 | `dummy` | not used | – |  | unused |
| 7 | `Delta eta` | Δη: scattering length density contrast at the centre | [η] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_boucher_cyl_plot.svg
:alt: plot of ff_boucher_cyl
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6169 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 78.54 |  |
| R_g (Guinier, from I(q) at small q) | 4.33 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.984 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_boucher_cyl")
p = f.defaults()[:8]  # [R0, sigma_R0, dummy, alpha, dummy, dummy, dummy, Delta eta] = [5, 0, 0, 4, 0, 0, 0, 1]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for R0 = p[0]
```

## Notes

- `ff_profile_boucher_cyl` returns the profile Δη(r) (argument r; the parameters σ_R and the dummies are not used).

## History

- 2026-11-24: boucher_cyl_f used a stale q; the Boucher profiles truncated r to an integer (abs); profile_fuzzy_cyl read σ from p[2], dropped η_sol, multiplied by Δη twice and overwrote r; profile_linsh_cyl used the SLD indices p[3..6] instead of p[5..8]; linsh_cyl_v was 0; rc_exp_sh_cyl_v replaced the wrong parameter; rc_exp_sh_cyl_f integrated over the SLD step at R_c (10⁻⁵ error).

## References

1. Boucher, B., Chieux, P., Convert, P. & Tournarie, M. (1983). Small-angle neutron scattering determination of the structure of amorphous Ni63Nb37 and Cu60Ti40 alloys. J. Phys. F: Met. Phys. 13, 1339–1355. [doi:10.1088/0305-4608/13/7/007](https://doi.org/10.1088/0305-4608/13/7/007)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_boucher2_cyl`, {ref}`ff_fuzzy_cyl`, {ref}`ff_boucher_planar`
