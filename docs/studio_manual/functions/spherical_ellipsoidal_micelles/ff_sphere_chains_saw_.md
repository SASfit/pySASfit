```{raw} latex
\clearpage
```

(ff_sphere_chains_saw_)=
# Spherical micelle with self-avoiding chains (R_core, n_agg)

`ff_sphere_chains_saw_` · form factor · plugin `spherical_ellipsoidal_micelles`

| | |
|---|---|
| **Function** | `sasfit_ff_sphere_chains_saw_` |
| **Type** | form factor |
| **Plugin** | `spherical_ellipsoidal_micelles` |
| **SASfit menu** | sphere+chains(SAW) (group `ff_spherical_micelles`, header `sasfit_spherical_ellipsoidal_micelles.h`) |
| **C source** | `src/plugins/spherical_ellipsoidal_micelles/sasfit_ff_sphere_chains_saw_.c` |
| **Python port** | `pysasfit.studio.ports.micelles_worm` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Spherical block copolymer micelle with a corona of interacting self-avoiding worm-like chains whose density decays as a half Gaussian from the core surface (Pedersen). Parametrised by the core radius and the chains per surface area. Absolute scale: I(0) is the squared excess scattering length of the micelle.

## Sketch

::::::{grid} 2
:gutter: 2

::::{grid-item}
:::{image} fig/ff_sphere_chains_saw__sketch.svg
:alt: sketch of Spherical micelle with self-avoiding chains (R_core, n_agg)
:width: 100%
:::
::::
::::{grid-item}
:::{image} fig/ff_sphere_chains_saw__profile.svg
:alt: scattering length density profile
:width: 100%
:::
::::
::::::

## Mathematics

**Model** (Pedersen; interacting chains in the corona). $N$ diblock copolymers form a homogeneous core of radius $R$
and a corona of self-avoiding worm-like chains. The excess scattering lengths are
$\rho_s = N V_{\rm core}(\eta_{\rm core}-\eta_{\rm solv})$ for the whole core (with the solvent fraction
$x_{\rm solv}$ for the parametrisation by $R$ and $n_{\rm agg}$) and $\rho_c = V_{\rm brush}(\eta_{\rm brush}-\eta_{\rm
solv})$ per chain:

$$
I(q) = \rho_s^2\Phi^2(qR) + N\rho_c^2\,P_{\rm ch}(q) + N\,(N - p_0)\,\rho_c^2A_c^2(q) + 2N\rho_s\rho_c\,\Phi(qR)A_c(q).
$$

**Chains.** $P_{\rm ch} = P_{\rm worm}(q;L,b)/\big(1+\nu P_{21}(qR_g)\big)$, $P_{\rm worm}$ the worm-like chain with
excluded volume of Pedersen & Schurtenberger (method 3), $R_g^2 = \alpha^2(L/b)\,R_{g,\rm ideal}^2$ its radius of
gyration, $P_{21}(x) = 2(e^{-x^2} - 1 + x^2)/x^4$. The factor $1/(1+\nu P_{21})$ describes the repulsion between the chains of the
corona (an RPA-like approximation) with the strength fitted to simulations,

$$
\nu = 1.4\,\sigma^{1.04},\qquad \sigma = \frac{N R_g^2}{4(R + R_g)^2}\quad\text{(surface coverage)},\qquad
p_0 = \frac{1}{1+\nu} = P_{\rm ch}(0).
$$

**Corona profile.** The chain density decays from the core surface as a half Gaussian of width $R_g$,
$\rho(r) \propto \exp\!\big(-(r-R)^2/2R_g^2\big)$ for $r \ge R$, with the normalised amplitude

$$
A_c(q) = \frac{1}{q R\,v_0}\Big[2Rs\sin qR + \sqrt{2\pi}\,e^{-q^2s^2/2}\big(qRs^2\cos qR + R^2\sin qR\big)
+ 2\sqrt2\,F\!\big(qs/\sqrt2\big)\big(R^2\cos qR - qRs^2\sin qR\big)\Big],
$$

$s = R_g$, $v_0 = 4Rs + \sqrt{2\pi}(R^2+s^2)$, $F$ Dawson's integral; $A_c(0) = 1$.

**Forward scattering.** $I(0) = (\rho_s + N\rho_c)^2$ (checked numerically for the default parameters), the squared
excess scattering length of the micelle: the interaction factor moves intensity between the self and the
interference term but does not change $I(0)$.

**Parametrisation R_core, n_agg.** $N = 4\pi R^2 n_{\rm agg}$; the core block of one molecule has
$V_{\rm core} = \frac43\pi R^3(1-x_{\rm solv})/N$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | R_core: core radius | nm | 5 | [0, ∞) |
| 1 | `n_agg` | n_agg: number of chains per core surface area | nm⁻² | 0.02 | [0, ∞) |
| 2 | `V_brush` | V_brush: molecular volume of the corona block (nm³ for q in nm⁻¹) | nm³ | 400 | (-∞, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core block | [η] | 6 | (-∞, ∞) |
| 4 | `eta_brush` | η_brush: scattering length density of the corona block | [η] | 1 | (-∞, ∞) |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | [η] | 0 | (-∞, ∞) |
| 6 | `xsolv_core` | xsolv_core: volume fraction of solvent in the core | – | 0 | [0, 1) |
| 7 | `L` | L: contour length of a corona chain | nm | 40 | (0, ∞) |
| 8 | `lb` | b: Kuhn length of a corona chain | nm | 4 | [0, ∞) |

The plots and numbers below use the defaults with `eta_core` = 0.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_sphere_chains_saw__plot.svg
:alt: plot of ff_sphere_chains_saw_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `lb`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6.317e+06 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 11.37 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.153 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_sphere_chains_saw_")
p = f.defaults()[:9]  # [R_core, n_agg, V_brush, eta_core, eta_brush, eta_solv, xsolv_core, L, lb] = [5, 0.02, 400, 6, 1, 0, 0, 40, 4]
p[3] = 0  # eta_core, as in the plots
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- The intensity is that of one micelle (multiply by the number density).
- The plots use η_core = η_solv = 0 (core contrast-matched), so that the corona is visible; with the default η_core = 6 the core dominates.
- The model is not covered by the scattering equations of pySEBpolymers: the corona is a smooth density profile, not a set of grafted chains (for Gaussian chains grafted on the core surface see sphere+chains(RW), which pySEB reproduces exactly).
- For dense coronas the interaction factor 1/(1+νP₂₁) is an approximation fitted to Monte Carlo simulations; it is not a full structure factor of the chains.

## History

- 2026-11-23: the core volume was V/(1 − xsolv_core) instead of V(1 − xsolv_core) (the other variants used the latter).
- 2026-11-23: the radius of gyration of the worm (fRg2) cancelled for L ≪ b.
- 2026-12-19: header documented.

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
3. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere_chains_saw__rc`, {ref}`ff_sphere_chains_saw__nagg`, {ref}`ff_sphere_chains_rw_`
