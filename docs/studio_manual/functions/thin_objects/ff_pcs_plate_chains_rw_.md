```{raw} latex
\clearpage
```

(ff_pcs_plate_chains_rw_)=
# Planar layer with grafted Gaussian chains (cross section)

`ff_pcs_plate_chains_rw_` · form factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_pcs_plate_chains_rw_` |
| **Type** | form factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | Pcs:Plate+Chains(RW) (group `ff_plugins_pcslocalplanar`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_ff_pcs_plate_chains_rw_.c` |
| **Python port** | `pysasfit.studio.ports.thin_objects` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Cross-section factor of a planar core layer with Gaussian chains grafted on both sides (planar block copolymer micelle / brush, Pedersen's model), per unit area.

## Sketch

:::{figure} fig/sasfit_anisotropic_Plate_Chains_RW.png
:alt: Layer with Gaussian chains grafted to both faces
:width: 420px

Layer with Gaussian chains grafted to both faces. (Figure from the SASfit manual.)
:::

## Mathematics

With $\beta_s = V_c(\eta_c - \eta_{\rm solv})$, $V_c = L_c(1-x_{\rm solv})/n_{\rm agg}$ (core volume per chain),
$\beta_c = V_{\rm brush}(\eta_{\rm brush} - \eta_{\rm solv})$, the Debye function $P_c$, the chain amplitude
$\psi = (1 - e^{-q^2R_g^2})/(q^2R_g^2)$, $F_s = j_0(qL_c/2)$ and $c = \cos\big(q(L_c/2 + dR_g)\big)$:

$$
I = \frac{1}{S^2}\Big[N^2\beta_s^2F_s^2 + N\beta_c^2P_c + N(N-1)\beta_c^2\psi^2c^2 + 2N^2\beta_s\beta_c\psi F_sc\Big],
$$

for $N = Sn_{\rm agg}$ chains on a reference area $S = \pi(100\max(L_c, 1))^2$ (as in the C code), i.e. per unit
area.

**Decoupling.** For objects whose thickness is small compared with their other dimensions,
$P(q) \approx P_{cs}(q)\,P'(q)$ (Pedersen 1997): the cross-section factor $P_{cs}$ (per unit length or area) times
the form factor $P'$ of the infinitely thin object (line, disc, shell); see the structure-factor slot functions
{ref}`sq_p__q___rod`, {ref}`sq_p__q___thin_disc`, {ref}`sq_p__q___thin_ellipsoidal_shell` and
{ref}`sq_p__q___thin_hollow_cylinder`.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `L_core` | L_core: core thickness | nm | 4 | [0, ∞) |
| 1 | `n_agg` | n_agg: chains per unit area | nm⁻² | 0.05 | (0, ∞) |
| 2 | `V_brush` | V_brush: volume of one chain | nm³ | 100 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core | nm⁻² | 1 | ℝ |
| 4 | `eta_brush` | η_brush: scattering length density of the chains | nm⁻² | 0.4 | ℝ |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 0 | ℝ |
| 6 | `xsolv_core` | x_solv,core: solvent fraction in the core | – | 0 | [0, 1) |
| 7 | `Rg` | R_g: radius of gyration of a chain | nm | 2 | (0, ∞) |
| 8 | `d` | d: distance of the chain centres from the surface in units of R_g (≈ 1) | – | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_pcs_plate_chains_rw__plot.svg
:alt: plot of ff_pcs_plate_chains_rw_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Rg`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 36 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 4.761 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.482 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_pcs_plate_chains_rw_")
p = f.defaults()[:9]  # [L_core, n_agg, V_brush, eta_core, eta_brush, eta_solv, xsolv_core, Rg, d] = [4, 0.05, 100, 1, 0.4, 0, 0, 2, 1]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- The reference area enters through the N(N−1) term only; for N ≫ 1 the result is independent of it.

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_pcs_homogeneousplate`
