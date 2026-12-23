```{raw} latex
\clearpage
```

(ff_cyl_chains_rw_)=
# Cylindrical micelle with Gaussian chains (R_core, n_agg)

`ff_cyl_chains_rw_` · form factor · plugin `local_cyl_micelle`

| | |
|---|---|
| **Function** | `sasfit_ff_cyl_chains_rw_`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `local_cyl_micelle` |
| **SASfit menu** | cyl_chains(RW) (group `ff_local_cyl_micelles`, header `sasfit_local_cyl_micelle.h`) |
| **C source** | `src/plugins/local_cyl_micelle/sasfit_ff_cyl_chains_rw_.c` |
| **Python port** | `pysasfit.studio.ports.cyl_micelles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Cylindrical micelle with Gaussian chains (block copolymer micelle with a finite cylindrical core, orientation averaged), parametrised by the core radius and the chains per surface area. Absolute scale: I(0) is the squared excess scattering length of the micelle.

## Sketch

:::{image} fig/ff_cyl_chains_rw__sketch.svg
:alt: sketch of Cylindrical micelle with Gaussian chains (R_core, n_agg)
:width: 360px
:::

## Mathematics

**Finite cylinder with Gaussian chains** (Pedersen 2000). A homogeneous cylinder of radius $R$ and length $H$ carries
$N$ Gaussian chains whose starting points lie on a cylinder surface of radius $R + dR_g$ and length $H + 2dR_g$,
distributed by area over the mantle and the caps. For the angle $\alpha$ between the cylinder axis and $\mathbf q$:

$$
\Psi = \frac{2J_1(qR\sin\alpha)}{qR\sin\alpha}\,\frac{\sin(qH\cos\alpha/2)}{qH\cos\alpha/2},\qquad
\Xi = \frac{R'}{R'+H'}\,\frac{2J_1(qR'\sin\alpha)}{qR'\sin\alpha}\cos\frac{qH'\cos\alpha}{2}
+ \frac{H'}{R'+H'}\,J_0(qR'\sin\alpha)\,\frac{\sin(qH'\cos\alpha/2)}{qH'\cos\alpha/2},
$$

$R' = R + dR_g$, $H' = H + 2dR_g$, and

$$
I = N^2b_c^2\langle\Psi^2\rangle + Nb_b^2P_{\rm D} + N(N-1)\,b_b^2\psi^2\langle\Xi^2\rangle + 2N^2b_cb_b\,\psi\langle\Psi\Xi\rangle,
$$

$\langle\cdot\rangle = \int_0^{\pi/2}\cdot\sin\alpha\,\mathrm d\alpha$ (Gauss–Legendre, panels adapted to $q$),
$P_{\rm D}$ the Debye function, $\psi = (1-e^{-u})/u$, $u = q^2R_g^2$.

**Check against the scattering equations** (pySEBpolymers: a solid cylinder with $N$ Gaussian polymers attached by
one end at random points of its whole surface, area-weighted). For $d = 0$ the two agree to $10^{-14}$: the formula is
exact, $d > 0$ is the empirical non-penetration correction.

**Forward scattering.** $I(0) = N^2(b_c + b_b)^2$.

**Parametrisation R_core, n_agg.** $N = n_{\rm agg}(2\pi RH + 2\pi R^2)$ (mantle and caps), $V_{\rm core} =
\pi R^2H(1-x_{\rm solv})/N$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | R_core: core radius | nm | 5 | [0, ∞) |
| 1 | `n_agg` | n_agg: chains per core surface area | nm⁻² | 0.02 | [0, ∞) |
| 2 | `V_brush` | V_brush: molecular volume of the corona block | nm³ | 800 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core block | [η] | 1.5 | (-∞, ∞) |
| 4 | `eta_brush` | η_brush: scattering length density of the corona block | [η] | 0.8 | (-∞, ∞) |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | [η] | 0.1 | (-∞, ∞) |
| 6 | `xsolv_core` | xsolv_core: volume fraction of solvent in the core | – | 0 | [0, 1) |
| 7 | `Rg` | R_g: radius of gyration of a corona chain | nm | 3 | [0, ∞) |
| 8 | `d` | d: distance of the chain starting points from the surface in units of R_g (≈ 1) | – | 1 | [0, ∞) |
| 9 | `H` | H: length of the cylinder | nm | 100 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_cyl_chains_rw__plot.svg
:alt: plot of ff_cyl_chains_rw_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `H`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.298e+09 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 7854 |  |
| R_g (Guinier, from I(q) at small q) | 32.79 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.838 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_cyl_chains_rw_")
p = f.defaults()[:10]  # [R_core, n_agg, V_brush, eta_core, eta_brush, eta_solv, xsolv_core, Rg, d, H] = [5, 0.02, 800, 1.5, 0.8, 0.1, 0, 3, 1, 100]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for R_core = p[0]
```

## Notes

- The intensity is that of one micelle (multiply by the number density).

## History

- 2026-12-11: implemented as plugin (port of the libsasfit function of the same model).

## References

1. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
2. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_cyl_chains_rw__rc`, {ref}`ff_cyl_chains_rw__nagg`, {ref}`ff_sphere_chains_rw_`, {ref}`ff_cylinder`, {ref}`ff_rod_chains_rw_`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_cyl_chains_rw__nagg` and {ref}`ff_cyl_chains_rw_` are the same micelle in two parametrisations.
- {ref}`ff_cyl_chains_rw__rc` and {ref}`ff_cyl_chains_rw_` are the same micelle in two parametrisations.
- {ref}`ff_rod_chains_rw_` is the long-rod factorisation of {ref}`ff_cyl_chains_rw_` (chains on the mantle only): within 1 % for H/R ≥ 80 where the corona dominates the contrast, but up to a factor 2 too low in the minima of the cross section.

The same model in other packages:

- SasView marketplace `cylindrical_micelle`: same model
- pySEBpolymers SolidCylinder with Gaussian chains on its whole surface: same for d = 0
