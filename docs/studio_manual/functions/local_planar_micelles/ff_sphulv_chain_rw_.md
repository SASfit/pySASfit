```{raw} latex
\clearpage
```

(ff_sphulv_chain_rw_)=
# Spherical unilamellar vesicle of a copolymer bilayer (t_core, n_agg)

`ff_sphulv_chain_rw_` · form factor · plugin `local_planar_micelles`

| | |
|---|---|
| **Function** | `sasfit_ff_sphulv_chain_rw_`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `local_planar_micelles` |
| **SASfit menu** | SphULV+Chain(RW) (group `ff_local_planar_micelles`, header `sasfit_local_planar_micelles.h`) |
| **C source** | `src/plugins/local_planar_micelles/sasfit_ff_sphulv_chain_rw_.c` |
| **Python port** | `pysasfit.studio.ports.planar_micelles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Spherical unilamellar vesicle of a copolymer bilayer in the local planar approximation: a bilayer of diblock copolymers (homogeneous core layer, Gaussian chains on both faces) whose mid surface forms a sphere. Parametrised by the core thickness and the chains per area. Absolute scale: I(0) is the squared excess scattering length of the object.

## Sketch

:::{image} fig/ff_sphulv_chain_rw__sketch.svg
:alt: sketch of Spherical unilamellar vesicle of a copolymer bilayer (t_core, n_agg)
:width: 360px
:::

## Mathematics

**Local planar approximation.** If the radius of curvature of the bilayer is much larger than its thickness, the
scattering factorises into the form factor $P'(q)$ of the infinitely thin mid surface ($P'(0) = 1$) and the terms of a
flat bilayer across its normal. The bilayer has a homogeneous core of thickness $L_c$ and Gaussian chains attached on
both faces; with $N$ molecules, $r_s = V_{\rm core}(\eta_{\rm core}-\eta_{\rm sol})$ and
$r_c = V_{\rm brush}(\eta_{\rm brush}-\eta_{\rm sol})$:

$$
I(q) = P'(q)\Big[N^2r_s^2F_s^2 + N(N-1)\,r_c^2\psi^2\cos^2\!\big(q(L_c/2+dR_g)\big)
+ 2N^2r_sr_c\,F_s\,\psi\cos\!\big(q(L_c/2+dR_g)\big)\Big] + Nr_c^2P_{\rm D}(q),
$$

$$
F_s = \frac{\sin(qL_c/2)}{qL_c/2},\qquad \psi = \frac{1-e^{-u}}{u},\qquad P_{\rm D} = \frac{2(e^{-u}-1+u)}{u^2},
\qquad u = q^2R_g^2 .
$$

$\cos(q(L_c/2+dR_g))$ is the amplitude of the two planes of starting points at $\pm(L_c/2 + dR_g)$ ($d \approx 1$
mimics the non-penetration of the chains into the core); the chain–chain term is dropped for $N < 1$.

**Molecules.** $N = 2Sn_{\rm agg}$, $S$ the area of the mid surface and $n_{\rm agg}$ the number of chains per area
on each face, and $L_c(1-x_{\rm solv}) = 2n_{\rm agg}V_{\rm core}$ (two layers of core blocks).

**Spherical vesicle** of mid radius $R$ ($S = 4\pi R^2$): $P'(q) = \big[\sin(qR)/(qR)\big]^2$.

**Parametrisation L_core, n_agg.** $V_{\rm core} = L_c(1-x_{\rm solv})/(2n_{\rm agg})$ follows (the molecules need not
be copolymers).

**Check against the scattering equations** (pySEBpolymers: a solid spherical shell $R \pm L_c/2$ with $N/2$ Gaussian
polymers attached by one end on its inner and $N/2$ on its outer surface, $d = 0$). $I(0)$ is the same. The local
planar factorisation puts exact zeros where $\sin(qR) = 0$ and where the bilayer amplitude vanishes; the exact
intensity is small but finite there, so close to these minima the relative deviation is large (up to 25 % for
$L_c = 4$, $R_g = 2$, $R = 30$–60 nm). Between the minima the two agree to 2–6 % when the corona dominates the
contrast, but differ by up to 15 % next to the bilayer minimum when the core does ($V_{\rm core}\Delta\eta_{\rm core}$
7 times $V_{\rm brush}\Delta\eta_{\rm brush}$).

**Forward scattering.** $I(0) = N^2(r_s + r_c)^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `t_core` | t_core: thickness of the core layer | nm | 6 | [0, ∞) |
| 1 | `nagg` | n_agg: chains per area on each face | nm⁻² | 0.02 | (0, ∞) |
| 2 | `V_brush` | V_brush: molecular volume of the corona block | nm³ | 800 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core block | [η] | 1.5 | (-∞, ∞) |
| 4 | `eta_brush` | η_brush: scattering length density of the corona block | [η] | 0.8 | (-∞, ∞) |
| 5 | `eta_sol` | η_sol: scattering length density of the solvent | [η] | 0.1 | (-∞, ∞) |
| 6 | `xsolv_core` | xsolv_core: volume fraction of solvent in the core | – | 0 | [0, 1) |
| 7 | `Rg` | R_g: radius of gyration of a corona chain | nm | 3 | [0, ∞) |
| 8 | `d` | d: distance of the chain starting points from the core surface in units of R_g (≈ 1) | – | 1 | [0, ∞) |
| 9 | `R` | R: radius of the mid surface of the vesicle | nm | 100 | [0, ∞) |
| 10 | `dummy` | not used | – |  | unused |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_sphulv_chain_rw__plot.svg
:alt: plot of ff_sphulv_chain_rw_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R`.

:::{figure} fig/ff_sphulv_chain_rw__seb.svg
:alt: Comparison with the scattering equations (pySEBpolymers) for a spherical vesicle, V_brush = 400 nm³, η = 2, 1, 0.3. Right
:width: 560px

Comparison with the scattering equations (pySEBpolymers) for a spherical vesicle, V_brush = 400 nm³, η = 2, 1, 0.3. Right: ratio exact/SASfit.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.498e+13 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 7.540e+05 |  |
| R_g (Guinier, from I(q) at small q) | 100.5 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.843 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_sphulv_chain_rw_")
p = f.defaults()[:11]  # [t_core, nagg, V_brush, eta_core, eta_brush, eta_sol, xsolv_core, Rg, d, R, dummy] = [6, 0.02, 800, 1.5, 0.8, 0.1, 0, 3, 1, 100, 0]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for t_core = p[0]
```

## Notes

- The intensity is that of one object (multiply by the number density).
- The local planar approximation needs a radius of curvature ≫ L_core + 2R_g.
- The same number of chains per area is assumed on both faces (for a strongly curved vesicle the outer face would carry more).

## History

- 2026-12-10: implemented as plugin (planar terms of DISC+Chains(RW) of libsasfit, P' of the mid surface).

## References

1. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
2. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphulv_chain_rw__tc`, {ref}`ff_sphulv_chain_rw__nagg`, {ref}`ff_sphere_chains_rw_`, {ref}`ff_cyl_chains_rw_`

The same model in other packages:

- pySEBpolymers SolidSphericalShell with Gaussian chains on both surfaces: local planar approximation: 2–6 % between the minima, more in them, d = 0
