```{raw} latex
\clearpage
```

(ff_ellulv_chain_rw__nagg)=
# Spheroidal unilamellar vesicle of a copolymer bilayer (n_agg, V_core)

`ff_ellulv_chain_rw__nagg` · form factor · plugin `local_planar_micelles`

| | |
|---|---|
| **Function** | `sasfit_ff_ellulv_chain_rw__nagg`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `local_planar_micelles` |
| **SASfit menu** | EllULV+Chain(RW)_nagg (group `ff_local_planar_micelles`, header `sasfit_local_planar_micelles.h`) |
| **C source** | `src/plugins/local_planar_micelles/sasfit_ff_ellulv_chain_rw__nagg.c` |
| **Python port** | `pysasfit.studio.ports.planar_micelles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Spheroidal unilamellar vesicle of a copolymer bilayer in the local planar approximation: a bilayer of diblock copolymers (homogeneous core layer, Gaussian chains on both faces) whose mid surface forms a spheroid. Parametrised by the chains per area and the molecular volume of the core block (the core thickness follows). Absolute scale: I(0) is the squared excess scattering length of the object.

## Sketch

:::{image} fig/ff_ellulv_chain_rw__nagg_sketch.svg
:alt: sketch of Spheroidal unilamellar vesicle of a copolymer bilayer (n_agg, V_core)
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

**Spheroidal vesicle** with the semi-axes $R, R, \varepsilon R$ of the mid surface (area of the spheroid, oblate or
prolate), averaged over the orientation $\alpha$ of its axis:

$$
P'(q) = \int_0^{\pi/2}A^2(q,\alpha)\sin\alpha\,\mathrm d\alpha,\qquad
A = \Phi(u) + \frac{3\varepsilon(\varepsilon\cos^2\alpha+\sin^2\alpha)}{(1+2\varepsilon)(\sin^2\alpha+\varepsilon^2
\cos^2\alpha)}\Big[\frac{\sin u}{u}-\Phi(u)\Big],
$$

$$
\Phi(u) = \frac{3(\sin u-u\cos u)}{u^3},\qquad u = qR\sqrt{\sin^2\alpha+\varepsilon^2\cos^2\alpha}
$$

(series for $u < 0.1$, Gauss–Legendre on panels in α). $A$ is the amplitude of the thin shell between the spheroids
$(R, R, \varepsilon R)$ and $(R+t, R+t, \varepsilon R+t)$ in the limit $t \to 0$, normalised to $A(0) = 1$: the thin
limit of the ellipsoidal shell `ff_ellipsoidal_shell_0`, as for the thin spheroidal shells of the thin_objects plugin
and of libsasfit. It stays within 3 % of the $P'$ of a layer of uniform thickness on the spheroid for
$0.5 \le \varepsilon \le 1.25$, and within about 10 % ($\varepsilon = 0.3$, 2) to 16 % ($\varepsilon = 3$) near the first
minimum.

**Parametrisation n_agg, V_core.** $L_c = 2n_{\rm agg}V_{\rm core}/(1-x_{\rm solv})$.

**Forward scattering.** $I(0) = N^2(r_s + r_c)^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `nagg` | n_agg: chains per area on each face | nm⁻² | 0.02 | [0, ∞) |
| 1 | `V_core` | V_core: molecular volume of the core block | nm³ | 300 | (0, ∞) |
| 2 | `V_brush` | V_brush: molecular volume of the corona block | nm³ | 800 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core block | [η] | 1.5 | (-∞, ∞) |
| 4 | `eta_brush` | η_brush: scattering length density of the corona block | [η] | 0.8 | (-∞, ∞) |
| 5 | `eta_sol` | η_sol: scattering length density of the solvent | [η] | 0.1 | (-∞, ∞) |
| 6 | `xsolv_core` | xsolv_core: volume fraction of solvent in the core | – | 0 | [0, 1) |
| 7 | `Rg` | R_g: radius of gyration of a corona chain | nm | 3 | [0, ∞) |
| 8 | `d` | d: distance of the chain starting points from the core surface in units of R_g (≈ 1) | – | 1 | [0, ∞) |
| 9 | `R` | R: equatorial semi-axis of the mid surface | nm | 100 | [0, ∞) |
| 10 | `epsilon` | ε: ratio of the polar to the equatorial semi-axis | – | 1.5 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ellulv_chain_rw__nagg_plot.svg
:alt: plot of ff_ellulv_chain_rw__nagg
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsilon`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 4.398e+13 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 2.030e+06 |  |
| R_g (Guinier, from I(q) at small q) | 118 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.841 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ellulv_chain_rw__nagg")
p = f.defaults()[:11]  # [nagg, V_core, V_brush, eta_core, eta_brush, eta_sol, xsolv_core, Rg, d, R, epsilon] = [0.02, 300, 800, 1.5, 0.8, 0.1, 0, 3, 1, 100, 1.5]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for nagg = p[0]
```

## Notes

- The intensity is that of one object (multiply by the number density).
- The local planar approximation needs a radius of curvature ≫ L_core + 2R_g.
- The same number of chains per area is assumed on both faces (for a strongly curved vesicle the outer face would carry more).
- Port notes: C and port changed 2026-12-23: P' with the thin-shell amplitude of ff_ellipsoidal_shell_0 (was [sin u/u]^2)

## History

- 2026-12-10: implemented as plugin (planar terms of DISC+Chains(RW) of libsasfit, P' of the mid surface).
- 2026-12-23: P' with the thin-shell amplitude of ff_ellipsoidal_shell_0 (was [sin u/u]², the thin limit of a homothetic shell, up to a factor 2 off near the first minimum).

## References

1. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
2. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ellulv_chain_rw_`, {ref}`ff_ellulv_chain_rw__tc`, {ref}`ff_sphere_chains_rw_`, {ref}`ff_cyl_chains_rw_`
