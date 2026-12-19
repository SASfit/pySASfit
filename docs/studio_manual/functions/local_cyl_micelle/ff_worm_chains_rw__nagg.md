```{raw} latex
\clearpage
```

(ff_worm_chains_rw__nagg)=
# Worm-like micelle with Gaussian chains (n_agg, V_core)

`ff_worm_chains_rw__nagg` · form factor · plugin `local_cyl_micelle`

| | |
|---|---|
| **Function** | `sasfit_ff_worm_chains_rw__nagg`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `local_cyl_micelle` |
| **SASfit menu** | worm_chains(RW)_nagg (group `ff_local_cyl_micelles`, header `sasfit_local_cyl_micelle.h`) |
| **C source** | `src/plugins/local_cyl_micelle/sasfit_ff_worm_chains_rw__nagg.c` |
| **Python port** | `pysasfit.studio.ports.cyl_micelles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Worm-like micelle with Gaussian chains (block copolymer micelle with a semiflexible worm-like core), parametrised by the chains per surface area and the molecular volume of the core block (the core radius follows). Absolute scale: I(0) is the squared excess scattering length of the micelle.

## Sketch

:::{image} fig/ff_worm_chains_rw__nagg_sketch.svg
:alt: sketch of Worm-like micelle with Gaussian chains (n_agg, V_core)
:width: 360px
:::

## Mathematics

**Cross section with Gaussian chains** (Pedersen 2000). With $b_c = V_{\rm core}(\eta_{\rm core}-\eta_{\rm solv})$,
$b_b = V_{\rm brush}(\eta_{\rm brush}-\eta_{\rm solv})$ and $N$ molecules,

$$
P_{cs}(q) = N^2b_c^2\Big[\frac{2J_1(qR)}{qR}\Big]^2 + N(N-1)\,b_b^2\,\psi^2(q)\,J_0^2\big(q(R+dR_g)\big)
+ 2N^2b_cb_b\,\frac{2J_1(qR)}{qR}\,\psi(q)\,J_0\big(q(R+dR_g)\big),
$$

$\psi = (1-e^{-u})/u$, $u = q^2R_g^2$, the amplitude of a Gaussian chain about its end, $J_0(q(R+dR_g))$ the
amplitude of a ring of starting points at the distance $R + dR_g$ from the axis ($d \approx 1$ mimics the
non-penetration of the chains into the core). The chain–chain term is dropped for $N < 1$.

**Worm-like micelle.** The axis of the micelle is a semiflexible chain (Kholodenko, Kuhn length $l$, contour length
$L$), and the cross-section term is factorised:

$$
I(q) = S_{\rm K}(q;l,L)\,P_{cs}(q) + N b_b^2P_{\rm D}(q),\qquad
S_{\rm K} = \frac{2}{3N_K}\int_0^{3N_K}\Big(1-\frac{x}{3N_K}\Big)f(x)\,\mathrm dx,\ N_K = L/l,
$$

$f(x) = \sinh(Ex)/(E\sinh x)$, $E = \sqrt{1-(ql/3)^2}$ for $ql/3 < 1$ and $\sin(Fx)/(F\sinh x)$,
$F = \sqrt{(ql/3)^2-1}$, above. The starting points of the chains are at $R + R_g$ ($d = 1$, fixed).

**Forward scattering.** $I(0) = N^2(b_c + b_b)^2$.

**Parametrisation n_agg, V_core.** The chains per mantle area $n_{\rm agg}$ and the molecular volume of the core
block fix the core radius, $R = 2n_{\rm agg}V_{\rm core}/(1-x_{\rm solv})$, and $N = 2\pi RHn_{\rm agg}$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `n_agg` | n_agg: chains per core (mantle) surface area | nm⁻² | 0.02 | [0, ∞) |
| 1 | `V_core` | V_core: molecular volume of the core block | nm³ | 300 | (0, ∞) |
| 2 | `V_brush` | V_brush: molecular volume of the corona block | nm³ | 800 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core block | [η] | 1.5 | (-∞, ∞) |
| 4 | `eta_brush` | η_brush: scattering length density of the corona block | [η] | 0.8 | (-∞, ∞) |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | [η] | 0.1 | (-∞, ∞) |
| 6 | `xsolv_core` | xsolv_core: volume fraction of solvent in the core | – | 0 | [0, 1) |
| 7 | `Rg` | R_g: radius of gyration of a corona chain | nm | 3 | [0, ∞) |
| 8 | `l` | l: Kuhn length of the worm-like micelle | nm | 30 | [0, ∞) |
| 9 | `L` | L: contour length of the worm-like micelle | nm | 1000 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_worm_chains_rw__nagg_plot.svg
:alt: plot of ff_worm_chains_rw__nagg
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `l`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.184e+12 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 4.524e+05 |  |
| R_g (Guinier, from I(q) at small q) | 71.46 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.84 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_worm_chains_rw__nagg")
p = f.defaults()[:10]  # [n_agg, V_core, V_brush, eta_core, eta_brush, eta_solv, xsolv_core, Rg, l, L] = [0.02, 300, 800, 1.5, 0.8, 0.1, 0, 3, 30, 1000]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
V = f.volume(np.array([p[0]]), p, 0)  # volume for n_agg = p[0]
```

## Notes

- The intensity is that of one micelle (multiply by the number density).

## History

- 2026-12-11: implemented as plugin (port of the libsasfit function of the same model).

## References

1. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
2. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_worm_chains_rw_`, {ref}`ff_worm_chains_rw__rc`, {ref}`ff_sphere_chains_rw_`, {ref}`ff_kholodenko_worm`
