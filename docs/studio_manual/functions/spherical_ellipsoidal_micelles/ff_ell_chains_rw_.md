```{raw} latex
\clearpage
```

(ff_ell_chains_rw_)=
# Ellipsoidal micelle with Gaussian chains (R_core, n_agg)

`ff_ell_chains_rw_` · form factor · plugin `spherical_ellipsoidal_micelles`

| | |
|---|---|
| **Function** | `sasfit_ff_ell_chains_rw_` |
| **Type** | form factor |
| **Plugin** | `spherical_ellipsoidal_micelles` |
| **SASfit menu** | ell+chains(RW) (group `ff_spherical_micelles`, header `sasfit_spherical_ellipsoidal_micelles.h`) |
| **C source** | `src/plugins/spherical_ellipsoidal_micelles/sasfit_ff_ell_chains_rw_.c` |
| **Python port** | `pysasfit.studio.ports.micelles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09 (the C code integrates numerically with SASfit's precision setting). |

## Description

Block copolymer micelle with a spheroidal homogeneous core and a corona of Gaussian chains (Pedersen & Gerstenberg 1996, Pedersen 2000), parametrised by the core radius and the number of chains per surface area. Absolute scale: I(0) is the squared excess scattering length of the micelle.

## Sketch

:::{image} fig/ff_ell_chains_rw__sketch.svg
:alt: sketch of Ellipsoidal micelle with Gaussian chains (R_core, n_agg)
:width: 360px
:::

## Mathematics

**Model** (Pedersen & Gerstenberg 1996). A micelle of $N$ diblock copolymers consists of a homogeneous core and a
corona of $N$ Gaussian chains, one per molecule, grafted to the core surface. With the excess scattering lengths of
the blocks, $\beta_c = V_{\rm core}(\eta_{\rm core}-\eta_{\rm solv})$ per core block and
$\beta_b = V_{\rm brush}(\eta_{\rm brush}-\eta_{\rm solv})$ per corona block, the four terms are the core, the
chains themselves, the chain–chain and the core–chain interference:

$$
I(q) = N^2\beta_c^2\,\Phi^2(qR) + N\beta_b^2\,P_{\rm D}(q) + N(N-1)\,\beta_b^2\,\psi^2(q)\,S_{cc}(q)
+ 2N^2\beta_c\beta_b\,\Phi(qR)\,\psi(q)\,S_{sc}(q),
$$

$$
\Phi(x) = \frac{3(\sin x - x\cos x)}{x^3},\quad P_{\rm D} = \frac{2(e^{-u}-1+u)}{u^2},\quad
\psi = \frac{1-e^{-u}}{u},\quad u = q^2R_g^2 ,
$$

$P_{\rm D}$ the Debye function of a chain and $\psi$ the amplitude of a Gaussian chain about its end. The chains do
not penetrate the core; Pedersen and Gerstenberg mimic this by placing the starting points at the distance
$R + dR_g$ from the centre (instead of on the surface, $d = 0$), $d \approx 1$:

**Ellipsoidal core** (Pedersen 2000). The core is a spheroid with the semi-axes $R, R, \varepsilon R$. For the
orientation $\mu = \cos\alpha$ of its axis to $\mathbf q$ the equivalent radius is
$r_e(\mu) = R\sqrt{1-\mu^2+\varepsilon^2\mu^2}$, and all spherical expressions are averaged over $\mu$:

$$
\Phi^2 \to \int_0^1\Phi^2(qr_e)\,\mathrm d\mu,\quad
\psi^2S_{cc} \to \psi^2\int_0^1\left[\frac{\sin q(r_e+dR_g)}{q(r_e+dR_g)}\right]^2\mathrm d\mu,\quad
\Phi\psi S_{sc} \to \psi\int_0^1\Phi(qr_e)\frac{\sin q(r_e+dR_g)}{q(r_e+dR_g)}\,\mathrm d\mu .
$$

$I(0) = N^2(\beta_c+\beta_b)^2$.

**Check against the scattering equations** (pySEBpolymers, chains attached at points distributed uniformly over the
spheroid surface, $d = 0$). Placing the chain ends at the equivalent-sphere radius $r_e(\mu)$ of the orientation is an
approximation: for $\varepsilon = 0.5$ and 2 the curves differ by about 1 % for $qR < 1$ and by up to 10–15 % near the
first minimum (plot below). For $\varepsilon = 1$ both are exact.

**Parametrisation R_core, n_agg.** $N = n_{\rm agg}\,S(R,\varepsilon)$ with the surface of the spheroid,
$S = 2\pi R^2\big(1 + \varepsilon^2\,\mathrm{artanh}(e)/e\big)$, $e = \sqrt{1-\varepsilon^2}$ (oblate) and
$S = 2\pi R^2\big(1 + \varepsilon\,\alpha/\sin\alpha\big)$, $\alpha = \arccos(1/\varepsilon)$ (prolate);
$N\beta_c = \frac43\pi R^3\varepsilon(1-x_{\rm solv})(\eta_{\rm core}-\eta_{\rm solv})$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | R_core: core radius (equatorial for the spheroid) | nm | 5 | [0, ∞) |
| 1 | `n_agg` | n_agg: number of chains per core surface area | nm⁻² | 0.3 | (0, ∞) |
| 2 | `V_brush` | V_brush: molecular volume of the corona block (nm³ for q in nm⁻¹) | nm³ | 5 | [0, ∞) |
| 3 | `eta_core` | η_core: scattering length density of the core block | [η] | 1 | (-∞, ∞) |
| 4 | `eta_brush` | η_brush: scattering length density of the corona block | [η] | 0.5 | (-∞, ∞) |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | [η] | 0 | (-∞, ∞) |
| 6 | `xsolv_core` | xsolv_core: volume fraction of solvent in the core | – | 0 | [0, 1) |
| 7 | `Rg` | R_g: radius of gyration of a corona chain | nm | 2 | [0, ∞) |
| 8 | `d` | d: distance of the chain starting points from the surface in units of R_g (≈ 1) | – | 1 | [0, ∞) |
| 9 | `epsilon` | ε: ratio of the polar to the equatorial semi-axis of the core | – | 1.5 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ell_chains_rw__plot.svg
:alt: plot of ff_ell_chains_rw_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsilon`.

:::{figure} fig/ff_ell_chains_rw__seb.svg
:alt: Comparison with the scattering equations (pySEBpolymers)
:width: 560px

Comparison with the scattering equations (pySEBpolymers): N = 40 chains, V_core = 300 nm³, V_brush = 500 nm³, η = 2, 1, 0.3, x_solv = 0.2, R_g = 3 nm. The equivalent-sphere approximation of the chain positions differs from the exact spheroid surface (ratio on the right).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.216e+06 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 6.056 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.219 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ell_chains_rw_")
p = f.defaults()[:10]  # [R_core, n_agg, V_brush, eta_core, eta_brush, eta_solv, xsolv_core, Rg, d, epsilon] = [5, 0.3, 5, 1, 0.5, 0, 0, 2, 1, 1.5]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- The intensity is that of one micelle; multiply by the number density for a dispersion (or use it with a size distribution of N(R) = number density).
- Gaussian chains do not interact: for dense coronas use the SAW variant or add a structure factor.

## History

- 2026-11-18: the spheroid surface used for N (n_agg variant) had ε instead of ε² (oblate) and α/tan α instead of α/sin α (prolate); ell+chains(RW)_Nagg computed R_core with 4/3 = 1 (integer division).

## References

1. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
2. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere_chains_rw_`, {ref}`ff_sphere_chains_rw__rc`, {ref}`ff_sphere_chains_rw__nagg`, {ref}`ff_ell_chains_rw__rc`, {ref}`ff_ell_chains_rw__nagg`, {ref}`ff_sphere_chains_saw_`, {ref}`ff_sphere_r__a`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_ell_chains_rw_` with ε = 1 is {ref}`ff_sphere_chains_rw_`.
