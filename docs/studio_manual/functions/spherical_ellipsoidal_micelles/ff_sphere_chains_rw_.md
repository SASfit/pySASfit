```{raw} latex
\clearpage
```

(ff_sphere_chains_rw_)=
# Spherical micelle with Gaussian chains (R_core, n_agg)

`ff_sphere_chains_rw_` · form factor · plugin `spherical_ellipsoidal_micelles`

| | |
|---|---|
| **Function** | `sasfit_ff_sphere_chains_rw_` |
| **Type** | form factor |
| **Plugin** | `spherical_ellipsoidal_micelles` |
| **SASfit menu** | sphere+Chains(RW) (group `ff_spherical_micelles`, header `sasfit_spherical_ellipsoidal_micelles.h`) |
| **C source** | `src/plugins/spherical_ellipsoidal_micelles/sasfit_ff_sphere_chains_rw_.c` |
| **Python port** | `pysasfit.studio.ports.micelles` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-11. |

## Description

Block copolymer micelle with a spherical homogeneous core and a corona of Gaussian chains (Pedersen & Gerstenberg 1996), parametrised by the core radius and the number of chains per surface area. Absolute scale: I(0) is the squared excess scattering length of the micelle.

## Sketch

:::{image} fig/ff_sphere_chains_rw__sketch.svg
:alt: sketch of Spherical micelle with Gaussian chains (R_core, n_agg)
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

$$
S_{cc} = \left[\frac{\sin q(R+dR_g)}{q(R+dR_g)}\right]^2 ,\qquad S_{sc} = \frac{\sin q(R+dR_g)}{q(R+dR_g)} .
$$

For $N < 1$ the chain–chain term is dropped (step function in the C code). Interactions between the chains (excluded
volume in a dense corona) are not included; for those use sphere+chains(SAW).

**Forward scattering and limits.** $I(0) = N^2(\beta_c + \beta_b)^2$, the square of the excess scattering length of
the whole micelle. With $\beta_b = 0$ it is a homogeneous sphere, with $\beta_c = 0$ (core matched) a hollow brush.
At large $q$ the chain term dominates, $I \to 2N\beta_b^2/(qR_g)^2$.

**Check against the scattering equations** (pySEBpolymers). For $d = 0$ the formula is exact: the scattering
equation formalism with $N$ Gaussian polymers attached by one end at independent random points of the surface of a
solid sphere gives the same four terms (agreement to $10^{-12}$). $d > 0$ is the empirical correction.

**Parametrisation R_core, n_agg.** $n_{\rm agg}$ is the number of chains per core surface area,
$N = 4\pi R^2 n_{\rm agg}$, and the core block of one molecule has the volume $V = \frac43\pi R^3/N$ with the solvent
fraction $x_{\rm solv}$: $N\beta_c = \frac43\pi R^3(1-x_{\rm solv})(\eta_{\rm core}-\eta_{\rm solv})$.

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
| 9 | `dummy` | not used | – |  | unused |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_sphere_chains_rw__plot.svg
:alt: plot of ff_sphere_chains_rw_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Rg`.

:::{figure} fig/ff_sphere_chains_rw__seb.svg
:alt: Comparison with the scattering equations (pySEBpolymers)
:width: 560px

Comparison with the scattering equations (pySEBpolymers): N = 40 chains, V_core = 300 nm³, V_brush = 500 nm³, η = 2, 1, 0.3, x_solv = 0.2, R_g = 3 nm. SASfit with d = 0 and the exact result agree to 10⁻¹²; d = 1 moves the chain–chain and core–chain terms outward.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 5.764e+05 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 5.405 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.244 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_sphere_chains_rw_")
p = f.defaults()[:10]  # [R_core, n_agg, V_brush, eta_core, eta_brush, eta_solv, xsolv_core, Rg, d, dummy] = [5, 0.3, 5, 1, 0.5, 0, 0, 2, 1, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- The intensity is that of one micelle; multiply by the number density for a dispersion (or use it with a size distribution of N(R) = number density).
- Gaussian chains do not interact: for dense coronas use the SAW variant or add a structure factor.

## History

- 2026-11-18: the series of the sphere amplitude and of the Debye function were used only below 10⁻⁴ (cancellation up to 10⁻⁸ in between); sphere+chains(RW) printed a line at every call.

## References

1. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Svaneborg, C. & Pedersen, J. S. (2012). A formalism for scattering of complex composite structures. I. Applications to branched structures of asymmetric sub-units. J. Chem. Phys. 136, 104105.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere_chains_rw__rc`, {ref}`ff_sphere_chains_rw__nagg`, {ref}`ff_ell_chains_rw_`, {ref}`ff_ell_chains_rw__rc`, {ref}`ff_ell_chains_rw__nagg`, {ref}`ff_sphere_chains_saw_`, {ref}`ff_sphere_r__a`, {ref}`ff_js_core_shell_gaussian_corona`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_sphere_chains_rw__nagg` is {ref}`ff_sphere_chains_rw_` with $N = 4\pi R^2 n_{\rm agg}$.
- {ref}`ff_sphere_chains_rw__rc` and {ref}`ff_sphere_chains_rw_` are the same micelle in two parametrisations.
- {ref}`ff_ell_chains_rw_` with ε = 1 is {ref}`ff_sphere_chains_rw_`.
- {ref}`ff_js_core_shell_gaussian_corona` with $R_s = R_c$, ν = 1/2 and mode 0 is {ref}`ff_sphere_chains_rw_` with $n_{agg} = N_{agg}/(4\pi R_c^2)$, $V_{brush} = N_{mon}V_{mon}$ (agreement $10^{-15}$).

The same model in other packages:

- SasView `polymer_micelle`: same (x_solv = 0)
- SasView marketplace `spherical_micelle`: same model
- pySEBpolymers SolidSphere with Gaussian chains on its surface: same for d = 0
