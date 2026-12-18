```{raw} latex
\clearpage
```

(ff_deformed_ring_polymer__bmb_)=
# Affinely deformed ring polymer (Bensafi–Maschke–Benmouna)

`ff_deformed_ring_polymer__bmb_` · form factor · plugin `deformed_polymers`

| | |
|---|---|
| **Function** | `sasfit_ff_deformed_ring_polymer__bmb_` |
| **Type** | form factor |
| **Plugin** | `deformed_polymers` |
| **SASfit menu** | deformed ring polymer (BMB) (group `ff_plugins_deformed_textured`, header `sasfit_deformed_polymers.h`) |
| **C source** | `src/plugins/deformed_polymers/sasfit_ff_deformed_ring_polymer__bmb_.c` |
| **Python port** | `pysasfit.studio.ports.deformed_polymers` |
| **Orientation** | ψ-dependent (2D): ψ = p[5], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Ring polymer with excluded volume (Bensafi, Maschke & Benmouna 2000) that is deformed affinely, with the radii of
gyration $R_{g,\parallel}$ and $R_{g,\perp}$ along and perpendicular to the deformation axis at $\theta_0$.

## Sketch

:::{image} fig/ff_deformed_ring_polymer__bmb__sketch.svg
:alt: sketch of Affinely deformed ring polymer (Bensafi–Maschke–Benmouna)
:width: 360px
:::

## Mathematics

**Affine deformation.** If every segment-segment vector of the coil is transformed by the same deformation tensor
(affine deformation), a Gaussian chain stays Gaussian and its form factor is the isotropic one with the squared radius
of gyration replaced by its projection on the direction of $\mathbf q$. With the main axis of the deformation at the
angle $\theta_0$ in the detector plane and $\mathbf q = q(\cos\psi, \sin\psi, 0)$,

$$
\beta(q,\psi) = q^2\left[R_{g,\parallel}^2\cos^2(\psi-\theta_0) + R_{g,\perp}^2\sin^2(\psi-\theta_0)\right],
$$

and the intensity is the isotropic form factor evaluated at $(qR_g)^2 = \beta$. For a uniaxial stretch by $\lambda$ at
constant volume, $R_{g,\parallel} = \lambda R_g$ and $R_{g,\perp} = R_g/\sqrt\lambda$. The iso-intensity lines on the
detector are ellipses with the long axis **perpendicular** to the stretching direction (the coil is longer along
$\theta_0$, so it scatters to smaller $q$ there). For $\nu \ne 1/2$ the substitution is a model assumption (the scaling
of a swollen chain is not affine).

**Isotropic form factor** (`ff_ringpolymerBMB`), with $\epsilon = 2\nu - 1$:

$$
\frac{I}{I_0} = 2\int_0^1(1-x)\exp\big(-\mu\,[x(1-x)]^{1+\epsilon}\big)\mathrm dx,\qquad
\mu = \frac{\beta}{6K_\epsilon},\qquad K_\epsilon = \frac{\Gamma(2+\epsilon)\Gamma(3+\epsilon)}{\Gamma(5+2\epsilon)} ,
$$

so that $I \simeq I_0(1 - \beta/3)$ and $R_g$ is the radius of gyration of the ring. $\nu = 1/2$ is the Casassa ring.
The integrand is symmetric about $x = 1/2$; the port integrates $2\int_0^{X}$ with tanh–sinh nodes, $X$ where
$\mu s(x) > 45$ (end-point layer at large $\beta$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg_ll` | radius of gyration R_g,∥ along the main deformation axis | nm | 12 | [0, ∞) |
| 1 | `Rg_perp` | radius of gyration R_g,⊥ perpendicular to it | nm | 8 | [0, ∞) |
| 2 | `nu` | Flory exponent ν (1/2 Gaussian, 0.588 good solvent) | – | 0.5 | (0, ∞) |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |
| 4 | `theta_0` | θ₀: direction of the main deformation axis on the detector | deg | 0 | (-∞, ∞) |
| 5 | `psi` | ψ: direction of q on the detector (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_deformed_ring_polymer__bmb__map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_deformed_ring_polymer__bmb__cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-04, ψ = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_deformed_ring_polymer__bmb_")
p = f.defaults()[:6]  # [Rg_ll, Rg_perp, nu, I0, theta_0, psi] = [12, 8, 0.5, 1, 0, 0]
p[5] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Only ψ − θ₀ matters; θ₀ and ψ may have any value.
- With R_g,∥ = R_g,⊥ the function is the isotropic one for every ψ.
- No amplitude and no volume function (`_f`, `_v` return 0).
- Port notes: tanh-sinh quadrature (~230 nodes) instead of adaptive sasfit_integrate

## History

- 2026-11-17: the deformed rings checked ψ < 0 on the scratch value of the previous call and lost the errors of the ring function (uninitialised sub-parameters); the generalized Gaussian chain used the Guinier approximation for √β < 0.1 (error up to 4·10⁻⁶).
- 2026-12-18: ψ is a local variable (was stored in p[MAXPAR−1] of the caller's parameters).

## References

1. Bensafi, A., Maschke, U. & Benmouna, M. (2000). Cyclic polymers in good solvents. Polym. Int. 49, 175–183. [doi:10.1002/(SICI)1097-0126(200002)49:2<175::AID-PI323>3.0.CO;2-M](https://doi.org/10.1002/(SICI)1097-0126(200002)49:2<175::AID-PI323>3.0.CO;2-M)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ringpolymerBMB`, {ref}`ff_deformed_ring_polymer__bz_`, {ref}`ff_deformed_generalized_gaussian_chain`, {ref}`ff_we__deformed_ringpolym__netw_`
