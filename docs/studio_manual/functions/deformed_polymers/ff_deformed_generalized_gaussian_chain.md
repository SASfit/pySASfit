```{raw} latex
\clearpage
```

(ff_deformed_generalized_gaussian_chain)=
# Affinely deformed generalized Gaussian chain

`ff_deformed_generalized_gaussian_chain` · form factor · plugin `deformed_polymers`

| | |
|---|---|
| **Function** | `sasfit_ff_deformed_generalized_gaussian_chain` |
| **Type** | form factor |
| **Plugin** | `deformed_polymers` |
| **SASfit menu** | deformed generalized Gaussian chain (group `ff_plugins_deformed_textured`, header `sasfit_deformed_polymers.h`) |
| **C source** | `src/plugins/deformed_polymers/sasfit_ff_deformed_generalized_gaussian_chain.c` |
| **Python port** | `pysasfit.studio.ports.deformed_polymers` |
| **Orientation** | ψ-dependent (2D): ψ = p[5], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-05. |

## Description

Form factor of a flexible chain (Flory exponent $\nu$) that is deformed affinely: different radii of gyration along
and perpendicular to the main axis of the deformation, which lies at the angle $\theta_0$ on the detector. For
$\nu = 1/2$ this is the exact form factor of an affinely stretched Gaussian chain (rubber in the affine limit, chains
in an elongational flow before relaxation).

## Sketch

:::{image} fig/ff_deformed_generalized_gaussian_chain_sketch.svg
:alt: sketch of Affinely deformed generalized Gaussian chain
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

**Isotropic form factor** (generalized Gaussian coil, Hammouda 1993), with $u = (2\nu+1)(2\nu+2)\beta/6$:

$$
\frac{I}{I_0} = \frac{1}{\nu}\left[u^{-\frac{1}{2\nu}}\gamma\Big(\frac{1}{2\nu}, u\Big)
- u^{-\frac{1}{\nu}}\gamma\Big(\frac{1}{\nu}, u\Big)\right],
$$

$\gamma$ the lower incomplete gamma function; $\nu = 1/2$ gives the Debye function $D(\beta)$. For $u < 1$ the
convergent series $\frac1\nu\sum_k\frac{(-u)^k}{k!}\big[\frac{1}{1/2\nu+k} - \frac{1}{1/\nu+k}\big]$ is used.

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

:::{image} fig/ff_deformed_generalized_gaussian_chain_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_deformed_generalized_gaussian_chain_cuts.svg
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

f = ports.get("ff_deformed_generalized_gaussian_chain")
p = f.defaults()[:6]  # [Rg_ll, Rg_perp, nu, I0, theta_0, psi] = [12, 8, 0.5, 1, 0, 0]
p[5] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Only ψ − θ₀ matters; θ₀ and ψ may have any value.
- With R_g,∥ = R_g,⊥ the function is the isotropic one for every ψ.
- No amplitude and no volume function (`_f`, `_v` return 0).
- Port notes: exact; SASfit builds before 2026-11-17 use Guinier for sqrt(β)<0.1 (up to ~4e-6)

## History

- 2026-11-17: the deformed rings checked ψ < 0 on the scratch value of the previous call and lost the errors of the ring function (uninitialised sub-parameters); the generalized Gaussian chain used the Guinier approximation for √β < 0.1 (error up to 4·10⁻⁶).
- 2026-12-18: ψ is a local variable (was stored in p[MAXPAR−1] of the caller's parameters).

## References

1. Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. 106, 87–133. [doi:10.1007/BFb0025862](https://doi.org/10.1007/BFb0025862)
2. Boué, F., Nierlich, M., Jannink, G. & Ball, R. (1982). Polymer coil relaxation in uniaxially strained polystyrene observed by small angle neutron scattering. J. Physique 43, 137–148.
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_generalized_gaussian_coil`, {ref}`ff_deformed_ring_polymer__bmb_`, {ref}`ff_deformed_ring_polymer__bz_`, {ref}`ff_we__deformed_polym__netw_`, {ref}`ff_reptating_chain`
