```{raw} latex
\clearpage
```

(ff_polymer_under_shearflow)=
# Polymer under shear flow (Rouse, Weissenberg number)

`ff_polymer_under_shearflow` · form factor · plugin `shearflow`

| | |
|---|---|
| **Function** | `sasfit_ff_polymer_under_shearflow` |
| **Type** | form factor |
| **Plugin** | `shearflow` |
| **SASfit menu** | Polymer under ShearFlow (group `ff_devel`, header `sasfit_shearflow.h`) |
| **C source** | `src/plugins/shearflow/sasfit_ff_polymer_under_shearflow.c` |
| **Python port** | `pysasfit.studio.ports.shearflow` |
| **Orientation** | ψ-dependent (2D): ψ = p[5], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Form factor of a flexible chain in steady shear flow, as measured in the flow–vorticity plane (rheo-SANS, radial
geometry). The flow stretches the chain through its Rouse modes in proportion to the squared Weissenberg number; the
model of Korolkovas et al. (2019, eq. 27), extended to excluded volume with the generalized Gaussian coil. An average
over a sector of flow directions is built in.

## Sketch

:::{image} fig/ff_polymer_under_shearflow_sketch.svg
:alt: sketch of Polymer under shear flow (Rouse, Weissenberg number)
:width: 360px
:::

## Mathematics

**Geometry.** The rheo-SANS geometry of these functions is the flow–vorticity plane (the beam along the velocity
gradient, a Couette cell in the radial position): $\mathbf q = q(\cos\psi, \sin\psi)$ on the detector, the flow
direction at the angle $\theta_0$. $q_\parallel = q\cos(\psi-\theta_0)$ is the component along the flow,
$q_\perp = q\sin(\psi-\theta_0)$ the one along the vorticity axis. With $\Delta\theta_0 > 0$ the intensity is averaged
uniformly over flow directions $\theta_0 \pm \Delta\theta_0/2$ (a sector average, or a distribution of the local flow
direction).

**Form factor of a Gaussian chain** with $N$ segments, written with the mean-square distance of two segments
$n, m$ (Gaussian statistics, $\mu = |n-m|/N$):

$$
P(\mathbf q) = 2\int_0^1 (1-\mu)\,\exp\!\Big[-\tfrac12\big\langle(\mathbf q\cdot\mathbf r_{nm})^2\big\rangle\Big]\,
\mathrm d\mu,\qquad \tfrac12\big\langle(\mathbf q\cdot\mathbf r_{nm})^2\big\rangle = (qR_g)^2\,g(\mu,\psi).
$$

At rest $g = \mu$ and $P$ is the Debye function $D(x) = 2(e^{-x} - 1 + x)/x^2$, $x = (qR_g)^2$. The models below differ
in $g$.

**Rouse chain in steady shear** (Korolkovas et al. 2019, eq. 27). For a Rouse chain the shear rate $\dot\gamma$
stretches every mode $p$ along the flow in proportion to $(\dot\gamma\tau_p)^2$, $\tau_p = \tau_1/p^2$. Averaged over
the position of the pair along the chain, the flow component of the mean-square distance gets the additional term

$$
g(\mu,\psi) = \mu + \frac{\pi^4}{180}\big(\mathrm{Wi}\,\mu\cos(\psi-\theta_0)\big)^2
\big(1 + \mu - \tfrac{\mu^2}{4} - 2\mu^3 + \mu^4\big),\qquad \mathrm{Wi} = \dot\gamma\tau_1 ,
$$

which grows like $\mu^2$: the local structure (large $q$) is hardly deformed, the whole coil is stretched along the
flow. The vorticity direction is not affected. For a chain with excluded volume the function uses the generalized
Gaussian coil (Hammouda 1993): $\mu \to \mu^{2\nu}$ in both terms and $(qR_g)^2 \to (qR_g)^2(2\nu+1)(2\nu+2)/6$, so that
$\mathrm{Wi} = 0$ gives the generalized Gaussian coil (a model assumption for $\nu \ne 1/2$).

$$
\frac{I}{I_0} = \frac{1}{\Delta\theta_0}\int_{-\Delta\theta_0/2}^{\Delta\theta_0/2}
2\int_0^1 (1-x)\,e^{-A\,g(x,\psi-t)}\,\mathrm dx\,\mathrm dt,\qquad A = (qR_g)^2\frac{(2\nu+1)(2\nu+2)}{6}.
$$

**Limits.** $I(0) = I_0$; Guinier region $I \approx I_0\exp(-q^2R_{g,\rm eff}^2/3)$ with an effective $R_g$ that is
larger along the flow; along the vorticity ($\psi - \theta_0 = 90°$) the curve is the one at rest for every Wi; at
large $q$, $I \propto (qR_g)^{-1/\nu}$ in all directions.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g of the chain at rest | nm | 10 | [0, ∞) |
| 1 | `Wi` | Weissenberg number Wi = shear rate × longest Rouse time τ₁ | – | 1 | [0, ∞) |
| 2 | `nu` | Flory exponent ν (1/2 θ solvent, 0.588 good solvent) | – | 0.5 | (0, ∞) |
| 3 | `I0` | forward scattering I(0) | [I] | 1 | (-∞, ∞) |
| 4 | `theta_0` | θ₀: flow direction on the detector, from the horizontal | deg | 0 | (-∞, ∞) |
| 5 | `psi` | ψ: direction of q on the detector (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |
| 6 | `Delta_theta_0` | Δθ₀: full opening angle of the average over flow directions (0: none) | deg | 0 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_polymer_under_shearflow_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_polymer_under_shearflow_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_polymer_under_shearflow_kratky_wi.svg
:alt: Kratky plot along the flow (solid) and the vorticity (dashed) for several Weissenberg numbers (ν = 1/2)
:width: 560px

Kratky plot along the flow (solid) and the vorticity (dashed) for several Weissenberg numbers (ν = 1/2): the vorticity curves coincide with the one at rest.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.200e-04, ψ = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_polymer_under_shearflow")
p = f.defaults()[:7]  # [Rg, Wi, nu, I0, theta_0, psi, Delta_theta_0] = [10, 1, 0.5, 1, 0, 0, 0]
p[5] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.2, 200)
I = f.intensity(q, p)
```

## Notes

- The plugin belongs to the menu group *devel plugins*: the models are used for the evaluation of rheo-SANS data and may still change.
- The Rouse result is for dilute chains (no entanglements, no hydrodynamic interaction); it ignores the tilt of the coil towards the flow, which is not visible in the flow–vorticity plane.
- The integral along the chain is cut where the exponent exceeds 45 (end-point layer of width (qR_g)^(−1/ν)).
- No amplitude and no volume function (`_f`, `_v` return 0).
- Port notes: C: sector average halved, ±Δθ0/4, 1/0 for Δθ0=0 (c_compat)

## History

- 2026-11-17: the sector average was halved and taken over θ₀ ± Δθ₀/4 instead of ± Δθ₀/2, Δθ₀ = 0 divided by 0; the two-stage formula lost digits for small q (10⁻⁵ at qR_g = 0.005) and was 0/0 at q = 0 (closed form with E₁, E₂ now).
- 2026-12-19: the scratch values (q, ψ, ...) live in a local copy of the parameters (they were written into p[MAXPAR−k] of the caller: not reentrant); header documented. ν ≤ 0 is rejected (was not checked).

## References

1. Korolkovas, A., Prévost, S., Kawecki, M., Devishvili, A., Adlmann, F. A., Gutfreund, P. & Wolff, M. (2019). The viscoelastic signature underpinning polymer deformation under shear flow. Soft Matter 15, 371–380. [doi:10.1039/c8sm02255k](https://doi.org/10.1039/c8sm02255k)
2. Rouse, P. E. (1953). A theory of the linear viscoelastic properties of dilute solutions of coiling polymers. J. Chem. Phys. 21, 1272–1280. [doi:10.1063/1.1699180](https://doi.org/10.1063/1.1699180)
3. Doi, M. & Edwards, S. F. (1986). The Theory of Polymer Dynamics. Oxford: Clarendon Press.
4. Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. 106, 87–133. [doi:10.1007/BFb0025862](https://doi.org/10.1007/BFb0025862)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ring_under_shearflow`, {ref}`ff_polymer_under_shearflow1`, {ref}`ff_polymer_under_shearflow2`, {ref}`ff_shearflow_lin`, {ref}`ff_generalized_gaussian_coil`
