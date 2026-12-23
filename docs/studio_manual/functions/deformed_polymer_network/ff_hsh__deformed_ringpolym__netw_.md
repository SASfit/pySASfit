```{raw} latex
\clearpage
```

(ff_hsh__deformed_ringpolym__netw_)=
# Labelled ring in a stretched network (Heinrich–Straube–Helmis tube model)

`ff_hsh__deformed_ringpolym__netw_` · form factor · plugin `deformed_polymer_network`

| | |
|---|---|
| **Function** | `sasfit_ff_hsh__deformed_ringpolym__netw_` |
| **Type** | form factor |
| **Plugin** | `deformed_polymer_network` |
| **SASfit menu** | HSH: deformed ring polym. netw. (group `ff_plugins_deformed_textured`, header `sasfit_deformed_polymer_network.h`) |
| **C source** | `src/plugins/deformed_polymer_network/sasfit_ff_hsh__deformed_ringpolym__netw_.c` |
| **Python port** | `pysasfit.studio.ports.networks` |
| **Orientation** | ψ-dependent (2D): ψ = p[6], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Form factor of a labelled ring in a uniaxially stretched polymer network, in the tube model of Heinrich, Straube & Helmis (one tube diameter for the direction of q), with an additional retraction coefficient γ of the chain inside the deformed tube. The 2D pattern is elongated perpendicular to the stretching direction.

## Sketch

:::{image} fig/ff_hsh__deformed_ringpolym__netw__sketch.svg
:alt: sketch of Labelled ring in a stretched network (Heinrich–Straube–Helmis tube model)
:width: 360px
:::

## Mathematics

**Tube model.** A labelled chain of radius of gyration $R_g$ (of the free chain) is cross-linked into a network that
is stretched uniaxially by $\lambda$ along the direction $\delta$ in the detector plane, at constant volume:
$\lambda_\parallel = \lambda$, $\lambda_\perp = \lambda^{-1/2}$. The chain is confined to a tube (harmonic potential)
whose mean path deforms affinely, while the fluctuations inside the tube relax. Following Warner & Edwards (1978) in
the form of Straube et al. (1994, eq. 11), with the reduced components $Q_\parallel = qR_g\cos(\psi-\delta)$,
$Q_\perp = qR_g\sin(\psi-\delta)$:

$$
\frac{I}{I_0} = 2\int_0^1 (1-x)\,K(x)\,\mathrm dx ,\qquad
\ln K(x) = \sum_{\mu=\parallel,\perp}\Big[-Q_\mu^2\lambda_\mu^2\,x - Q_\mu^2(1-\lambda_\mu^2)\,\xi_\mu
\big(1 - e^{-x/\xi_\mu}\big)\Big] ,
$$

$x$ being the contour distance of two segments in units of the chain length. $\xi_\mu = d_\mu^2/(2\sqrt6\,R_g^2)$ is
the tube diameter in units of $R_g$; the tube itself deforms as $d_\mu = d_0\lambda_\mu^{\nu}$ (Heinrich & Straube
1987: $\nu = 1/2$ for networks; $\nu = 1$ affine tube, $\nu = 0$ undeformed tube). For segments close on the
chain ($x \ll \xi$) $\ln K \to -Q^2x$: the local structure is that of the undeformed coil; for $x \gg \xi$ the chain
follows the affinely deformed tube, $\ln K \to -\sum_\mu Q_\mu^2\lambda_\mu^2 x$. Limits: $d_0 \to 0$ is the affine
(phantom-free) deformation, $I/I_0 = D\big(q^2R_g^2[\lambda^2\cos^2(\psi-\delta) + \lambda^{-1}\sin^2(\psi-\delta)]\big)$
with the Debye function $D$; $d_0 \to \infty$ or $\lambda = 1$ the isotropic Debye function $D(q^2R_g^2)$.

**HSH variant.** Heinrich, Straube & Helmis use one tube diameter for the direction of $\mathbf q$,
$d_\psi = d_0\big[\lambda_\parallel^2\cos^2(\psi-\delta) + \lambda_\perp^2\sin^2(\psi-\delta)\big]^{\nu}$,
$\xi_\psi = d_\psi^2/(2\sqrt6 R_g^2)$, and SASfit adds a retraction coefficient $\gamma \ge 1$ of the chain inside the
deformed tube (Blanchard 2004):

$$
\ln K(x) = \sum_{\mu}\Big[-Q_\mu^2\lambda_\mu^2\Big(\frac{x}{\gamma} - \xi_\psi\big(1 - e^{-x/(\gamma\xi_\psi)}\big)\Big)
 - Q_\mu^2\,\xi_\psi\big(1 - e^{-x/\xi_\psi}\big)\Big] .
$$

A chain section $x$ retracted by $\gamma$ occupies the tube length $x/\gamma$, so the large-scale distances are
$\lambda_\mu^2x/\gamma$; locally ($x \ll \xi_\psi$) $\ln K \to -Q^2x$ as in the WE model. $\gamma = 1$ is the WE
expression with $\xi_\psi$ instead of $\xi_\mu$. (The formula in the SASfit manual puts $\gamma$ into the other
exponential; that form does not reduce to the undeformed coil at small $x$ for $\gamma \ne 1$. The code, documented
here, does.)

**Rings.** For a ring the contour distance $x$ is replaced by $x(1-x)$ (Gaussian loop) and

$$
\frac{I}{I_0} = 2\int_0^1 (1-x)\,K\big(x(1-x)\big)\,\mathrm dx = 2\int_0^{1/2} K\big(x(1-x)\big)\,\mathrm dx .
$$

$R_g$ is the radius of gyration of the **linear** chain of the same length; the ring has $R_{g,\rm ring}^2 = R_g^2/2$
(the undeformed limit is the Casassa ring with that radius, checked to 10⁻¹⁵).

**Numerics.** $\ln K$ is evaluated without the cancellation of $-ax + a\xi(1 - e^{-x/\xi})$ (as
$-a\xi(u - 1 + e^{-u})$, $u = x/\xi$, with `expm1`; port, and C since 2026-12-23). The integrand is concentrated at small $x$ for large $qR_g$: the
port splits the integral where $\ln K < -45$ and integrates both parts with tanh–sinh quadrature; C uses
`sasfit_integrate`.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |
| 1 | `Rg` | radius of gyration R_g of the undeformed (linear) chain | nm | 10 | [0, ∞) |
| 2 | `d0` | tube diameter d₀ of the undeformed network | nm | 5 | [0, ∞) |
| 3 | `nu` | exponent ν of the tube deformation (1/2 networks, 1 affine) | – | 0.5 | [0, ∞) |
| 4 | `lambda` | uniaxial stretch ratio λ along δ (λ_⊥ = λ^{−1/2}) | – | 1.5 | [0, ∞) |
| 5 | `gamma` | retraction coefficient γ of the chain inside the tube (1: no retraction) | – | 1.5 | [1, ∞) |
| 6 | `psi` | ψ: direction of q on the detector (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |
| 7 | `delta` | δ: stretching direction on the detector | deg | 0 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_hsh__deformed_ringpolym__netw__map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_hsh__deformed_ringpolym__netw__cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_hsh__deformed_ringpolym__netw__kratky.svg
:alt: Kratky plot (qR_g)²I/I₀ parallel (ψ = δ) and perpendicular to the stretching direction for λ = 2, ν = 1/2 and several tube diameters
:width: 560px

Kratky plot (qR_g)²I/I₀ parallel (ψ = δ) and perpendicular to the stretching direction for λ = 2, ν = 1/2 and several tube diameters: the tube interpolates between the affine deformation (d₀ = 0) and the undeformed coil (d₀ → ∞). Compare Straube et al. (1994), Fig. 1.
:::

:::{figure} fig/ff_hsh__deformed_ringpolym__netw__gamma.svg
:alt: Kratky plot for γ = 1, 1.5 and 3 (λ = 2, d₀ = 5 nm, R_g = 10 nm)
:width: 560px

Kratky plot for γ = 1, 1.5 and 3 (λ = 2, d₀ = 5 nm, R_g = 10 nm): the retraction reduces the anisotropy at large scales.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.500e-04, ψ = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_hsh__deformed_ringpolym__netw_")
p = f.defaults()[:8]  # [I0, Rg, d0, nu, lambda, gamma, psi, delta] = [1, 10, 5, 0.5, 1.5, 1.5, 0, 0]
p[6] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.5, 200)
I = f.intensity(q, p)
```

## Notes

- Heinrich & Straube (1987) allow −1 ≤ ν ≤ 1 (ν < 0 for trapped entanglements); the code rejects ν ≤ 0 (WE) and ν < 0 (HSH).
- Only ψ − δ matters. The function is the form factor of one labelled chain (I₀ = contrast² × volume fraction × chain volume for a dilute label in an unlabelled network); interchain terms are not included.
- No amplitude and no volume function.
- Port notes: tanh-sinh, split at the end-point layer

## History

- 2026-11-17: the WE functions checked ψ < 0 on the scratch value of the previous call.
- 2026-12-18: q and ψ are kept in a local copy of the parameters (were written into p[MAXPAR−2..−1] of the caller); integration errors are passed on.
- 2026-12-23: ln K without cancellation (expm1) also in C; C and port agree to 10⁻¹⁵.

## References

1. Warner, M. & Edwards, S. F. (1978). Neutron scattering from strained polymer networks. J. Phys. A: Math. Gen. 11, 1649–1655. [doi:10.1088/0305-4470/11/8/024](https://doi.org/10.1088/0305-4470/11/8/024)
2. Heinrich, G. & Straube, E. (1987). Theoretical investigation of SANS from elastomeric networks with topological constraints. Polym. Bull. 17, 255–261. [doi:10.1007/BF00285358](https://doi.org/10.1007/BF00285358)
3. Heinrich, G., Straube, E. & Helmis, G. (1988). Rubber elasticity of polymer networks: theories. Adv. Polym. Sci. 85, 33–87. [doi:10.1007/BFb0024050](https://doi.org/10.1007/BFb0024050)
4. Straube, E., Urban, V., Pyckhout-Hintzen, W. & Richter, D. (1994). SANS investigations of topological constraints and microscopic deformations in rubberelastic networks. Macromolecules 27, 7681–7688. [doi:10.1021/ma00104a025](https://doi.org/10.1021/ma00104a025)
5. Straube, E., Urban, V., Pyckhout-Hintzen, W., Richter, D. & Glinka, C. J. (1995). Small-angle neutron scattering investigation of topological constraints and tube deformation in networks. Phys. Rev. Lett. 74, 4464–4467. [doi:10.1103/PhysRevLett.74.4464](https://doi.org/10.1103/PhysRevLett.74.4464)
6. Blanchard, A. (2004). SANS study of the non-linear relaxation mechanisms in a step-strain elongated linear polymer melt. PhD thesis, Universität Münster.
7. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_we__deformed_polym__netw_`, {ref}`ff_hsh__deformed_polym__netw_`, {ref}`ff_we__deformed_ringpolym__netw_`, {ref}`ff_deformed_generalized_gaussian_chain`, {ref}`ff_reptating_chain`
