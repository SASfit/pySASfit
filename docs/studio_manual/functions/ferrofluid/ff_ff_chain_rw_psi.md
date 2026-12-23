```{raw} latex
\clearpage
```

(ff_ff_chain_rw_radial)=
(ff_ff_chain_rw_psi_pp)=
(ff_ff_chain_rw_psi_mm)=
(ff_ff_chain_rw_psi_pm)=
(ff_ff_chain_rw_psi_mp)=
(ff_ff_chain_rw_magnetic)=
(ff_ff_chain_rw_cross_term)=
(ff_ff_chain_rw_cross_term_radial)=
(ff_ff_chain_rw_psi_POLARIS)=
(ff_ff_chain_rw_psi)=
# Ferrofluid: magnetic core-shell particle with random-walk chains

`ff_ff_chain_rw_psi` · form factor · plugin `ferrofluid`

| | |
|---|---|
| **Function** | `sasfit_ff_ff_chain_rw_psi`, `sasfit_ff_ff_chain_rw_radial`, `sasfit_ff_ff_chain_rw_psi_pp`, `sasfit_ff_ff_chain_rw_psi_mm`, `sasfit_ff_ff_chain_rw_psi_pm`, `sasfit_ff_ff_chain_rw_psi_mp`, `sasfit_ff_ff_chain_rw_magnetic`, `sasfit_ff_ff_chain_rw_cross_term`, `sasfit_ff_ff_chain_rw_cross_term_radial`, `sasfit_ff_ff_chain_rw_psi_POLARIS`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `ferrofluid` |
| **SASfit menu** | FF+(Chain, RW) - psi (group `ff_plugins_ferrofluid`, header `sasfit_ferrofluid.h`) |
| **C source** | `src/plugins/ferrofluid/sasfit_ff_ff_chain_rw_psi.c` |
| **Python port** | `pysasfit.studio.ports.magnetic_b10` |
| **Orientation** | ψ-dependent (2D): ψ = p[13], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Sterically stabilised magnetic nanoparticle in a field: magnetic core, solid shell and a brush of grafted Gaussian chains, with the moments distributed by the Langevin statistics. Gives the polarised (SANSPOL), spin-resolved (POLARIS) and unpolarised cross sections as a function of the angle ψ between q and the field.

## Sketch

:::{figure} fig/sasfit_ferrofluid_ferrfluidparticle.png
:alt: Ferrofluid particle
:width: 320px

Ferrofluid particle: magnetic core (radius R_core) and shell (t_shell) with grafted chains; arrows: magnetic moments. (Figure from the SASfit manual.)
:::

## Mathematics

**Particle.** A magnetic core of radius $R_c$ is covered by a solid shell up to $R_s = R_c + t_{\rm shell}$, at which
$N_{\rm agg} = n_{\rm agg}\,4\pi R_s^2$ chains are grafted. The nuclear and magnetic amplitudes of the core-shell
particle are

$$
F_N(q) = (\eta_{\rm core}-\eta_{\rm sh})\,V(R_c)\,\Phi(qR_c) + (\eta_{\rm sh}-\eta_{\rm solv})\,V(R_s)\,\Phi(qR_s),
$$

$$
F_M(q) = (\eta_{\rm mag,core}-\eta_{\rm mag,shell})\,V(R_c)\,\Phi(qR_c) + \eta_{\rm mag,shell}\,V(R_s)\,\Phi(qR_s),
$$

with $\Phi(x) = 3(\sin x - x\cos x)/x^3$ and $V(R) = 4\pi R^3/3$. A chain contributes the excess scattering length
$\beta = (\eta_{\rm brush}-\eta_{\rm solv})\,V_{\rm brush}$. With the normalised amplitude $A(q)$ of the chain
density in the brush and the chain form factor $P_{\rm ch}(q)$, the nuclear intensity is (Pedersen & Gerstenberg)

$$
I_{NN} = F_N^2 + N_{\rm agg}(N_{\rm agg}-1)\,\beta^2A^2 + 2N_{\rm agg}\beta A F_N + N_{\rm agg}\beta^2P_{\rm ch}
$$

(the term $N_{\rm agg}(N_{\rm agg}-1)$ is dropped for $N_{\rm agg} < 1$), and the total nuclear amplitude is
$F = F_N + N_{\rm agg}\beta A$.

**Magnetic moments.** The moments $\mu \propto V(R_c)$ are distributed by the Langevin statistics in the field, with
$\xi = \alpha\,V(R_c)/V(R_{\rm av})$, $S_1 = L(\xi) = \coth\xi - 1/\xi$ and $S_2 = 1 - 3L(\xi)/\xi$. For the angle
$\psi$ between $\mathbf q$ and the field the basis terms are

$$
I_{NM} = F_MF\,S_1\sin^2\psi,\qquad I_{MH} = F_M^2\Big(S_2\sin^4\psi + \tfrac{1-S_2}{3}\sin^2\psi\Big),
$$

$$
I_{MSF} = F_M^2\Big(\tfrac23(1-S_2) - S_2\sin^4\psi + \tfrac{4S_2-1}{3}\sin^2\psi\Big),
$$

and the cross sections, labelled by the neutron moment as in SASfit, are

$$
I_{++} = I_{NN} - 2I_{NM} + I_{MH},\qquad I_{--} = I_{NN} + 2I_{NM} + I_{MH},\qquad I_{+-} = I_{-+} = I_{MSF}.
$$

**Versions** (the suffix of the function name):

| suffix | intensity |
|---|---|
| `_psi` | $\frac{1+{\rm pol}}{2}(I_{++}+I_{+-}) + \frac{1-{\rm pol}}{2}(I_{--}+I_{-+})$ at the angle ψ |
| `_radial` | the same with the azimuthal averages $\langle\sin^2\psi\rangle = 1/2$, $\langle\sin^4\psi\rangle = 3/8$ |
| `_psi_pp`, `_psi_mm`, `_psi_pm`, `_psi_mp` | one cross section $I_{++}$, $I_{--}$, $I_{+-}$, $I_{-+}$ (pol unused) |
| `_magnetic` | the magnetic part $I_{MH} + I_{MSF} - 2\,{\rm pol}\,I_{NM}$ |
| `_cross_term` | ${\rm pol}\,(I_{++} - I_{--}) = -4\,{\rm pol}\,I_{NM}$ |
| `_cross_term_radial` | the same, azimuthally averaged |
| `_psi_POLARIS` | with analyser transmissions $T_\pm$: $\frac{1+{\rm pol}}{2}(T_+I_{++} + T_-I_{+-}) + \frac{1-{\rm pol}}{2}(T_-I_{--} + T_+I_{-+})$ |

In the POLARIS version a negative ψ means that the abscissa is the detector angle ψ (deg) at the fixed $q = -\psi$.

**Labels in pySASstudio.** The `_psi` and `_radial` ports follow an active polarisation setting of pySASstudio
(Moon–Riste–Koehler labels, + = neutron spin parallel to the field, so SASfit's $I_{++}$ is $I^{--}$ there);
without one they use pol as above. The fixed-channel, magnetic, cross-term and POLARIS versions always compute the
C channel.

**Random-walk chains.** The chains are Gaussian coils whose centres sit at $R_s + R_g$; with $u = q^2R_g^2$

$$
A(q) = \frac{1-e^{-u}}{u}\;\frac{\sin q(R_s+R_g)}{q(R_s+R_g)},\qquad
P_{\rm ch}(q) = \frac{2\,(e^{-u} - 1 + u)}{u^2}.
$$

**POLARIS extras.** `_psi_POLARIS` of this model has five more parameters: pep (0 sphere, 1 cube of edge $2R$),
the yaw angle of the cubes (deg) and the width σ (deg) of its Gaussian distribution, and the analyser
transmissions $T_+$, $T_-$. For cubes, $\Phi$ is replaced by
$\mathrm{sinc}(qR\sin\delta)\,\mathrm{sinc}(qR\cos\delta)$ with δ the angle between q and a cube edge.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_core` | R_core: radius of the magnetic core (without the shell) | nm | 5 | [0, ∞) |
| 1 | `t_shell` | t_shell: thickness of the solid (e.g. oxide or surfactant) shell | nm | 0.5 | [0, ∞) |
| 2 | `nagg` | nagg: grafting density, chains per unit area of the grafting surface at R_core + t_shell | nm⁻² | 0.5 | [0, ∞) |
| 3 | `Vbrush` | Vbrush: volume of one chain | nm³ | 0.5 | (0, ∞) |
| 4 | `eta_core` | η_core: nuclear scattering length density of the core | nm⁻² | 7 | ℝ |
| 5 | `eta_sh` | η_sh: nuclear scattering length density of the shell | nm⁻² | 1 | ℝ |
| 6 | `eta_brush` | η_brush: scattering length density of the chain material | nm⁻² | 0.6 | ℝ |
| 7 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 6.3 | ℝ |
| 8 | `eta_mag_core` | η_mag,core: magnetic scattering length density of the core | nm⁻² | 1.5 | ℝ |
| 9 | `eta_mag_shell` | η_mag,shell: magnetic scattering length density of the shell | nm⁻² | 0 | ℝ |
| 10 | `R_av` | R_av: reference radius at which the Langevin parameter equals α | nm | 5 | (0, ∞) |
| 11 | `alpha` | α: Langevin parameter μB/k_BT of a particle with core radius R_av (0: no field) | – | 5 | ℝ |
| 12 | `Rg` | R_g: radius of gyration of one chain | nm | 1 | [0, ∞) |
| 13 | `psi` | ψ: angle between q and the field on the detector (unused in the radial versions) | deg | 90 | ℝ |
| 14 | `pol` | pol: polarisation of the incoming beam, +1 / −1 for the two flipper states, 0 unpolarised (unused in the fixed-channel versions) | – | 1 | [−1, 1] |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ff_chain_rw_psi_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_ff_chain_rw_psi_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_ff_chain_rw_psi_channels.svg
:alt: Cross sections at ψ = 90° and the azimuthal average.
:width: 560px

Cross sections at ψ = 90° and the azimuthal average.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.394e+06 | evaluated at q = 1.500e-04, ψ = 0 |
| V (volume function `_v`) | 2211 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ff_chain_rw_psi")
p = f.defaults()[:15]  # [R_core, t_shell, nagg, Vbrush, eta_core, eta_sh, eta_brush, eta_solv, eta_mag_core, eta_mag_shell, R_av, alpha, Rg, psi, pol] = [5, 0.5, 0.5, 0.5, 7, 1, 0.6, 6.3, 1.5, 0, 5, 5, 1, 90, 1]
p[13] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.5, 200)
I = f.intensity(q, p)
```

## Notes

- The volume function `_v` returns V(R_core + t_shell + 2√(5/3) R_g) (sphere including the brush); the self-avoiding versions use the core-shell volume plus the volume of the Gaussian brush layer.
- nagg is a grafting density, not an aggregation number: N_agg = nagg · 4π(R_core + t_shell)².
- The Langevin parameter scales with the core volume: particles larger than R_av are aligned more strongly, which matters when R_core is distributed.
- Port notes: random walk chains

## History

- 2026-11-28: FFphi uses a series below |x| = 0.01 (cancellation); the cube version of POLARIS uses the right radius for every shell.
- 2026-12-10: R_core is the core radius without the shell (the C code had taken it as R_core + t_shell); random-walk chains start at the grafting surface R_core + t_shell.

## References

1. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
2. Wiedenmann, A. (2000). Small-angle neutron scattering investigations of magnetic nanostructures using polarized neutrons. J. Appl. Cryst. 33, 428–432.
3. Moon, R. M., Riste, T. & Koehler, W. C. (1969). Polarization analysis of thermal-neutron scattering. Phys. Rev. 181, 920–931. [doi:10.1103/PhysRev.181.920](https://doi.org/10.1103/PhysRev.181.920)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ff_chain_saw_psi`, {ref}`ff_ff_chain_parabolic_psi`, {ref}`ff_langevin`, {ref}`ff_superparamagnetic_ff_psi`
