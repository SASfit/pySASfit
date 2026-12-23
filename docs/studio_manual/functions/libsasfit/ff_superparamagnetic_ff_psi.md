```{raw} latex
\clearpage
```

(ff_superparamagnetic_ff_psi)=
# Superparamagnetic core-shell sphere

`ff_superparamagnetic_ff_psi` · form factor · plugin `libsasfit`

| | |
|---|---|
| **Function** | `sasfit_ff_superparamagnetic_ff_psi`, `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `libsasfit` |
| **SASfit menu** | Superparamagnetic core-shell sphere (Langevin) (group `magnetic`) |
| **C source** | `src/sasfit_ff/superparamagnetic_ff_psi/sasfit_ff_superparamagnetic_ff_psi.c` |
| **Python port** | `pysasfit.studio.ports.magnetic` |
| **Orientation** | ψ-dependent (2D): ψ = p[8], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Polarised SANS of a core-shell sphere with a magnetic core whose moment follows the Langevin statistics in the field (superparamagnetic particles).

## Sketch

:::{image} fig/ff_superparamagnetic_ff_psi_sketch.svg
:alt: sketch of Superparamagnetic core-shell sphere
:width: 360px
:::

## Mathematics

With the core-shell amplitudes $K_N$ (nuclear) and $K_M$ (magnetic),
$K = (\eta_{\rm core}-\eta_{\rm shell})V(R)\Phi(qR) + (\eta_{\rm shell}-\eta_{\rm matrix})V(R+\Delta R)\Phi(q(R+\Delta R))$,
the basis terms of the polarised cross sections are

$$
I_{NN} = K_N^2,\quad I_{NM} = K_NK_MS_1\sin^2\psi,\quad I_{MH} = K_M^2\big(S_2\sin^4\psi + \tfrac{1-S_2}{3}\sin^2\psi\big),
$$

$I_{MSF} = K_M^2\big(\tfrac23(1-S_2) - S_2\sin^4\psi + \tfrac{4S_2-1}{3}\sin^2\psi\big)$, combined as
$\frac{1+{\rm pol}}{2}(I_{++}+I_{+-}) + \frac{1-{\rm pol}}{2}(I_{--}+I_{-+})$ with
$I_{\pm\pm} = I_{NN} \mp 2I_{NM} + I_{MH}$, $I_{+-} = I_{MSF}$ (SASfit moment labels; in pySASstudio an active
polarisation setting takes over, see {ref}`ff_ff_chain_rw_psi`).

Only the core is magnetic ($K_M$ with $\eta_{\rm mag,core}$); the Langevin parameter scales with the core volume,
$\xi = (\mu B/kT)(R/R_{\rm av})^3$, $S_1 = L(\xi)$, $S_2 = 1 - 3L(\xi)/\xi$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R: core radius | nm | 5 | [0, ∞) |
| 1 | `dR` | ΔR: shell thickness | nm | 1 | [0, ∞) |
| 2 | `eta_nuc_core` | η_nuc,core | nm⁻² | 6.9 | ℝ |
| 3 | `eta_nuc_shell` | η_nuc,shell | nm⁻² | 0.5 | ℝ |
| 4 | `eta_nuc_matrix` | η_nuc,matrix | nm⁻² | 6 | ℝ |
| 5 | `eta_mag_core` | η_mag,core | nm⁻² | 1.5 | ℝ |
| 6 | `R_av` | R_av: reference radius at which the Langevin parameter is μ/kT | nm | 5 | (0, ∞) |
| 7 | `mu_kT` | μB/kT: Langevin parameter of a particle with radius R_av | – | 5 | ℝ |
| 8 | `psi` | ψ: angle between q and the field | deg | 90 | ℝ |
| 9 | `pol` | pol: polarisation (+1 / −1 flipper states, 0 unpolarised) | – | 0 | [−1, 1] |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_superparamagnetic_ff_psi_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_superparamagnetic_ff_psi_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 2.839e+06 | evaluated at q = 1.500e-04, ψ = 0 |
| V (volume function `_v`) | 904.8 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_superparamagnetic_ff_psi")
p = f.defaults()[:10]  # [R, dR, eta_nuc_core, eta_nuc_shell, eta_nuc_matrix, eta_mag_core, R_av, mu_kT, psi, pol] = [5, 1, 6.9, 0.5, 6, 1.5, 5, 5, 90, 0]
p[8] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.5, 200)
I = f.intensity(q, p)
```

## Notes

- Port notes: magnetic core, Langevin statistics with ξ = mu_kT (R/R_av)³

## References

1. Wiedenmann, A. (2000). Small-angle neutron scattering investigations of magnetic nanostructures using polarized neutrons. J. Appl. Cryst. 33, 428–432.
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_magnetic_shell_psi`, {ref}`ff_ff_chain_rw_psi`
