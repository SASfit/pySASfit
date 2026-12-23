```{raw} latex
\clearpage
```

(ff_langevin_static)=
(ff_langevin_tau)=
(ff_langevin_up)=
(ff_langevin_static_up)=
(ff_langevin_down)=
(ff_langevin_static_down)=
(ff_langevin_up_up)=
(ff_langevin_static_up_up)=
(ff_langevin_up_down)=
(ff_langevin_static_up_down)=
(ff_langevin_down_up)=
(ff_langevin_static_down_up)=
(ff_langevin_down_down)=
(ff_langevin_static_down_down)=
(ff_langevin)=
# Stroboscopic SANSPOL of a ferrofluid in an oscillating field

`ff_langevin` · form factor · plugin `langevin_polaris`

| | |
|---|---|
| **Function** | `sasfit_ff_langevin`, `sasfit_ff_langevin_static`, `sasfit_ff_langevin_tau`, `sasfit_ff_langevin_up`, `sasfit_ff_langevin_static_up`, `sasfit_ff_langevin_down`, `sasfit_ff_langevin_static_down`, `sasfit_ff_langevin_up_up`, `sasfit_ff_langevin_static_up_up`, `sasfit_ff_langevin_up_down`, `sasfit_ff_langevin_static_up_down`, `sasfit_ff_langevin_down_up`, `sasfit_ff_langevin_static_down_up`, `sasfit_ff_langevin_down_down`, `sasfit_ff_langevin_static_down_down` |
| **Type** | form factor |
| **Plugin** | `langevin_polaris` |
| **SASfit menu** | Langevin (group `ff_plugins_stroboscopic_superparamagnet`, header `sasfit_langevin_polaris.h`) |
| **C source** | `src/plugins/langevin_polaris/sasfit_ff_langevin.c` |
| **Python port** | `pysasfit.studio.ports.magnetic_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 0.0005 (the C code integrates numerically with SASfit's precision setting). |

## Description

Time-resolved polarised SANS of superparamagnetic particles in an oscillating magnetic field: the intensity at time t within the field period, from the Langevin statistics of the moments, a field-induced structure factor, the time of flight to the detector, the wavelength spread and the polarisation analysis.

## Sketch

:::{figure} fig/sasfit_ferrofluid_ferrfluidparticle.png
:alt: Ferrofluid particle
:width: 320px

Ferrofluid particle: magnetic core (radius R_core) and shell (t_shell) with grafted chains; arrows: magnetic moments. (Figure from the SASfit manual.)
:::

## Mathematics

**Field and magnetisation.** The detector records the intensity at time $t$ within the period of an oscillating
field. A neutron of wavelength λ (Å) needs $SD\,\lambda/3956.03$ s (SD in m) from the sample to the detector, so it
saw the field at the phase

$$
\phi(t,\lambda) = 2\pi\nu\Big(t - \frac{SD\,\lambda}{3956.03}\Big) + \rho_0,\qquad B = B_1 - B_0\cos\phi .
$$

The Langevin parameter follows the field with the phase lag $\varphi_\alpha$ (and the damping $d$),
$\alpha = \mu/k_BT\,\big(B_1 - d\,B_0\cos(\phi - \varphi_\alpha)\big)$. In the `_tau` versions the lag and damping come
from a Debye relaxation time τ: $\tan\varphi_\alpha = 2\pi\nu\tau$, $d = 1/\sqrt{1 + (2\pi\nu\tau)^2}$. The `_static`
versions use the constant $\alpha = \mu/k_BT\,B_{\rm static}$.

**Cross sections.** With $S_1 = L(|\alpha|)$, $S_2 = 1 - 3L(|\alpha|)/|\alpha|$, $F_N = 1$, $F_M = 1/(F_{\rm nuc}/F_{\rm mag})$
and $s = \sin\psi$, $c = \cos\psi$:

$$
f_{\pm\pm} = F_N \mp F_MS_1s^2,\quad f_{+-} = F_MS_1cs,
$$

$$
\langle f^2_{\pm\pm}\rangle = F_N^2 + F_M^2\big(S_2s^4 + \tfrac{1-S_2}{3}s^2\big) \mp 2F_NF_MS_1s^2,\quad
\langle f^2_{+-}\rangle = F_M^2\big(\tfrac23(1-S_2) - S_2s^4 + \tfrac{4S_2-1}{3}s^2\big),
$$

and $I_{xy} = \langle f^2_{xy}\rangle + f_{xy}^2\,(S-1)$ with the field-induced structure factor

$$
S = (S_A - 1)\big[(1-S_S)\,L(\alpha_S)^2 + S_S\big] + 1
$$

($\alpha_S$: Langevin parameter at the phase SQ_PHASE). When $B\,\alpha < 0$ (field reversed while the neutron spin
follows it adiabatically) $I_{++}$ and $I_{--}$ swap.

**Polarisation analysis.** With the populations $n_+ = \varepsilon\frac{1-P}{2} + (1-\varepsilon)\frac{1+P}{2}$,
$n_- = \varepsilon\frac{1+P}{2} + (1-\varepsilon)\frac{1-P}{2}$ and the analyser transmissions $T_\pm$

$$
I(t,\lambda) = n_+\big(I_{++}T_+ + I_{+-}T_-\big) + n_-\big(I_{-+}T_+ + I_{--}T_-\big),
$$

which is averaged over a triangular wavelength distribution of centre $\lambda_c$ and half width
$\lambda_c\,\Delta\lambda/\lambda$ (Δλ/λ = 0: monochromatic).

**Preset channels.** `ff_langevin_<s>` and `ff_langevin_static_<s>` with $s$ = up, down, up_up, up_down, down_up,
down_down have 15 parameters; P is replaced by $-|P|$ and (ε, T₊, T₋) are set to (1, 1, 1), (0, 1, 1), (1, 1, 0),
(1, 0, 1), (0, 1, 0), (0, 0, 1).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `B0` | B₀: amplitude of the oscillating field | mT | 1 | ℝ |
| 1 | `B1` | B₁: static offset field | mT | 0 | ℝ |
| 2 | `NU` | ν: frequency of the field | Hz | 500 | (0, ∞) |
| 3 | `RHO_0` | ρ₀: phase of the field at t = 0 | rad | 0 | ℝ |
| 4 | `PHI_ALPHA` | φ_α: phase lag of the magnetisation behind the field (τ in the _tau versions: relaxation time, s) | rad | 0 | ℝ |
| 5 | `PSI_DEG` | ψ: angle between q and the field | deg | 90 | ℝ |
| 6 | `SQ_AMPL` | SQ_AMPL: amplitude of the field-induced structure factor S | – | 1 | [0, ∞) |
| 7 | `SQ_PHASE` | SQ_PHASE: phase lag of the structure factor | rad | 0 | ℝ |
| 8 | `SQ_STATIC` | SQ_STATIC: field-independent part of the structure factor term | – | 0 | [0, 1] |
| 9 | `FNUC_FMAG` | F_nuc/F_mag: ratio of the nuclear to the magnetic amplitude | – | 1 | (0, ∞) |
| 10 | `MU_KT` | μ/k_BT: moment over thermal energy, per unit field | 1/mT | 2 | ℝ |
| 11 | `LAM_CENTER` | λ_c: centre of the triangular wavelength distribution (TISANE: bottom width of the time window, s) | Å | 6 | (0, ∞) |
| 12 | `D_LAM_LAM` | Δλ/λ: half width of the wavelength distribution (TISANE: top width of the time window, s) | – | 0.1 | [0, ∞) |
| 13 | `SD` | SD: sample-detector distance (TISANE: unused) | m | 10 | [0, ∞) |
| 14 | `P_POL` | P: polarisation of the beam | – | 0.95 | [−1, 1] |
| 15 | `Epsilon` | ε: flipper efficiency | – | 0 | [0, 1] |
| 16 | `T_up` | T₊: analyser transmission of the + state | – | 1 | [0, 1] |
| 17 | `T_down` | T₋: analyser transmission of the − state | – | 1 | [0, 1] |

The plots and numbers below use the defaults with `NU` = 100, `D_LAM_LAM` = 0.02.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_langevin_plot.svg
:alt: plot of ff_langevin
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `MU_KT`.

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_langevin")
p = f.defaults()[:18]  # [B0, B1, NU, RHO_0, PHI_ALPHA, PSI_DEG, SQ_AMPL, SQ_PHASE, SQ_STATIC, FNUC_FMAG, MU_KT, LAM_CENTER, D_LAM_LAM, SD, P_POL, Epsilon, T_up, T_down] = [1, 0, 500, 0, 0, 90, 1, 0, 0, 1, 2, 6, 0.1, 10, 0.95, 0, 1, 1]
p[2] = 100  # NU, as in the plots
p[12] = 0.02  # D_LAM_LAM, as in the plots
x = np.linspace(0, 0.01, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The abscissa is the time t (s) within the field period, not q: the function describes the intensity in one detector region as a function of time.
- The port integrates between the jumps of the adiabatic sign; the C code uses QAGS over them (agreement ≈ 1e-4).
- Port notes: x = time t (s); stroboscopic SANSPOL of a ferrofluid in an oscillating field; the port integrates between the jumps of the adiabatic sign (C: QAGS over them, ~1e-4)

## History

- 2026-11-28: the polarised variants set the phase lag (it was left over from the last call), the caller's parameters are no longer overwritten, Δλ/λ = 0 means monochromatic, and a TISANE window of zero width no longer returns inf.

## References

1. Wiedenmann, A., Keiderling, U., Habicht, K., Russina, M. & Gähler, R. (2006). Dynamics of field-induced ordering in magnetic colloids studied by new time-resolved small-angle neutron-scattering techniques. Phys. Rev. Lett. 97, 057202. [doi:10.1103/PhysRevLett.97.057202](https://doi.org/10.1103/PhysRevLett.97.057202)
2. Wiedenmann, A. (2000). Small-angle neutron scattering investigations of magnetic nanostructures using polarized neutrons. J. Appl. Cryst. 33, 428–432.
3. Moon, R. M., Riste, T. & Koehler, W. C. (1969). Polarization analysis of thermal-neutron scattering. Phys. Rev. 181, 920–931. [doi:10.1103/PhysRev.181.920](https://doi.org/10.1103/PhysRev.181.920)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_tisane`, {ref}`ff_ff_chain_rw_psi`
