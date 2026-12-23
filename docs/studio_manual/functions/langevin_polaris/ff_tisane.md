```{raw} latex
\clearpage
```

(ff_tisane_static)=
(ff_tisane_tau)=
(ff_tisane)=
# TISANE: time-resolved SANSPOL with a chopped beam

`ff_tisane` · form factor · plugin `langevin_polaris`

| | |
|---|---|
| **Function** | `sasfit_ff_tisane`, `sasfit_ff_tisane_static`, `sasfit_ff_tisane_tau` |
| **Type** | form factor |
| **Plugin** | `langevin_polaris` |
| **SASfit menu** | TISANE (group `ff_plugins_stroboscopic_superparamagnet`, header `sasfit_langevin_polaris.h`) |
| **C source** | `src/plugins/langevin_polaris/sasfit_ff_tisane.c` |
| **Python port** | `pysasfit.studio.ports.magnetic_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 0.0005 (the C code integrates numerically with SASfit's precision setting). |

## Description

TISANE (time-involved small-angle neutron experiment) version of ff_langevin: the time-of-flight term is absent (the chopper-detector timing compensates it) and the intensity is averaged over a trapezoidal time window instead of a wavelength distribution.

## Sketch

:::{figure} fig/sasfit_ferrofluid_ferrfluidparticle.png
:alt: Ferrofluid particle
:width: 320px

Ferrofluid particle: magnetic core (radius R_core) and shell (t_shell) with grafted chains; arrows: magnetic moments. (Figure from the SASfit manual.)
:::

## Mathematics

The cross sections are those of {ref}`ff_langevin` with $\lambda = 0$ in the field phase,
$\phi = 2\pi\nu t + \rho_0$. Instead of the wavelength average, $I(t)$ is averaged over a trapezoid of bottom width
$\Delta T_b$ and top width $\Delta T_t$ centred at t (normalised to unit area; both widths zero: no averaging).
`ff_tisane_static` and `ff_tisane_tau` are the static-field and Debye-relaxation versions.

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
| 11 | `DELTA_T_(bottom)` | ΔT_bottom: bottom width of the trapezoidal time window | s | 1.000e-04 | [0, ∞) |
| 12 | `DELTA_T_(top)` | ΔT_top: top width of the trapezoidal time window | s | 0 | [0, ∞) |
| 13 | `dummy` | unused | – |  | unused |
| 14 | `P_POL` | P: polarisation of the beam | – | 0.95 | [−1, 1] |
| 15 | `Epsilon` | ε: flipper efficiency | – | 0 | [0, 1] |
| 16 | `T_up` | T₊: analyser transmission of the + state | – | 1 | [0, 1] |
| 17 | `T_down` | T₋: analyser transmission of the − state | – | 1 | [0, 1] |

The plots and numbers below use the defaults with `NU` = 100.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_tisane_plot.svg
:alt: plot of ff_tisane
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `DELTA_T_(bottom)`.

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_tisane")
p = f.defaults()[:18]  # [B0, B1, NU, RHO_0, PHI_ALPHA, PSI_DEG, SQ_AMPL, SQ_PHASE, SQ_STATIC, FNUC_FMAG, MU_KT, DELTA_T_(bottom), DELTA_T_(top), dummy, P_POL, Epsilon, T_up, T_down] = [1, 0, 500, 0, 0, 90, 1, 0, 0, 1, 2, 1.000e-04, 0, 0, 0.95, 0, 1, 1]
p[2] = 100  # NU, as in the plots
x = np.linspace(0, 0.01, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The abscissa is the time t (s) within the field period, not q: the function describes the intensity in one detector region as a function of time.
- Port notes: x = time t (s); stroboscopic SANSPOL of a ferrofluid in an oscillating field; the port integrates between the jumps of the adiabatic sign (C: QAGS over them, ~1e-4)

## History

- 2026-11-28: the polarised variants set the phase lag (it was left over from the last call), the caller's parameters are no longer overwritten, Δλ/λ = 0 means monochromatic, and a TISANE window of zero width no longer returns inf.

## References

1. Wiedenmann, A., Keiderling, U., Habicht, K., Russina, M. & Gähler, R. (2006). Dynamics of field-induced ordering in magnetic colloids studied by new time-resolved small-angle neutron-scattering techniques. Phys. Rev. Lett. 97, 057202. [doi:10.1103/PhysRevLett.97.057202](https://doi.org/10.1103/PhysRevLett.97.057202)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_langevin`
