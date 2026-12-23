```{raw} latex
\clearpage
```

(ff_juelichcoreshell)=
# Jülich core-shell micelle

`ff_juelichcoreshell` · form factor · plugin `juelichcoreshell`

| | |
|---|---|
| **Function** | `sasfit_ff_juelichcoreshell` |
| **Type** | form factor |
| **Plugin** | `juelichcoreshell` |
| **SASfit menu** | JuelichCoreShell (group `ff_plugins_fuzzy_sph`, header `sasfit_juelichcoreshell.h`) |
| **C source** | `src/plugins/juelichcoreshell/sasfit_ff_juelichcoreshell.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08 (the C code integrates numerically with SASfit's precision setting). |

## Description

Block-copolymer micelle model of the Jülich group: compact core, an inner shell and a star-like or parabolic corona with smooth interfaces, parametrised by molecular weights, mass densities and scattering lengths; result in absolute units (cm⁻¹).

## Sketch

:::{image} fig/ff_juelichcoreshell_sketch.svg
:alt: sketch of Jülich core-shell micelle
:width: 360px
:::

## Mathematics

The core volume follows from $N_{\rm agg}M_{\rm core}/(\rho_{\rm core}N_A)$ (with solvent fraction $f_{\rm core}$),
the corona volume from $N_{\rm agg}M_{\rm brush}/(\rho_{\rm brush}N_A)$. The radial profile consists of the core,
an inner shell, and a corona with a star-like $r^{-\gamma}$ or a parabolic profile, each interface smeared by a
Gaussian of width σ; the scattering amplitude is the Fourier transform of the contrast profile and the intensity
$I(q) = n\,A(q)^2$ with the number density from C, in cm⁻¹ (lengths in Å).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `C` | C: concentration | g/cm³ | 1 | [0, ∞) |
| 1 | `Mcore` | M_core: molar mass of the core block | g/mol | 1e+04 | (0, ∞) |
| 2 | `Mbrush` | M_brush: molar mass of the corona block | g/mol | 1e+04 | (0, ∞) |
| 3 | `rho_core` | ρ_core: mass density of the core block | g/cm³ | 1.05 | (0, ∞) |
| 4 | `rho_brush` | ρ_brush: mass density of the corona block | g/cm³ | 1.1 | (0, ∞) |
| 5 | `b_core` | b_core: SLD of the core block | cm⁻² | 1.000e+10 | ℝ |
| 6 | `b_brush` | b_brush: SLD of the corona block | cm⁻² | 6.000e+09 | ℝ |
| 7 | `Nagg` | N_agg: aggregation number | – | 50 | (0, ∞) |
| 8 | `d1_plus` | d₁⁺: thickness parameter of the inner shell | Å | 2 | [0, ∞) |
| 9 | `part23` | part23: fraction of corona material in shell 2 | – | 1 | [0, ∞) |
| 10 | `d2_plus` | d₂⁺: thickness parameter of shell 2 | Å | 5 | [0, ∞) |
| 11 | `d3_plus` | d₃⁺: thickness parameter of the corona | Å | 10 | [0, ∞) |
| 12 | `sigma1` | σ₁: width of the core interface | Å | 2 | [0, ∞) |
| 13 | `sigma2` | σ₂: width of interface 2 | Å | 2 | [0, ∞) |
| 14 | `sigma3` | σ₃: width of the outer interface | Å | 5 | [0, ∞) |
| 15 | `partstar` | part*: fraction of the star-like part | – | 10 | [0, ∞) |
| 16 | `gamma` | γ: exponent of the star-like profile r^(−γ) | – | 1.333 | ℝ |
| 17 | `lparabol` | l_parabol: parabolic profile switch / length | – | 0 | [0, ∞) |
| 18 | `f_brush` | f_brush: solvent fraction in the corona | – | 0 | [0, 1] |
| 19 | `f_core` | f_core: solvent fraction in the core | – | 0 | [0, 1] |
| 20 | `rhosolv` | ρ_solv: SLD of the solvent | cm⁻² | 6.300e+10 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_juelichcoreshell_plot.svg
:alt: plot of ff_juelichcoreshell
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Nagg`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 4667 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 60.19 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.311 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_juelichcoreshell")
p = f.defaults()[:21]  # [C, Mcore, Mbrush, rho_core, rho_brush, b_core, b_brush, Nagg, d1_plus, part23, d2_plus, d3_plus, sigma1, sigma2, sigma3, partstar, gamma, lparabol, f_brush, f_core, rhosolv] = [1, 1e+04, 1e+04, 1.05, 1.1, 1.000e+10, 6.000e+09, 50, 2, 1, 5, 10, 2, 2, 5, 10, 1.333, 0, 0, 0, 6.300e+10]
q = np.logspace(-3, -0.301, 200)
I = f.intensity(q, p)
```

## Notes

- The parameter descriptions follow the C code; the plugin header gives only the names. The model is rarely used and documented here for completeness.

## References

1. Bergström, M. & Pedersen, J. S. (1999). Structure of pure SDS and DTAB micelles in brine determined by small-angle neutron scattering (SANS). Phys. Chem. Chem. Phys. 1, 4437–4446. [doi:10.1039/a903469b](https://doi.org/10.1039/a903469b)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere_chains_rw_`, {ref}`ff_coreshellmicrogel`
