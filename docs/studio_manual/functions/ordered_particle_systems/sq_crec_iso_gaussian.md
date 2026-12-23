```{raw} latex
\clearpage
```

(sq_crec_iso_lorentzian)=
(sq_crec_iso_pearson)=
(sq_crec_iso_gaussian)=
# Centred rectangular rods (CREC) lattice factor, powder

`sq_crec_iso_gaussian` · structure factor · plugin `ordered_particle_systems`

| | |
|---|---|
| **Function** | `sasfit_sq_crec_iso_gaussian`, `sasfit_sq_crec_iso_lorentzian`, `sasfit_sq_crec_iso_pearson` |
| **Type** | structure factor |
| **Plugin** | `ordered_particle_systems` |
| **SASfit menu** | CREC-iso-Gaussian (group `sq_plugins_CREC`, header `sasfit_ordered_particle_systems.h`) |
| **C source** | `src/plugins/ordered_particle_systems/sasfit_sq_crec_iso_gaussian.c` |
| **Python port** | `pysasfit.studio.ports.lattice` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Lattice factor S(q) of randomly oriented crystallites (powder) of the 2D centred rectangular lattice of parallel rods (cmm), cell a × b: Bragg peaks at the lengths g_hkl of the reciprocal lattice vectors with the chosen peak shape, damped by the Debye–Waller factor. For ordered mesophases and colloidal crystals in the decoupling approximation (Förster et al. 2005). Three functions with Gaussian, Lorentzian or Pearson VII peaks.

## Sketch

:::{image} fig/sq_crec_iso_gaussian_sketch.svg
:alt: sketch of Centred rectangular rods (CREC) lattice factor, powder
:width: 360px
:::

## Mathematics

**Lattice.** 2D centred rectangular lattice of parallel rods (cmm), cell a × b: n = 2 particles per cell at (0,0), (½,½), nearest-neighbour distance ā = min(a, b), d = 2, Ω_d = 2π.

**Powder (randomly oriented crystallites)** — every reflection g_hkl of the reciprocal lattice is spread uniformly
over the sphere (circle, line) of radius g_hkl (Förster et al. 2005, eq. 23):

$$
Z_0(q) = \left(\frac{2\pi}{q}\right)^{d-1} \frac{c_L}{n\,V_d\,\Omega_d}\sum_{hkl}|F_{hkl}|^2\,L(q - g_{hkl}),
\qquad F_{hkl} = \sum_{j=1}^{n} e^{2\pi i\,(h x_j + k y_j + l z_j)} ,
$$

summed over all hkl with |h|, |k|, |l| ≤ max(hkl) (lamellae: h = 1 … max(hkl)), with the number n of particles per
cell, the volume (area, period) V_d of the cell and Ω₃ = 4π, Ω₂ = 2π, Ω₁ = 1. **c_L = 2π** normalises Z₀ so that
its mean over q is 1 (Z₀ → 1 between the peaks of a dense set of reflections); the default c_L = 1 of SASfit gives
Z₀/(2π). For d = 3 the factor 1/q² is the Lorentz factor of the powder average; lamellae (d = 1) have none (it belongs
to the form factor of the layers).

**Peak shapes** (radial, x = q − g_hkl, unit area; the three functions of the sheet):

| function | L(x) | δ is |
|---|---|---|
| `…_gaussian` | $\dfrac{2}{\pi\delta}\exp\!\left(-\dfrac{4x^2}{\pi\delta^2}\right)$ | FWHM/√(π ln 2) (σ = √(π/8) δ) |
| `…_lorentzian` | $\dfrac{2}{\pi\delta}\,\dfrac{1}{1 + 4x^2/\delta^2}$ | FWHM |
| `…_pearson` | $\dfrac{1}{\delta}\left(1 + \dfrac{B^2x^2}{\delta^2}\right)^{-\nu}$, $B = B(\nu - \tfrac12, \tfrac12)$ | integral breadth |

The Pearson VII shape has the additional parameter p[13] = ν (1 ≤ ν ≤ 100): ν = 1 is a Lorentzian of FWHM 2δ/π,
ν → ∞ a Gaussian of integral breadth δ. A domain of size D gives δ ≈ 4/D (Förster et al. 2011, eqs. 91–92).

**Disorder of the first kind** (statistically independent displacements of the particles from their lattice points,
Förster et al. 2005, eqs. 24–25):

$$
S = Z_0\,G + 1 - G = 1 + (Z_0 - 1)\,G, \qquad G(q) = \exp\!\left(-\sigma_a^2\,\bar a^2 q^2\right),
$$

with the relative root-mean-square displacement σ_a and the nearest-neighbour distance ā. G damps the Bragg peaks
and returns S to 1 (diffuse scattering) at large q. In the decoupling approximation the intensity of a lattice of
particles is $I(q) \propto P(q)\,[1 + \beta(q)(Z_0 - 1)G]$ with β = ⟨F⟩²/⟨F²⟩ of the particles; these functions
correspond to β = 1.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `a` | lattice constant a | nm | 20 | (0, ∞) |
| 1 | `b` | lattice constant b | nm | 30 | (0, ∞) |
| 2 | `dummy` | unused |  |  | unused |
| 3 | `sigma_a` | relative rms displacement σ_a from the lattice points, in units of ā = min(a, b) | – | 0.05 | [0, ∞) |
| 4 | `delta` | peak width δ (≈ 4/D for a domain size D) | nm⁻¹ | 0.01 | (0, ∞) |
| 5 | `dummy` | unused |  |  | unused |
| 6 | `cL` | normalisation c_L of Z₀ (2π: mean of Z₀ = 1) | – | 1 | [0, ∞) |
| 7 | `dummy` | unused |  |  | unused |
| 8 | `dummy` | unused |  |  | unused |
| 9 | `dummy` | unused |  |  | unused |
| 10 | `dummy` | unused |  |  | unused |
| 11 | `dummy` | unused |  |  | unused |
| 12 | `max(hkl)` | largest absolute value of h, k and l (truncated to an integer) | – | 4 | [0, ∞) |

The plots and numbers below use the defaults with `cL` = 6.283.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_crec_iso_gaussian_plot.svg
:alt: plot of sq_crec_iso_gaussian
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma_a`.

:::{figure} fig/sq_crec_iso_gaussian_shapes.svg
:alt: The three peak shapes with the same δ (c_L = 2π, other parameters at their defaults; Pearson VII with ν = 2).
:width: 560px

The three peak shapes with the same δ (c_L = 2π, other parameters at their defaults; Pearson VII with ν = 2).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 4.000e-12 |  |
| main peak position q* | 0.3776 |  |
| main peak height S(q*) | 12.38 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_crec_iso_gaussian")
p = f.defaults()[:13]  # [a, b, dummy, sigma_a, delta, dummy, cL, dummy, dummy, dummy, dummy, dummy, max(hkl)] = [20, 30, 0, 0.05, 0.01, 0, 1, 0, 0, 0, 0, 0, 4]
p[6] = 6.283  # cL, as in the plots
q = np.linspace(0.02, 1.6, 200)
S = f.intensity(q, p)
```

## Notes

- The plots use c_L = 2π (normalised Z₀) instead of the default c_L = 1.
- The three peak shapes are separate SASfit functions (`…_gaussian`, `…_lorentzian`, `…_pearson`) with the same parameters; the Pearson VII function has the additional exponent p[13] = ν.
- max(hkl) is truncated to an integer and should reach beyond the q range: max(hkl) ≳ q_max·a/(2π).
- The same lattice factor, with more lattices (Fd3m, bicontinuous cubic phases, orthorhombic), peak shapes and particles, is calculated by pySCAtter; both use the module `pysasfit.scatter.ops_core`. pySCAtter's powder lattice factor equals these iso functions with c_L = 2π.
- ā is min(a, b) (C: p[1], limited by a and b).

## History

- 2026-11-28 (C): the argument of K of the Pearson VII shape is (B g/Δψ)², as the peak shape requires (was (B/Δψ)² (g/Δψ)²).
- 2026-12-13 (port): peaks, K, Debye–Waller factor and prefactors come from `pysasfit.scatter.ops_core`, shared with pySCAtter; K in closed form (before: adaptive quadrature).
- 2026-12-23 (C): K of the Lorentzian and Pearson VII shapes by Gauss–Legendre quadrature instead of truncated series (up to 5·10⁻⁶ off for the Pearson VII shape with ν = 1).

## References

1. Förster, S., Timmann, A., Konrad, M., Schellbach, C., Meyer, A., Funari, S. S., Mulvaney, P. & Knott, R. (2005). Scattering curves of ordered mesoscopic materials. J. Phys. Chem. B 109, 1347–1360. [doi:10.1021/jp0467494](https://doi.org/10.1021/jp0467494)
2. Förster, S., Fischer, S., Zielske, K., Schellbach, C., Sztucki, M., Lindner, P. & Perlich, J. (2011). Calculation of scattering-patterns of ordered nano- and mesoscale materials. Adv. Colloid Interface Sci. 163, 53–83. [doi:10.1016/j.cis.2010.12.003](https://doi.org/10.1016/j.cis.2010.12.003)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_crec_aniso_gaussian`, {ref}`sq_sc_iso_gaussian`, {ref}`sq_bcc_iso_gaussian`, {ref}`sq_bct_iso_gaussian`, {ref}`sq_fcc_iso_gaussian`
