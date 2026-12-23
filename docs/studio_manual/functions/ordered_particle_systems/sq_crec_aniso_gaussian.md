```{raw} latex
\clearpage
```

(sq_crec_aniso_lorentzian)=
(sq_crec_aniso_pearson)=
(sq_crec_aniso_gaussian)=
# Centred rectangular rods (CREC) lattice factor, oriented crystal

`sq_crec_aniso_gaussian` · structure factor · plugin `ordered_particle_systems`

| | |
|---|---|
| **Function** | `sasfit_sq_crec_aniso_gaussian`, `sasfit_sq_crec_aniso_lorentzian`, `sasfit_sq_crec_aniso_pearson` |
| **Type** | structure factor |
| **Plugin** | `ordered_particle_systems` |
| **SASfit menu** | CREC-aniso-Gaussian (group `sq_plugins_CREC`, header `sasfit_ordered_particle_systems.h`) |
| **C source** | `src/plugins/ordered_particle_systems/sasfit_sq_crec_aniso_gaussian.c` |
| **Python port** | `pysasfit.studio.ports.lattice` |
| **Orientation** | ψ-dependent (2D): ψ = p[10], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Lattice factor S(q, Ψ) of a single crystal (domain) of the 2D centred rectangular lattice of parallel rods (cmm), cell a × b, as seen on a 2D detector: Bragg spots with radial and azimuthal peak shapes, rotated by yaw, pitch and roll, damped by the Debye–Waller factor. For oriented mesophases (shear-aligned micelles, cylinders, lamellae) and colloidal crystals. Three functions with Gaussian, Lorentzian or Pearson VII peaks.

## Sketch

:::{image} fig/sq_crec_aniso_gaussian_sketch.svg
:alt: sketch of Centred rectangular rods (CREC) lattice factor, oriented crystal
:width: 360px
:::

## Mathematics

**Lattice.** 2D centred rectangular lattice of parallel rods (cmm), cell a × b: n = 2 particles per cell at (0,0), (½,½), nearest-neighbour distance ā = min(a, b), d = 2, Ω_d = 2π.

**Oriented single crystal** — each reflection is a radial peak in |q| − g_hkl times an azimuthal peak in the arc
length |q|ψ_hkl, ψ_hkl being the angle between **q** and **g**_hkl (Förster et al. 2005, 2011):

$$
Z_0(\mathbf q) = \frac{(2\pi)^3}{n\,V_d}\sum_{hkl}|F_{hkl}|^2\,L_q\bigl(|\mathbf q| - g_{hkl}\bigr)\,
L_\psi\bigl(|\mathbf q|\,\psi_{hkl}\bigr),
\qquad
L_\psi = \frac{f(|\mathbf q|\psi)}{2\pi g_{hkl}^2\,K},\quad K = \int_0^\pi f(g_{hkl}\psi)\,\sin\psi\,d\psi ,
$$

summed over all hkl ≠ 0 with |h|, |k|, |l| ≤ max(hkl) (the prefactor (2π)³ is used for the 2D and 1D lattices too).
L_q is the radial peak shape with δ_q, f the azimuthal profile of the same kind with δ_ψ: exp(−4x²/(πδ_ψ²)),
1/(1 + 4x²/δ_ψ²) or (1 + B²x²/δ_ψ²)^−ν. L_ψ is normalised on the sphere |q| = g_hkl.

**The normalisation K is evaluated in closed form** (SASfit's `K()`, derived with Maple, in place of the numerical
normalisation of Förster et al. 2011): for the Gaussian, with a = 4g²/(πδ_ψ²), y = 1/(2√a),

$$
K = \frac{F(y)}{\sqrt a} + \frac{\sqrt\pi}{2\sqrt a}\,e^{-\pi^2 a}\,\operatorname{Im} w\bigl(y + i\pi\sqrt a\bigr)
$$

(F: Dawson's integral, w: Faddeeva function; the C code writes it with the complex error function); for the
Lorentzian and Pearson VII profiles, (1 + aψ²)^−b, K is the Taylor series of sin ψ with the exact moments
∫₀^π ψ^{2n+1}(1 + aψ²)^−b dψ. The Python port evaluates the same closed forms (`pysasfit.scatter.ops_core`, shared with
pySCAtter, ≤ 4·10⁻¹³ for 10⁻¹⁰ ≤ a ≤ 10¹⁰). Since 2026-12-23 the C code computes K of the Lorentzian and Pearson VII
profiles by 64-point Gauss–Legendre quadrature (agreement ≤ 4·10⁻¹³; its truncated series deviated by up to 10⁻¹⁰
and 5·10⁻⁶).

**Scattering vector on the detector**: the function is evaluated on the Ewald sphere of the wavelength λ,
$\mathbf q = k\,(\cos\Psi\sin\theta,\ \sin\Psi\sin\theta,\ 1 - \cos\theta)$, k = 2π/λ, θ = 2 asin(qλ/4π), with the
detector angle Ψ = p[10] in degrees (Ψ = 0: horizontal). For Ψ < 0 the modulus is fixed, |q| = −Ψ, and the argument of
the function is the detector angle in degrees (an azimuthal scan). The lattice is rotated by
R = R_z(yaw) R_y(pitch) R_x(roll) (Tait–Bryan angles in degrees, z–y′–x″).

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
| 4 | `delta_q` | radial peak width δ_q | nm⁻¹ | 0.01 | (0, ∞) |
| 5 | `delta_psi` | azimuthal peak width δ_ψ (arc length on the sphere |q| = g) | nm⁻¹ | 0.02 | (0, ∞) |
| 6 | `dummy` | unused |  |  | unused |
| 7 | `yaw` | yaw: rotation of the lattice about z | deg | 0 | any |
| 8 | `pitch` | pitch: rotation about the new y axis | deg | 0 | any |
| 9 | `roll` | roll: rotation about the new x axis | deg | 0 | any |
| 10 | `Psi (deg)` | detector angle Ψ of q (0: horizontal); Ψ < 0: |q| = −Ψ fixed, argument = angle in deg | deg | 0 | any |
| 11 | `lambda` | wavelength λ (Ewald sphere) | nm | 0.6 | (0, ∞) |
| 12 | `max(hkl)` | largest absolute value of h, k and l (truncated to an integer) | – | 4 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_crec_aniso_gaussian_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/sq_crec_aniso_gaussian_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/sq_crec_aniso_gaussian_shapes.svg
:alt: Azimuthal profile of the first in-plane reflection at |q| = g (Ψ < 0 mode) for the three peak shapes with the same δ_ψ.
:width: 560px

Azimuthal profile of the first in-plane reflection at |q| = g (Ψ < 0 mode) for the three peak shapes with the same δ_ψ.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 1.440e-08 | evaluated at q = 1.200e-04, ψ = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_crec_aniso_gaussian")
p = f.defaults()[:13]  # [a, b, dummy, sigma_a, delta_q, delta_psi, dummy, yaw, pitch, roll, Psi (deg), lambda, max(hkl)] = [20, 30, 0, 0.05, 0.01, 0.02, 0, 0, 0, 0, 0, 0.6, 4]
p[10] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.2, 200)
I = f.intensity(q, p)
```

## Notes

- The three peak shapes are separate SASfit functions (`…_gaussian`, `…_lorentzian`, `…_pearson`) with the same parameters; the Pearson VII function has the additional exponent p[13] = ν.
- max(hkl) is truncated to an integer and should reach beyond the q range: max(hkl) ≳ q_max·a/(2π).
- The same lattice factor, with more lattices (Fd3m, bicontinuous cubic phases, orthorhombic), peak shapes and particles, is calculated by pySCAtter; both use the module `pysasfit.scatter.ops_core`. pySCAtter's powder lattice factor equals these iso functions with c_L = 2π.
- ā is min(a, b) (C: p[1], limited by a and b).
- Port notes: azimuthal normalisation K in closed form (ops_core: Dawson/Faddeeva; C: complex error function, same value)

## History

- 2026-11-28 (C): the argument of K of the Pearson VII shape is (B g/Δψ)², as the peak shape requires (was (B/Δψ)² (g/Δψ)²).
- 2026-12-13 (port): peaks, K, Debye–Waller factor and prefactors come from `pysasfit.scatter.ops_core`, shared with pySCAtter; K in closed form (before: adaptive quadrature).
- 2026-12-23 (C): K of the Lorentzian and Pearson VII shapes by Gauss–Legendre quadrature instead of truncated series (up to 5·10⁻⁶ off for the Pearson VII shape with ν = 1).

## References

1. Förster, S., Timmann, A., Konrad, M., Schellbach, C., Meyer, A., Funari, S. S., Mulvaney, P. & Knott, R. (2005). Scattering curves of ordered mesoscopic materials. J. Phys. Chem. B 109, 1347–1360. [doi:10.1021/jp0467494](https://doi.org/10.1021/jp0467494)
2. Förster, S., Fischer, S., Zielske, K., Schellbach, C., Sztucki, M., Lindner, P. & Perlich, J. (2011). Calculation of scattering-patterns of ordered nano- and mesoscale materials. Adv. Colloid Interface Sci. 163, 53–83. [doi:10.1016/j.cis.2010.12.003](https://doi.org/10.1016/j.cis.2010.12.003)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_crec_iso_gaussian`, {ref}`sq_sc_aniso_gaussian`, {ref}`sq_bcc_aniso_gaussian`, {ref}`sq_bct_aniso_gaussian`, {ref}`sq_fcc_aniso_gaussian`
