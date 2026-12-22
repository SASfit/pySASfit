```{raw} latex
\clearpage
```

(ff_gauss3)=
# Gaussian coil (Debye function), I(0) from molar mass and density

`ff_gauss3` · form factor · plugin `polymer_chains`

| | |
|---|---|
| **Function** | `sasfit_ff_gauss3`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `polymer_chains` |
| **SASfit menu** | Gauss3 (group `ff_polymer_chains`, header `sasfit_polymer_chains.h`) |
| **C source** | `src/plugins/polymer_chains/sasfit_ff_gauss3.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Debye function of an ideal polymer chain on absolute scale, with the dry volume of the chain computed from its molar
mass $M_w$ and the mass density $\rho_p$ of the polymer: $I(0) = (b_p - M_w\eta_s/(N_A\rho_p))^2$.

## Sketch

:::{image} fig/ff_gauss3_sketch.svg
:alt: sketch of Gaussian coil (Debye function), I(0) from molar mass and density
:width: 360px
:::

## Mathematics

$$I(q) = \Big(b_p - \frac{M_w}{N_A\rho_p}\,\eta_s\Big)^2 P_\mathrm D(q^2R_g^2) .$$

**Forward scattering.** $I(0) = (b_p - V\eta_s)^2$ is the square of the excess scattering length of one chain:
$b_p$ is the sum of the scattering lengths of its atoms, $V$ its dry volume $V = M_w/(N_A\rho_p)$, computed from the molar mass and the mass density of the polymer, and $\eta_s$ the scattering length
density of the solvent. In cm², i.e. the cross section per chain; multiplied with the number density of chains
(cm⁻³, e.g. as the parameter of a size distribution) it gives $I(q)$ in cm⁻¹.

A Gaussian chain of $N$ segments, in which the distance of segments $i$ and $j$ is Gaussian distributed with
$\langle r_{ij}^2\rangle = |i - j|\,b^2$, has (Debye 1947)

$$
P(q) = \frac{1}{N^2}\sum_{i,j} e^{-q^2|i-j|b^2/6}
\;\xrightarrow{N\to\infty}\; P_\mathrm{D}(u) = \frac{2\,(e^{-u} + u - 1)}{u^2}, \qquad u = q^2R_g^2 ,
$$

with $R_g^2 = Nb^2/6$. $P_\mathrm D(0) = 1$, $P_\mathrm D \simeq 1 - u/3$ (Guinier) at small $q$ and
$P_\mathrm D \simeq 2/u = 2/(qR_g)^2$ at large $q$: the $q^{-2}$ tail of a random walk, which gives the plateau
$q^2 I \to 2 I(0)/R_g^2$ of the Kratky plot. Real chains deviate from it at $q \gtrsim 1/l_p$ (stiffness, see the
worm-like chains) and in good solvents (excluded volume, see the generalized Gaussian coil).

The amplitude function `_f` returns the amplitude of the chain relative to one of its ends,

$$
F(q) = \frac{1}{N}\sum_j e^{-q^2 j b^2/6} \to \frac{1 - e^{-u}}{u} ,
$$

as needed for chains grafted to a surface (corona of block-copolymer micelles); $F^2 \ne P$. The volume function
`_v` returns the volume $V = \tfrac{4\pi}{3}R_h^3$ of the equivalent hydrodynamic sphere of the non-draining coil,
$R_h = \tfrac{3\sqrt\pi}{8}R_g = 0.665\,R_g$ (Kirkwood & Riseman 1948).

For small $u$ the C code and the port use the Taylor series of $P_\mathrm D$ and `expm1` for $F$ (the closed forms
lose all digits by cancellation for $u \to 0$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g | nm | 10 | [0, ∞) |
| 1 | `dummy` | not used | – |  | unused |
| 2 | `b_p` | total scattering length b_p of one chain | cm | 1.000e-10 | (-∞, ∞) |
| 3 | `Mw` | molar mass M_w of the chain | g/mol | 1.000e+05 | [0, ∞) |
| 4 | `rho_p` | mass density ρ_p of the polymer | g/cm³ | 1 | (0, ∞) |
| 5 | `eta_s` | scattering length density η_s of the solvent | cm⁻² | 0 | (-∞, ∞) |

The plots and numbers below use the defaults with `b_p` = 9.500e-09, `Mw` = 1.000e+05, `rho_p` = 1.12, `eta_s` = 9.400e+09.

R_g in the unit reciprocal to q (nm for q in nm⁻¹). The scattering lengths are in cm and the volume in cm³, so that I(q) is the cross section of one chain in cm² (multiply by the number density of chains in cm⁻³ for I(q) in cm⁻¹).

## Plots

:::{image} fig/ff_gauss3_plot.svg
:alt: plot of ff_gauss3
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta_s`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6.571e-17 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 1230 |  |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.997 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_gauss3")
p = f.defaults()[:6]  # [Rg, dummy, b_p, Mw, rho_p, eta_s] = [10, 0, 1.000e-10, 1.000e+05, 1, 0]
p[2] = 9.500e-09  # b_p, as in the plots
p[3] = 1.000e+05  # Mw, as in the plots
p[4] = 1.12  # rho_p, as in the plots
p[5] = 9.400e+09  # eta_s, as in the plots
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for Rg = p[0]
```

## Notes

- Example (plot): one deuterated polystyrene chain, M_w = 10⁵ g/mol (b_p = 9.5·10⁻⁹ cm, ρ_p = 1.12 g/cm³, V = 1.48·10⁻¹⁹ cm³), in vacuum (η_s = 0), in toluene-h₈ (0.94·10¹⁰ cm⁻²) and in toluene-d₈ (5.66·10¹⁰ cm⁻²): the contrast, not the shape, changes.
- N_A = 6.0221415·10²³ mol⁻¹. The second parameter is not used.
- b_p is the scattering length of the whole chain (∝ M_w): change it together with M_w.

## History

- 2026-11-18: `_f` returned (1 − e^{+u})/u instead of (1 − e^{−u})/u; series for small u.
- 2026-12-13: `_v` used ρ = 8/3/√π with integer division (ρ = 2/√π), so V was (4/3)³ = 2.37 times too large; now R_h = R_g·3√π/8.

## References

1. Debye, P. (1947). Molecular-weight determination by light scattering. J. Phys. Colloid Chem. 51, 18–32. [doi:10.1021/j150451a002](https://doi.org/10.1021/j150451a002)
2. Kirkwood, J. G. & Riseman, J. (1948). The intrinsic viscosities and diffusion constants of flexible macromolecules in solution. J. Chem. Phys. 16, 565–573.
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_gauss`, {ref}`ff_gauss2`, {ref}`ff_gauspoly`, {ref}`ff_generalized_gaussian_coil`, {ref}`ff_generalized_gaussian_coil_2`, {ref}`ff_generalized_gaussian_coil_3`, {ref}`ff_kholodenko_worm`, {ref}`ff_benoitstar`
