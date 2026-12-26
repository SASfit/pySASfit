```{raw} latex
\clearpage
```

(ff_gauss)=
# Gaussian coil (Debye function)

`ff_gauss` · form factor · plugin `polymer_chains`

| | |
|---|---|
| **Function** | `sasfit_ff_gauss`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `polymer_chains` |
| **SASfit menu** | Gauss (group `ff_polymer_chains`, header `sasfit_polymer_chains.h`) |
| **C source** | `src/plugins/polymer_chains/sasfit_ff_gauss.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Form factor of an ideal (Gaussian) polymer chain, the Debye function, scaled by the forward scattering $I_0$.
Describes flexible chains in a θ-solvent and in the melt, and is the reference for all other chain models.
`ff_gauss2` and `ff_gauss3` are the same function with $I(0)$ computed from scattering lengths.

## Sketch

:::{image} fig/ff_gauss_sketch.svg
:alt: sketch of Gaussian coil (Debye function)
:width: 360px
:::

## Mathematics

$$I(q) = I_0\,P_\mathrm D(q^2R_g^2) .$$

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
| 2 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_gauss_plot.svg
:alt: plot of ff_gauss
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Rg`.

:::{figure} fig/ff_gauss_kratky.svg
:alt: Kratky plot q²I(q)/I(0) for three radii of gyration
:width: 560px

Kratky plot q²I(q)/I(0) for three radii of gyration: the plateau 2/R_g² of the Gaussian chain.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 1230 |  |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.997 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_gauss")
p = f.defaults()[:3]  # [Rg, dummy, I0] = [10, 0, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for Rg = p[0]
```

## Notes

- The second parameter is not used.
- For polydisperse chains use `ff_gauspoly` (Schulz–Zimm) or a size distribution of R_g.
- Port notes: C before 2026-11-18: _f with e^{+u}, digits lost for small q

## History

- 2026-11-18: `_f` returned (1 − e^{+u})/u instead of (1 − e^{−u})/u; series for small u.
- 2026-12-13: `_v` used ρ = 8/3/√π with integer division (ρ = 2/√π), so V was (4/3)³ = 2.37 times too large; now R_h = R_g·3√π/8.

## References

1. Debye, P. (1947). Molecular-weight determination by light scattering. J. Phys. Colloid Chem. 51, 18–32. [doi:10.1021/j150451a002](https://doi.org/10.1021/j150451a002)
2. Kirkwood, J. G. & Riseman, J. (1948). The intrinsic viscosities and diffusion constants of flexible macromolecules in solution. J. Chem. Phys. 16, 565–573.
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_gauss2`, {ref}`ff_gauss3`, {ref}`ff_gauspoly`, {ref}`ff_generalized_gaussian_coil`, {ref}`ff_generalized_gaussian_coil_2`, {ref}`ff_generalized_gaussian_coil_3`, {ref}`ff_kholodenko_worm`, {ref}`ff_benoitstar`, {ref}`ff_js_linear_chain_orz`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_gauspoly` with $M_w = M_n$ is {ref}`ff_gauss`.
- {ref}`ff_generalized_gaussian_coil` with ν = 1/2 is {ref}`ff_gauss`.
- {ref}`ff_benoitstar` with f = 1 or 2 is {ref}`ff_gauss` with the same $R_g$.
- {ref}`ff_js_linear_chain_orz` with g = 0 tends to {ref}`ff_gauss` with $R_g^2 = Nl^2/6$: below $10^{-5}$ for ql < 0.2 at N = 500.

The same model in other packages:

- SasView `mono_gauss_coil`: same model
- pySEBpolymers `GaussianPolymer`: same model
- Jscatter `ff.gaussianChain`: same model
