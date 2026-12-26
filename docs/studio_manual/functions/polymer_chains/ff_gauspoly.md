```{raw} latex
\clearpage
```

(ff_gauspoly)=
# Polydisperse Gaussian coils (Schulz–Zimm)

`ff_gauspoly` · form factor · plugin `polymer_chains`

| | |
|---|---|
| **Function** | `sasfit_ff_gauspoly` |
| **Type** | form factor |
| **Plugin** | `polymer_chains` |
| **SASfit menu** | GausPoly (group `ff_polymer_chains`, header `sasfit_polymer_chains.h`) |
| **C source** | `src/plugins/polymer_chains/sasfit_ff_gauspoly.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07. |

## Description

Debye function averaged over a Schulz–Zimm distribution of the chain length with the polydispersity index
$M_w/M_n$ (Zimm 1948). Polydispersity flattens the Guinier knee and raises the $q^{-2}$ tail relative to $I(0)$.

## Sketch

:::{image} fig/ff_gauspoly_sketch.svg
:alt: sketch of Polydisperse Gaussian coils (Schulz–Zimm)
:width: 360px
:::

## Mathematics

For chains with a Schulz–Zimm distribution of the molar mass, $w(M) \propto M^{1/U}e^{-M/(U M_n)}$ (weight
fraction), $U = M_w/M_n - 1$, the weight-averaged Debye function is

$$
I(q) = I_0\,\frac{2\left[(1 + Ux)^{-1/U} + x - 1\right]}{(1 + U)\,x^2}, \qquad x = \frac{q^2R_g^2}{1 + 2U} .
$$

$R_g$ is the z-average radius of gyration, i.e. the one seen in a Guinier plot: $I \simeq I_0(1 - q^2R_g^2/3)$. At large $q$,

$$
I \simeq I_0\,\frac{2(1 + 2U)}{(1 + U)\,q^2R_g^2} ,
$$

$(1 + 2U)/(1 + U)$ times the tail of monodisperse chains with the same $R_g$. $U \to 0$ is the Debye function.
For $x(1 + U) < 1/4$ the C code and the port sum the Taylor series (the closed form loses digits by cancellation),
otherwise $(1 + Ux)^{-1/U}$ is evaluated as $\exp(-\mathrm{log1p}(Ux)/U)$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | z-average radius of gyration R_g | nm | 10 | [0, ∞) |
| 1 | `Mw` | weight-average molar mass M_w (only M_w/M_n is used) | g/mol | 2e+04 | [M_n, ∞) |
| 2 | `Mn` | number-average molar mass M_n | g/mol | 1e+04 | (0, M_w] |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Conditions between parameters (checked before evaluation):

- error if `Mw < Mn`
- error if `Mw < Mn`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_gauspoly_plot.svg
:alt: plot of ff_gauspoly
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Mw`.

:::{figure} fig/ff_gauspoly_kratky.svg
:alt: Kratky plot q²I(q)/I(0) for M_w/M_n = 1, 2 and 5 at the same z-average R_g = 10 nm.
:width: 560px

Kratky plot q²I(q)/I(0) for M_w/M_n = 1, 2 and 5 at the same z-average R_g = 10 nm.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.99 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_gauspoly")
p = f.defaults()[:4]  # [Rg, Mw, Mn, I0] = [10, 2e+04, 1e+04, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- M_w and M_n enter only through M_w/M_n; I₀ is a free scale.
- No amplitude and no volume function (`_f`, `_v` return 0).
- Port notes: C before 2026-11-18: digits lost for small q

## History

- 2026-11-18: Taylor series for small x (digits were lost by cancellation).
- 2026-12-13: M_n = 0 (division by zero) and M_w < M_n (U < 0: NaN for x > 1/|U|) are rejected.

## References

1. Zimm, B. H. (1948). Apparatus and methods for measurement and interpretation of the angular variation of light scattering; preliminary results on polystyrene solutions. J. Chem. Phys. 16, 1099–1116. [doi:10.1063/1.1746740](https://doi.org/10.1063/1.1746740)
2. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_gauss`, {ref}`ff_gauss2`, {ref}`ff_gauss3`, {ref}`ff_generalized_gaussian_coil`, {ref}`ff_generalized_gaussian_coil_2`, {ref}`ff_generalized_gaussian_coil_3`, {ref}`ff_kholodenko_worm`, {ref}`ff_benoitstar`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_gauspoly` with $M_w = M_n$ is {ref}`ff_gauss`.

The same model in other packages:

- SasView `poly_gauss_coil`: same model
