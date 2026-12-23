```{raw} latex
\clearpage
```

(ff_generalized_gaussian_coil_3)=
# Generalized Gaussian coil, I(0) from molar mass and density

`ff_generalized_gaussian_coil_3` · form factor · plugin `polymer_chains`

| | |
|---|---|
| **Function** | `sasfit_ff_generalized_gaussian_coil_3`, `_f` (amplitude) |
| **Type** | form factor |
| **Plugin** | `polymer_chains` |
| **SASfit menu** | generalized Gaussian coil 3 (group `ff_polymer_chains`, header `sasfit_polymer_chains.h`) |
| **C source** | `src/plugins/polymer_chains/sasfit_ff_generalized_gaussian_coil_3.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Generalized Gaussian coil (Flory exponent $\nu$) on absolute scale, with the dry volume $V = M_w/(N_A\rho_p)$ of the
chain computed from its molar mass and the mass density of the polymer.

## Sketch

:::{image} fig/ff_generalized_gaussian_coil_3_sketch.svg
:alt: sketch of Generalized Gaussian coil, I(0) from molar mass and density
:width: 360px
:::

## Mathematics

$$I(q) = \Big(b_p - \frac{M_w}{N_A\rho_p}\,\eta_s\Big)^2 P(u) .$$

**Forward scattering.** $I(0) = (b_p - V\eta_s)^2$ is the square of the excess scattering length of one chain:
$b_p$ is the sum of the scattering lengths of its atoms, $V$ its dry volume $V = M_w/(N_A\rho_p)$, computed from the molar mass and the mass density of the polymer, and $\eta_s$ the scattering length
density of the solvent. In cm², i.e. the cross section per chain; multiplied with the number density of chains
(cm⁻³, e.g. as the parameter of a size distribution) it gives $I(q)$ in cm⁻¹.

For a chain with excluded volume the mean square distance of two segments grows as
$\langle r_{ij}^2\rangle = |i-j|^{2\nu}\,b^2$ with the Flory exponent $\nu$ ($R \propto N^\nu$). Inserting this into the
Debye double sum, keeping the Gaussian distribution of $r_{ij}$ (Hammouda 1993), gives

$$
P(u) = \frac{1}{\nu}\left[u^{-\frac{1}{2\nu}}\,\gamma\!\left(\tfrac{1}{2\nu}, u\right)
      - u^{-\frac{1}{\nu}}\,\gamma\!\left(\tfrac{1}{\nu}, u\right)\right],
\qquad u = \frac{(2\nu+1)(2\nu+2)}{6}\,q^2R_g^2 ,
$$

with the lower incomplete gamma function $\gamma(a, u) = \int_0^u t^{a-1}e^{-t}\,\mathrm dt$ and
$R_g^2 = N^{2\nu}b^2/[(2\nu+1)(2\nu+2)]$. $P(0) = 1$, $P \simeq 1 - q^2R_g^2/3$ at small $q$, and

$$
P \simeq \frac{\Gamma(1/2\nu)}{\nu\,u^{1/2\nu}} \propto q^{-1/\nu}
$$

at large $q$ (mass-fractal dimension $1/\nu$). $\nu = 1/2$ gives the Debye function exactly; $\nu = 0.588$ (≈ 3/5) is a
swollen chain in a good solvent, $\nu = 1/3$ a collapsed globule (for which the model is only a rough description).

The amplitude function `_f` returns the amplitude relative to one chain end,
$F(u) = u^{-1/2\nu}\gamma(1/2\nu, u)/(2\nu)$, $F(0) = 1$. Both are evaluated exactly for all $q$: a power series for
small $u$, the regularised incomplete gamma function otherwise.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | radius of gyration R_g | nm | 10 | [0, ∞) |
| 1 | `nu` | Flory exponent ν (1/3 collapsed, 1/2 θ-solvent, 0.588 good solvent) | – | 0.588 | (0, ∞) |
| 2 | `b_p` | total scattering length b_p of one chain | cm | 1.000e-10 | (-∞, ∞) |
| 3 | `Mw` | molar mass M_w of the chain | g/mol | 1.000e+05 | [0, ∞) |
| 4 | `rho_p` | mass density ρ_p of the polymer | g/cm³ | 1 | (0, ∞) |
| 5 | `eta_s` | scattering length density η_s of the solvent | cm⁻² | 0 | (-∞, ∞) |

The plots and numbers below use the defaults with `b_p` = 9.500e-09, `Mw` = 1.000e+05, `rho_p` = 1.12, `eta_s` = 9.400e+09.

R_g in the unit reciprocal to q (nm for q in nm⁻¹). The scattering lengths are in cm and the volume in cm³, so that I(q) is the cross section of one chain in cm² (multiply by the number density of chains in cm⁻³ for I(q) in cm⁻¹).

## Plots

:::{image} fig/ff_generalized_gaussian_coil_3_plot.svg
:alt: plot of ff_generalized_gaussian_coil_3
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta_s`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 6.571e-17 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.696 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_generalized_gaussian_coil_3")
p = f.defaults()[:6]  # [Rg, nu, b_p, Mw, rho_p, eta_s] = [10, 0.588, 1.000e-10, 1.000e+05, 1, 0]
p[2] = 9.500e-09  # b_p, as in the plots
p[3] = 1.000e+05  # Mw, as in the plots
p[4] = 1.12  # rho_p, as in the plots
p[5] = 9.400e+09  # eta_s, as in the plots
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- Example (plot): one deuterated polystyrene chain, M_w = 10⁵ g/mol (b_p = 9.5·10⁻⁹ cm, ρ_p = 1.12 g/cm³, V = 1.48·10⁻¹⁹ cm³), in vacuum (η_s = 0), in toluene-h₈ (0.94·10¹⁰ cm⁻²) and in toluene-d₈ (5.66·10¹⁰ cm⁻²): the contrast, not the shape, changes.
- N_A = 6.0221415·10²³ mol⁻¹. No volume function (`_v` returns 0).
- Port notes: C before 2026-11-18: exp(-q²Rg²/3) for q Rg < 0.1 (c_compat)

## History

- 2026-11-18: the C code replaced P by exp(−q²R_g²/3) for qR_g < 0.1 (relative error up to 3·10⁻⁶; reproduced by the port with `c_compat=True`); now exact everywhere.
- 2026-12-13: `_f` returned 0; now the end-referenced amplitude, as for `_2`.

## References

1. Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. 106, 87–133. [doi:10.1007/BFb0025862](https://doi.org/10.1007/BFb0025862)
2. Hammouda, B. (2012). Small-Angle Scattering From Branched Polymers. Macromolecular Theory and Simulations 21, 372–381. [doi:10.1002/mats.201100111](https://doi.org/10.1002/mats.201100111)
3. Hammouda, B. (2016). Form Factors for Branched Polymers with Excluded Volume. Journal of Research of the National Institute of Standards and Technology 121, 139. [doi:10.6028/jres.121.006](https://doi.org/10.6028/jres.121.006)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_gauss`, {ref}`ff_gauss2`, {ref}`ff_gauss3`, {ref}`ff_gauspoly`, {ref}`ff_generalized_gaussian_coil`, {ref}`ff_generalized_gaussian_coil_2`, {ref}`ff_kholodenko_worm`, {ref}`ff_benoitstar`
