```{raw} latex
\clearpage
```

(ff_generalized_gaussian_coil)=
# Generalized Gaussian coil (excluded volume)

`ff_generalized_gaussian_coil` · form factor · plugin `polymer_chains`

| | |
|---|---|
| **Function** | `sasfit_ff_generalized_gaussian_coil`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `polymer_chains` |
| **SASfit menu** | generalized Gaussian coil (group `ff_polymer_chains`, header `sasfit_polymer_chains.h`) |
| **C source** | `src/plugins/polymer_chains/sasfit_ff_generalized_gaussian_coil.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Form factor of a flexible chain with excluded volume, characterised by the Flory exponent $\nu$: $\nu = 1/2$ is the
Gaussian chain, $\nu \approx 0.588$ a swollen chain in a good solvent. The high-$q$ slope is $-1/\nu$.
`_2` and `_3` give the same function with $I(0)$ from scattering lengths.

## Sketch

:::{image} fig/ff_generalized_gaussian_coil_sketch.svg
:alt: sketch of Generalized Gaussian coil (excluded volume)
:width: 360px
:::

## Mathematics

$$I(q) = |I_0|\,P(u) .$$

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
| 2 | `I0` | forward scattering I(q = 0) (|I₀| is used) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_generalized_gaussian_coil_plot.svg
:alt: plot of ff_generalized_gaussian_coil
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `nu`.

:::{figure} fig/ff_generalized_gaussian_coil_kratky.svg
:alt: Kratky plot q²I(q)/I(0) for ν = 1/3, 1/2 and 0.588 (R_g = 10 nm)
:width: 560px

Kratky plot q²I(q)/I(0) for ν = 1/3, 1/2 and 0.588 (R_g = 10 nm): only ν = 1/2 has a plateau; for ν > 1/2 q²I rises like q^{2−1/ν}, for ν < 1/2 it falls.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 1000 |  |
| R_g (Guinier, from I(q) at small q) | 10 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.696 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_generalized_gaussian_coil")
p = f.defaults()[:3]  # [Rg, nu, I0] = [10, 0.588, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for Rg = p[0]
```

## Notes

- The volume function returns the cube of the distributed parameter (no physical meaning).
- Fitting ν and R_g together needs data well beyond qR_g ≈ 3, where the slope −1/ν is reached.
- Port notes: C before 2026-11-18: exp(-q²Rg²/3) for q Rg < 0.1 (c_compat)

## History

- 2026-11-18: the C code replaced P by exp(−q²R_g²/3) for qR_g < 0.1 (relative error up to 3·10⁻⁶; reproduced by the port with `c_compat=True`); now exact everywhere.

## References

1. Hammouda, B. (1993). SANS from homogeneous polymer mixtures: a unified overview. Adv. Polym. Sci. 106, 87–133. [doi:10.1007/BFb0025862](https://doi.org/10.1007/BFb0025862)
2. Hammouda, B. (2016). The SANS Toolbox. NIST Center for Neutron Research. [link](http://www.ncnr.nist.gov/staff/hammouda/the_SANS_toolbox.pdf)
3. Hammouda, B. (2012). Small-Angle Scattering From Branched Polymers. Macromolecular Theory and Simulations 21, 372–381. [doi:10.1002/mats.201100111](https://doi.org/10.1002/mats.201100111)
4. Hammouda, B. (2016). Form Factors for Branched Polymers with Excluded Volume. Journal of Research of the National Institute of Standards and Technology 121, 139. [doi:10.6028/jres.121.006](https://doi.org/10.6028/jres.121.006)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_gauss`, {ref}`ff_gauss2`, {ref}`ff_gauss3`, {ref}`ff_gauspoly`, {ref}`ff_generalized_gaussian_coil_2`, {ref}`ff_generalized_gaussian_coil_3`, {ref}`ff_kholodenko_worm`, {ref}`ff_benoitstar`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_generalized_gaussian_coil` with ν = 1/2 is {ref}`ff_gauss`.

The same model in other packages:

- SasView `polymer_excl_volume`: same model
- pySEBpolymers `FloryPolymer`: same model
- Jscatter ff.gaussianChain with ν: same model
