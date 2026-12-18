```{raw} latex
\clearpage
```

(ff_fract_branched_polym)=
# Branched polymer, mass-fractal scaling model (Hammouda)

`ff_fract_branched_polym` · form factor · plugin `hammouda_branched`

| | |
|---|---|
| **Function** | `sasfit_ff_fract_branched_polym` |
| **Type** | form factor |
| **Plugin** | `hammouda_branched` |
| **SASfit menu** | fract branched polym (group `ff_polymer_branched`, header `sasfit_hammouda_branched.h`) |
| **C source** | `src/plugins/hammouda_branched/sasfit_ff_fract_branched_polym.c` |
| **Python port** | `pysasfit.studio.ports.polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Form factor of a branched polymer from a scaling argument (Hammouda 2012): the minimum path (backbone) through the
molecule is a chain with excluded volume (Flory exponent $\nu$), and the number of segments grows with the minimum path
length as $n_t = n_m^{\,c}$. The mass-fractal dimension of the molecule is $c/\nu$, which is the slope of $I(q)$ at
large $q$. $c = 1$ is the linear generalized Gaussian coil.

## Sketch

:::{image} fig/ff_fract_branched_polym_sketch.svg
:alt: sketch of Branched polymer, mass-fractal scaling model (Hammouda)
:width: 360px
:::

## Mathematics

**Model.** For a linear chain with $\langle r_{ij}^2\rangle = a^2|i-j|^{2\nu}$ the Debye double sum becomes
$P_L = 2\int_0^1 (1-x)\,e^{-U x^{2\nu}}\,\mathrm dx$. For the branched polymer the pair distance is taken along the
minimum path of $n_m$ segments, and each point of the path carries $x^{c-1}$ times more segments (Hammouda 2012,
eqs. 11–19):

$$
P_B(q) = \frac{c(c+1)}{2}\,2\int_0^1 (1-x)\,x^{c-1}\,e^{-U_B x^{2\nu}}\,\mathrm dx
 = \frac{c(c+1)}{2\nu}\Big[U_B^{-c/2\nu}\,\gamma\!\big(\tfrac{c}{2\nu}, U_B\big)
 - U_B^{-(c+1)/2\nu}\,\gamma\!\big(\tfrac{c+1}{2\nu}, U_B\big)\Big],
$$

$$
U_B = \frac{q^2a^2n_m^{2\nu}}{6} = \frac{(2\nu + c)(2\nu + c + 1)}{6}\,q^2R_{gB}^2,\qquad
R_{gB}^2 = \frac{a^2n_m^{2\nu}}{(2\nu+c)(2\nu+c+1)} ,
$$

with the lower incomplete gamma function $\gamma$; $I(q) = I_0P_B(q)$, $P_B(0) = 1$.

**Radius of gyration.** The parameter $R_g$ of the function is Hammouda's $R_{gB}$ (eq. 23), which omits the
normalisation $c(c+1)/2$ of the weight $x^{c-1}(1-x)$. The Guinier expansion of $P_B$ gives the true radius of
gyration

$$
P_B \simeq 1 - \frac{q^2R_g^2}{3},\qquad R_g^2 = \frac{c(c+1)}{2}\,R_{gB}^2 ,
$$

so $R_g = R_{gB}$ only for the linear chain ($c = 1$); for $c = 2$ the true $R_g$ is $\sqrt3\,R_{gB}$ (checked
numerically for several $\nu$). Fitted values of the parameter have to be converted with this factor.

**Large q.** $P_B \simeq \frac{c(c+1)}{2\nu}\,\Gamma(c/2\nu)\,U_B^{-c/2\nu} \propto q^{-c/\nu}$: the mass-fractal
dimension $d_t = c\,d_m = c/\nu$ of the whole molecule (eq. 13). With $\nu = 1/2$, $c = 2$ the slope is −4, i.e. the
model does not reproduce the $q^{-2}$ of the Gaussian branches at the largest $q$ (the paper adds a second length
scale for this, eq. 35, which is not implemented).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `Rg` | R_gB of Hammouda's eq. 23 (the true radius of gyration only for c = 1, see below) | nm | 10 | [0, ∞) |
| 1 | `vm` | Flory exponent ν of the minimum path (1/2 θ-solvent, 0.588 good solvent) | – | 0.588 | (0, ∞) |
| 2 | `c` | scaling exponent c (n_t = n_m^c; 1 linear chain, larger: more branched) | – | 1.5 | (0, ∞) |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_fract_branched_polym_plot.svg
:alt: plot of ff_fract_branched_polym
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `c`.

:::{figure} fig/ff_fract_branched_polym_kratky.svg
:alt: Kratky plot (qR_g)²I/I(0) against qR_g with the true R_g² = c(c+1)R_gB²/2, ν = 1/2
:width: 560px

Kratky plot (qR_g)²I/I(0) against qR_g with the true R_g² = c(c+1)R_gB²/2, ν = 1/2: c = 1 is the Debye function; the maximum of branched molecules grows with c.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 13.69 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.546 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_fract_branched_polym")
p = f.defaults()[:4]  # [Rg, vm, c, I0] = [10, 0.588, 1.5, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- The parameter R_g is R_gB of Hammouda's eq. 23; the true radius of gyration is R_g·√(c(c+1)/2). Not changed in the code, to keep fitted values comparable with the paper.
- For c = 1 the function equals `ff_generalized_gaussian_coil`.
- Only the single-length-scale model (eq. 17) is implemented; no amplitude or volume function (`_f`, `_v` return 0).
- Port notes: C before 2026-11-18: Guinier for q Rg < 0.01 (c_compat), all digits lost above

## History

- 2026-11-18: the C code used exp(−q²R_g²/3) for qR_g < 0.01 and Γ − Γ_inc above, which lost all digits at small q; now a series of u^{−a}γ(a, u) for small u (exact for all q).
- 2026-12-18: header text rewritten (meaning of R_g, ranges).

## References

1. Hammouda, B. (2012). Small-angle scattering from branched polymers. Macromol. Theory Simul. 21, 372–381. [doi:10.1002/mats.201100111](https://doi.org/10.1002/mats.201100111)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_generalized_gaussian_coil`, {ref}`ff_fract_hyperbranched_polym`, {ref}`ff_f_funct_homo_polym`, {ref}`ff_ideal_dendrimer`
