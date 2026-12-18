```{raw} latex
\clearpage
```

(ff_f_funct_homo_polym)=
# Randomly branched f-functional polycondensate (cascade theory)

`ff_f_funct_homo_polym` · form factor · plugin `hyperbranched_polymer`

| | |
|---|---|
| **Function** | `sasfit_ff_f_funct_homo_polym` |
| **Type** | form factor |
| **Plugin** | `hyperbranched_polymer` |
| **SASfit menu** | f-funct. homopolymer (group `ff_polymer_branched`, header `sasfit_hyperbranched_polymer.h`) |
| **C source** | `src/plugins/hyperbranched_polymer/sasfit_ff_f_funct_homo_polym.c` |
| **Python port** | `pysasfit.studio.ports.hyperbranched` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Randomly branched molecules from the polycondensation of $f$-functional monomers below the gel point, z-averaged
over the very broad molecular weight distribution (Flory–Stockmayer statistics, cascade theory of Gordon; Kajiwara,
Burchard & Gordon 1970). $\alpha$ is the extent of reaction, $\sigma$ the root-mean-square length of one link.

## Sketch

:::{image} fig/ff_f_funct_homo_polym_sketch.svg
:alt: sketch of Randomly branched f-functional polycondensate (cascade theory)
:width: 360px
:::

## Mathematics

With $\varphi = e^{-q^2\sigma^2/6}$ (the Fourier transform of one Gaussian link) the cascade theory gives the exact
z-average particle scattering factor and radius of gyration (Kajiwara, Burchard & Gordon 1970, eqs. 17, 20;
Burchard 1983, eqs. C.28–C.30):

$$
\textbf{type 1:}\quad \frac{I}{I_0} = \frac{1 + \alpha\varphi}{1 - \alpha(f-1)\varphi}\cdot
\frac{1 - \alpha(f-1)}{1 + \alpha},\qquad
\langle S^2\rangle_z = \frac{\sigma^2 f\alpha}{2(1+\alpha)\big(1 - \alpha(f-1)\big)},
$$

the sum $1 + f\alpha\sum_{n\ge0}[\alpha(f-1)]^n\varphi^{n+1}$ over the paths of $n+1$ links, divided by the
weight-average degree of polymerisation $DP_w = (1+\alpha)/(1-\alpha(f-1))$ (Stockmayer). It diverges at the gel
point $\alpha_c = 1/(f-1)$. The units are point scatterers: at large $q$ only their self term survives,
$I \to I_0/DP_w = I_0(1-\alpha(f-1))/(1+\alpha)$ (plateau in the plot).

$$
\textbf{type 0:}\quad \frac{I}{I_0} = \frac{1}{1 + q^2\langle S^2\rangle_z/3},
$$

Zimm's form, a straight line in the Zimm plot, which type 1 follows closely as long as $q\sigma \lesssim 1$.

**Types 2 and 3** are SASfit's variants for excluded volume, an average of the Gaussian-like factor of a path of
$n$ units with $\langle r^2\rangle \propto n^{2\nu}$ ($\nu = 0.588$) over an exponential path-length distribution,
$\alpha_s = \alpha(1-f)$:

$$
\frac{I}{I_0} = \int_0^\infty (1-\alpha_s)\,e^{-(1-\alpha_s)n}\,
\exp\!\Big(-\frac{(q\sigma)^2 n^{2\nu}}{6}\Big)\,\mathrm dn \quad (\text{type 2}),
$$

type 3 with $n^{2.18\nu}$ and the denominator 6.2.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `sigma` | rms length σ of one link (bond between two connected units) | nm | 1 | (0, ∞) |
| 1 | `f` | functionality f of the monomers | – | 3 | (1, ∞) |
| 2 | `alpha` | extent of reaction α (fraction of reacted groups) | – | 0.2 | [0, 1/(f−1)) |
| 3 | `I0` | forward scattering I(q = 0) | [I] | 1 | (-∞, ∞) |
| 4 | `type` | type: 0 Zimm form, 1 cascade theory (exact), 2, 3 excluded-volume variants | – | 1 | 0 … 3 |

Conditions between parameters (checked before evaluation):

- error if `alpha*(f-1) >= 1 (gel point)`
- error if `f < (1 + alpha)/alpha`
- error if `alpha < 1/(f - 1)`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_f_funct_homo_polym_plot.svg
:alt: plot of ff_f_funct_homo_polym
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `alpha`.

:::{figure} fig/ff_f_funct_homo_polym_zimm.svg
:alt: Zimm plot I₀/I against (qσ)² for the four types (σ = 1, f = 3, α = 0.2)
:width: 560px

Zimm plot I₀/I against (qσ)² for the four types (σ = 1, f = 3, α = 0.2): type 0 is the straight line with the exact initial slope of type 1.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 0.6455 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -0.02967 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_f_funct_homo_polym")
p = f.defaults()[:5]  # [sigma, f, alpha, I0, type] = [1, 3, 0.2, 1, 1]
q = np.logspace(-2, 1.48, 200)
I = f.intensity(q, p)
```

## Notes

- The scattering is the z-average over all molecules of the polycondensate; I₀ is proportional to the weight-average molar mass.
- Types 2 and 3 are not from the cited papers; their path-length distribution does not diverge at the gel point.
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-24: types 2 and 3 were not multiplied by I₀.
- 2026-12-18: types 0 and 1 used ⟨S²⟩ = σ²/(2(1 − α(f−1))) instead of the z-average of the cascade theory, and type 1 lacked the self term of the units (I ∝ φ'(1−α(f−1))/(1−α(f−1)φ') with φ' = exp(−q²⟨S²⟩/6)); now eqs. C.28–C.30 of Burchard (1983). The C code wrote q into the caller's p[MAXPAR−1] (types 2, 3): now a local copy.

## References

1. Kajiwara, K., Burchard, W. & Gordon, M. (1970). Angular distribution of Rayleigh scattering from randomly branched polycondensates. Br. Polym. J. 2, 110–115. [doi:10.1002/pi.4980020203](https://doi.org/10.1002/pi.4980020203)
2. Burchard, W. (1983). Static and dynamic light scattering from branched polymers and biopolymers. Adv. Polym. Sci. 48, 1–124 (section C.2). [doi:10.1007/3-540-12030-0_1](https://doi.org/10.1007/3-540-12030-0_1)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_fract_hyperbranched_polym`, {ref}`ff_ideal_dendrimer`, {ref}`ff_polydispersestar`
