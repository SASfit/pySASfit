```{raw} latex
\clearpage
```

(sq_square_well_potential)=
# Square-well potential (Sharma & Sharma)

`sq_square_well_potential` · structure factor · plugin `hs_plus_shoulder_or_well`

| | |
|---|---|
| **Function** | `sasfit_sq_square_well_potential` |
| **Type** | structure factor |
| **Plugin** | `hs_plus_shoulder_or_well` |
| **SASfit menu** | Square Well Potential (group `sq_plugins_sticky_hard_sphere`, header `sasfit_hs_plus_shoulder_or_well.h`) |
| **C source** | `src/plugins/hs_plus_shoulder_or_well/sasfit_sq_square_well_potential.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-08. |

## Description

Structure factor of hard spheres with an attractive square well of depth $\varepsilon$ and range $\lambda\sigma$,
in the closure of Sharma and Sharma: a hard-sphere direct correlation function inside the core and
$c(r) = \varepsilon/k_BT$ (random-phase / mean-spherical tail) in the well. Analytic and fast; adequate for weak
attraction ($\varepsilon \lesssim k_BT$).

## Sketch

:::{image} fig/sq_square_well_potential_sketch.svg
:alt: sketch of Square-well potential (Sharma & Sharma)
:width: 360px
:::

## Mathematics

With $\sigma = 2R_{HS}$, $k = q\sigma$ and the volume fraction $\phi$,

$$
S(q) = \frac{1}{1 - C(k)}, \qquad
C(k) = -24\phi\left[\alpha f_2(k) + \beta f_3(k) + \gamma f_5(k)
- \frac{\varepsilon}{k_BT}\left(\lambda^3 f_2(\lambda k) - f_2(k)\right)\right],
$$

$$
\alpha = \frac{(1+2\phi)^2 + \phi^3(\phi - 4)}{(1-\phi)^4}, \qquad
\beta = -\frac{\phi}{3}\,\frac{18 + 20\phi - 12\phi^2 + \phi^4}{(1-\phi)^4}, \qquad \gamma = \frac{\phi\alpha}{2}.
$$

$C(k) = n\hat c(q)$ is the transform of

$$
c(r) = \begin{cases} -\left[\alpha + \beta\,\dfrac{r}{\sigma} + \gamma\left(\dfrac{r}{\sigma}\right)^3\right], & r < \sigma \\[6pt]
\varepsilon/k_BT, & \sigma < r < \lambda\sigma \\ 0, & r > \lambda\sigma . \end{cases}
$$

The hard-sphere coefficients differ from the PY ones; for $\varepsilon = 0$ they give exactly the Carnahan–Starling
compressibility, $S(0) = (1-\phi)^4/(1 + 4\phi + 4\phi^2 - 4\phi^3 + \phi^4)$. In general

$$
\frac{1}{S(0)} = 1 + 24\phi\left[\frac{\alpha}{3} + \frac{\beta}{4} + \frac{\gamma}{6}
- \frac{\varepsilon}{k_BT}\,\frac{\lambda^3 - 1}{3}\right],
$$

and $S(0)$ diverges at the spinodal of the model.

The Fourier transforms of the polynomial pieces of $c(r)$ inside the core are written with the kernels

$$
f_1(k) = \frac{1-\cos k}{k^2}, \quad f_2(k) = \frac{\sin k - k\cos k}{k^3}, \quad
f_3(k) = \frac{2k\sin k - (k^2-2)\cos k - 2}{k^4},
$$

$$
f_5(k) = \frac{(4k^3 - 24k)\sin k - (k^4 - 12k^2 + 24)\cos k + 24}{k^6},
$$

with $f_1(0) = \tfrac12$, $f_2(0) = \tfrac13$, $f_3(0) = \tfrac14$, $f_5(0) = \tfrac16$ (evaluated from their Taylor
series for $k < 1$).

**Interaction.**

$$
U(r) = \begin{cases} \infty, & r < \sigma \\ -\varepsilon, & \sigma < r < \lambda\sigma \\ 0, & r > \lambda\sigma, \end{cases}
\qquad
B_2 = \frac{2\pi\sigma^3}{3}\left[1 - \left(e^{\varepsilon/k_BT} - 1\right)(\lambda^3 - 1)\right].
$$

The closure linearises the Mayer function of the well ($e^{\varepsilon/k_BT} - 1 \approx \varepsilon/k_BT$); the
[Zepeda-López](sq_square_well_zepeda_lopez.md) variant keeps the full Mayer function.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RHS` | hard-sphere radius; contact distance σ = 2·RHS | nm | 50 | [0, ∞) |
| 1 | `fp` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |
| 2 | `epsi/kT` | well depth ε/k_BT (> 0 attractive well, < 0 repulsive shoulder) | – | 0.5 | (-∞, ∞) |
| 3 | `lambda` | relative range of the well, λ > 1; well width Δ = 2·RHS·(λ − 1) | – | 1.5 | (1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_square_well_potential_plot.svg
:alt: plot of sq_square_well_potential
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsi/kT`.

## Interaction potential and pair correlation

:::{image} fig/sq_square_well_potential_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.3558 | isothermal compressibility |
| main peak position q* | 0.06047 |  |
| main peak height S(q*) | 1.545 |  |
| second virial coefficient B₂ | -1.132e+06 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_square_well_potential")
p = f.defaults()[:4]  # [RHS, fp, epsi/kT, lambda] = [50, 0.2, 0.5, 1.5]
q = np.linspace(0, 0.2, 200)
S = f.intensity(q, p)
```

## Notes

- Negative ε/k_BT gives a repulsive square shoulder.
- Near the spinodal (1 − C(0) → 0) S(q) diverges at small q; beyond it the model is unphysical (negative S(0)).
- The closure fixes c(r) inside the core to the hard-sphere form, so g(r) is not zero inside the core (g(r) panel); the error grows with the well depth.
- Port notes: Sharma & Sharma MSA; kernels with small-q series (C 2026-12-12)

## History

- 2026-12-12 (C and port): written with the kernels f₂, f₃, f₅ (the closed form cancelled as 1/k⁶: S(q) was wrong for qσ ≲ 0.1 and undefined at q = 0).

## References

1. Sharma, R. V. & Sharma, K. C. (1977). The structure factor and the transport properties of dense fluids having molecules with square well potential, a possible generalization. Physica A 89, 213–218. [doi:10.1016/0378-4371(77)90151-0](https://doi.org/10.1016/0378-4371(77)90151-0)
2. Zepeda-López, J. B., Torres-Carbajal, A., Ramírez-González, P. E. & Medina-Noyola, M. (2019). Analytical treatment of the structure and thermodynamics of the square-well fluid. arXiv:1906.09894. [link](https://arxiv.org/abs/1906.09894)
3. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_square_well_zepeda_lopez`, {ref}`sq_square_well_nonlin_orpa`, {ref}`sq_square_well_potential_2`, {ref}`sq_thin_square_well_potential`, {ref}`sq_two_piecewise_constant`, {ref}`sq_hard_sphere__py_`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_square_well_potential` with depth 0 is not exactly {ref}`sq_hard_sphere__py_`: the Sharma–Sharma approximation is 1.6 % off in S(0) (same in sasmodels' squarewell).

The same model in other packages:

- SasView `squarewell`: same model
