```{raw} latex
\clearpage
```

(sq_hard_sphere__py_)=
# Hard spheres, Percus–Yevick

`sq_hard_sphere__py_` · structure factor · plugin `hard_spheres`

| | |
|---|---|
| **Function** | `sasfit_sq_hard_sphere__py_` |
| **Type** | structure factor |
| **Plugin** | `hard_spheres` |
| **SASfit menu** | 3D Hard Sphere (PY) (group `sq_plugins_hard_sphere`, header `sasfit_hard_spheres.h`) |
| **C source** | `src/plugins/hard_spheres/sasfit_sq_hard_sphere__py_.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Structure factor of a fluid of hard spheres of radius $R$ at volume fraction $\eta$, from the analytic solution of
the Ornstein–Zernike equation with the Percus–Yevick closure. It is the standard model for excluded-volume
interactions of compact particles and the reference for the other hard-sphere approximations of the plugin.
Note that here $\eta$ is a volume fraction, not a scattering length density.

## Sketch

:::{image} fig/sq_hard_sphere__py__sketch.svg
:alt: sketch of Hard spheres, Percus–Yevick
:width: 360px
:::

## Mathematics

With $A = 2qR$ and the volume fraction $\eta$,

$$
S(q) = \frac{1}{1 + 24\,\eta\, G(A)/A},
$$

$$
\begin{aligned}
G(A) ={}& \alpha\,\frac{\sin A - A\cos A}{A^2} + \beta\,\frac{2A\sin A + (2-A^2)\cos A - 2}{A^3} \\
&+ \gamma\,\frac{-A^4\cos A + 4\left[(3A^2-6)\cos A + (A^3-6A)\sin A + 6\right]}{A^5},
\end{aligned}
$$

$$
\alpha = \frac{(1+2\eta)^2}{(1-\eta)^4}, \qquad
\beta = -\frac{6\eta\,(1+\eta/2)^2}{(1-\eta)^4}, \qquad
\gamma = \frac{\eta\,\alpha}{2}.
$$

The forward value is the reduced isothermal compressibility of the PY fluid,

$$
S(0) = \frac{(1-\eta)^4}{(1+2\eta)^2},
$$

and the main peak lies near $q^* \approx 2\pi/(2R)$, moving to larger $q$ and growing with $\eta$.

**Interaction.** The pair potential and its Mayer function are, with the contact distance $\sigma = 2R$,

$$
U(r) = \begin{cases} \infty, & r < \sigma \\ 0, & r \ge \sigma \end{cases}, \qquad
f(r) = e^{-U(r)/k_BT} - 1 = \begin{cases} -1, & r < \sigma \\ 0, & r \ge \sigma \end{cases},
$$

so the second virial coefficient is $B_2 = -2\pi\int_0^\infty f(r)\,r^2\,\mathrm dr = \tfrac{2\pi}{3}\sigma^3 = 4V_{\mathrm{HS}}$.
The pair distribution function $g(r)$ is 0 inside the core and jumps at contact to the PY value

$$
g(\sigma^+) = \frac{1 + \eta/2}{(1-\eta)^2}
$$

(the virial route gives the PY pressure $\beta P/n = 1 + 4\eta\, g(\sigma^+)$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | hard-sphere (interaction) radius; contact distance 2R | nm | 50 | [0, ∞) |
| 1 | `eta` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_hard_sphere__py__plot.svg
:alt: plot of sq_hard_sphere__py_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta`.

## Interaction potential and pair correlation

:::{image} fig/sq_hard_sphere__py__pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.209 | isothermal compressibility |
| main peak position q* | 0.06099 |  |
| main peak height S(q*) | 1.243 |  |
| second virial coefficient B₂ | 2.094e+06 | −2π ∫ f(r) r² dr |
| contact value g(100+) | 1.719 | analytic |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_hard_sphere__py_")
p = f.defaults()[:2]  # [R, eta] = [50, 0.2]
q = np.linspace(0, 0.3, 200)
S = f.intensity(q, p)
```

## Notes

- Use the interaction radius, which may be larger than the particle radius of the form factor (stabiliser layer, electrostatic double layer). For polydisperse or anisotropic particles use the decoupling or local monodisperse approximation in SASfit.
- The PY solution is accurate up to η ≈ 0.4; close to freezing (η ≈ 0.49) it underestimates the peak height. Compare with the Carnahan–Starling-based variants of the plugin.
- G(A)/A is evaluated with the kernels (sin A − A cos A)/A³ etc., which use their Taylor series for A < 1 (C and port).
- Port notes: Percus-Yevick

## History

- 2026-12-12 (C and port): the closed form cancels as 1/A⁵ and was used down to A = 2qR = 10⁻⁶ (below, a Taylor series): S(q) was wrong for 10⁻⁶ < A ≲ 0.05, e.g. 0.67 instead of 0.209 at A = 3·10⁻³, η = 0.2. Now kernels with Taylor series for A < 1; this also repairs the hard-shell and Verlet–Weis variants, which call the PY function.

## References

1. Percus, J. K. & Yevick, G. J. (1958). Analysis of classical statistical mechanics by means of collective coordinates. Phys. Rev. 110, 1–13. [doi:10.1103/PhysRev.110.1](https://doi.org/10.1103/PhysRev.110.1)
2. Wertheim, M. S. (1963). Exact solution of the Percus-Yevick integral equation for hard spheres. Phys. Rev. Lett. 10, 321–323. [doi:10.1103/PhysRevLett.10.321](https://doi.org/10.1103/PhysRevLett.10.321)
3. Thiele, E. (1963). Equation of state for hard spheres. J. Chem. Phys. 39, 474–479. [doi:10.1063/1.1734272](https://doi.org/10.1063/1.1734272)
4. Kinning, D. J. & Thomas, E. L. (1984). Hard-sphere interactions between spherical domains in diblock copolymers. Macromolecules 17, 1712–1718. [doi:10.1021/ma00139a013](https://doi.org/10.1021/ma00139a013)
5. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
6. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_hard_sphere__cs_`, {ref}`sq_hard_sphere__mv_`, {ref}`sq_hard_sphere__gh_`, {ref}`sq_sticky_hard_sphere`, {ref}`ff_sphere`, {ref}`sq_square_well_potential`, {ref}`sq_RMSA`, {ref}`sq_one_yukawa`, {ref}`sq_hard_sphere_hard_shell_py`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_sticky_hard_sphere` tends to {ref}`sq_hard_sphere__py_` for τ → ∞.
- {ref}`sq_square_well_potential` with depth 0 is not exactly {ref}`sq_hard_sphere__py_`: the Sharma–Sharma approximation is 1.6 % off in S(0) (same in sasmodels' squarewell).
- {ref}`sq_RMSA` for zero charge is {ref}`sq_hard_sphere__py_` (the MSA of hard spheres is PY).
- {ref}`sq_one_yukawa` with K → 0 is {ref}`sq_hard_sphere__py_`: up to 5·10⁻⁴ (median 7·10⁻⁵) at |K| = 10⁻⁴, the smallest value the code accepts.
- {ref}`sq_hard_sphere_hard_shell_py` with ΔR = 0 is {ref}`sq_hard_sphere__py_`.

The same model in other packages:

- SasView `hardsphere`: same model
- mixscatter `PercusYevick`: same (10⁻⁶)
- Jscatter `sf.PercusYevick`: same; Jscatter loses digits at small q (10⁻⁴ at qσ ≈ 0.2, more below qσ ≈ 3·10⁻³)
- pyOZsolver HardSphere, Percus-Yevick closure: the numerical solution agrees within 5·10⁻⁴ (grid)
