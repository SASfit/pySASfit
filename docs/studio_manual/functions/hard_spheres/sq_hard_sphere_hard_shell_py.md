```{raw} latex
\clearpage
```

(sq_hard_sphere_hard_shell_py)=
# Hard spheres with a hard shell, Percus–Yevick

`sq_hard_sphere_hard_shell_py` · structure factor · plugin `hard_spheres`

| | |
|---|---|
| **Function** | `sasfit_sq_hard_sphere_hard_shell_py` |
| **Type** | structure factor |
| **Plugin** | `hard_spheres` |
| **SASfit menu** | 3D Hard Sphere Hard Shell (PY) (group `sq_plugins_hard_sphere`, header `sasfit_hard_spheres.h`) |
| **C source** | `src/plugins/hard_spheres/sasfit_sq_hard_sphere_hard_shell_py.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Percus–Yevick structure factor for particles of radius $R$ at volume fraction $\eta$ that interact as hard spheres
of the larger radius $R + \Delta R$ (e.g. a stabilising polymer layer that is invisible in the form factor). The
interaction volume fraction is $\eta\,(1 + \Delta R/R)^3$.

## Sketch

:::{image} fig/sq_hard_sphere_hard_shell_py_sketch.svg
:alt: sketch of Hard spheres with a hard shell, Percus–Yevick
:width: 360px
:::

## Mathematics

$$
S(q) = S_{\mathrm{PY}}\big(q;\; R_{\mathrm{HS}} = R + \Delta R,\; \eta_{\mathrm{HS}} = \eta\,(1 + \Delta R/R)^3\big),
$$

with the Percus–Yevick structure factor of [hard spheres](sq_hard_sphere__py_.md):

$$
S_{\mathrm{PY}}(q) = \frac{1}{1 + 24\,\eta_{\mathrm{HS}}\, G(A)/A}, \qquad A = 2qR_{\mathrm{HS}} .
$$

The number density is that of the cores, $n = \eta/(\tfrac43\pi R^3) = \eta_{\mathrm{HS}}/(\tfrac43\pi R_{\mathrm{HS}}^3)$.

**Interaction.** $U(r) = \infty$ for $r < 2(R + \Delta R)$; $B_2 = \tfrac{2\pi}{3}\,8(R+\Delta R)^3$; the PY contact
value $g(2R_{\mathrm{HS}}^+) = (1 + \eta_{\mathrm{HS}}/2)/(1 - \eta_{\mathrm{HS}})^2$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | particle (core) radius | nm | 50 | [0, ∞) |
| 1 | `eta` | volume fraction of the cores | – | 0.2 | [0, 1), with η(1+ΔR/R)³ < 1 |
| 2 | `Delta R` | thickness of the hard shell; interaction radius R + ΔR | nm | 5 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `effective volume fraction eta (1+Delta_R/R)^3 >= 1`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_hard_sphere_hard_shell_py_plot.svg
:alt: plot of sq_hard_sphere_hard_shell_py
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `Delta R`.

## Interaction potential and pair correlation

:::{image} fig/sq_hard_sphere_hard_shell_py_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.1235 | isothermal compressibility |
| main peak position q* | 0.05679 |  |
| main peak height S(q*) | 1.404 |  |
| second virial coefficient B₂ | 2.787e+06 | −2π ∫ f(r) r² dr |
| contact value g(110+) | 2.104 | analytic |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_hard_sphere_hard_shell_py")
p = f.defaults()[:3]  # [R, eta, Delta R] = [50, 0.2, 5]
q = np.linspace(0, 0.3, 200)
S = f.intensity(q, p)
```

## Notes

- ΔR = 0 is the plain PY structure factor. The C function refuses η(1+ΔR/R)³ ≥ 1 (returns 0 with an error); the port raises an error.
- Useful together with a core–shell form factor whose shell is not contrast-matched only in the interaction (e.g. sterically stabilised colloids in a good solvent).
- Port notes: PY with R+ΔR and eta (1+ΔR/R)^3

## References

1. Percus, J. K. & Yevick, G. J. (1958). Analysis of classical statistical mechanics by means of collective coordinates. Phys. Rev. 110, 1–13. [doi:10.1103/PhysRev.110.1](https://doi.org/10.1103/PhysRev.110.1)
2. Wertheim, M. S. (1963). Exact solution of the Percus-Yevick integral equation for hard spheres. Phys. Rev. Lett. 10, 321–323. [doi:10.1103/PhysRevLett.10.321](https://doi.org/10.1103/PhysRevLett.10.321)
3. Kinning, D. J. & Thomas, E. L. (1984). Hard-sphere interactions between spherical domains in diblock copolymers. Macromolecules 17, 1712–1718. [doi:10.1021/ma00139a013](https://doi.org/10.1021/ma00139a013)
4. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_hard_sphere__py_`, {ref}`sq_sticky_hard_sphere_2`, {ref}`ff_sphere`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_hard_sphere_hard_shell_py` with ΔR = 0 is {ref}`sq_hard_sphere__py_`.
