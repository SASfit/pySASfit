```{raw} latex
\clearpage
```

(sq_square_well_nonlin_orpa)=
# Square-well potential, nonlinear ORPA

`sq_square_well_nonlin_orpa` · structure factor · plugin `hs_plus_shoulder_or_well`

| | |
|---|---|
| **Function** | `sasfit_sq_square_well_nonlin_orpa` |
| **Type** | structure factor |
| **Plugin** | `hs_plus_shoulder_or_well` |
| **SASfit menu** | Square Well (nonlin. ORPA) (group `sq_plugins_sticky_hard_sphere`, header `sasfit_hs_plus_shoulder_or_well.h`) |
| **C source** | `src/plugins/hs_plus_shoulder_or_well/sasfit_sq_squarewell_nonlinear_orpa.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06. |

## Description

Square-well fluid in the nonlinear optimised random-phase approximation (ORPA) of Pini, Parola and Reatto: the
direct correlation function is the PY hard-sphere one plus the Mayer function of the well, plus a cubic polynomial
inside the core whose four coefficients are fitted numerically so that $g(r)$ vanishes inside the core. More
accurate than the analytic closures for narrow, deep wells, at the cost of a small nonlinear solve per parameter
set.

## Sketch

:::{image} fig/sq_square_well_nonlin_orpa_sketch.svg
:alt: sketch of Square-well potential, nonlinear ORPA
:width: 360px
:::

## Mathematics

In reduced units ($\sigma = 2R_{HS} = 1$, $k = q\sigma$, $\rho^* = 6\phi/\pi$)

$$
S(q) = \frac{1}{1 - \rho^*\,\hat c(k)}, \qquad
\hat c(k) = \hat c_{\mathrm{PY}}(k;\phi) + \hat c_1(k) + \sum_{j=0}^{3} u_j\,\hat P_j(k),
$$

with $\hat c_1$ the transform of the Mayer function $e^{\varepsilon/k_BT} - 1$ on $1 < r < \lambda$ (as in the
[Zepeda-López](sq_square_well_zepeda_lopez.md) model) and $\hat P_j$ the transforms of $r^j$ on $r < 1$,

$$
\hat P_j(k) = 4\pi\int_0^1 r^{j+2}\,\frac{\sin kr}{kr}\,\mathrm dr .
$$

The coefficients $u_j$ enforce the core condition $h(r) = g(r) - 1 = -1$ for $r < 1$ in the projected form

$$
\frac{1}{2\pi^2}\int_0^\infty k^2\,\hat P_j(k)\,\frac{\hat c(k)}{1 - \rho^*\hat c(k)}\,\mathrm dk = -\hat P_j(0),
\qquad j = 0,\dots,3,
$$

solved by Newton–Powell iteration on a $k$ grid ($k \le 60$, 6000 points) with a continuation in the well depth
from $\varepsilon/k_BT = 0.05$ in 15 steps.

**Interaction.** Square well, $U = \infty$ ($r < \sigma$), $-\varepsilon$ ($\sigma < r < \lambda\sigma$), 0 beyond;
$B_2 = \tfrac{2\pi\sigma^3}{3}[1 - (e^{\varepsilon/k_BT} - 1)(\lambda^3 - 1)]$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RHS` | hard-sphere radius; contact distance σ = 2·RHS | nm | 50 | [0, ∞) |
| 1 | `fp` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |
| 2 | `epsi/kT` | well depth ε/k_BT (> 0 attractive) | – | 0.5 | (-∞, ∞) |
| 3 | `lambda` | relative range of the well, λ > 1 | – | 1.5 | (1, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_square_well_nonlin_orpa_plot.svg
:alt: plot of sq_square_well_nonlin_orpa
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsi/kT`.

## Interaction potential and pair correlation

:::{image} fig/sq_square_well_nonlin_orpa_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.656 | isothermal compressibility |
| main peak position q* | 0.06087 |  |
| main peak height S(q*) | 1.41 |  |
| second virial coefficient B₂ | -1.132e+06 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_square_well_nonlin_orpa")
p = f.defaults()[:4]  # [RHS, fp, epsi/kT, lambda] = [50, 0.2, 0.5, 1.5]
q = np.linspace(0, 0.2, 200)
S = f.intensity(q, p)
```

## Notes

- If the continuation fails (close to the spinodal or for very deep wells) the C function reports "did not converge" and the port raises an error.
- The solution is cached per (φ, λ, ε): a fit varying only RHS does not repeat the solve.
- The C cache of the last solution is thread-local (since 2026-12-13; before a plain static shared between threads), the port's cache is protected by a lock; both may be evaluated in parallel.
- The spinodal lies at ε/k_BT ≈ 0.72 for φ = 0.2, λ = 1.5; beyond it the solver may still converge but S(q) has a pole and negative values. As Pini, Parola & Reatto state, the theory has no solution inside the liquid–vapour coexistence region: a converged solve is not necessarily physical, check S(q) ≥ 0.
- Validation noted in the SASfit header and in pyOZsolver (pysasfit.oz.orpaWrapper): for λ = 1.5 the breakdown into negative S(q) at low density (η = 0.08) lies close to the simulated critical temperature T*_c = 1.218, i.e. ε/k_BT_c = 0.821 (Sastre 2019). Against pyOZsolver's numerical square-well + PY solution (φ = 0.15, ε/k_BT = 0.5, well width 0.3σ) ORPA deviates by 0.057 at most (mean 0.013), the Sharma–Sharma formula by 0.33 (mean 0.10).
- pyOZsolver offers the same model as an analytic reference (pysasfit.oz.orpaWrapper.orpa_compute, Python port or the stand-alone C library liborpa built from extern/oz/orpa_c_source).
- The core condition is imposed on four moments (r⁰…r³) only, so g(r) inside the core is small but not exactly zero (g(r) panel); compare the much larger violations of the analytic closures.
- Port notes: Pini-Parola-Reatto nonlinear ORPA; the self-consistency equations are solved with MINPACK hybr (C: GSL hybrids, residual 1e-8), hence rtol 1e-6. C fix 2026-11-27: the convergence flag was an uninitialised local variable for cached parameters (now static)

## References

1. Pini, D., Parola, A. & Reatto, L. (2002). A simple approximation for fluids with narrow attractive potentials. Mol. Phys. 100, 1507. arXiv:cond-mat/0109311. [doi:10.1080/00268970110109736](https://doi.org/10.1080/00268970110109736)
2. Sastre, F. (2019). Critical temperature determination on a square-well fluid using an adaptation of the microcanonical-ensemble computer simulation method. Mol. Phys. arXiv:1810.09816. [doi:10.1080/00268976.2019.1593534](https://doi.org/10.1080/00268976.2019.1593534)
3. Zepeda-López, J. B., Torres-Carbajal, A., Ramírez-González, P. E. & Medina-Noyola, M. (2019). Analytical treatment of the structure and thermodynamics of the square-well fluid. arXiv:1906.09894. [link](https://arxiv.org/abs/1906.09894)
4. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_square_well_zepeda_lopez`, {ref}`sq_square_well_potential`, {ref}`sq_two_piecewise_constant`
