```{raw} latex
\clearpage
```

(sq_hard_sphere__lhr_)=
# Hard spheres, rational-function approximation (López de Haro–Robles)

`sq_hard_sphere__lhr_` · structure factor · plugin `hard_spheres`

| | |
|---|---|
| **Function** | `sasfit_sq_hard_sphere__lhr_` |
| **Type** | structure factor |
| **Plugin** | `hard_spheres` |
| **SASfit menu** | 3D Hard Sphere (LHR) (group `sq_plugins_hard_sphere`, header `sasfit_hard_spheres.h`) |
| **C source** | `src/plugins/hard_spheres/sasfit_sq_hard_sphere__lhr_.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06. |

## Description

Structure factor of a fluid of hard spheres of radius $R$ at volume fraction $\eta$ in the rational-function
approximation (RFA) of Yuste and Santos, made thermodynamically consistent with the López de Haro–Robles (LHR) equation of state:
$S(0)$ and the contact value $g(2R^+)$ follow exactly from that equation of state. It improves on Percus–Yevick
at high volume fractions (peak height, phase of the oscillations) at the same cost.

## Sketch

:::{image} fig/sq_hard_sphere__lhr__sketch.svg
:alt: sketch of Hard spheres, rational-function approximation (López de Haro–Robles)
:width: 360px
:::

## Mathematics

The rational-function approximation (RFA) of Yuste and Santos constructs $g(r)$ of the hard-sphere fluid from its
Laplace transform. With $\sigma = 2R$ and $t$ the Laplace variable in units of $1/\sigma$,

$$
G(t) = \frac{t}{12\eta}\,\frac{1}{1 - e^{t}\,\Phi(t)}, \qquad
\Phi(t) = \frac{1 + S_1 t + S_2 t^2 + S_3 t^3 + S_4 t^4}{1 + L_1 t + L_2 t^2},
$$

and the structure factor follows on the imaginary axis $t = \mathrm i\,q\sigma$:

$$
S(q) = 1 - 24\,\eta\;\mathrm{Re}\!\left[\frac{t^2 G(t) - 1}{t^3}\right]_{t = \mathrm i q\sigma}.
$$

The six coefficients are fixed by the exact low-$t$ behaviour of $G$ (four conditions) and by two thermodynamic
inputs: the compressibility factor $Z = \beta P/n$ of an equation of state (through the contact value
$g(\sigma^+) = (Z-1)/(4\eta)$) and the consistent isothermal compressibility

$$
\chi = S(0) = \left[\frac{\mathrm d(\eta Z)}{\mathrm d\eta}\right]^{-1}.
$$

This gives

$$
S_4 = \frac{1-\eta}{36\,\eta\,(Z - \tfrac13)}\left[1 - \sqrt{1 + \frac{Z - \tfrac13}{Z - Z_{\mathrm{PY}}}
\left(\frac{\chi}{\chi_{\mathrm{PY}}} - 1\right)}\,\right], \qquad L_2 = -3\,(Z-1)\,S_4,
$$

$$
\begin{aligned}
L_1 &= \frac{\eta + 12\eta L_2 + 2 - 24\eta S_4}{2(1+2\eta)}, &
S_1 &= \frac{3\eta\,(-1 + 4L_2 - 8S_4)}{2(1+2\eta)}, \\
S_2 &= -\frac{1 - \eta + 8\eta L_2 - 2L_2 - 24\eta S_4}{2(1+2\eta)}, &
S_3 &= \frac{2\eta - \eta^2 + 12\eta^2 L_2 - 12\eta L_2 - 1 - 72\eta^2 S_4}{12\,\eta\,(1+2\eta)},
\end{aligned}
$$

with the Percus–Yevick values $Z_{\mathrm{PY}} = (1+2\eta+3\eta^2)/(1-\eta)^2$ and
$\chi_{\mathrm{PY}} = (1-\eta)^4/(1+2\eta)^2$. For $S_4 = L_2 = 0$ the RFA reduces to the PY solution. The physical
root requires $\chi \ge \chi_{\mathrm{PY}}$, which holds for the usual equations of state up to beyond freezing.

**Equation of state of this variant.**

the equation of state of López de Haro and Robles (LHR),

$$
Z_{\mathrm{LHR}} = \frac{1 + 0.153555\,\eta - 0.428376\,\eta^2 - 2.7987\,\eta^3 - 0.317417\,\eta^4
- 0.105806\,\eta^5}{1 - 3.84644\,\eta + 4.9574\,\eta^2 - 2.16386\,\eta^3} .
$$

It was built to reproduce the first eight virial coefficients of the Carnahan–Starling equation of state
($1, 4, 10, 18, 28, 40, 54, 70$, up to the rounding of the printed coefficients) and to diverge at random
close packing (pole at $\eta_{\mathrm{rcp}} = 0.6504$). It agrees with
Carnahan–Starling to better than 0.05 % up to $\eta = 0.4$ and lies 0.4 % above it at freezing ($\eta = 0.49$).
With this equation of state the RFA has a physical solution only up to $\eta = 0.5684$, identified with a glass
transition (López de Haro & Robles 2004).


**Interaction.** Hard spheres, $U(r) = \infty$ for $r < \sigma$ and 0 otherwise; $f(r) = -1$ inside the core,
$B_2 = 2\pi\sigma^3/3 = 4V_{\mathrm{HS}}$. The RFA reproduces the contact value of the chosen equation of state
exactly, $g(\sigma^+) = (Z-1)/(4\eta)$ (marked in the $g(r)$ panel).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | hard-sphere (interaction) radius; contact distance 2R | nm | 50 | [0, ∞) |
| 1 | `eta` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_hard_sphere__lhr__plot.svg
:alt: plot of sq_hard_sphere__lhr_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta`.

## Interaction potential and pair correlation

:::{image} fig/sq_hard_sphere__lhr__pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.2123 | isothermal compressibility |
| main peak position q* | 0.06114 |  |
| main peak height S(q*) | 1.242 |  |
| second virial coefficient B₂ | 2.094e+06 | −2π ∫ f(r) r² dr |
| contact value g(100+) | 1.758 | analytic |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_hard_sphere__lhr_")
p = f.defaults()[:2]  # [R, eta] = [50, 0.2]
q = np.linspace(0, 0.3, 200)
S = f.intensity(q, p)
```

## Notes

- Same parameters as the PY structure factor; use the interaction radius (it may exceed the particle radius of the form factor).
- The C code differentiates Z(η) numerically (central difference, h = 10⁻⁸), the Python port with a complex step; they agree to about 10⁻⁷.
- Reentrant since 2026-12-13: the RFA coefficients are kept on the stack (before in the scratch slots param->p[MAXPAR−1…MAXPAR−10] of the caller's parameter set).
- For q·2R < 0.25 the cancelling expression (t²G − 1)/t³ is evaluated with Cauchy's integral formula on |t| = 0.5 (C: 64-point trapezoid rule; port: its Taylor series from the same samples).
- The coefficients are those of Eq. (15) of Robles & López de Haro (2003). López de Haro & Robles (2004) reprint them rounded to four digits, with the η³ coefficient as 2.7981 (a misprint: the 2003 paper has 2.7987, which is also the value implied by the denominator and the Carnahan–Starling virial coefficients).
- Port notes: rational-function approximation (Yuste-Santos) with the LHR equation of state; the C code differentiates Z numerically (h = 1e-8), hence rtol 1e-6

## History

- 2026-12-12 (C): small-q evaluation by Cauchy's integral formula. The closed form cancels as 1/t³ and was used down to q = 0: S(q) was wrong below q·2R ≈ 0.03 (2.6·10³ at q·2R = 10⁻³, −1.8·10¹⁶ at 10⁻⁶, η = 0.2) and undefined at q = 0. The port already used the series.
- 2026-12-13 (C and port): η² coefficient of the numerator corrected to 0.428376 as printed in the 2003 paper (the code had 0.428476, a digit slip). With it the η² term of the series of Z is 10 − 2·10⁻⁵ (was 10 − 1.2·10⁻⁴, Carnahan–Starling: 10); S(q) changes by at most 1.4·10⁻⁴ (η = 0.55).

## References

1. Yuste, S. B. & Santos, A. (1991). Radial distribution function for hard spheres. Phys. Rev. A 43, 5418–5423. [doi:10.1103/PhysRevA.43.5418](https://doi.org/10.1103/PhysRevA.43.5418)
2. Yuste, S. B., López de Haro, M. & Santos, A. (1996). Structure of hard-sphere metastable fluids. Phys. Rev. E 53, 4820–4826. [doi:10.1103/PhysRevE.53.4820](https://doi.org/10.1103/PhysRevE.53.4820)
3. López de Haro, M. & Robles, M. (2004). The structure factor and equation of state of hard-sphere fluids. J. Phys.: Condens. Matter 16, S2089–S2096. [doi:10.1088/0953-8984/16/22/007](https://doi.org/10.1088/0953-8984/16/22/007)
4. Robles, M. & López de Haro, M. (2003). On the liquid-glass transition line in monatomic Lennard-Jones fluids. Europhys. Lett. 62, 56–62. [doi:10.1209/epl/i2003-00362-7](https://doi.org/10.1209/epl/i2003-00362-7)
5. Percus, J. K. & Yevick, G. J. (1958). Analysis of classical statistical mechanics by means of collective coordinates. Phys. Rev. 110, 1–13. [doi:10.1103/PhysRev.110.1](https://doi.org/10.1103/PhysRev.110.1)
6. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
7. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_hard_sphere__py_`, {ref}`sq_hard_sphere__cs_`, {ref}`sq_hard_sphere__mv_`, {ref}`sq_hard_sphere__4_3_`, {ref}`sq_hard_sphere__gh_`
