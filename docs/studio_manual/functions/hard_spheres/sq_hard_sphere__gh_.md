```{raw} latex
\clearpage
```

(sq_hard_sphere__gh_)=
# Hard spheres, Verlet–Weis / Henderson–Grundke

`sq_hard_sphere__gh_` · structure factor · plugin `hard_spheres`

| | |
|---|---|
| **Function** | `sasfit_sq_hard_sphere__gh_` |
| **Type** | structure factor |
| **Plugin** | `hard_spheres` |
| **SASfit menu** | 3D Hard Sphere (GH) (group `sq_plugins_hard_sphere`, header `sasfit_hard_spheres.h`) |
| **C source** | `src/plugins/hard_spheres/sasfit_sq_hard_sphere__gh_.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Structure factor of a hard-sphere fluid from the semi-empirical $g(r)$ of Verlet and Weis with the
Henderson–Grundke Fourier transform: a Percus–Yevick $g(r)$ at a slightly reduced density and diameter, corrected by
a damped oscillating tail so that the Carnahan–Starling contact value and compressibility are reproduced. It is close
to simulation data up to freezing.

## Sketch

:::{image} fig/sq_hard_sphere__gh__sketch.svg
:alt: sketch of Hard spheres, Verlet–Weis / Henderson–Grundke
:width: 360px
:::

## Mathematics

With $\sigma = 2R$, Verlet and Weis write

$$
g(r) = \begin{cases} 0, & r < \sigma \\[2pt]
g_{\mathrm{PY}}(r;\,\sigma_0,\eta_0) + \dfrac{C}{r}\,e^{-m(r-\sigma)}\cos\!\big(m(r-\sigma)\big), & r > \sigma
\end{cases}
\qquad
\eta_0 = \eta\Big(1 - \frac{\eta}{16}\Big), \quad \sigma_0 = \sigma\Big(\frac{\eta_0}{\eta}\Big)^{1/3},
$$

so that the number density $n = 6\eta/(\pi\sigma^3) = 6\eta_0/(\pi\sigma_0^3)$ is unchanged. The amplitude $C$ makes
the contact value equal to the Carnahan–Starling one,

$$
C = \sigma\left[\frac{1 - \eta/2}{(1-\eta)^3} - g_0\!\Big(\frac{\sigma}{\sigma_0}\Big)\right], \qquad
g_0(s) = \frac{1 + \eta_0/2}{(1-\eta_0)^2} - \frac{9\eta_0(1+\eta_0)}{2(1-\eta_0)^3}\,(s - 1),
$$

where $g_0$ is the linear expansion of the PY $g(r)$ at contact (used in the thin shell $\sigma_0 < r < \sigma$). The
structure factor is

$$
S(q) = S_{\mathrm{PY}}(q;\,\sigma_0,\eta_0) + n\left[\hat\delta(q)
- \int_{\sigma_0}^{\sigma} 4\pi r^2\, g_0\!\Big(\frac{r}{\sigma_0}\Big)\, \frac{\sin qr}{qr}\,\mathrm dr\right],
$$

$$
\hat\delta(q) = \frac{2\pi C}{q}\left\{\cos(q\sigma)\left[\frac{q+m}{m^2+(q+m)^2} + \frac{q-m}{m^2+(q-m)^2}\right]
+ \sin(q\sigma)\left[\frac{m}{m^2+(q+m)^2} + \frac{m}{m^2+(q-m)^2}\right]\right\},
$$

($\hat\delta(0) = 2\pi C\sigma/m$). The decay constant $m$ makes $S(0)$ equal to the Carnahan–Starling
compressibility:

$$
m = \frac{12\,\eta\,C/\sigma^2}{\chi_{\mathrm{CS}} - \chi_{\mathrm{PY}}(\eta_0)
+ n\int_{\sigma_0}^{\sigma} 4\pi r^2 g_0(r/\sigma_0)\,\mathrm dr},
\qquad \chi_{\mathrm{CS}} = \frac{(1-\eta)^4}{1+4\eta+4\eta^2-4\eta^3+\eta^4}.
$$

**Interaction.** Hard spheres ($B_2 = 2\pi\sigma^3/3$); the contact value is the Carnahan–Starling one,
$g(\sigma^+) = (1-\eta/2)/(1-\eta)^3$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | hard-sphere (interaction) radius; contact distance σ = 2R | nm | 50 | [0, ∞) |
| 1 | `eta` | volume fraction of the hard spheres | – | 0.2 | [0, 1) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_hard_sphere__gh__plot.svg
:alt: plot of sq_hard_sphere__gh_
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `eta`.

## Interaction potential and pair correlation

:::{image} fig/sq_hard_sphere__gh__pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.2123 | isothermal compressibility |
| main peak position q* | 0.06122 |  |
| main peak height S(q*) | 1.242 |  |
| second virial coefficient B₂ | 2.094e+06 | −2π ∫ f(r) r² dr |
| contact value g(100+) | 1.758 | analytic |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_hard_sphere__gh_")
p = f.defaults()[:2]  # [R, eta] = [50, 0.2]
q = np.linspace(0, 0.3, 200)
S = f.intensity(q, p)
```

## Notes

- The shell integral over σ₀ < r < σ is evaluated by 10-point Gauss–Legendre quadrature (exact to machine precision for the thin shell, stable at q → 0).
- Close to the RFA with the Carnahan–Starling equation of state (deviations below about 0.05 in S(q) up to η = 0.4), which shares S(0) and the contact value.
- Sources of the construction: Verlet & Weis (1972) Eqs. (2.5)–(2.17): η_w = η − η²/16 with η_w/d_w³ = η/d³, the tail (A/r) e^{−μ(r−d)} cos μ(r−d), A from the Carnahan–Starling contact value (2.10), and μ from the k → 0 limit (2.15′) of the transform, in which the shell term δh̃₂(0) = −4π∫_{d_w}^{d} g_W r² dr enters with a minus sign, so that the tail has to supply χ_CS − χ_PY + n·shell. Verlet & Weis neglect χ_CS − χ_PY (Eq. 2.16, about 1/200 at freezing); Henderson & Grundke (1975) keep it, Eqs. (17)–(18), as done here.
- Henderson & Grundke's Eq. (18) is printed as 12ηC/(mσ₀²) = χ_CS − χ_PY(η₀) − 24η₀∫₁^{σ/σ₀} g₀(s) s² ds. The minus sign of the integral contradicts their own Eq. (25) at k → 0 and Verlet & Weis Eq. (2.15′); with it S(0) is not χ_CS (0.146 instead of 0.212 at η = 0.2). The SASfit C code had taken this form literally (see history). The code now uses +24η₀∫… and the prefactor 12ηC/(mσ²) that follows from n = 6η/(πσ³).
- Port notes: Verlet-Weis / Henderson-Grundke: PY at (sigma0, eta0) plus the HG tail; C fix 2026-12-12 (sign of the shell term in the compressibility condition for m, m with sigma^2, prefactor with eta, shell by quadrature)

## History

- 2026-12-12 (C and port): the shell term in the compressibility condition for m had the wrong sign, so m was negative and the 'damped' tail grew: S(0) was 0.146 instead of χ_CS = 0.212 at η = 0.2, and S(q) was negative at small q for η = 0.4. Also m = 12ηC/σ² (was σ₀²), prefactor n with η (was η₀), and the shell integral by quadrature (the closed form cancelled as 1/(qσ₀)³ at small q). S(0) now equals χ_CS to machine precision.
- 2026-12-13 (C): reentrant. The PY term is evaluated with a local parameter set; before, R and η of the caller's parameters were overwritten during the call, so parallel calls sharing one parameter set could change them permanently (seen in a threaded test: R = 50 → 47.7, η = 0.4 → 0.35).

## References

1. Verlet, L. & Weis, J.-J. (1972). Equilibrium theory of simple liquids. Phys. Rev. A 5, 939–952. [doi:10.1103/PhysRevA.5.939](https://doi.org/10.1103/PhysRevA.5.939)
2. Henderson, D. & Grundke, E. W. (1975). Direct correlation function: hard sphere fluid. J. Chem. Phys. 63, 601–607. [doi:10.1063/1.431378](https://doi.org/10.1063/1.431378)
3. Carnahan, N. F. & Starling, K. E. (1969). Equation of state for nonattracting rigid spheres. J. Chem. Phys. 51, 635–636. [doi:10.1063/1.1672048](https://doi.org/10.1063/1.1672048)
4. Percus, J. K. & Yevick, G. J. (1958). Analysis of classical statistical mechanics by means of collective coordinates. Phys. Rev. 110, 1–13. [doi:10.1103/PhysRev.110.1](https://doi.org/10.1103/PhysRev.110.1)
5. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
6. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_hard_sphere__py_`, {ref}`sq_hard_sphere__cs_`, {ref}`sq_hard_sphere__mv_`, {ref}`sq_hard_sphere__4_3_`, {ref}`sq_hard_sphere__lhr_`

The same model in other packages:

- mixscatter `VerletWeis`: the PY part only: PY at φ(1 − φ/16) with R(1 − φ/16)^(1/3), without the Henderson–Grundke tail of this function (5 % apart at φ = 0.45)
