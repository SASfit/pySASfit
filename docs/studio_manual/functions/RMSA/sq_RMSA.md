```{raw} latex
\clearpage
```

(sq_RMSA)=
# Charged spheres, rescaled MSA (Hayter–Penfold / Hansen–Hayter)

`sq_RMSA` · structure factor · plugin `RMSA`

| | |
|---|---|
| **Function** | `sasfit_sq_RMSA` |
| **Type** | structure factor |
| **Plugin** | `RMSA` |
| **SASfit menu** | RMSA (rescaled MSA charged sphere) (group `sq_plugins_yukawa`, header `sasfit_RMSA.h`) |
| **C source** | `src/plugins/RMSA/rmsa.c` |
| **Python port** | `pysasfit.studio.ports.sqliquid` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07. |

## Description

Structure factor of charged colloidal spheres (micelles, proteins, latex) with a screened Coulomb (DLVO) repulsion,
in the mean spherical approximation of Hayter & Penfold with the rescaling of Hansen & Hayter for dilute,
weakly screened systems. Input are the physical quantities – radius, effective charge, volume fraction, temperature,
1:1 salt concentration and dielectric constant – from which the Debye screening length and the contact potential
follow. **Lengths in Å, q in Å⁻¹.**

## Sketch

:::{image} fig/sq_RMSA_sketch.svg
:alt: sketch of Charged spheres, rescaled MSA (Hayter–Penfold / Hansen–Hayter)
:width: 360px
:::

## Mathematics

**Interaction.** Hard spheres of diameter $\sigma = 2R$ with the screened Coulomb repulsion of linearised
Poisson–Boltzmann (DLVO) theory, with $x = r/\sigma$ and $k = \kappa\sigma$,

$$
\frac{U(r)}{k_BT} = \gamma\,\frac{e^{-kx}}{x} \quad (x \ge 1), \qquad
\gamma e^{-k} = \frac{U(\sigma^+)}{k_BT} = \frac{Z^2 e^2}{\pi\varepsilon\varepsilon_0\,\sigma\,(2+k)^2\,k_BT}
= \frac{Z^2\,\ell_B}{\sigma\,(1+\kappa R)^2},
$$

with the Bjerrum length $\ell_B = e^2/(4\pi\varepsilon\varepsilon_0 k_BT)$ (0.71 nm in water at 25 °C). The inverse Debye
length counts the counterions of the macroions ($|Z|$ per particle) and the added salt (concentration $c_s$):

$$
\kappa^2 = \frac{e^2}{\varepsilon\varepsilon_0 k_BT}\,\big(|Z|\,n + 2 N_A c_s\big), \qquad n = \frac{\eta}{\tfrac{4\pi}{3}R^3}.
$$

**MSA.** With the closure $g(r) = 0$ for $r < \sigma$ and $c(r) = -U(r)/k_BT$ for $r > \sigma$ the Ornstein–Zernike
equation is solved analytically (Hayter & Penfold 1981): the coefficients follow from a quartic, and the root is the one
that gives $g(r) \approx 0$ near contact. This is the one-Yukawa MSA of `sq_one_yukawa` with $K = -\gamma e^{-k}$ and
$Z = k$.

**Rescaling.** For dilute, weakly screened systems the MSA gives an unphysical $g(\sigma^+) < 0$. Hansen & Hayter
then increase the hard-sphere diameter to $\sigma' > \sigma$ (volume fraction $\eta' = \eta(\sigma'/\sigma)^3$) while
keeping the potential for $r \ge \sigma'$, i.e. $k' = \kappa\sigma'$ and contact potential $U(\sigma')/k_BT$, and choose
$\sigma'$ such that $g(\sigma'^+) = 0$ (Gillan's condition). This is done automatically when the unrescaled solution
has $g(\sigma^+) < 0$; $S(q)$ is then evaluated at $q\sigma'$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `RADIUS` | hard-sphere radius R of the macroion; σ = 2R | Å | 30 | (0, ∞) |
| 1 | `CHARGE` | effective charge Z of the macroion in elementary charges (its sign does not matter) | e | 20 | (-∞, ∞) |
| 2 | `VOLFRACTION` | volume fraction η of the macroions | – | 0.05 | (0, 1) |
| 3 | `TEMPERATURE` | temperature | K | 298.1 | (0, ∞) |
| 4 | `SALT_MOLARITY` | concentration of added 1:1 salt | mol/l | 0.01 | [0, ∞) |
| 5 | `DIELECTRIC_CONST` | relative permittivity ε of the solvent (78.4 for water at 25 °C) | – | 78.4 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_RMSA_plot.svg
:alt: plot of sq_RMSA
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `SALT_MOLARITY`.

## Interaction potential and pair correlation

:::{image} fig/sq_RMSA_pair.svg
:alt: interaction potential, Mayer function and g(r)
:width: 100%
:::

Left: pair potential U(r) in units of k_BT. Middle: Mayer function f(r) = exp(−U(r)/k_BT) − 1, whose integral gives the second virial coefficient B₂ = −2π ∫ f(r) r² dr. Right: pair distribution function g(r) = 1 + (2π² n r)⁻¹ ∫ q [S(q) − 1] sin(qr) dq, computed numerically from S(q) of the port (Lanczos window against truncation ringing), with the number density n of the parameters.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 0.143 | isothermal compressibility |
| main peak position q* | 0.06137 |  |
| main peak height S(q*) | 1.176 |  |
| second virial coefficient B₂ | 3.252e+06 | −2π ∫ f(r) r² dr |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_RMSA")
p = f.defaults()[:6]  # [RADIUS, CHARGE, VOLFRACTION, TEMPERATURE, SALT_MOLARITY, DIELECTRIC_CONST] = [30, 20, 0.05, 298.1, 0.01, 78.4]
q = np.linspace(0, 0.3, 200)
S = f.intensity(q, p)
```

## Notes

- At the default parameters 1/κ ≈ 23 Å, κσ ≈ 2.6 and U(σ⁺) ≈ 9.0 k_BT.
- The charge Z is an effective (renormalised) charge; for strongly charged particles it is much smaller than the structural charge. Only Z² and |Z| enter, so the sign of the charge does not matter.
- The C code keeps the solution of the last parameter set per thread and starts a new solution from the previous one for small parameter changes (fits); the port solves from scratch (same root within 1e-10).
- For κσ > 15 a large-screening branch is used; κσ is capped at 200 (the potential is then negligible).
- Port notes: Hayter-Penfold MSA with Hansen-Hayter rescaling (port of rmsa.c, cold solve: the C warm start from the previous parameters converges to the same root within ~1e-10). Large-screening branch (k > 15): w56 = m5 l6 - l5 m6 (the jscatter-derived C code had l5 l6, which made S(q) jump by up to 3% at k = 15). C and port fixed 2026-12-13: gamma lacked the factor exp(k) (contact potential exp(-k) too small); now identical to SasView hayter_msa

## History

- 2026-11-27 (C and port): large-screening branch w56 = m5 l6 − l5 m6 (the jscatter-derived code had l5 l6, a jump of S(q) by up to 3 % at κσ = 15).
- 2026-12-13 (C and port): the conversion of the physical parameters lacked the factor e^{κσ} in γ, so the contact potential was e^{−κσ} too small (0.074 × at the default parameters: S(0) was 0.51 instead of 0.14). Now identical to SasView's hayter_msa. In the menu the function moved from "user plugins" to "Yukawa like".

## References

1. Hayter, J. B. & Penfold, J. (1981). An analytic structure factor for macroion solutions. Mol. Phys. 42, 109–118. [doi:10.1080/00268978100100091](https://doi.org/10.1080/00268978100100091)
2. Hansen, J.-P. & Hayter, J. B. (1982). A rescaled MSA structure factor for dilute charged colloidal dispersions. Mol. Phys. 46, 651–656. [doi:10.1080/00268978200101471](https://doi.org/10.1080/00268978200101471)
3. Høye, J. S. & Blum, L. (1977). Solution of the Yukawa closure of the Ornstein–Zernike equation. J. Stat. Phys. 16, 399–413.
4. Kotlarchyk, M. & Chen, S.-H. (1983). Analysis of small angle neutron scattering spectra from polydisperse interacting colloids. J. Chem. Phys. 79, 2461–2469.
5. SasView model hayter_msa (Hayter's routines SQHPA/SQCOEF/SQFUN). [link](https://www.sasview.org/docs/user/models/hayter_msa.html)
6. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_one_yukawa`, {ref}`sq_two_yukawa`, {ref}`sq_hard_sphere__py_`

Cross-checked relations (regression tests of pySASfit):

- {ref}`sq_RMSA` for zero charge is {ref}`sq_hard_sphere__py_` (the MSA of hard spheres is PY).

The same model in other packages:

- SasView `hayter_msa`: same within 10⁻⁵ where its root search works; it uses the original Hayter–Penfold search (estimate + Newton), which in 8 of 300 random sets found no root and in one took a wrong one (φ = 0.39, γ = 2.0, k = 2.43: S(0) = 0.15 instead of 0.041)
- Jscatter `sf.RMSA`: same algorithm (all four roots, the physical one by g(r < σ) = 0), within 10⁻⁶ for qσ ≥ 0.05; its S(q) loses precision below qσ ≈ 3·10⁻³; `rescale='useHP'` is the original Hayter–Penfold search; for κσ > 15 Jscatter 1.9 still has the w56 typo that SASfit removed in 2026-12 (1.2 % off at κσ = 16.9; this function equals the one-Yukawa MSA there to 5·10⁻⁵)
