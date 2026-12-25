```{raw} latex
\clearpage
```

(ff_ellsh_sd_bilayergauss)=
(ff_ellsh_sd_homoxs)=
# Thin spheroidal shell (vesicle) with homogeneous or Gaussian-bilayer cross section

`ff_ellsh_sd_homoxs` · form factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_ellsh_sd_homoxs`, `sasfit_ff_ellsh_sd_bilayergauss`, `_f` (amplitude), `_v` (volume) |
| **Type** | form factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | EllSh+SD+homoXS (group `ff_plugins_localplanar`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_ff_ellsh_sd_homoxs.c` |
| **Python port** | `pysasfit.studio.ports.thin_objects` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09 (the C code integrates numerically with SASfit's precision setting). |

## Description

Form factor of a thin closed spheroidal shell (semi-axes R, R, εR; log-normal R) as P_cs · P': unilamellar vesicles of spherical (ε = 1) or spheroidal shape, with a homogeneous or Gaussian-bilayer membrane profile.

## Sketch

:::{figure} fig/sasfit_anisotropic_Ellipsoid_hollow.png
:alt: Thin spheroidal shell (cut open)
:width: 380px

Thin spheroidal shell (cut open). (Figure from the SASfit manual.)
:::

## Mathematics

$$
I(q) = P_{cs}(q)\,\Big\langle\int_0^1 F(q,\alpha)^2\,\mathrm d\cos\alpha\Big\rangle_R,
$$

with the amplitude per thickness of the thin shell, the limit $t \to 0$ of the shell between the spheroids
$(R, R, \varepsilon R)$ and $(R+t, R+t, \varepsilon R+t)$ of {ref}`ff_ellipsoidal_shell_0`:

$$
F(q,\alpha) = \frac{\mathrm d}{\mathrm dt}\big[V(t)\,\Phi(q\,r(t))\big]
= V'\,\Phi(x) + 3V\,\frac{r'}{r}\Big(\frac{\sin x}{x} - \Phi(x)\Big),\qquad x = qR\sqrt{\sin^2\alpha + \varepsilon^2\cos^2\alpha},
$$

$V = \frac{4\pi}{3}\varepsilon R^3$, $V' = \frac{4\pi}{3}R^2(1 + 2\varepsilon)$, $r r' = R^2(\varepsilon\cos^2\alpha + \sin^2\alpha)$,
$\Phi(x) = 3(\sin x - x\cos x)/x^3$. For $\varepsilon = 1$, $F = 4\pi R^2\sin(qR)/(qR)$. $F(0) = V'$ is the volume per
thickness of that shell; it is 2.5–3.5 % smaller than the surface area of the spheroid for $\varepsilon$ = 0.5–2
(the normal thickness of the $(R+t, \varepsilon R+t)$ shell is slightly below $t$ between pole and equator).

$P_{cs}$ of the homogeneous plate or (`ff_ellsh_sd_bilayergauss`, p[6..9] = σ_out, b_out, σ_core, b_core) of the
Gaussian bilayer. For a thin homogeneous layer the function equals {ref}`ff_ellipsoidal_shell_0` (core and solvent
alike) to $O(t/R)$. The volume function returns ⟨V'⟩ t.

**Size distributions.** Every length with a width σ has a log-normal distribution with that median and width
(σ = 0: monodisperse); the averages are done by Gauss–Legendre in ln(size) over ±10σ, on panels sized to the phase.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `t` | t: thickness (median) | nm | 4 | [0, ∞) |
| 1 | `sigma_t` | σ_t: width of the log-normal of t | – | 0 | [0, ∞) |
| 2 | `R0` | R₀: equatorial radius (median) | nm | 50 | [0, ∞) |
| 3 | `sigma_R0` | σ_R0: width of the log-normal of R | – | 0 | [0, ∞) |
| 4 | `epsilon` | ε: axis ratio of the spheroid | – | 1 | (0, ∞) |
| 5 | `dummy` | unused | – |  | unused |
| 6 | `eta_l` | η_l: scattering length density of the layer | nm⁻² | 1 | ℝ |
| 7 | `eta_sol` | η_sol: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_ellsh_sd_homoxs_plot.svg
:alt: plot of ff_ellsh_sd_homoxs
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `epsilon`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.579e+10 | evaluated at q = 1.000e-06 |
| V (volume function `_v`) | 1.257e+05 |  |
| R_g (Guinier, from I(q) at small q) | 50.04 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -4.719 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_ellsh_sd_homoxs")
p = f.defaults()[:8]  # [t, sigma_t, R0, sigma_R0, epsilon, dummy, eta_l, eta_sol] = [4, 0, 50, 0, 1, 0, 1, 0]
q = np.logspace(-3, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
V = f.volume(np.array([p[0]]), p, 0)  # volume for t = p[0]
```

## Notes

- Port notes: C fixed 2026-12-23: thin limit of ff_ellipsoidal_shell_0 (was S j0(q r(α)) with a wrong surface S)

## History

- 2026-11-24: the bilayer version had amplitude 0 and a volume (4πR₀/3)³e^{9σ²/2}; the homogeneous version had volume 0 (C fixed).
- 2026-12-23 (C and port): the amplitude was S j₀(q r(α)) (the thin limit of a scaled shell, up to a factor 2 off ff_ellipsoidal_shell_0 near the minima for ε ≠ 1) with a wrong surface S (−35 % … +28 %); now the thin limit of ff_ellipsoidal_shell_0, volume ⟨V'⟩ t. Same change in libsasfit EllSh+SD+homoXS.

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_p__q___thin_ellipsoidal_shell`, {ref}`ff_cylsh_sd_homoxs`, {ref}`ff_disc_sd_homoxs`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_ellsh_sd_homoxs` is {ref}`sq_p__q___thin_ellipsoidal_shell` (R₀, ε, σ_R₀) times the plate cross section `ff_pcs_homogeneousplate` (t, σ_t, contrast).
