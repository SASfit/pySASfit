```{raw} latex
\clearpage
```

(ff_clipped_random_waves_twocut_1)=
(ff_clipped_random_waves_twocut_intersection_1)=
(ff_clipped_random_waves_2)=
(ff_clipped_random_waves_twocut_2)=
(ff_clipped_random_waves_twocut_intersection_2)=
(ff_clipped_random_waves_3)=
(ff_clipped_random_waves_twocut_3)=
(ff_clipped_random_waves_twocut_intersection_3)=
(ff_clipped_random_waves_4)=
(ff_clipped_random_waves_twocut_4)=
(ff_clipped_random_waves_twocut_intersection_4)=
(ff_clipped_random_waves_5)=
(ff_clipped_random_waves_twocut_5)=
(ff_clipped_random_waves_twocut_intersection_5)=
(ff_clipped_random_waves_1)=
# Clipped Gaussian random fields (clipped random waves)

`ff_clipped_random_waves_1` · form factor · plugin `stochastic_models`

| | |
|---|---|
| **Function** | `sasfit_ff_clipped_random_waves_1`, `sasfit_ff_clipped_random_waves_twocut_1`, `sasfit_ff_clipped_random_waves_twocut_intersection_1`, `sasfit_ff_clipped_random_waves_2`, `sasfit_ff_clipped_random_waves_twocut_2`, `sasfit_ff_clipped_random_waves_twocut_intersection_2`, `sasfit_ff_clipped_random_waves_3`, `sasfit_ff_clipped_random_waves_twocut_3`, `sasfit_ff_clipped_random_waves_twocut_intersection_3`, `sasfit_ff_clipped_random_waves_4`, `sasfit_ff_clipped_random_waves_twocut_4`, `sasfit_ff_clipped_random_waves_twocut_intersection_4`, `sasfit_ff_clipped_random_waves_5`, `sasfit_ff_clipped_random_waves_twocut_5`, `sasfit_ff_clipped_random_waves_twocut_intersection_5` |
| **Type** | form factor |
| **Plugin** | `stochastic_models` |
| **SASfit menu** | CRW 1 (group `ff_stochastic`, header `sasfit_stochastic_models.h`) |
| **C source** | `src/plugins/stochastic_models/sasfit_ff_clipped_random_waves_1.c` |
| **Python port** | `pysasfit.studio.ports.stochastic` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 0.002. |

## Description

Two-phase random media obtained by level-cutting a Gaussian random field (Berk, Teubner): bicontinuous structures such as microemulsions, porous glasses and spinodal morphologies. Five field correlation functions, one or two cuts, and the intersection of two two-cut fields.

## Sketch

:::{image} fig/ff_clipped_random_waves_1_sketch.svg
:alt: sketch of Clipped Gaussian random fields (clipped random waves)
:width: 360px
:::

## Mathematics

$$
I(q) = {\rm scale}\int_0^\infty 4\pi r^2\,\gamma(r)\,\frac{\sin qr}{qr}\,\mathrm dr,
$$

with the normalised two-point correlation function γ of the phase indicator ($\gamma(0) = 1$, $\gamma(\infty) = 0$),
obtained from the correlation $g(r)$ of the Gaussian field $y$:

* **one cut** (phase $y > \alpha$, $\alpha = \sqrt2\,\mathrm{erf}^{-1}(1-2\varphi)$):
  $\gamma = \frac{1}{2\pi\varphi(1-\varphi)}\int_0^{\arcsin g}\exp\big(-\frac{\alpha^2}{1+\sin\theta}\big)\mathrm d\theta$;
* **two cuts** (phase $|y| < \alpha$, $\alpha = \sqrt2\,\mathrm{erf}^{-1}(\varphi)$):
  $\gamma = \frac{1}{\pi\varphi(1-\varphi)}\int_0^{\arcsin g}\big[e^{-\alpha^2/(1+\sin\theta)} - e^{-\alpha^2/(1-\sin\theta)}\big]\mathrm d\theta$;
* **intersection** of two independent two-cut fields with $\varphi_s = \sqrt\varphi$:
  $\gamma = (2\varphi_s^2X_s + X_s^2)/(\varphi(1-\varphi))$, $X_s = \varphi_s(1-\varphi_s)\gamma_s$.

The field correlation functions are

| suffix | field correlation $g(r)$, $k = 2\pi/d$ |
|---|---|
| `_1` | $\mathrm{sech}(r/\xi)\,j_0(kr)$ |
| `_2` | $\dfrac{e^{-r/\xi} - (r_c/\xi)e^{-r/r_c}}{1 - r_c/\xi}\,j_0(kr)$ |
| `_3` | $\dfrac{a(a+1)}{(a-1)^2}\Big[e^{-r/\xi} + \dfrac{e^{-ar/\xi}}{a} - \dfrac{4\xi\,(e^{-r/\xi} - e^{-ar/\xi})}{(a^2-1)\,r}\Big]j_0(kr)$, $a = \xi/r_c$ |
| `_4` | spectral form of Berk with cut-off $r_c$, normalised to $g(0) = 1$ |
| `_5` | $\dfrac{(k^2 + r_c^{-2} - \xi^{-2})\,j_0(kr)\,e^{-r/\xi} + \frac{2}{\xi}\,(e^{-r/r_c} - e^{-r/\xi}\cos kr)/r}{k^2 + (r_c^{-1} - \xi^{-1})^2}$ |

($j_0(x) = \sin x/x$.)

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `scale` | scale: prefactor (Δη² per volume) | – | 1 | [0, ∞) |
| 1 | `phi_1` | φ₁: volume fraction of the selected phase | – | 0.5 | (0, 1) |
| 2 | `d` | d: periodicity of the field | nm | 50 | (0, ∞) |
| 3 | `xi` | ξ: correlation length | nm | 10 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_clipped_random_waves_1_plot.svg
:alt: plot of ff_clipped_random_waves_1
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `phi_1`.

:::{figure} fig/ff_clipped_random_waves_1_kinds.svg
:alt: One cut, two cuts and intersection for g1 (default parameters, φ₁ = 0.3).
:width: 560px

One cut, two cuts and intersection for g1 (default parameters, φ₁ = 0.3).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 4378 | evaluated at q = 1.000e-06 |
| R_g² (Guinier) | -62.5 | negative: I(q) rises at small q (contrast changes sign) |
| high-q slope d ln I / d ln q | -4.092 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_clipped_random_waves_1")
p = f.defaults()[:4]  # [scale, phi_1, d, xi] = [1, 0.5, 50, 10]
q = np.logspace(-3, 0.477, 200)
I = f.intensity(q, p)
```

## Notes

- The port integrates with Gauss–Legendre panels (≤ 2 rad of phase, range to γ < 1e-17); the C code uses Ooura's DE rule, accurate to ≈ 1e-3 for long correlation lengths.
- Port notes: C fixed 2026-11-23 (see module doc); C quadrature (intdeo) ~1e-3

## History

- 2026-11-23: one cut subtracted φ² (γ(∞) ≠ 0), two cuts used the sum of the exponentials with 1/(2π), the intersection C11²/(2π) − φ², integer abs() of asin g, gy4 not normalised (C fixed).

## References

1. Berk, N. F. (1987). Scattering properties of a model bicontinuous structure with a well defined length scale. Phys. Rev. Lett. 58, 2718–2721. [doi:10.1103/PhysRevLett.58.2718](https://doi.org/10.1103/PhysRevLett.58.2718)
2. Berk, N. F. (1991). Scattering properties of the leveled-wave model of random morphologies. Phys. Rev. A 44, 5069–5079. [doi:10.1103/PhysRevA.44.5069](https://doi.org/10.1103/PhysRevA.44.5069)
3. Teubner, M. (1991). Level surfaces of Gaussian random fields and microemulsions. Europhys. Lett. 14, 403–408.
4. Roberts, A. P. (1997). Statistical reconstruction of three-dimensional porous media from two-dimensional images. Phys. Rev. E 56, 3203–3212. [doi:10.1103/PhysRevE.56.3203](https://doi.org/10.1103/PhysRevE.56.3203)
5. Gommes, C. J. (2018). Stochastic models of disordered mesoporous materials for small-angle scattering analysis and more. Microporous Mesoporous Mater. 257, 62–78. [doi:10.1016/j.micromeso.2017.08.009](https://doi.org/10.1016/j.micromeso.2017.08.009)
6. Chen, S.-H. & Choi, S.-M. (1998). Mesoscopic scale structures in self-organized surfactant solutions determined by small-angle neutron scattering. Supramolecular Science 5, 197–206. [doi:10.1016/s0968-5677(98)80001-1](https://doi.org/10.1016/s0968-5677(98)80001-1)
7. Gommes, C. J. & Roberts, A. P. (2008). Structure development of resorcinol-formaldehyde gels: Microphase separation or colloid aggregation. Physical Review E 77, 041409. [doi:10.1103/physreve.77.041409](https://doi.org/10.1103/physreve.77.041409)
8. Ingham, B., Li, H., Allen, E. L. & Toney, M. F. (2010). SAXSMorph: a program for generating representative morphologies for two-phase materials from small-angle X-ray and neutron scattering data. Journal of Applied Crystallography 44, 221–224. [doi:10.1107/s0021889810048557](https://doi.org/10.1107/s0021889810048557)
9. Jinnai, H., Nishikawa, Y., Chen, S.-H., Koizumi, S. & Hashimoto, T. (2000). Morphological characterization of bicontinuous structures in polymer blends and microemulsions by the inverse-clipping method in the context of the clipped-random-wave model. Physical Review E 61, 6773–6780. [doi:10.1103/physreve.61.6773](https://doi.org/10.1103/physreve.61.6773)
10. Levitz, P. (1998). Off-lattice reconstruction of porous media: critical evaluation, geometrical confinement and molecular transport. Advances in Colloid and Interface Science 76–77, 71–106. [doi:10.1016/s0001-8686(98)00042-6](https://doi.org/10.1016/s0001-8686(98)00042-6)
11. Pieruschka, P. & Marčelja, S. (1992). Statistical mechanics of random bicontinuous phases. Journal de Physique II 2, 235–247. [doi:10.1051/jp2:1992127](https://doi.org/10.1051/jp2:1992127)
12. Quintanilla, J., Reidy, R. F., Gorman, B. P. & Mueller, D. W. (2003). Gaussian random field models of aerogels. Journal of Applied Physics 93, 4584–4589. [doi:10.1063/1.1563038](https://doi.org/10.1063/1.1563038)
13. Roberts, A. P. & Teubner, M. (1995). Transport properties of heterogeneous materials derived from Gaussian random fields: Bounds and simulation. Physical Review E 51, 4141–4154. [doi:10.1103/physreve.51.4141](https://doi.org/10.1103/physreve.51.4141)
14. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_teubner_strey`, {ref}`ff_boolean_union_model`
