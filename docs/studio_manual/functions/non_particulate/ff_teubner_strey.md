```{raw} latex
\clearpage
```

(ff_teubner_strey)=
# Teubner–Strey model

`ff_teubner_strey` · form factor · plugin `non_particulate`

| | |
|---|---|
| **Function** | `sasfit_ff_teubner_strey` |
| **Type** | form factor |
| **Plugin** | `non_particulate` |
| **SASfit menu** | Teubner-Strey (group `ff_non-particulate`, header `sasfit_non_particulate.h`) |
| **C source** | `src/plugins/non_particulate/sasfit_ff_teubner_strey.c` |
| **Python port** | `pysasfit.studio.ports.nonparticulate` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Scattering of bicontinuous microemulsions and other disordered structures with a characteristic repeat distance d and correlation length ξ: a broad peak followed by q⁻⁴.

## Sketch

:::{image} fig/ff_teubner_strey_sketch.svg
:alt: sketch of Teubner–Strey model
:width: 360px
:::

## Mathematics

$$
I(q) = \frac{8\pi\eta^2/\xi}{a^2 - 2bq^2 + q^4},\qquad a = k^2 + \xi^{-2},\quad b = k^2 - \xi^{-2},\quad k = \frac{2\pi}{d},
$$

the Fourier transform of $\gamma(r) = \frac{\sin kr}{kr}e^{-r/\xi}$. A peak exists for $k\xi > 1$, at
$q_{\max} = \sqrt b$; the amphiphilicity factor is $f_a = -b/a$ ($f_a = -1$ lamellar, $f_a = 1$ disordered).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `eta` | η: contrast | nm⁻² | 1 | [0, ∞) |
| 1 | `xi` | ξ: correlation length | nm | 10 | [0, ∞) |
| 2 | `d` | d: periodicity | nm | 20 | (0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_teubner_strey_plot.svg
:alt: plot of ff_teubner_strey
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `xi`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 212.7 | evaluated at q = 1.000e-05 |
| R_g² (Guinier) | -45.04 | negative: I(q) rises at small q (contrast changes sign) |
| high-q slope d ln I / d ln q | -4.243 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_teubner_strey")
p = f.defaults()[:3]  # [eta, xi, d] = [1, 10, 20]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## References

1. Teubner, M. & Strey, R. (1987). Origin of the scattering peak in microemulsions. J. Chem. Phys. 87, 3195–3200. [doi:10.1063/1.453006](https://doi.org/10.1063/1.453006)
2. Sottmann, T., Strey, R. & Chen, S.-H. (1997). A small-angle neutron scattering study of nonionic surfactant molecules at the water–oil interface: Area per molecule, microemulsion domain size, and rigidity. The Journal of Chemical Physics 106, 6483–6491. [doi:10.1063/1.473638](https://doi.org/10.1063/1.473638)
3. Strey, R., Winkler, J. & Magid, L. (1991). Small-angle neutron scattering from diffuse interfaces. 1. Mono- and bilayers in the water-octane-pentaoxyethylene monododecyl ether (C₁₂E₅) system. The Journal of Physical Chemistry 95, 7502–7507. [doi:10.1021/j100172a070](https://doi.org/10.1021/j100172a070)
4. Schubert, K.-V., Strey, R., Kline, S. R. & Kaler, E. W. (1994). Small angle neutron scattering near Lifshitz lines: Transition from weakly structured mixtures to microemulsions. The Journal of Chemical Physics 101, 5343–5355. [doi:10.1063/1.467387](https://doi.org/10.1063/1.467387)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_spinodal`, {ref}`ff_broad_peak`, {ref}`ff_clipped_random_waves_1`

The same model in other packages:

- SasView `teubner_strey`: same up to the scale
- Jscatter `ff.teubnerStrey`: same model
