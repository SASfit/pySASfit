```{raw} latex
\clearpage
```

(ff_js_polymer_cor_length)=
# Polymer correlation length (generalized Lorentzian)

`ff_js_polymer_cor_length` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_polymer_cor_length`, `ff_py_js_polymer_cor_length` (pySASstudio) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Polymers ▸ Polymer correlation length (generalized Lorentzian) |
| **Python port** | `pysasfit.studio.ports.jscatter_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Scattering of semidilute polymer solutions or gels at length scales below the mesh size: a Lorentzian with a free Porod exponent m (Hammouda & Ho).

## Mathematics

$$
I(q) = \frac{I_0}{1 + (q\xi)^m}
$$

For $m = 2$ this is the Ornstein–Zernike Lorentzian (`ff_ornstein_zernike`); $m = 1/\nu$ gives the high-$q$ decay of
chains with Flory exponent $\nu$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `xi` | correlation length ξ | nm | 5 | [0, ∞) |
| 1 | `m` | Porod exponent m (2: Ornstein–Zernike; 5/3 swollen chains) | – | 2 | (0, ∞) |
| 2 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_polymer_cor_length_plot.svg
:alt: plot of ff_js_polymer_cor_length
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `m`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 8.66 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.987 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_polymer_cor_length")
p = f.defaults()[:3]  # [xi, m, I0] = [5, 2, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Identical to Jscatter `polymerCorLength`.
- Port notes: I0/(1 + (q xi)^m); m = 2 is the Ornstein-Zernike Lorentzian (ff_ornstein_zernike).

## References

1. Hammouda, B. & Ho, D. L. (2007). Insight into chain dimensions in PEO/water solutions. J. Polym. Sci. B 45, 2196–2200. [doi:10.1002/polb.21221](https://doi.org/10.1002/polb.21221)
2. Hammouda, B., Ho, D. L. & Kline, S. (2004). Insight into clustering in poly(ethylene oxide) solutions. Macromolecules 37, 6932–6937. [doi:10.1021/ma049623d](https://doi.org/10.1021/ma049623d)
3. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ornstein_zernike`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_polymer_cor_length` with m = 2 is {ref}`ff_ornstein_zernike`.

The same model in other packages:

- Jscatter `ff.polymerCorLength`: same model
