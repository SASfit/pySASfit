```{raw} latex
\clearpage
```

(sq_p_ra)=
# P-RA: randomly branched polycondensate

`sq_p_ra` · structure factor · plugin `pra`

| | |
|---|---|
| **Function** | `sasfit_sq_p_ra` |
| **Type** | structure factor |
| **Plugin** | `pra` |
| **SASfit menu** | P_RA (group `sq_plugins_devel`, header `sasfit_pra.h`) |
| **C source** | `src/plugins/pra/sasfit_sq_p_ra.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Structure factor of randomly branched clusters (polycondensates) of f-functional units with bond length b and a weight-average of n_w units, e.g. polyelectrolyte complexes.

## Sketch

:::{image} fig/sq_p_ra_sketch.svg
:alt: sketch of P-RA: randomly branched polycondensate
:width: 360px
:::

## Mathematics

With $x = 1 - \dfrac{\sin qb}{qb}$,

$$
S(q) = \frac{f n_w - (n_w - 1)\,x}{f n_w + (f-1)\,n_w(n_w - 1)\,x},
$$

$S(0) = 1$; for $qb \gg 1$ ($x \to 1$) the curve levels off at
$(f n_w - n_w + 1)/(f n_w + (f-1)n_w(n_w-1))$, roughly $1/((f-1)n_w)$ for large $n_w$. The form follows from the
Debye sum over a tree of f-functional units with random bond directions (the $q$ dependence enters only through
the bond factor $\sin(qb)/qb$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `b` | b: bond length of the polycondensate | nm | 10 | [0, ∞) |
| 1 | `f` | f: functionality of the units | – | 3 | [0, ∞) |
| 2 | `nw` | n_w: weight-average number of units per complex | – | 10 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_p_ra_plot.svg
:alt: plot of sq_p_ra
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `f`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 1 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_p_ra")
p = f.defaults()[:3]  # [b, f, nw] = [10, 3, 10]
q = np.linspace(0, 1, 200)
S = f.intensity(q, p)
```

## Notes

- The C header gives no reference for this function.

## References

1. Burchard, W. (1977). Particle Scattering Factors of Some Branched Polymers. Macromolecules 10, 919–927. [doi:10.1021/ma60059a008](https://doi.org/10.1021/ma60059a008)
2. Burchard, W. & Schweins, R. (2015). Branched conformational properties of macromolecules in close relation to chemical synthesis. I. Unperturbed structures. The Journal of Chemical Physics 143, 114906. [doi:10.1063/1.4928962](https://doi.org/10.1063/1.4928962)
3. Burchard, W., Schweins, R. & Werner, M. (2015). Branched conformational properties of macromolecules in close relation to chemical synthesis. II. Influence of excluded volume interactions. The Journal of Chemical Physics 143, 114907. [doi:10.1063/1.4928963](https://doi.org/10.1063/1.4928963)
4. Kajiwara, K., Burchard, W. & Gordon, M. (1970). Angular distribution of rayleigh scattering from randomly branched polycondensates. British Polymer Journal 2, 110–115. [doi:10.1002/pi.4980020203](https://doi.org/10.1002/pi.4980020203)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)
