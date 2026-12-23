```{raw} latex
\clearpage
```

(ff_js_ring_orz)=
# Ring of Gaussian beads (ORZ statics)

`ff_js_ring_orz` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_ring_orz`, `ff_py_js_ring_orz` (pySASstudio) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Polymers ▸ Ring of beads (Gaussian, ORZ statics) |
| **Python port** | `pysasfit.studio.ports.jscatter_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Static form factor of a closed ring of N Gaussian beads (flexible ring), exact sum over the beads.

## Sketch

:::{image} fig/ff_js_ring_orz_sketch.svg
:alt: sketch of Ring of Gaussian beads (ORZ statics)
:width: 360px
:::

## Mathematics

Two beads $n$ bonds apart on a Gaussian ring of $N$ bonds are connected by two Gaussian paths of $n$ and $N-n$ bonds
in parallel, $\langle r^2(n)\rangle = l^2\,n(N-n)/N$:

$$
I(q) = \frac{I_0}{N}\sum_{n=0}^{N-1}\exp\!\left(-\frac{q^2l^2n(N-n)}{6N}\right),\qquad
R_g^2 = \frac{l^2(N^2-1)}{12N}.
$$

For $N\to\infty$ this is Casassa's ring (`ff_ringpolymerCasassa`, $R_g^2 = Nl^2/12$).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `N` | number N of beads | – | 100 | [3, ∞) |
| 1 | `l` | bond length l | nm | 0.5 | (0, ∞) |
| 2 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_ring_orz_plot.svg
:alt: plot of ff_js_ring_orz
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `N`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 1.443 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.173 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_ring_orz")
p = f.defaults()[:3]  # [N, l, I0] = [100, 0.5, 1]
q = np.logspace(-2, 1.3, 200)
I = f.intensity(q, p)
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `ringORZ` omits the 1/6 in the Gaussian: its I(q) equals this function at q·√6.
- Port notes: Gaussian ring of N beads, <r^2(n)> = l^2 n(N-n)/N; Jscatter ringORZ(q) equals this function at q*sqrt(6).

## References

1. Zwanzig, R. (1974). Theoretical basis for the Rouse-Zimm model in polymer solution dynamics. J. Chem. Phys. 60, 2717–2720. [doi:10.1063/1.1681433](https://doi.org/10.1063/1.1681433)
2. Casassa, E. F. (1965). Some statistical properties of flexible ring polymers. J. Polym. Sci. A 3, 605–614. [doi:10.1002/pol.1965.100030217](https://doi.org/10.1002/pol.1965.100030217)
3. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ringpolymerCasassa`, {ref}`ff_js_linear_chain_orz`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_ring_orz` tends to {ref}`ff_ringpolymerCasassa` with $R_g^2 = Nl^2/12$: below $10^{-5}$ for ql < 0.2 at N = 500.

The same model in other packages:

- Jscatter `ff.ringORZ`: 1/6 omitted: its I(q) is this one at q√6
