```{raw} latex
\clearpage
```

(ff_js_ideal_helix)=
# Ideal helix of beads

`ff_js_ideal_helix` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_ideal_helix`, `ff_py_js_ideal_helix` (pySASstudio) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Bead models ▸ Ideal helix of beads |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Finite helix of N beads (e.g. the backbone atoms of an α-helix): exact Debye sum over the bead pairs.

## Sketch

:::{image} fig/ff_js_ideal_helix_sketch.svg
:alt: sketch of Ideal helix of beads
:width: 360px
:::

## Mathematics

$N = \mathrm{round}(Ln/P)$ beads at $(R\cos j\varphi, R\sin j\varphi, j\Delta h)$, $\varphi = 2\pi/n$,
$\Delta h = P/n$. Beads $d$ apart along the helix are $r_d = \sqrt{(2R\sin\frac{d\varphi}2)^2 + (d\Delta h)^2}$
apart, so (Debye 1915)

$$
I(q) = b^2\Phi^2(qR_{bead})\Big[N + 2\sum_{d=1}^{N-1}(N-d)\frac{\sin qr_d}{qr_d}\Big],\qquad I(0) = (Nb)^2 .
$$

An α-helix: $P = 0.54$ nm, $n = 3.6$, $R \approx 0.23$ nm (Cα).

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `L` | length L along the helix axis | nm | 6 | (0, ∞) |
| 1 | `R` | helix radius R | nm | 0.3 | [0, ∞) |
| 2 | `P` | pitch P | nm | 0.54 | (0, ∞) |
| 3 | `n` | beads n per turn | – | 3.6 | (0, ∞) |
| 4 | `R_bead` | bead radius R_bead (0: point scatterers) | nm | 0 | [0, ∞) |
| 5 | `b` | scattering length b per bead | [b] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_ideal_helix_plot.svg
:alt: plot of ff_js_ideal_helix
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1600 | evaluated at q = 1.000e-04 |
| R_g (Guinier, from I(q) at small q) | 1.757 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -0.2124 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_ideal_helix")
p = f.defaults()[:6]  # [L, R, P, n, R_bead, b] = [6, 0.3, 0.54, 3.6, 0, 1]
q = np.logspace(-1, 1.48, 200)
I = f.intensity(q, p)
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Jscatter `idealHelix` (point beads) averages the orientation numerically (relative error ~10⁻³) and normalises by its value at the first q of the call, not at q = 0.
- `ff_beads_helix` is the continuous version (infinitely long helix of smeared beads); both agree for q below the first helix layer line when the helix is long.
- Port notes: N = round(L n/P) beads (scattering length b, sphere radius R_bead) on a helix of radius R and pitch P, n beads per turn; exact Debye sum, I(0) = (N b)^2. Jscatter idealHelix uses point scatterers, averages numerically and normalises by its value at the first q of the call (not at q = 0).

## References

1. Pauling, L. & Corey, R. B. (1951). Atomic coordinates and structure factors for two helical configurations of polypeptide chains. Proc. Natl. Acad. Sci. USA 37, 235–240. [doi:10.1073/pnas.37.5.235](https://doi.org/10.1073/pnas.37.5.235)
2. Spaar, A., Münster, C. & Salditt, T. (2004). Conformation of peptides in lipid membranes studied by X-ray grazing incidence scattering. Biophys. J. 87, 396–407. [doi:10.1529/biophysj.104.040667](https://doi.org/10.1529/biophysj.104.040667)
3. Debye, P. (1915). Zerstreuung von Röntgenstrahlen. Ann. Phys. 351, 809–823. [doi:10.1002/andp.19153510606](https://doi.org/10.1002/andp.19153510606)
4. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_beads_helix`, {ref}`ff_js_polygon_beads`

Cross-checked relations (regression tests of pySASfit):

- A long {ref}`ff_js_ideal_helix` (L = H, b = $\eta V_{bead}$) and {ref}`ff_beads_helix` agree to 1 % below the first layer line, q < 2π/P.

The same model in other packages:

- Jscatter `ff.idealHelix`: point beads, normalised at the first q
