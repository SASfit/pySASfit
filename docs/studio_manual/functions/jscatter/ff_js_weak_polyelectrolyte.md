```{raw} latex
\clearpage
```

(ff_js_weak_polyelectrolyte)=
# Weak polyelectrolyte solution (Borue–Erukhimovich RPA)

`ff_js_weak_polyelectrolyte` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_weak_polyelectrolyte`, `ff_py_js_weak_polyelectrolyte` (pySASstudio) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Polymers ▸ Weak polyelectrolyte (Borue-Erukhimovich) |
| **Python port** | `pysasfit.studio.ports.jscatter_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Scattering of a semidilute solution of weakly charged flexible polyelectrolytes with salt: random phase approximation of Borue & Erukhimovich, showing the polyelectrolyte peak at low salt.

## Sketch

:::{image} fig/ff_js_weak_polyelectrolyte_sketch.svg
:alt: sketch of Weak polyelectrolyte solution (Borue–Erukhimovich RPA)
:width: 360px
:::

## Mathematics

With the Bjerrum length $l_B = e^2/(4\pi\varepsilon_r\varepsilon_0k_BT)$, the Debye–Hückel screening
$\kappa^2 = 4\pi l_B(2c_s + fc_p)$ and the screening length without salt
$r_0^2 = l/(f\sqrt{48\pi l_Bc_p})$ (concentrations as number densities in nm⁻³), Borue & Erukhimovich (1988, eq. 39)
give the monomer structure factor

$$
S(q) = \frac{1}{4\pi l_Bf^2}\,\frac{q^2+\kappa^2}{1 + r_0^4(q^2+\kappa^2)(q^2 - 12hc_p/l^2)},
\qquad I(q) = (\Delta\eta\,V_{mon})^2S(q).
$$

For $\kappa < 1/r_0$ the peak lies at $(q^{*2}+\kappa^2)^2 = r_0^{-4}$; it disappears for $\kappa > 1/r_0$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `c_p` | monomer concentration c_p | mol/l | 0.1 | (0, ∞) |
| 1 | `l` | monomer length l | nm | 0.38 | (0, ∞) |
| 2 | `f` | fraction f of charged monomers | – | 0.1 | [-1, 1], ≠ 0 |
| 3 | `c_s` | monovalent salt concentration c_s | mol/l | 0.001 | [0, ∞) |
| 4 | `h` | additional inverse osmotic compressibility h = v + w² c | nm³ | 0 | (-∞, ∞) |
| 5 | `eps_r` | relative dielectric constant ε_r | – | 80.08 | [1, ∞) |
| 6 | `T` | temperature T | K | 293.1 | (0, ∞) |
| 7 | `Delta_eta` | monomer contrast Δη (0: S(q) only) | nm⁻² | 0 | (-∞, ∞) |
| 8 | `V_mon` | monomer volume V_mon (0: S(q) only) | nm³ | 0 | [0, ∞) |

Conditions between parameters (checked before evaluation):

- error if `f != 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_weak_polyelectrolyte_plot.svg
:alt: plot of ff_js_weak_polyelectrolyte
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `c_s`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 0.7227 | evaluated at q = 1.000e-05 |
| R_g² (Guinier) | -45.98 | negative: I(q) rises at small q (contrast changes sign) |
| high-q slope d ln I / d ln q | -1.363 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_weak_polyelectrolyte")
p = f.defaults()[:9]  # [c_p, l, f, c_s, h, eps_r, T, Delta_eta, V_mon] = [0.1, 0.38, 0.1, 0.001, 0, 80.08, 293.1, 0, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- q must be in nm⁻¹ (the Bjerrum length is computed in nm); I(q) is in nm⁻¹ for Δη in nm⁻² and V_mon in nm³ (multiply by 10⁷ for cm⁻¹). Identical to Jscatter `weakPolyelectrolyte`.
- The RPA overestimates the peak for strongly charged chains (Muthukumar 2017).
- Port notes: q in nm^-1, c_p and c_s in mol/l, V_mon in nm^3, Delta_eta in nm^-2: I(q) in nm^-1 (x 1e7 for cm^-1). Delta_eta*V_mon = 0 returns the monomer structure factor S(q) itself. Identical to Jscatter weakPolyelectrolyte.

## References

1. Borue, V. Yu. & Erukhimovich, I. Ya. (1988). A statistical theory of weakly charged polyelectrolytes: fluctuations, equation of state and microphase separation. Macromolecules 21, 3240–3249. [doi:10.1021/ma00189a019](https://doi.org/10.1021/ma00189a019)
2. Joanny, J. F. & Leibler, L. (1990). Weakly charged polyelectrolytes in a poor solvent. J. Phys. France 51, 545–557. [doi:10.1051/jphys:01990005106054500](https://doi.org/10.1051/jphys:01990005106054500)
3. Muthukumar, M. (2017). 50th anniversary perspective: a perspective on polyelectrolyte solutions. Macromolecules 50, 9528–9560. [doi:10.1021/acs.macromol.7b01929](https://doi.org/10.1021/acs.macromol.7b01929)
4. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_ornstein_zernike`, {ref}`ff_js_polymer_cor_length`

The same model in other packages:

- Jscatter `sf.weakPolyelectrolyte`: same model
