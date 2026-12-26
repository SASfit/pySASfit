```{raw} latex
\clearpage
```

(ff_js_flowerlike_micelle)=
# Flower-like micelle (sphere with polymer loops)

`ff_js_flowerlike_micelle` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_flowerlike_micelle`, `ff_py_js_flowerlike_micelle` (pySASstudio), `_f` (amplitude) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Micelles ▸ Flower-like micelle (sphere with polymer loops) |
| **Python port** | `pysasfit.studio.ports.jscatter_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Micelle of telechelic polymers (both chain ends in the core): a sphere decorated with N_ring polymer loops whose ends are anchored on the surface.

## Sketch

:::{image} fig/ff_js_flowerlike_micelle_sketch.svg
:alt: sketch of Flower-like micelle (sphere with polymer loops)
:width: 360px
:::

## Mathematics

As for grafted chains (see `ff_js_core_shell_gaussian_corona`), with the sphere amplitude
$A = \tfrac{4\pi}{3}R^3(\eta_{sphere}-\eta_{solv})\Phi(qR)$, the loop excess
$F = N_{mon}V_{mon}(\eta_{ring}-\eta_{solv})$ and $R_d = R + dR_{g,ring}$:

$$
I(q) = A^2 + N_rF^2P_{ring} + 2N_rAF\psi\frac{\sin qR_d}{qR_d} + N_r(N_r-1)F^2\psi^2\left(\frac{\sin qR_d}{qR_d}\right)^2.
$$

A loop of $N$ monomers with $\langle r^2\rangle = a^2[Nt(1-t)]^{2\nu}$ between points a contour fraction $t$ apart has

$$
P_{ring} = \int_0^1 e^{-x[t(1-t)]^{2\nu}}\mathrm dt,\qquad x = \frac{q^2a^2N^{2\nu}}6,\qquad
R_{g,ring}^2 = \frac{a^2N^{2\nu}}2B(2\nu+1,2\nu+1),
$$

and, by the symmetry of the ring, the amplitude about any monomer — the anchor — is the same integral:
$\psi = P_{ring}$ (mode 0). Mode 1 uses $\psi = \sqrt{P_{ring}}$ about the loop centre as Jscatter. For $\nu = 1/2$
$P_{ring}$ is Casassa's ring.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | sphere radius R | nm | 5 | [0, ∞) |
| 1 | `N_ring` | number N_ring of loops | – | 30 | [0, ∞) |
| 2 | `N_mon` | monomers N_mon per loop | – | 60 | [1, ∞) |
| 3 | `V_mon` | monomer volume V_mon | nm³ | 0.1 | [0, ∞) |
| 4 | `a` | monomer segment length a | nm | 0.5 | [0, ∞) |
| 5 | `nu` | Flory exponent ν | – | 0.5 | (0, 1) |
| 6 | `eta_sphere` | SLD η_sphere | [η] | 2 | (-∞, ∞) |
| 7 | `eta_ring` | SLD η_ring of the loop material | [η] | 0.8 | (-∞, ∞) |
| 8 | `eta_solv` | SLD η_solv | [η] | 0.1 | (-∞, ∞) |
| 9 | `d` | loops anchored at R + d R_g,ring | – | 1 | [0, ∞) |
| 10 | `mode` | 0: loop amplitude about its anchor, 1: √P (Jscatter) | – | 0 | {0, 1} |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_flowerlike_micelle_plot.svg
:alt: plot of ff_js_flowerlike_micelle
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `N_ring`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1.256e+06 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 4.217 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.091 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_flowerlike_micelle")
p = f.defaults()[:11]  # [R, N_ring, N_mon, V_mon, a, nu, eta_sphere, eta_ring, eta_solv, d, mode] = [5, 30, 60, 0.1, 0.5, 0.5, 2, 0.8, 0.1, 1, 0]
q = np.logspace(-2, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Mode 1 with ν = 1/2 equals Jscatter `flowerlikeMicelle`. For ν ≠ 1/2 Jscatter's `ringPolymer` uses Hammouda's 2∫(1-t) exp(-x t^{2ν}(1-t^{2ν})) dt, which is not symmetric in t ↔ 1-t; this model uses the symmetric form [t(1-t)]^{2ν}.
- Port notes: mode 0: loop amplitude about its anchor = ring form factor, mode 1: sqrt(P_ring) about the loop centre (Jscatter flowerlikeMicelle). Ring statistics <r^2> = a^2 (N t(1-t))^(2nu); for nu = 1/2 identical to Jscatter's ringPolymer.

## References

1. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
2. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
3. Casassa, E. F. (1965). Some statistical properties of flexible ring polymers. J. Polym. Sci. A 3, 605–614. [doi:10.1002/pol.1965.100030217](https://doi.org/10.1002/pol.1965.100030217)
4. Hammouda, B. (2016). Form factors for branched polymers with excluded volume. J. Res. NIST 121, 139–164. [doi:10.6028/jres.121.006](https://doi.org/10.6028/jres.121.006)
5. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
6. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_js_core_shell_gaussian_corona`, {ref}`ff_ringpolymerCasassa`, {ref}`ff_sphere_chains_rw_`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_flowerlike_micelle` with ν = 1/2, $\eta_{sphere} = \eta_{solv}$ and one loop is {ref}`ff_ringpolymerCasassa` with $R_g^2 = N_{mon}a^2/12$.

The same model in other packages:

- Jscatter `ff.flowerlikeMicelle`: mode 1, same for ν = 1/2; for ν ≠ 1/2 Jscatter takes its ringPolymer (Hammouda's ⟨r²(s)⟩ ∝ s^(2ν)(1 − s^(2ν)), not symmetric in s ↔ 1 − s, and its R_g), this function the symmetric [s(1 − s)]^(2ν): 21 % apart at ν = 0.6; with Jscatter's ring the two formulas agree to 10⁻¹⁵
