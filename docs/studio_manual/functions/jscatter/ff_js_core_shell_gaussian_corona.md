```{raw} latex
\clearpage
```

(ff_js_core_shell_gaussian_corona)=
# Core-shell sphere with polymer corona

`ff_js_core_shell_gaussian_corona` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_core_shell_gaussian_corona`, `ff_py_js_core_shell_gaussian_corona` (pySASstudio), `_f` (amplitude) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Micelles ▸ Core-shell sphere with polymer corona |
| **Python port** | `pysasfit.studio.ports.jscatter_polymers` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Block copolymer micelle or grafted nanoparticle: a core-shell sphere with N_agg polymer chains (N_mon monomers, Flory exponent ν) grafted to its outer surface, in the form of Pedersen & Gerstenberg; optionally with Jscatter's approximation of the chain amplitude.

## Sketch

:::{image} fig/ff_js_core_shell_gaussian_corona_sketch.svg
:alt: sketch of Core-shell sphere with polymer corona
:width: 360px
:::

## Mathematics

With the core-shell amplitude
$A_{cs} = \tfrac{4\pi}{3}\big[(\eta_{core}-\eta_{shell})R_c^3\Phi(qR_c) + (\eta_{shell}-\eta_{solv})R_s^3\Phi(qR_s)\big]$,
the chain excess $F_c = N_{mon}V_{mon}(\eta_{coil}-\eta_{solv})$ and $R_d = R_s + dR_g$,

$$
I(q) = A_{cs}^2 + N_{agg}F_c^2P(q) + 2N_{agg}A_{cs}F_c\,\psi(q)\frac{\sin qR_d}{qR_d}
+ N_{agg}(N_{agg}-1)F_c^2\,\psi^2(q)\left(\frac{\sin qR_d}{qR_d}\right)^2 .
$$

For chains with $\langle r^2(n)\rangle = a^2n^{2\nu}$ and $x = q^2a^2N_{mon}^{2\nu}/6$,
$R_g^2 = a^2N_{mon}^{2\nu}/[(2\nu+1)(2\nu+2)]$,

$$
P = 2\int_0^1(1-t)e^{-xt^{2\nu}}\mathrm dt, \qquad
\psi = \int_0^1 e^{-xt^{2\nu}}\mathrm dt = \frac{\gamma\!\left(\frac1{2\nu},x\right)}{2\nu\,x^{1/(2\nu)}}
\quad(\text{mode } 0)
$$

($\psi$ is the amplitude of a chain about its grafted end; for $\nu = 1/2$, $\psi = (1-e^{-x})/x$, Pedersen &
Gerstenberg 1996). Mode 1 uses $\psi = \sqrt P$ as Jscatter.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R_c` | core radius R_c | nm | 4 | [0, ∞) |
| 1 | `R_s` | outer radius R_s of the shell | nm | 5 | [R_c, ∞) |
| 2 | `N_agg` | number N_agg of chains | – | 30 | [0, ∞) |
| 3 | `N_mon` | monomers N_mon per chain | – | 60 | [1, ∞) |
| 4 | `V_mon` | monomer volume V_mon | nm³ | 0.1 | [0, ∞) |
| 5 | `a` | monomer segment length a | nm | 0.5 | [0, ∞) |
| 6 | `nu` | Flory exponent ν of the chains | – | 0.5 | (0, 1) |
| 7 | `eta_core` | SLD η_core of the core | [η] | 2 | (-∞, ∞) |
| 8 | `eta_shell` | SLD η_shell of the shell | [η] | 1 | (-∞, ∞) |
| 9 | `eta_coil` | SLD η_coil of the chain material | [η] | 0.8 | (-∞, ∞) |
| 10 | `eta_solv` | SLD η_solv of the solvent | [η] | 0.1 | (-∞, ∞) |
| 11 | `d` | chains start at R_s + d R_g | – | 1 | [0, ∞) |
| 12 | `mode` | 0: chain amplitude about the grafted end, 1: √P (Jscatter) | – | 0 | {0, 1} |

Conditions between parameters (checked before evaluation):

- error if `R_s >= R_c`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_core_shell_gaussian_corona_plot.svg
:alt: plot of ff_js_core_shell_gaussian_corona
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `N_agg`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 7.488e+05 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 4.302 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.64 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_core_shell_gaussian_corona")
p = f.defaults()[:13]  # [R_c, R_s, N_agg, N_mon, V_mon, a, nu, eta_core, eta_shell, eta_coil, eta_solv, d, mode] = [4, 5, 30, 60, 0.1, 0.5, 0.5, 2, 1, 0.8, 0.1, 1, 0]
q = np.logspace(-2, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- For R_s = R_c, ν = 1/2 and mode 0 identical to `ff_sphere_chains_rw_` (n_agg = N_agg/(4π R_c²), V_brush = N_mon V_mon).
- Mode 1 equals Jscatter `sphereCoreShellGaussianCorona` except for the chain volume: Jscatter uses N_agg·V_mon instead of N_mon·V_mon (a typo; its `sphereGaussianCorona` uses N_mon).
- Chains do not interact (no excluded volume between chains); for dense coronas use the models with a corona profile.
- Port notes: mode 0: chain amplitude about its grafted end (Pedersen-Gerstenberg), mode 1: sqrt(P) about a chain centre (Jscatter sphereCoreShellGaussianCorona). Chain volume N_mon*V_mon (Jscatter: N_agg*V_mon).

## References

1. Pedersen, J. S. & Gerstenberg, M. C. (1996). Scattering form factor of block copolymer micelles. Macromolecules 29, 1363–1365. [doi:10.1021/ma9512115](https://doi.org/10.1021/ma9512115)
2. Pedersen, J. S. (2000). Form factors of block copolymer micelles with spherical, ellipsoidal and cylindrical cores. J. Appl. Cryst. 33, 637–640. [doi:10.1107/S0021889899012248](https://doi.org/10.1107/S0021889899012248)
3. Hammouda, B. (2016). Form factors for branched polymers with excluded volume. J. Res. NIST 121, 139–164. [doi:10.6028/jres.121.006](https://doi.org/10.6028/jres.121.006)
4. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
5. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_sphere_chains_rw_`, {ref}`ff_sphere_chains_saw_`, {ref}`ff_js_flowerlike_micelle`, {ref}`ff_js_multishell_sphere`

Cross-checked relations (regression tests of pySASfit):

- {ref}`ff_js_core_shell_gaussian_corona` with $R_s = R_c$, ν = 1/2 and mode 0 is {ref}`ff_sphere_chains_rw_` with $n_{agg} = N_{agg}/(4\pi R_c^2)$, $V_{brush} = N_{mon}V_{mon}$ (agreement $10^{-15}$).

The same model in other packages:

- Jscatter `ff.sphereCoreShellGaussianCorona`: mode 1; Jscatter's chain volume is N_agg V_mon (typo)
