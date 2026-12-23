```{raw} latex
\clearpage
```

(ff_js_multilayer)=
# Multilayer profile (boxes and Gaussians)

`ff_js_multilayer` · form factor · Jscatter model (Python)

| | |
|---|---|
| **Function** | `ff_js_multilayer`, `ff_py_js_multilayer` (pySASstudio), `_f` (amplitude) |
| **Type** | form factor |
| **Origin** | model of Jscatter, implemented in Python in pySASfit (no SASfit C plugin) |
| **pySASstudio menu** | Jscatter models ▸ Multi-shell bodies ▸ Multilayer profile (boxes and Gaussians) |
| **Python port** | `pysasfit.studio.ports.jscatter_shapes` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Python-only model; compared with Jscatter and with limiting cases in `tests/studio/test_jscatter_models.py` (deviations from Jscatter are explained in the notes). |

## Description

Planar cross section of a layered object (lipid bilayer, lamella, coating): |F(q)|² of a one-dimensional profile of up to four box layers and three Gaussian layers, with optional thickness fluctuations of the central layer.

## Sketch

:::{image} fig/ff_js_multilayer_profile.svg
:alt: sketch of Multilayer profile (boxes and Gaussians)
:width: 360px
:::

## Mathematics

A box of thickness $d_i$ centred at $a_i$ and a Gaussian
$\rho(z) = \frac{\eta g_i}{\sqrt{2\pi}}e^{-(z-z_i)^2/(2s_i^2)}$ have the amplitudes

$$
F_{box} = (\eta_i - \eta_{solv})\,d_i\,\frac{\sin(qd_i/2)}{qd_i/2}e^{iqa_i},\qquad
F_{gauss} = (\eta g_i - \eta_{solv})\,s_i\,e^{-q^2s_i^2/2}e^{iqz_i},
$$

$I(q) = |\sum F|^2$ (units $[\eta]^2$nm²; no Lorentz factor — multiply by $2\pi A/q^2$ for randomly oriented sheets of
area $A$). With $\sigma_d > 0$ the thickness of the central layer fluctuates by $\delta\sim N(0,\sigma_d)$: every edge
and centre beyond the middle moves by $+\delta/2$, the others by $-\delta/2$; $I$ is averaged by Gauss–Hermite
quadrature. The returned amplitude is $\mathrm{Re}\,F$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `n_box` | number of box layers | – | 3 | [0, 4] |
| 1 | `d1` | thickness d1 of box 1 | nm | 1 | [0, ∞) |
| 2 | `d2` | thickness d2 of box 2 | nm | 3 | [0, ∞) |
| 3 | `d3` | thickness d3 of box 3 | nm | 1 | [0, ∞) |
| 4 | `d4` | thickness d4 of box 4 | nm | 1 | [0, ∞) |
| 5 | `eta1` | SLD η1 of box 1 | [η] | 1 | (-∞, ∞) |
| 6 | `eta2` | SLD η2 of box 2 | [η] | -0.5 | (-∞, ∞) |
| 7 | `eta3` | SLD η3 of box 3 | [η] | 1 | (-∞, ∞) |
| 8 | `eta4` | SLD η4 of box 4 | [η] | 0 | (-∞, ∞) |
| 9 | `n_gauss` | number of Gaussian layers | – | 0 | [0, 3] |
| 10 | `z1` | centre z1 of Gaussian 1 | nm | 0 | (-∞, ∞) |
| 11 | `z2` | centre z2 of Gaussian 2 | nm | 0 | (-∞, ∞) |
| 12 | `z3` | centre z3 of Gaussian 3 | nm | 0 | (-∞, ∞) |
| 13 | `s1` | width s1 of Gaussian 1 | nm | 0.5 | [0, ∞) |
| 14 | `s2` | width s2 of Gaussian 2 | nm | 0.5 | [0, ∞) |
| 15 | `s3` | width s3 of Gaussian 3 | nm | 0.5 | [0, ∞) |
| 16 | `etag1` | SLD ηg1 of Gaussian 1 (area ηg s) | [η] | 0 | (-∞, ∞) |
| 17 | `etag2` | SLD ηg2 of Gaussian 2 (area ηg s) | [η] | 0 | (-∞, ∞) |
| 18 | `etag3` | SLD ηg3 of Gaussian 3 (area ηg s) | [η] | 0 | (-∞, ∞) |
| 19 | `ds` | Gaussian fluctuation (σ) of the central layer thickness | nm | 0 | [0, ∞) |
| 20 | `eta_solv` | SLD η_solv | [η] | 0 | (-∞, ∞) |
| 21 | `centred` | 1: box layers centred around z = 0 | – | 1 | {0, 1} |

Conditions between parameters (checked before evaluation):

- error if `n_box + n_gauss >= 1`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_js_multilayer_plot.svg
:alt: plot of ff_js_multilayer
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `ds`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 0.25 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 6.5 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -3.165 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_js_multilayer")
p = f.defaults()[:22]  # [n_box, d1, d2, d3, d4, eta1, eta2, eta3, eta4, n_gauss, z1, z2, z3, s1, s2, s3, etag1, etag2, etag3, ds, eta_solv, centred] = [3, 1, 3, 1, 1, 1, -0.5, 1, 0, 0, 0, 0, 0, 0.5, 0.5, 0.5, 0, 0, 0, 0, 0, 1]
q = np.logspace(-2, 1, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## Notes

- Python-only model: Jscatter has it, SASfit has no C plugin. pySASstudio offers it as `ff_py_js_…` in the menu **Jscatter models**.
- Identical to Jscatter `multilayer` for ds = 0. With ds > 0 Jscatter averages over 23 points within ±2σ and moves the centre of the central layer by -δ/2 together with its left edge (its centre is not beyond the middle), which breaks the symmetry of a symmetric profile; here the central layer stays centred (deviations up to 25 % near minima).
- Port notes: |F(q)|^2 of a planar density profile (units [eta]^2 length^2, no Lorentz factor: multiply by 2π A/q^2 for randomly oriented sheets of area A). The amplitude returned is Re F. Box layers d_i from z = 0 (centred = 1: around z = 0), Gaussian layers at z_i with width s_i and area eta_i s_i. ds: Gaussian fluctuation of the thickness of the central layer (Gauss-Hermite average; Jscatter: 23 points within ±2 ds). Identical to Jscatter multilayer for ds = 0.

## References

1. Nallet, F., Laversanne, R. & Roux, D. (1993). Modelling X-ray or neutron scattering spectra of lyotropic lamellar phases: interplay between form and structure factors. J. Phys. II France 3, 487–502. [doi:10.1051/jp2:1993146](https://doi.org/10.1051/jp2:1993146)
2. Pabst, G., Rappolt, M., Amenitsch, H. & Laggner, P. (2000). Structural information from multilamellar liposomes at full hydration: full q-range fitting with high quality X-ray data. Phys. Rev. E 62, 4000–4009. [doi:10.1103/PhysRevE.62.4000](https://doi.org/10.1103/PhysRevE.62.4000)
3. Biehl, R. (2019). Jscatter, a program for evaluation and analysis of experimental data. PLoS ONE 14, e0218789. [doi:10.1371/journal.pone.0218789](https://doi.org/10.1371/journal.pone.0218789)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_pcs_layeredcentrosymmetricxs`, {ref}`ff_js_multishell_disc`

The same model in other packages:

- Jscatter `ff.multilayer`: same for ds = 0; with ds > 0 Jscatter shifts the central layer
