```{raw} latex
\clearpage
```

(ff_pcs_layeredcentrosymmetricxs)=
(ff_pcs_bilayergauss)=
(ff_pcs_twoinfinitelythinlayers)=
(ff_pcs_homogeneousplate)=
# Planar cross sections: plate, layered, Gaussian bilayer, two thin layers

`ff_pcs_homogeneousplate` · form factor · plugin `thin_objects`

| | |
|---|---|
| **Function** | `sasfit_ff_pcs_homogeneousplate`, `sasfit_ff_pcs_layeredcentrosymmetricxs`, `sasfit_ff_pcs_bilayergauss`, `sasfit_ff_pcs_twoinfinitelythinlayers`, `_f` (amplitude) |
| **Type** | form factor |
| **Plugin** | `thin_objects` |
| **SASfit menu** | Pcs:homogeneousPlate (group `ff_plugins_pcslocalplanar`, header `sasfit_thin_objects.h`) |
| **C source** | `src/plugins/thin_objects/sasfit_ff_pcs_homogeneousplate.c` |
| **Python port** | `pysasfit.studio.ports.thin_objects` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-10. |

## Description

Cross-section factors P_cs(q) of planar layers (per unit area): homogeneous plate, a centrosymmetric core-shell layer, a bilayer of Gaussian head and tail profiles, and two infinitely thin layers; for vesicles, discs and lamellae in the decoupling approximation.

## Sketch

:::{figure} fig/sasfit_anisotropic_Pcs_homogeneousXS_txt.png
:alt: Homogeneous layer of thickness t
:width: 380px

Homogeneous layer of thickness t. (Figure from the SASfit manual.)
:::

:::{figure} fig/sasfit_anisotropic_planar2thin_txt.png
:alt: Two infinitely thin layers at the distance t
:width: 380px

Two infinitely thin layers at the distance t. (Figure from the SASfit manual.)
:::

## Mathematics

**Homogeneous plate:** $P_{cs} = (\eta_L - \eta_{\rm solv})^2\big\langle t^2j_0(qt/2)^2\big\rangle_t$
(σ_t ≤ 10⁻⁶: monodisperse).

**Layered centrosymmetric** (`ff_pcs_layeredcentrosymmetricxs`: core thickness $L_c$, shell thickness $L_{sh}$ on
both sides, widths, $\eta_{Lc}$, $\eta_{Lsh}$, $\eta_{\rm solv}$):
$P_{cs} = \big\langle\big[(\eta_{sh}-\eta_{\rm solv})(L_c+2L_{sh})\,j_0\big(\tfrac{q(L_c+2L_{sh})}{2}\big) - (\eta_{sh}-\eta_c)L_c\,j_0\big(\tfrac{qL_c}{2}\big)\big]^2\big\rangle$.

**Gaussian bilayer** (`ff_pcs_bilayergauss`: σ_core, b_core, σ_out, b_out, D, σ_D): a Gaussian core profile and two
Gaussian head groups at ±νD/2,
$P_{cs} = \big\langle\big(\sqrt{2\pi}\sigma_cb_ce^{-q^2\sigma_c^2/2} + 2\sqrt{2\pi}\sigma_ob_oe^{-q^2\sigma_o^2/2}\cos(qD\nu/2)\big)^2\big\rangle_\nu$,
ν log-normal with median 1 and width σ_D.

**Two infinitely thin layers** (`ff_pcs_twoinfinitelythinlayers`: t, σ_t): $P_{cs} = \langle\cos^2(qt/2)\rangle_t$,
normalised to $P_{cs}(0) = 1$.

$j_0(x) = \sin x/x$.

**Size distributions.** Every length with a width σ has a log-normal distribution with that median and width
(σ = 0: monodisperse); the averages are done by Gauss–Legendre in ln(size) over ±10σ, on panels sized to the phase.

**Decoupling.** For objects whose thickness is small compared with their other dimensions,
$P(q) \approx P_{cs}(q)\,P'(q)$ (Pedersen 1997): the cross-section factor $P_{cs}$ (per unit length or area) times
the form factor $P'$ of the infinitely thin object (line, disc, shell); see the structure-factor slot functions
{ref}`sq_p__q___rod`, {ref}`sq_p__q___thin_disc`, {ref}`sq_p__q___thin_ellipsoidal_shell` and
{ref}`sq_p__q___thin_hollow_cylinder`.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `t` | t: thickness (median) | nm | 4 | [0, ∞) |
| 1 | `sigma_t` | σ_t: width of the log-normal of t | – | 0 | [0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `dummy` | unused | – |  | unused |
| 4 | `eta_L` | η_L: scattering length density of the layer | nm⁻² | 1 | ℝ |
| 5 | `eta_solv` | η_solv: scattering length density of the solvent | nm⁻² | 0 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_pcs_homogeneousplate_plot.svg
:alt: plot of ff_pcs_homogeneousplate
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma_t`.

:::{figure} fig/ff_pcs_homogeneousplate_cmp.svg
:alt: The four planar cross sections with their default parameters.
:width: 560px

The four planar cross sections with their default parameters.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 16 | evaluated at q = 1.000e-05 |
| R_g (Guinier, from I(q) at small q) | 2 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.814 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_pcs_homogeneousplate")
p = f.defaults()[:6]  # [t, sigma_t, dummy, dummy, eta_L, eta_solv] = [4, 0, 0, 0, 1, 0]
q = np.logspace(-2, 0.699, 200)
I = f.intensity(q, p)
F = f.amplitude(q, p)  # scattering amplitude
```

## History

- 2026-11-24: Pcs:BilayerGauss used an uninitialised parameter structure for the log-normal and had no amplitude (C fixed).

## References

1. Pedersen, J. S. (1997). Analysis of small-angle scattering data from colloids and polymer solutions: modeling and least-squares fitting. Adv. Colloid Interface Sci. 70, 171–210. [doi:10.1016/S0001-8686(97)00312-6](https://doi.org/10.1016/S0001-8686(97)00312-6)
2. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_disc_sd_homoxs`, {ref}`ff_ellsh_sd_homoxs`, {ref}`ff_pcs_plate_chains_rw_`
