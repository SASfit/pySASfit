```{raw} latex
\clearpage
```

(ff_polymer_confined)=
# Gaussian chain under strong confinement (channel, film)

`ff_polymer_confined` · form factor · plugin `polymer_confined`

| | |
|---|---|
| **Function** | `sasfit_ff_polymer_confined` |
| **Type** | form factor |
| **Plugin** | `polymer_confined` |
| **SASfit menu** | polymer_confined (group `ff_polymer_chains`, header `sasfit_polymer_confined.h`) |
| **C source** | `src/plugins/polymer_confined/sasfit_ff_polymer_confined.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-09. |

## Description

Form factor of an ideal chain whose segments can move freely in only $D$ of the three directions (Zorn 2014): $D = 1$
a chain in a narrow channel, $D = 2$ a chain in a thin film, $D = 3$ the free chain (Debye function). Strong
confinement means that the channel or film is narrow compared with the size of the chain; the orientation of the
confinement is averaged (powder average).

## Sketch

:::{image} fig/ff_polymer_confined_sketch.svg
:alt: sketch of Gaussian chain under strong confinement (channel, film)
:width: 360px
:::

## Mathematics

In each of the $D$ free directions the distance of two segments is Gaussian with the bulk variance
$|i-j|\,l^2/3$; in the confined directions it is (nearly) zero. The anisotropic form factor of an oriented channel is
$P^{(2)} = {}_1F_1(1; 3; -q_x^2R_0^2/6)$; averaging over the orientation of the confinement gives for all $D$ one
hypergeometric function (Zorn 2014, eq. 26)

$$
I(q) = I_0\;{}_2F_2\!\left(\frac D2, 1;\ \frac32, 3;\ -\frac{q^2R_0^2}{6}\right) .
$$

$D = 3$ is the Debye function with $R_g^2 = R_0^2/6$, $D = 1$ has the closed form
$P = \big[4\sqrt\pi z^{3/2}\mathrm{erf}\sqrt z - 6z + 2 - 2e^{-z}(1-2z)\big]/(3z^2)$, $z = q^2R_0^2/6$ (eq. 14). In
general the confined chain has

$$
\langle R^2\rangle = \frac{D}{3}R_0^2,\qquad R_g^2 = \frac{D}{18}R_0^2,\qquad
I \simeq I_0\Big(1 - \frac{q^2R_g^2}{3}\Big) .
$$

At large $q$ the channel behaves like a thin rod, $P \simeq 4\sqrt{6\pi}/(3qR_0) \propto q^{-1}$, the film like a
free chain with a logarithmic correction, $P \simeq (\ln z - 1 + \gamma + 2\ln 2)/z \approx 12\ln(qR_0)/(qR_0)^2$ (eqs. 16, 24, 25; $\gamma$ Euler's constant), the free chain as
$12/(qR_0)^2$.

**Numerics.** Power series of ${}_2F_2$ for $q^2R_0^2 < 1$; above it a closed form through
${}_1F_1(D/2-2; -1/2; -z)$, which for $z > 40$ is evaluated by its asymptotic series (GSL fails there for
$D \geq 4$). At $D = 2$ and $D = 4$ the closed form is 0/0: the port uses mpmath there.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R0` | rms end-to-end distance R₀ of the free (bulk) chain, R₀² = N l² | nm | 10 | [0, ∞) |
| 1 | `D` | number D of unconfined dimensions (1 channel, 2 film, 3 free; non-integer values allowed) | – | 2.5 | [0, ∞) |
| 2 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_polymer_confined_plot.svg
:alt: plot of ff_polymer_confined
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `D`.

:::{figure} fig/ff_polymer_confined_asymptotes.svg
:alt: Strong confinement
:width: 560px

Strong confinement: D = 1 (channel), 2 (film) and 3 (free chain), with the large-q asymptotes 4√(6π)/(3qR₀) (channel), (ln z − 1 + γ + 2 ln 2)/z with z = (qR₀)²/6 (film) and 12/(qR₀)² (Debye).
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 3.727 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -1.868 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_polymer_confined")
p = f.defaults()[:3]  # [R0, D, I0] = [10, 2.5, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- The model is the limit of infinitely strong confinement: it does not describe the return to the free chain at q larger than the inverse width of the channel or film. For finite harmonic confinement use `ff_dolgushev_krutyeva_polymer`.
- D > 3 is allowed by the code but has no physical meaning.
- No amplitude and no volume function (`_f`, `_v` return 0).

## History

- 2026-11-27: port; at D = 2 and D = 4 the closed form is 0/0 (series / mpmath).
- 2026-12-12: GSL ₁F₁(D/2 − 2; −1/2; −z) failed for z ≳ 40 (I = −∞ for D ≥ 4 at qR₀ ≳ 100); replaced by the asymptotic series (agreement with mpmath ≤ 10⁻⁹).

## References

1. Zorn, R. (2014). Closed-form expressions for the form factor of a polymer under strong confinement. Macromol. Theory Simul. 23, 84–89. [doi:10.1002/mats.201300135](https://doi.org/10.1002/mats.201300135)
2. Dolgushev, M. & Krutyeva, M. (2012). Coherent dynamic structure factor of a polymer chain confined into a harmonic radial potential. Macromol. Theory Simul. 21, 565–572. [doi:10.1002/mats.201200045](https://doi.org/10.1002/mats.201200045)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_dolgushev_krutyeva_polymer`, {ref}`ff_gauss`, {ref}`ff_generalized_gaussian_coil`
