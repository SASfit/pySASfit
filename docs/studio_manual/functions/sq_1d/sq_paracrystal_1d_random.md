```{raw} latex
\clearpage
```

(sq_paracrystal_1d_aligned)=
(sq_paracrystal_orig_1d_random)=
(sq_paracrystal_orig_1d_aligned)=
(sq_paracrystal_1d_random)=
# 1D paracrystal

`sq_paracrystal_1d_random` · structure factor · plugin `sq_1d`

| | |
|---|---|
| **Function** | `sasfit_sq_paracrystal_1d_random`, `sasfit_sq_paracrystal_1d_aligned`, `sasfit_sq_paracrystal_orig_1d_random`, `sasfit_sq_paracrystal_orig_1d_aligned` |
| **Type** | structure factor |
| **Plugin** | `sq_1d` |
| **SASfit menu** | 1D paracrystal (random) (group `sq_plugins_hard_sphere`, header `sasfit_sq_1d.h`) |
| **C source** | `src/plugins/sq_1d/sasfit_sq_paracrystal_1d_random.c` |
| **Python port** | `pysasfit.studio.ports.sqother` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-07. |

## Description

Structure factor of a finite one-dimensional stack of N particles with Gaussian distributed nearest-neighbour distances (paracrystal of the first kind), averaged over the stack orientation; the aligned version keeps the stack direction fixed.

## Sketch

:::{image} fig/sq_paracrystal_1d_random_sketch.svg
:alt: sketch of 1D paracrystal
:width: 360px
:::

## Mathematics

For $N$ particles on a line whose neighbour distances are independent Gaussians (mean $D$, width $\sigma$), the
distance between particles $k$ apart is Gaussian with mean $kD$ and variance $k\sigma^2$, so

$$
S_N(t) = 1 + \frac{2}{N}\sum_{k=1}^{N-1} (N-k)\,\cos(kDt)\,e^{-k t^2\sigma^2/2}.
$$

A non-integer $N$ is handled by linear interpolation between $\lfloor N\rfloor$ and $\lfloor N\rfloor + 1$.
The random orientation average has the closed form

$$
\int_0^1 \cos(a x)\,e^{-b x^2}\,\mathrm dx = \frac{\sqrt\pi}{2\sqrt b}\,\mathrm{Re}\Big[e^{-a^2/4b}
- e^{ia - b}\,w\Big(\frac{a}{2\sqrt b} + i\sqrt b\Big)\Big]
$$

($w$ the Faddeeva function), with $a = kDq$, $b = kq^2\sigma^2/2$. The Bragg-like peaks at $q \approx 2\pi m/D$
broaden with $m$ (loss of long-range order), as for a liquid-like stack.

**Aligned version.** The aligned function has the extra parameters θ, φ (direction of the stacking axis, deg) and
ψ (direction of $\mathbf Q$ on the detector). Only the component of $\mathbf Q$ along the axis matters,
$t = q\cos\gamma$ with

$$
\cos\gamma = \cos\psi\cos\theta + \sin\psi\sin\theta\cos\varphi
$$

(θ = 0: axis along $x$, the direction ψ = 0 of the detector). The random version averages over the axis direction,
$S(q) = \int_0^1 S_{\rm aligned}(q x)\,\mathrm dx$.

**Orig versions.** `sq_paracrystal_orig_1d_random` and `sq_paracrystal_orig_1d_aligned` compute the same function
(the C code sums the series directly); the only difference is that the *orig* random version accepts σ = 0.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `D` | D: mean centre-to-centre distance | nm | 50 | [0, ∞) |
| 1 | `sigma` | σ: standard deviation of the distance | nm | 5 | (0, ∞) |
| 2 | `N` | N: number of particles in the stack (non-integer: interpolation) | – | 10 | [1, ∞) |

Conditions between parameters (checked before evaluation):

- error if `sigma == 0`

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/sq_paracrystal_1d_random_plot.svg
:alt: plot of sq_paracrystal_1d_random
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `sigma`.

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| S(q → 0) | 10 |  |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("sq_paracrystal_1d_random")
p = f.defaults()[:3]  # [D, sigma, N] = [50, 5, 10]
q = np.linspace(0, 0.5, 200)
S = f.intensity(q, p)
```

## Notes

- σ = 0 is refused by sq_paracrystal_1d_random ("sigma != 0 required"), allowed by the orig version.
- Port notes: orientation average in closed form with the Faddeeva function; C fixed: fractional N

## References

1. Hosemann, R. & Bagchi, S. N. (1962). Direct Analysis of Diffraction by Matter. Amsterdam: North-Holland. (Paracrystal theory.)
2. Guinier, A. (1963). X-Ray Diffraction in Crystals, Imperfect Crystals, and Amorphous Bodies. San Francisco: Freeman.
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`sq_clusteryukawa`, {ref}`sq_cluster__linear_chain_`, {ref}`sq_paracrystalline`, {ref}`sq_perfect_ordered`

Cross-checked relations (regression tests of pySASfit):

- For integer N and ν = 0, {ref}`sq_paracrystalline` is N × {ref}`sq_paracrystal_1d_aligned` with D = d, σ = Δ and the stack axis along Q (θ = ψ = 0) (agreement $10^{-13}$). Non-integer N is interpolated differently: {ref}`sq_paracrystalline` interpolates $S_N$, {ref}`sq_paracrystal_1d_aligned` $S_N/N$.
- For integer N and ν = 0, {ref}`sq_perfect_ordered` is N × {ref}`sq_paracrystal_orig_1d_aligned` with D = d, σ = 0 and θ = ψ = 0.
- {ref}`sq_clusteryukawa` is `sq_one_yukawa` times {ref}`sq_paracrystal_1d_random` with σ = Δ and N = n.
