```{raw} latex
\clearpage
```

(ff_dolgushev_krutyeva_polymer)=
# Rouse chain in a harmonic radial potential (Dolgushev–Krutyeva)

`ff_dolgushev_krutyeva_polymer` · form factor · plugin `polymer_confined`

| | |
|---|---|
| **Function** | `sasfit_ff_dolgushev_krutyeva_polymer` |
| **Type** | form factor |
| **Plugin** | `polymer_confined` |
| **SASfit menu** | Dolgushev-Krutyeva-polymer (group `ff_polymer_chains`, header `sasfit_polymer_confined.h`) |
| **C source** | `src/plugins/polymer_confined/sasfit_ff_dolgushev_krutyeva_polymer.c` |
| **Python port** | `pysasfit.studio.ports.micelles_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Form factor of a Gaussian (Rouse) chain of $N$ segments held near the axis of a cylindrical pore by a harmonic
radial potential (Dolgushev & Krutyeva 2012), orientation averaged. It goes over continuously from the free chain
(Debye function, weak confinement) to the strong-confinement channel limit of `ff_polymer_confined` (D = 1).

## Sketch

:::{image} fig/ff_dolgushev_krutyeva_polymer_sketch.svg
:alt: sketch of Rouse chain in a harmonic radial potential (Dolgushev–Krutyeva)
:width: 360px
:::

## Mathematics

**Discrete chain** (Zorn 2014, appendix, after Dolgushev & Krutyeva 2012). With the normal modes $p$ of the Rouse
chain, the transverse (confined, $X_{1p}$) and axial (free, $X_{3p}$) mode amplitudes are

$$
\langle X_{1p}^2\rangle = \Big[\frac{24N}{l^2}\sin^2\frac{p\pi}{2N} + \frac{16N}{d^2}\Big]^{-1},\qquad
\langle X_{3p}^2\rangle = \Big[\frac{24N}{l^2}\sin^2\frac{p\pi}{2N}\Big]^{-1},
$$

and for the segments $m, n$ (eigenvectors $\cos[p\pi(n-\tfrac12)/N]$)

$$
A_{mn} = 2\sum_{p=1}^{N-1}\langle X_{1p}^2\rangle\Big(\cos\tfrac{p\pi(n-\frac12)}{N} - \cos\tfrac{p\pi(m-\frac12)}{N}\Big)^2,
\qquad B_{mn}\ \text{the same with}\ X_{3p} .
$$

$2A$ and $2B$ are the mean square distances per transverse and along the axial direction. The orientation average of
$\exp(-q_\perp^2 A - q_\parallel^2 B)$ gives

$$
I(q) = \frac{|I_0|\sqrt\pi}{2N^2}\sum_{m,n=1}^{N}\frac{\mathrm{erf}\big(q\sqrt{B_{mn}-A_{mn}}\big)}{q\sqrt{B_{mn}-A_{mn}}}
\,e^{-A_{mn}q^2} .
$$

**Continuous chain** ($I_0 > 0$, the default): the continuum limit for contour positions $0 \le \mu \le \nu \le 1$,
with $a = \sqrt{8/3}\,Nl/d$,

$$
B = \frac{Nl^2}{6}(\nu-\mu),\qquad
A = \frac{Nl^2}{12\,a\sinh a}\big[2\cosh a - 2\cosh a(1-\nu-\mu) - 2\cosh a(1-\nu+\mu) + \cosh a(1-2\nu) + \cosh a(1-2\mu)\big],
$$

$$
I(q) = I_0\sqrt\pi\int_0^1\!\!\int_\mu^1 \frac{\mathrm{erf}\big(q\sqrt{B-A}\big)}{q\sqrt{B-A}}\,e^{-Aq^2}\,
\mathrm d\nu\,\mathrm d\mu .
$$

For $a \to 0$, $A \to B$ and $I$ is the Debye function of $R_g^2 = Nl^2/6$. For strong confinement $A$ saturates at
$\approx Nl^2/(6a)$ (the transverse excursion), and at small $q$ the curve follows the channel limit
${}_2F_2(\tfrac12, 1; \tfrac32, 3; -q^2R_0^2/6)$ with $R_0^2 = Nl^2$ (see the second plot).

**Parameter d.** Zorn (2014) defines the confinement by the rms displacement $d_Z$ of the segments from the axis,
$d_Z = d/(2\sqrt N)$ in terms of the length $d$ used here (DK's $\tilde d$); the potential acts more strongly on long
chains for fixed $d$.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R0` | not used (R₀² = N l²) | – | 1 | (-∞, ∞) |
| 1 | `d` | confinement length d (DK's d̃, of the order of the pore diameter); confinement term 16N/d² | nm | 40 | (0, ∞) |
| 2 | `l` | rms length l of one segment (spring) | nm | 4 | [0, ∞) |
| 3 | `Nl` | number of segments N (rounded for the discrete sums) | – | 100 | (0, ∞) |
| 4 | `I0` | forward scattering I(q = 0); I₀ < 0 selects the discrete Rouse sums with I(0) = |I₀| | [I] | 1 | (-∞, ∞) |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_dolgushev_krutyeva_polymer_plot.svg
:alt: plot of ff_dolgushev_krutyeva_polymer
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `d`.

:::{figure} fig/ff_dolgushev_krutyeva_polymer_limits.svg
:alt: Dolgushev–Krutyeva chain (N = 100, l = 4 nm, R₀ = √N l = 40 nm) for decreasing d, compared with the free chain (D = 3) and the channel limit (D = 1) of `ff_polymer_confined` (dotted)
:width: 560px

Dolgushev–Krutyeva chain (N = 100, l = 4 nm, R₀ = √N l = 40 nm) for decreasing d, compared with the free chain (D = 3) and the channel limit (D = 1) of `ff_polymer_confined` (dotted): strong confinement shows the channel behaviour at small q and returns to the free chain at large q.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.000e-06 |
| R_g (Guinier, from I(q) at small q) | 10.93 | R_g² = −3 d ln I / d(q²) at q → 0 |
| high-q slope d ln I / d ln q | -2.012 | fit over the last decade of the plot |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_dolgushev_krutyeva_polymer")
p = f.defaults()[:5]  # [R0, d, l, Nl, I0] = [1, 40, 4, 100, 1]
q = np.logspace(-3, 1, 200)
I = f.intensity(q, p)
```

## Notes

- The continuous (I₀ > 0) and the discrete (I₀ < 0) chains agree within 10⁻⁵ at small q and within 0.1–2 % at large q for very strong confinement only.
- Numerics: the integral over the triangle μ < ν is taken in t = ν − μ, where the integrand is concentrated in a layer t ≲ 6/(q²Nl²) at large q: C with the substitution t = x⁴ and `sasfit_cubature`, the port with geometric panels in t (C and port agree to 4·10⁻⁸).
- No amplitude and no volume function.
- Port notes: since 2026-12-18 C integrates in t = nu - mu (t = x^4); port and C with reference quadrature agree to 4e-8

## History

- 2026-11-27: the double integral covered only the half square μ < ν without the factor 2 (I(0) = I₀/2).
- 2026-12-12: the coefficient of cosh a in A was 1 instead of 2 (A < 0, I(q) grew with q), and a = √(2N/3) l/d instead of √(8/3) N l/d (fitted d change by about 2√N); discrete eigenvectors cos(pπ(n − ½)/N) (was n).
- 2026-12-18: C integrates in t = ν − μ (t = x⁴); the port's 96 × 96 grid on the triangle was too coarse for qR₀ ≳ 100 (30 % low at qR₀ = 400). C works on a local copy of the parameters (q and a/π were written into p[MAXPAR−2..−1] of the caller); d ≤ 0 and N ≤ 0 are rejected.

## References

1. Dolgushev, M. & Krutyeva, M. (2012). Coherent dynamic structure factor of a polymer chain confined into a harmonic radial potential. Macromol. Theory Simul. 21, 565–572. [doi:10.1002/mats.201200045](https://doi.org/10.1002/mats.201200045)
2. Zorn, R. (2014). Closed-form expressions for the form factor of a polymer under strong confinement. Macromol. Theory Simul. 23, 84–89. [doi:10.1002/mats.201300135](https://doi.org/10.1002/mats.201300135)
3. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_polymer_confined`, {ref}`ff_gauss`
