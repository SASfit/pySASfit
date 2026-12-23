```{raw} latex
\clearpage
```

(ff_gz_dab)=
(ff_gz_generalized_dab)=
(ff_gz_ggc)=
(ff_gz_sphere)=
# SESANS projected correlation functions G(z) − G(0)

`ff_gz_sphere` · form factor · plugin `sesans`

| | |
|---|---|
| **Function** | `sasfit_ff_gz_sphere`, `sasfit_ff_gz_dab`, `sasfit_ff_gz_generalized_dab`, `sasfit_ff_gz_ggc` |
| **Type** | form factor |
| **Plugin** | `sesans` |
| **SASfit menu** | G_Sphere(delta) (group `ff_sesans`, header `sasfit_sesans.h`) |
| **C source** | `src/plugins/sesans/sasfit_ff_gz_sphere.c` |
| **Python port** | `pysasfit.studio.ports.magnetic_b10` |
| **Orientation** | isotropic (depends only on the modulus q of the scattering vector) |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-12. |

## Description

Spin-echo SANS measures the projected correlation function G(z). These functions return G(z) − G(0) as a function of the spin-echo length z for spheres (ff_gz_sphere), the Debye–Anderson–Brumberger model (ff_gz_dab), its generalisation with a Hurst exponent (ff_gz_generalized_dab) and the generalised Gaussian coil (ff_gz_ggc).

## Sketch

:::{image} fig/ff_gz_sphere_sketch.svg
:alt: sketch of SESANS projected correlation functions G(z) − G(0)
:width: 360px
:::

## Mathematics

The SESANS signal of a dilute sample is $P(z)/P(0) = \exp\{\Sigma_t t\,[G(z)/G(0) - 1]\}$, with the projection

$$
G(z) = \frac{1}{k_0^2}\int_0^\infty J_0(qz)\,\frac{\mathrm d\Sigma}{\mathrm d\Omega}(q)\,q\,\mathrm dq .
$$

The functions return the decaying part $G(z) - G(0)$ (0 at z = 0):

| function | G(z) | G(0) |
|---|---|---|
| `ff_gz_sphere` | $\pi R^4\eta^2 f(\xi)$, $\xi = z/2R$ | $2\pi R^4\eta^2$ |
| `ff_gz_dab` | $G(0)\,u\,K_1(u)$, $u = z/\xi$ | $16\pi\xi^4\eta^2$ |
| `ff_gz_generalized_dab` | $\frac{\eta^2V^2}{2\pi a^2\Gamma(3/2+H)}\big(\frac u2\big)^{H+1/2}K_{H+1/2}(u)$, $u = z/a$ | $\frac{\eta^2V^2}{2\pi a^2(1+2H)}$ |
| `ff_gz_ggc` | $\frac{4\pi\beta^2}{(2\pi)^2\nu z^2}\big[w^{1/2\nu}\Gamma(1-\tfrac{1}{2\nu},w) - w^{1/\nu}\Gamma(1-\tfrac1\nu,w)\big]$ | $\frac{3\pi\beta^2}{(2\pi)^2(1-5\nu^2+4\nu^4)R_g^2}$ |

with $f(\xi) = \sqrt{1-\xi^2}\,(2+\xi^2) + \xi^2(4-\xi^2)\ln\frac{\xi}{1+\sqrt{1-\xi^2}}$ for $\xi \le 1$ and
$f = 0$ beyond for the sphere, $V = (2a)^3\pi^{3/2}\,(H)_{3/2}$ (Pochhammer symbol) for the generalised DAB model and
$w = \frac{3z^2}{4(1+3\nu+2\nu^2)R_g^2}$ for the generalised Gaussian coil. The generalised DAB model reduces to
the DAB model for H = 1/2.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `R` | R, ξ, a or R_g: size parameter of the model (see the table) | nm | 50 | (0, ∞) |
| 1 | `dummy` | H or ν: second shape parameter (gDAB: Hurst exponent H; gGC: Flory exponent ν; else unused) | – |  | (0, ∞) |
| 2 | `dummy` | unused | – |  | unused |
| 3 | `eta` | η (gGC: β², the forward intensity scale) | nm⁻² | 1 | ℝ |

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_gz_sphere_plot.svg
:alt: plot of ff_gz_sphere
:width: 560px
:::

Computed with the Python port for the default parameters (black) and other values of `R`.

:::{figure} fig/ff_gz_sphere_models.svg
:alt: G(z)/G(0) − 1 of the four models for size parameter 50 nm (gDAB H = 0.6, gGC ν = 0.4).
:width: 560px

G(z)/G(0) − 1 of the four models for size parameter 50 nm (gDAB H = 0.6, gGC ν = 0.4).
:::

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_gz_sphere")
p = f.defaults()[:4]  # [R, dummy, dummy, eta] = [50, 0, 0, 1]
x = np.linspace(0, 150, 200)
y = f.intensity(x, p)  # f(x)
```

## Notes

- The abscissa is the spin-echo length z, not q.
- Near z = 0 the C versions of gDAB and gGC lose digits by cancellation (G(z) − G(0)); the port uses Taylor series (gDAB) and checked values (gGC, mpmath).
- Port notes: x = spin-echo length z; G(z) - G(0)

## References

1. Andersson, R., van Heijkamp, L. F., de Schepper, I. M. & Bouwman, W. G. (2008). Analysis of spin-echo small-angle neutron scattering measurements. J. Appl. Cryst. 41, 868–885. [doi:10.1107/S0021889808026770](https://doi.org/10.1107/S0021889808026770)
2. Krouglov, T., de Schepper, I. M., Bouwman, W. G. & Rekveldt, M. T. (2003). Real-space interpretation of spin-echo small-angle neutron scattering. J. Appl. Cryst. 36, 117–124. [doi:10.1107/S0021889802020368](https://doi.org/10.1107/S0021889802020368)
3. Debye, P., Anderson, H. R. & Brumberger, H. (1957). Scattering by an inhomogeneous solid. II. The correlation function and its application. J. Appl. Phys. 28, 679–683. [doi:10.1063/1.1722830](https://doi.org/10.1063/1.1722830)
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_msas_spheres`, {ref}`ff_g_dab`, {ref}`ff_generalized_gaussian_coil`
