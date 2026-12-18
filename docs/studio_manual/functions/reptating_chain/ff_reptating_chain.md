```{raw} latex
\clearpage
```

(ff_reptating_chain)=
# Reptating chain after a stretching step (Hong–Noolandi)

`ff_reptating_chain` · form factor · plugin `reptating_chain`

| | |
|---|---|
| **Function** | `sasfit_ff_reptating_chain` |
| **Type** | form factor |
| **Plugin** | `reptating_chain` |
| **SASfit menu** | reptating chain (group `ff_plugins_deformed_textured`, header `sasfit_reptating_chain.h`) |
| **C source** | `src/plugins/reptating_chain/sasfit_ff_reptating_chain.c` |
| **Python port** | `pysasfit.studio.ports.reptation` |
| **Orientation** | ψ-dependent (2D): ψ = p[5], direction of q on the detector |
| **Validation** | Port and C function agree to a relative deviation ≤ 1e-06 (the C code integrates numerically with SASfit's precision setting). |

## Description

Non-equilibrium form factor of a labelled chain in a polymer melt that was stretched uniaxially by $\lambda$ (along
$\theta_0$ on the detector) and then relaxes by reptation: at $t = 0$ the affinely deformed and retracted coil, for
$t \gg \tau$ the isotropic coil again. For SANS on step-strain or elongated melts (Boué et al. 1982).

## Sketch

:::{image} fig/ff_reptating_chain_sketch.svg
:alt: sketch of Reptating chain after a stretching step (Hong–Noolandi)
:width: 360px
:::

## Mathematics

**Model** (Hong & Noolandi 1983). A melt is stretched uniaxially by $\lambda$ at time 0 along $\theta_0$ (detector
plane). After a fast Rouse retraction inside the affinely deformed tube, the labelled chain leaves its deformed tube by
reptation (tube renewal from the ends, reptation time $\tau$). The continuum limit of the earthworm model gives

$$
\frac{I}{I_0} = D(\alpha) + \frac{\alpha-\beta}{6}\big(1+e^{-\alpha}\big)H\Big(\alpha,\frac t\tau\Big)
 + \frac{(\alpha-\beta)^2}{6}\,e^{-\beta}\int_0^1 y^3e^{\beta y}\big(1+e^{-\alpha y}\big)
 H\Big(\alpha y,\frac{t}{\tau y^2}\Big)\mathrm dy ,
$$

$$
H(x, t/\tau) = \frac{96}{\pi^2}\sum_{n\ \rm odd}\frac{e^{-n^2t/\tau}}{n^2(n^2\pi^2 + x^2)},\qquad
D(x) = \frac{2(x - 1 + e^{-x})}{x^2},
$$

with $\alpha = q^2R_g^2$ (undeformed chain) and

$$
\beta = \big(\lambda^2q_\parallel^2 + q_\perp^2/\lambda\big)\frac{R_g^2}{E},\qquad
E = \frac12\Big[\lambda + \frac{\operatorname{asinh}\sqrt{\lambda^3-1}}{\sqrt{\lambda(\lambda^3-1)}}\Big] ,
$$

$q_\parallel = q\cos(\psi-\theta_0)$, $q_\perp = q\sin(\psi-\theta_0)$. $E$ is the retraction factor of the contour
length in the deformed tube (Doi–Edwards). **Limits** (checked numerically to 10⁻¹⁴):
$t = 0$: $I/I_0 = D(\beta)$, the Debye function of the affinely deformed, retracted chain ($R_{g,\parallel}^2 =
\lambda^2R_g^2/E$); $t \gg \tau$: $I/I_0 = D(\alpha)$, the isotropic equilibrium coil; $\lambda = 1$: $D(\alpha)$ for all
$t$.

**Numerics.** At $t = 0$ the series for $H$ decays only like $n^{-4}$. The code sums $n \le 99$ and adds the exact tail
of the undamped series, $H(x, 0) = 12/x^2 - 24\tanh(x/2)/x^3$ (from $\sum_{\rm odd}1/(n^2\pi^2+x^2) = \tanh(x/2)/(4x)$),
damped like the first omitted term. The $y$ integral has a layer of width $1/\beta$ at $y = 1$ and is split there.

## Parameters

| p[i] | name | meaning | unit | default | domain |
|---:|---|---|---|---:|---|
| 0 | `I0` | forward scattering I(q = 0) | [I] | 1 | [0, ∞) |
| 1 | `Rg` | radius of gyration R_g of the undeformed chain | nm | 10 | [0, ∞) |
| 2 | `lambda` | stretch ratio λ (λ ≥ 1) | – | 1.5 | [1, ∞) |
| 3 | `t/tau` | time t after the stretching step in units of the reptation time τ | – | 0.1 | [0, ∞) |
| 4 | `theta_0` | θ₀: stretching direction on the detector | deg | 0 | (-∞, ∞) |
| 5 | `psi` | ψ: direction of q on the detector (set per pixel by the 2D map) | deg | 0 | (-∞, ∞) |

The plots and numbers below use the defaults with `lambda` = 3.

Lengths are in the unit reciprocal to q (nm for q in nm⁻¹). [η] is the unit chosen for scattering length densities; I(q) is then in [η]² nm⁶ per particle (multiply by the number density for an absolute intensity).

## Plots

:::{image} fig/ff_reptating_chain_map.png
:alt: detector maps
:width: 100%
:::

Detector maps as seen looking towards the sample (beam out of the page, q_x to the right, q_y up; see {doc}`../../../conventions`), logarithmic colour scale common to all panels.

:::{image} fig/ff_reptating_chain_cuts.svg
:alt: I(q) along q_x and q_y
:width: 560px
:::

:::{figure} fig/ff_reptating_chain_relax.svg
:alt: Kratky plot (qR_g)²I/I₀ parallel (ψ = θ₀, solid) and perpendicular (dashed) to the stretching direction for λ = 3 at t/τ = 0 … 3
:width: 560px

Kratky plot (qR_g)²I/I₀ parallel (ψ = θ₀, solid) and perpendicular (dashed) to the stretching direction for λ = 3 at t/τ = 0 … 3: relaxation from the affinely deformed chain D(β) to the isotropic coil D(α). Compare Hong & Noolandi (1983), Fig. 2.
:::

## Characteristic values (default parameters)

| quantity | value | remark |
|---|---:|---|
| I(q → 0) | 1 | evaluated at q = 1.500e-04, ψ = 0 |

## Python

```python
import numpy as np
from pysasfit.studio import ports

f = ports.get("ff_reptating_chain")
p = f.defaults()[:6]  # [I0, Rg, lambda, t/tau, theta_0, psi] = [1, 10, 1.5, 0.1, 0, 0]
p[2] = 3  # lambda, as in the plots
p[5] = 30.0  # direction of q on the detector, psi in degrees
q = np.linspace(0.0, 1.5, 200)
I = f.intensity(q, p)
```

## Notes

- The model describes the reptation regime only: it neglects the fast Rouse relaxation inside the tube (t of the order of the Rouse time) and is valid for q a ≪ 1 (a: tube diameter).
- λ < 1 (compression) is rejected (the retraction factor E is defined for λ ≥ 1).
- No amplitude and no volume function.
- Port notes: C ignores I0 and loses digits in D(x) for small q Rg (compared with c_compat)

## History

- 2026-11-17: the C code did not multiply with I₀; D(x) lost all digits for small x; ψ < 0 was checked on the scratch value of the previous call.
- 2026-12-18: H(x, t/τ) includes the tail of the series beyond n = 99 (at t = 0 the truncation made I deviate from D(β) by up to 2 % at qR_g = 60); the y integral is split at the end-point layer; ψ, α and β are kept in a local copy of the parameters (were written into p[MAXPAR−3..−1] of the caller).

## References

1. Hong, K. M. & Noolandi, J. (1983). Non-equilibrium static form factor of a reptating chain. Makromol. Chem., Rapid Commun. 4, 617–621. [doi:10.1002/marc.1983.030040907](https://doi.org/10.1002/marc.1983.030040907)
2. Noolandi, J. & Hong, K. M. (1984). Non-equilibrium correlation function of a reptating chain. J. Physique Lett. 45, 149–157. [doi:10.1051/jphyslet:01984004503014900](https://doi.org/10.1051/jphyslet:01984004503014900)
3. Boué, F., Nierlich, M., Jannink, G. & Ball, R. (1982). Polymer coil relaxation in uniaxially strained polystyrene observed by small angle neutron scattering. J. Physique 43, 137–148.
4. Breßler, I., Kohlbrecher, J. & Thünemann, A. F. (2015). SASfit: a tool for small-angle scattering data analysis using a library of analytical expressions. J. Appl. Cryst. 48, 1587–1598. [doi:10.1107/S1600576715016544](https://doi.org/10.1107/S1600576715016544)

## See also

{ref}`ff_deformed_generalized_gaussian_chain`, {ref}`ff_we__deformed_polym__netw_`, {ref}`ff_gauss`
