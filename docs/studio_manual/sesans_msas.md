# SESANS and multiple scattering

pySASstudio has the **transform** of SASfit: the model can be shown and fitted as the scattering intensity, as a
SESANS signal, or as an intensity with multiple small-angle scattering. The choice is in the **Transform** box of the
Model panel, below the mixture. It corresponds to SASfit's *transform* menu:

| SASfit             | Transform box                         | what is computed                                                     |
| ------------------ | ------------------------------------- | -------------------------------------------------------------------- |
| `1`                | `1   I(Q)`                            | the intensity I(Q)                                                   |
| `H{…}/2pi`         | `H{…}/2π   SESANS  G(δ)−G(0)`         | G(δ) − G(0) = 1/(2π) ∫ I(Q) [J0(Qδ) − 1] Q dQ = ln(P/P0)/(λ²t)       |
| `Exp(H{…}/2pi)`    | `Exp(λ²t·H{…}/2π)   SESANS  P/P0`     | P/P0 = exp(λ²t [G(δ) − G(0)]) (λ = t = 1 gives SASfit's exp(G−G0))   |
| `MSAS`             | `MSAS   multiple small-angle scattering` | I(Q) with multiple scattering in a slab of thickness t            |

The SESANS transforms change the x axis from q to the **spin-echo length δ**. With MSAS the axis stays q, and the
single-scattering curve is drawn dash-dotted next to the curve with multiple scattering.

## Units

SASfit functions carry no units, so keep them consistent, as in SASfit:

- the intensity in absolute units, **1/cm**;
- the sample **thickness t in cm**;
- the **wavelength λ in the reciprocal unit of Q**: nm for Q in 1/nm, Å for Q in 1/Å.

G(δ) − G(0) then has the unit cm⁻¹·[Q]²: Å⁻²cm⁻¹ for Q in 1/Å, which is the unit of the "Depolarisation" column of
`.ses` files. λ²t·G is dimensionless, and λ²t·G(0) = Σt is the probability that a neutron is scattered (once or more)
in the sample. The q unit selector of the plot decides the length unit: 1/nm → δ and λ in nm, 1/Å → Å.

## SESANS data

**Add data…** in the Fit panel reads `.ses` files (and other text files whose header mentions the spin-echo length).
A dialog shows what was found in the file and asks for:

- the units of the spin-echo length and the wavelength *in the file*. Some files print a wrong unit (the
  core-shell example in sasfit-collab writes "µm" for values that are nm); choose the right one here;
- the sample thickness in cm (read from the header if it is there, also from `Thickness [mm]`);
- what to fit and show: G(δ) − G(0) or P/P0.

Both file styles are read: the SasView format (`FileFormatVersion 1.0`, `BEGIN_DATA`, columns `SpinEchoLength
Depolarisation Depolarisation_error … Wavelength … Polarisation Polarisation_error`) and the older Delft files
(`Thickness [cm]: 0.2`, a line of column titles with units in brackets). A missing quantity is derived:
G(δ) − G(0) = ln(P/P0)/(λ²t) from the polarisation, or P/P0 from the depolarisation. The lengths are converted to the
length unit of the plot. An acceptance in the header sets the SESANS resolution (next section).

A SESANS data set keeps its transform: you can switch it between G(δ) − G(0) and P/P0 (the data points follow), but
not to I(Q) or MSAS. The wavelength of every point is used for P/P0 when **λ from file** is ticked; time-of-flight
SESANS, where λ grows with δ, needs it.

The background row is an *offset* of G(δ) − G(0) for SESANS data (ideally zero). The power-law term of the background
is not used.

SANS and SESANS data sets can be fitted together (several data sets, see {doc}`fitting`): the contributions and
global parameters are shared, every data set has its own transform. The plot shows the data sets on the axis of the
current data set (q or δ); choose the data set in "background above is that of data set" to switch. χ² and the fit use
all data sets. The **fit q range** of the Fit panel is not applied to SESANS data.

## SESANS resolution

The resolution of SESANS is the acceptance of the instrument: only neutrons scattered up to Q_max reach the analyser,
so the Hankel transform is clipped there. As in SASfit (which takes the resolution column as the upper limit), *both*
Q integrals end at Q_max:

    G(δ) − G(0) = 1/(2π) ∫_0^Q_max(δ) I(Q) [J0(Qδ) − 1] Q dQ.

Choose it in the **resolution** row of the Transform box:

- **none** — the integrals run over all Q (with a Porod tail above the grid);
- **Q_max** — a fixed value in the unit of Q (from `z-acceptance [nm^-1]` in a file);
- **θ_max [rad]** — the acceptance angle (from `Theta_zmax` in a file); Q_max = 4π/λ · sin(θ_max/2), as in SASfit, is
  computed for every spin-echo length with its own wavelength, so in time-of-flight SESANS the cut moves with δ.

This truncated transform is described in J. Kohlbrecher and A. Studer, *J. Appl. Cryst.* **50** (2017) 1395–1403,
[doi:10.1107/S1600576717011979](https://doi.org/10.1107/S1600576717011979). It holds for weak scattering. If a neutron
is scattered more than about 0.2 times on average, the multiply scattered intensity has to be cut instead, together with
the direct beam (A. Kusmin et al., *Nucl. Instrum. Methods A* **856** (2017) 119–132, eq. C.24,
[doi:10.1016/j.nima.2016.12.013](https://doi.org/10.1016/j.nima.2016.12.013)). From Python:
`SESANSTransform(…, theta_max=0.0168, multiple=True)`; `theta_max_y` adds the second angle of a rectangular detector.
{doc}`../pore/index` shows how large the difference is.

The cut is exact, also between two Q points; the Q range then ends at the largest Q_max. In Python:
`SESANSTransform(…, q_accept=0.03)`, `q_accept=<array>` with `accept_delta=<δ>`, or `theta_max=0.0168` (with
`wavelength`/`wavelength_delta`). Tested against direct quadrature of the clipped integral, every δ with its own limit: relative error
below 5·10⁻⁴ (`tests/core/test_hankel_pieces.py`).

## Multiple small-angle scattering

Choose **MSAS**, enter the thickness and the wavelength, and say how the data were normalised:

- **incident beam: × exp(−Σt) (SASfit)** — the data were divided by a transmission that does not contain the loss
  by small-angle scattering. This is SASfit's MSAS.
- **measured transmission** — the measured transmission already contains exp(−Σt).

The status line and the Transform box show Σt and the fractions of the beam scattered once and more than once, and, as for SESANS,
the number of points where I(Q) was calculated and the estimated error of the transform.
For a thin sample the MSAS curve equals I(Q). A data set added while MSAS is shown takes over the MSAS settings.

With MSAS the model is no longer a sum of its contributions: variable projection leaves the scales, the amplitudes
N and the background of such data sets to the optimiser. For SESANS G(δ) − G(0) the model stays linear, and variable
projection works as for I(Q).

## How it is computed

`pysasfit.core.hankel` is the Python counterpart of SASfit's `Gztransform` and `imMSAStransform` (`sasfit.c`). All tools
use it, with the same settings. `pysasfit.studio.hankel` is the same module under its older name.

**SESANS.** The Q axis is divided into pieces with five points each. On every piece I(Q)·Q is the polynomial of degree 4 through these
points, and it is integrated *exactly* against J0(Qδ) − 1. The oscillation of J0 therefore needs no sampling; only I(Q) itself must be
resolved. Below the first point I(Q) is taken as constant, above the last one as a Porod tail Q⁻⁴, so that G(0) is complete. The weights
depend only on δ and the Q points: they are computed once, and every evaluation in a fit is one call of the model and one matrix product.

**Where I(Q) is calculated.** The Q points are chosen for the model. The search starts with 16 points per decade between 0.01/δ_max and
60/δ_min, extends this range until I(Q) is constant at the lower and follows Q⁻⁴ at the upper end, and halves pieces until the
estimated relative error of G(δ) − G(0) is below 10⁻³ at *every* spin-echo length (the real error is usually ten times smaller). Smooth
curves need 100–250 points, size distributions of a few per cent 250–500. For particles of exactly one size the search can end at the largest
number of points (2000); a warning gives the error that is left if it is above 1 %. The Transform box shows the number of points and the
estimated error. The points stay the same while the estimate for the changed model is below 3·10⁻³. During a fit they are never changed,
because the derivatives would suffer; if the result needs other points than the start values, the fit is repeated from there with new
ones, and its message says so.

**Small spin-echo lengths (quasi-static limit).** For δ much smaller than the structure, G(δ) − G(0) is of the order (δ/size)² G(0).
SASfit calculates the transform at δ and the integral for δ = 0 and subtracts them, so the errors of both remain. Here J0 − 1 is one
kernel, taken from its power series for small arguments, and nothing has to cancel. A standard adaptive integration routine is just as accurate
for such lengths if it integrates I(Q)·[J0(Qδ) − 1]·Q as one function, but it chooses its points for every δ again and calls the model point
by point. The table shows the relative error of G(δ) − G(0) for single spin-echo lengths (`python tools/hankel_benchmark.py`; with
`--sasfit` for the strategies of the installed SASfit library). The values for SASfit were measured with its C code of `sasfit_hankel`
compiled on its own, and G(0) from `scipy.integrate.quad`. SASfit itself calculates G(0) with a tolerance of 10⁻⁵ only; at δ/size = 10⁻³
this alone can make an error of up to 80 % for such spheres, whatever the strategy (see {doc}`sasfit_bugs`):

| δ/size | 10⁻⁴ | 10⁻³ | 10⁻² | 0.1 | 1 |
|---|---|---|---|---|---|
| **spheres, diameter ± 10 %** | | | | | |
| exact (default, wanted error 10⁻³) | 2·10⁻⁵ | 4·10⁻⁵ | 2·10⁻⁴ | 1·10⁻⁴ | 1·10⁻⁴ |
| exact, wanted error 10⁻⁴ | 2·10⁻⁵ | 4·10⁻⁶ | 2·10⁻⁵ | 2·10⁻⁵ | 1·10⁻⁵ |
| FFTLog, N = 2048 | 1·10⁻³ | 3·10⁻⁵ | 4·10⁻⁷ | 7·10⁻⁷ | 4·10⁻⁶ |
| SASfit OOURA_DEO (its default) | 5·10⁻³ | 4·10⁻⁵ | 3·10⁻⁶ | 2·10⁻⁸ | 9·10⁻¹⁰ |
| SASfit GSL_QAWF | 4·10⁻³ | 5·10⁻⁴ | 9·10⁻⁷ | 2·10⁻⁸ | 9·10⁻¹⁰ |
| SASfit QWE, CHAVE | 5·10⁻³ | 7·10⁻⁵ | 1·10⁻⁶ | 2·10⁻⁸ | 9·10⁻¹⁰ |
| SASfit ANDERSON_801 | 0.2 | 2·10⁻³ | 2·10⁻⁵ | 5·10⁻⁸ | 6·10⁻⁶ |
| SASfit GUPTASARMA_97 | > 1 | > 1 | 5·10⁻³ | 7·10⁻⁴ | 1·10⁻⁴ |
| SASfit KEY_201 | > 1 | > 1 | 8·10⁻⁴ | 4·10⁻⁷ | 2·10⁻⁶ |
| SASfit FFTLOG | > 1 | 1 | 4·10⁻³ | 6·10⁻⁶ | 3·10⁻⁹ |
| SASfit QDHT | > 1 | 0.6 | 2·10⁻⁴ | 2·10⁻⁹ | 9·10⁻¹⁰ |
| SASfit KEY_51, KEY_101, FBT0, SINC_SEO, GUPTASARMA_97_FAST | > 1 | > 1 | 0.01 to 20 | 3·10⁻⁶ to 5·10⁻³ | 4·10⁻⁷ to 4·10⁻⁴ |
| SASfit OGATA_2005, FBT1, FBT2 | > 1 | > 1 | > 0.8 | 0.03 to 5 | 6·10⁻⁷ to 2·10⁻³ |

**MSAS.** With φ(r) = λ²t G(r), τ = φ(0) = Σt and k0 = 2π/λ (Schelten & Schmatz 1980):

    I_MSAS(Q) = c · k0²/(2π t) ∫ [exp(φ(r)) − 1] J0(Qr) r dr,   c = exp(−τ) (incident beam) or 1 (transmission).

The single-scattering term φ is split off, exp(φ) − 1 = φ + ψ, and evaluated directly as I(Q); only ψ = exp(φ) − 1 − φ
goes through the two transforms, both with polynomial pieces as above. The Q points are chosen for the model here too: the search starts with
12 points per decade from Q_min/100 to 30 Q_max and refines until the polynomials follow I(Q) itself to 10⁻³ between Q_min/2 and 2 Q_max
and Σt is ten times more accurate (still more if Σt is above 2). G(r) is calculated on an r grid with 192 points per decade; only
exp(φ) is needed there. Σt > 100 is refused as unphysical (check thickness, wavelength and absolute scale).

**Hankel method.** The Transform box offers three methods (row "Hankel method"; `method=` in Python):

| method | as in SASfit | points of I(Q) | notes |
|---|---|---|---|
| exact on polynomial pieces (`filon`, default) | — | 100–250 for smooth curves, chosen for the model | the method described above; exact resolution cut, error estimate |
| FFTLog (`fftlog`) | `HANKEL_FFTLOG`, `MSAS_FFTLOG` | N (default 2048; MSAS about 1200 of them) | Hamilton's fast Hankel transform, `scipy.fft.fht` with the low-ringing offset; for SESANS with the bias −2, which makes J0 − 1 the kernel; Q grid 10⁻⁸/δ_max … 10³/δ_min (SESANS) or 10⁻⁸ Q_min … 10⁵ Q_max (MSAS, where I(Q) is calculated only from 10⁻⁵ Q_min to 30 Q_max and continued as a constant and as Q⁻⁴); results interpolated in ln x (cubic); for MSAS the inverse leg uses the same reciprocal grid |
| QDHT (`qdht`) | `HANKEL_QDHT`, `MSAS_QDHT` | N (default 2048) | Fourier–Bessel series on the zeros of J0 (Guizar-Sicairos & Gutiérrez-Vega 2004), evaluated at the data points themselves; support X = 2 δ_max (SESANS) or 10/Q_min (MSAS), band limit K = j_N+1/X |

**Settings.** The defaults are in **Settings → Integration…**, tab **Hankel transform (SESANS, MSAS)**: the method; for the exact
method the wanted error, the largest number of Q points and the grids (the search starts with a quarter of "Q points / decade";
raise this number if I(Q) has very narrow peaks, which a coarse start could miss; with the error 0 the grid is fixed, with this number
of points per decade); the r grid of MSAS; the exponent of the tail; the number of points of FFTLog/QDHT and their ranges and supports. With "Remember these settings" they are kept for the
next sessions and used by scripts too (`pysasfit.core.hankel.set_defaults(...)`, `load_settings()`,
`save_settings()`). In the Transform box of a data set, the method "as in Settings → Integration…" and "auto" grid
fields take these defaults; another method or number of points there overrides them for that data set. The
"Hankel transform" strategy of the SASfit library tab applies only inside the compiled SASfit functions.

**SASfit's own transform.** The method **SASfit sasfit_hankel** calls libsasfit's `sasfit_hankel` with the strategy of
Settings → Integration… → SASfit library (`hankel_strategy`: OOURA, Ogata 2005, FBT, GSL QAWF, Guptasarma, Key,
Anderson, QWE, Chave, sinc, BESTLIME, FFTLog, QDHT, with `N_Ogata`, `h_Ogata`, `nriq`), as SASfit's `Gztransform` and
`imMSAStransform` do:

- SESANS: G(δ) − G(0) = [sasfit_hankel(I, δ) − ∫ I Q dQ]/2π, one adaptive transform per δ; with a resolution
  Q_max, ∫₀^Q_max I (J0 − 1) Q dQ / 2π with `sasfit_integrate` (SASfit's branch with Qres > 0).
- MSAS: G(r) by sasfit_hankel on a log r grid ("sasfit_hankel MSAS: r points / decade", default 32), ψ(r) splined in
  ln r, then sasfit_hankel back at every q (the single scattering split off as for the other methods).
- I(Q) comes from a cubic spline of the model on the fixed Q grid of the exact method ("sasfit_hankel: I(Q) from" = spline,
  fast) or, for SESANS, from the model at every point the strategy asks for (= direct, as SASfit; slow).
- For spin-echo lengths far below the size of the structure most strategies fail (table above); a warning says so.

The strategies call I(Q) point by point from C, there is no weight matrix: this method is meant for comparisons and
checks, not for routine fits (variable projection is not used with it). It needs the SASfit library. In Python:
`pysasfit.studio.library.get_library().hankel(f, x)` gives ∫ f(k) J0(kx) k dk directly.

All three grid methods are written as cached matrices, so in a fit only I(Q) on the nodes is computed. FFTLog and QDHT serve as an
independent check. QDHT assumes G(r) = 0 beyond X (particles smaller than the support); it warns if I(Q) shows larger structures or goes on
above its band limit. The resolution cut is exact only for the default method; FFTLog and QDHT cut the node sum
inside the cell of Q_max (error ~10⁻⁴ for FFTLog, a few 10⁻³ for QDHT in the tests). In MSAS all three keep the
single-scattering split (SASfit's MSAS_QDHT / MSAS_FFTLOG transform exp(φ) − 1 as a whole); the result is the
same, the dynamic range is better. SASfit's other strategies are not ported. Those that are accurate at all spin-echo lengths (QWE, CHAVE,
OOURA_DEO, GSL_QAWF) call the model point by point, hundreds to thousands of times for every δ; the others fail at small δ. All of them stay
available through the SASfit library.

**Speed** (`python tools/hankel_benchmark.py`; Python stand-in model, a polydisperse sphere summed over 41 radii, which
costs about 1 µs per q point; a SASfit form factor with a size distribution costs much more, so the share of I(Q)
grows further). Times per model evaluation with the weights in place, 2026-12-26, cloud machine with two processor cores:

| case | method | points of I(Q) | set-up (once) | one evaluation | of which transform | error |
|---|---|---|---|---|---|---|
| SESANS, 200 δ, polydisperse | exact (default) | 149 | 18 ms | 0.27 ms | 0.005 ms | 5·10⁻⁶ |
| | FFTLog | 2048 | 17 ms | 1.7 ms | 0.10 ms | 3·10⁻⁶ |
| | QDHT | 2048 | 15 ms | 1.9 ms | 0.11 ms | 2·10⁻⁶ |
| MSAS, 150 q, Σt = 2 | exact (default) | 483 | 0.20 s | 1.0 ms | 0.23 ms | 2·10⁻⁶ (single points 5·10⁻⁴) |
| | FFTLog | 1324 | 3 ms | 1.4 ms | 0.27 ms | 1·10⁻⁶ (2·10⁻⁴) |
| | QDHT | 2198 | 0.16 s | 3.3 ms | 1.4 ms | 3·10⁻⁵ (2·10⁻⁴) |

The set-up of the default method includes the search for the Q points. The errors of single MSAS points are close to that of the
reference. The evaluation time is set by the number of points where I(Q) is computed; the transform itself is a small part, so the default
is the fastest where the model is expensive. With a cheap model FFTLog can be faster for MSAS, because its set-up takes no time (a
fit of R, scale and thickness: 0.06 s against 0.4 s, most of it set-up).

**Reuse in FFTLog.** FFTLog is a circular convolution in ln k: the FFTLog matrix is T[j, i] = c[(i + j) mod n], so the
transform of one unit vector (n numbers) defines it completely. This kernel and its spectrum are computed once per grid
(`FFTLogPlan`, shared between data sets with the same grid). MSAS then needs two real FFTs of length n per evaluation
and no matrix; SESANS forms only the four rows around each δ from the kernel. Fast FFT lengths have only the factors 2, 3, 5 (2048,
2025, 4096, …); a slow N such as 2047 = 23·89 is used as entered, but the settings dialog, the Transform box and a warning name the
nearest fast lengths (OZ solvers prefer 2^m − 1 because their sine transform needs an FFT of length 2(N+1); FFTLog
does not).

**Coarse structures.** The intensity of large pores or particles falls by many decades within the q range. Multiple scattering must then be right
where the curve is 10⁻¹⁰ of its maximum. For an exponential correlation function with 400 nm, Σt = 4 and q up to 1 nm⁻¹ the relative error of
the default method is below 3·10⁻⁴ everywhere, that of FFTLog 10⁻⁶. For 5 µm it is 3·10⁻³ against 10⁻² for FFTLog, whose rounding errors
are larger. A warning appears when rounding errors dominate at the largest q (intensity below 10⁻¹⁷ of its maximum; FFTLog 10⁻¹⁵).

**Accuracy** (tests in `tests/core/test_hankel_pieces.py` and `tests/studio/test_sesans_msas.py`): G(δ) − G(0) of an exponential correlation
function and of spheres with size distributions of 10, 3 and 1 % agrees with the closed forms to better than 10⁻³ of its own value for
δ from 10⁻⁵ to 3000 times the size, and to better than 3·10⁻⁴ with a wanted error of 10⁻⁴. MSAS of the same curves agrees with FFTLog with 16384 points to 10⁻³ at every point over six decades of the
intensity (median below 10⁻⁴), for Σt = 0.3 and 4; the MSAS of a Gaussian agrees with its series Σ τⁿ/n! ….

## From Python

```python
from pysasfit.core.sesans_io import load_sesans
from pysasfit.studio import ModelFunction, ScatteringContribution
from pysasfit.studio.fitting import FitProblem
from pysasfit.core.hankel import make_transform

ses = load_sesans("se008731_01.ses", length_unit="A")         # δ in Å, G in Å⁻²cm⁻¹, t in cm
c1 = ScatteringContribution("ff_sphere", {"R": 9000, "eta": 1})
model = ModelFunction([c1], scales=[2e-18],
                      transform=make_transform("sesans"))      # or "sesans_p", thickness=ses.thickness,
                                                               #    wavelength=ses.wavelength, wavelength_delta=ses.delta
problem = FitProblem()
problem.add_dataset((ses.delta, *ses.observable("G")), model)
problem.add_parameter("0.ff.R", lower=1000, upper=30000)
problem.add_parameter("scale.0", lower=0)
print(problem.fit("scipy", vp=True).text())

# multiple scattering: the thickness can be a fit parameter
msas = ModelFunction([c1], scales=[1e-6], background=0.01,
                     transform=make_transform("msas", thickness=0.2, wavelength=0.6, norm="incident"))
```

Fit addresses of a transform: `transform.thickness`, `transform.wavelength` (a single wavelength). The Copy Python
button writes the transform and the `load_sesans` call of every SESANS data set.

**In your own compiled code (Numba, GPU).** After the Q points are chosen, a transform is nothing but arrays. The model is evaluated at all points in one
call, and the transform is a matrix product:

```python
import numba
import numpy as np
from pysasfit.core.hankel import MSASTransform, SESANSTransform

def debye(k, size):                                    # any vectorised I(Q)
    return 1 / (1 + (k * size) ** 2) ** 2

delta = np.geomspace(30, 20000, 100)
k, W = SESANSTransform("G").weights(delta, lambda k: debye(k, 500.0))    # points chosen for this model, weights

@numba.njit
def signal(k, W, size):                                # G(δ) − G(0) without Python objects
    G = np.zeros(W.shape[0])
    for j in range(k.size):
        G += W[:, j] / (1 + (k[j] * size) ** 2) ** 2
    return G

# CuPy: the same two lines on the GPU
# kg, Wg = cp.asarray(k), cp.asarray(W);  G = Wg @ debye(kg, 500.0)

# multiple scattering: two matrix products
q = np.geomspace(0.005, 1, 100)
k, r, (Wkr, Wrq) = MSASTransform(0.1, 0.6).weights(q, lambda k: debye(k, 50.0))
lt = 0.6**2 * 0.1                                      # λ² t
phi = lt * (Wkr @ debye(k, 50.0))                      # φ(0) = Σt, then φ(r)
I = np.exp(-phi[0]) * (debye(q, 50.0) + 2 * np.pi / lt * (Wrq @ (np.expm1(phi[1:]) - phi[1:])))
```

With 200 points the matrix product takes less than 0.01 ms, so the time of a fit is that of the model. A GPU pays only if the model itself runs there.

## Not yet

- a fit box for the thickness in the explorer (the engine can fit `transform.thickness`);
- a wavelength distribution for MSAS.
