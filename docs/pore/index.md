# pyPOREsas: porosity from SANS and SAXS

```{image} ../pySASfit-logo-bundle/logos/pyPOREsas/svg/pyPOREsas-light.svg
:alt: pyPOREsas
:height: 56px
:class: only-light
```

```{image} ../pySASfit-logo-bundle/logos/pyPOREsas/svg/pyPOREsas-dark.svg
:alt: pyPOREsas
:height: 56px
:class: only-dark
```

pyPOREsas (`pysasfit-pore`, or its icon in the launcher) determines the porosity of a solid from the scattering
invariant. With a contrast series, i.e. the pores filled with solvents of different scattering length density (SLD), it
separates **open pores** (filled by the solvent) from **closed pores** and gives the SLD of the solid. From the same
curves it builds a representative **3D pore structure**.

Units: q in 1/nm, I in 1/cm (absolute scale), SLD in 10¹⁰ cm⁻² (= 10⁻⁶ Å⁻²), lengths in nm.

## Method

The invariant $Q^* = \int_0^\infty q^2\,(I-B)\,dq$ gives the mean square fluctuation of the SLD,
$V = \langle\Delta\rho^2\rangle = Q^*/2\pi^2$, whatever the shape of the pores. For a solid of SLD $\rho_s$ with open pores
(volume fraction $\varphi_o$, filled with a solvent of SLD $\rho_o$) and empty closed pores (fraction $x$ of the
skeleton) the law of total variance gives

$$
V(\rho_o) = \varphi_o(1-\varphi_o)\,(\rho_o-\rho_m)^2 + (1-\varphi_o)\,x(1-x)\,\rho_s^2, \qquad \rho_m = (1-x)\,\rho_s .
$$

This parabola contains everything:

* its **curvature** gives the open porosity, without any knowledge of the solid;
* its **position** is the match point $\rho_m$, the mean SLD of the skeleton;
* its **minimum** gives the closed pores: $R = V_{min}/[(1-\varphi_o)\rho_m^2]$, $x = R/(1+R)$,
  $\varphi_c = x\,(1-\varphi_o)$.

| model | contrasts | result |
|---|---|---|
| open + closed pores | at least 3 | φ open, φ closed, match point, SLD of the solid |
| open pores, matrix SLD fitted | 2 or more, on both sides of the matrix (e.g. air or H₂O, and D₂O) | φ open, SLD of the solid |
| open pores, matrix SLD known | 1 or more | φ open |

φ and 1 − φ give the same invariant: choose under *majority* which one is meant. A single SAXS curve can be used with
the third model and the X-ray SLD of the solid ({doc}`../sld/index`).

**Invariant.** Trapezoidal rule in the measured range, constant intensity below the first point, Porod law $K/q^4$ above
the last one. $K$ and, if *background* is `fit`, a flat background $B$ are fitted above the start of the Porod window.
Data with a subtracted background get `0`.

## Error budget

Results lists three contributions and their quadratic sum:

* **counting**: the errors of the data, including the correlation with $K$ and $B$;
* **Porod**: the largest change when the Porod window starts at 0.7 to 1.4 times the chosen q;
* **scale**: all invariants changed together by the *scale error* (calibration, thickness). This is usually the largest
  part. It grows as $1/|1-2\varphi|$: near 50 % porosity the invariant hardly depends on φ.

**τ (MS)** is the mean number of scattering events per neutron, from the curve, the wavelength and the thickness (next
section). Above 0.1 pyPOREsas warns: multiple scattering changes the curve and its invariant.

Not recognised by the fit, because the invariants still lie on a parabola (examples for φ open 0.30, closed 0.05):

| deviation from the assumptions | φ open | φ closed |
|---|---|---|
| 5 % of the open pores are not filled | 0.285 | 0.065 |
| SLD of the solid varies by ±10 % | 0.300 | 0.056 |
| H/D exchange raises the SLD of the solid by 0.3 in D₂O | 0.263 | 0.051 |
| absolute scale 5 % too high | 0.328 | 0.052 |

In powders the voids between the grains count as open pores if they scatter in the measured q range.

## Multiple scattering

*multiple scattering: correct* calculates the single scattering from every curve before the invariant. With the Hankel
transform of the measured curve, $S(r) = \frac{\lambda^2 t}{2\pi}\int I_{meas}(q)\,J_0(qr)\,q\,dq$, the inversion of the formula
of Schelten and Schmatz (*J. Appl. Cryst.* **13** (1980) 385) is

$$
\varphi(r) = \ln\left[1 + S(r)/c\right], \qquad \tau = \varphi(0),
$$

and $\varphi$ is the transform of the single scattering. The factor $c$ depends on how the absolute scale was made:

| data | c | τ | uncorrected invariant |
|---|---|---|---|
| divided by T (direct beam): the measured transmission contains the loss by small-angle scattering | 1 | ln[1 + S(0)] | too large |
| per neutron that is not absorbed | 1 − S(0) | −ln[1 − S(0)] | too small |

**The two change the porosity in opposite directions**, so this must be known. Results shows the porosity for both.

The transforms are those of pySASstudio (one module for all tools, {mod}`pysasfit.core.hankel`). Multiple scattering always uses FFTLog:
with coarse pores the intensity falls by ten decades, and the other strategies lose the small values at large q. In simulations the
invariant is recovered within 0.2 % up to τ = 2. The scale error is
propagated through the correction. Below the first point the intensity is taken as constant. If that part were more than 20 % of
all scattering, these neutrons count as unscattered instead, as in every measured transmission; τ is then a lower limit
(`Options.ms_low`). SESANS data replace both. Patterns of oriented samples are corrected in two dimensions (see *Oriented pores*). The wavelength
spread is neglected.

**Which transmission.** T summed over a wide detector area at a short distance contains absorption and incoherent scattering only:
use it and choose *per neutron not absorbed*. T of the beam spot also contains the scattering loss: *divided by T (direct beam)*.

### Broadened direct beam: runs without beam stop

With large structures or strong multiple scattering the scattering loss cannot be measured. It is not needed if the complete
patterns, direct beam included, are measured with an attenuator for sample + container and for the container (or the empty beam). The
ratio of their Hankel transforms is $T\exp[\varphi(r)-\tau]$, as in SESANS: beam profile, container and multiple scattering drop
out together ({func}`pysasfit.pore.openbeam.open_beam`).

    from pysasfit.pore import analyse, merge_runs, open_beam
    s, ds = merge_runs(q, (open_s, n_open_s, bg), (stop_s, n_stop_s, bg), q_stop=0.07)     # counts, incident neutrons, background
    c, dc = merge_runs(q, (open_c, n_open_c, bg), (stop_c, n_stop_c, bg), q_stop=0.07)
    ob = open_beam(q, s, ds, c, dc, pixel=dq, wavelength=0.6, thickness=0.1)
    res = analyse([ob.curve(rho=0.0)], options)                                            # without *correct*

Tested with a neutron-by-neutron simulation of the 8 m setting of SANS-I (0.6 nm, beam width σ = 0.018 1/nm; 10⁷ neutrons without and
1.5·10⁸ with beam stop, T = 0.60, container scattering, flat background). Invariant found, relative to the true one:

| correlation length | τ = 0.3 | τ = 1 | τ = 3 |
|---|---|---|---|
| 10 nm | 0.98 | 0.98 | 0.98 |
| 50 nm | 0.96 | 0.97 | 0.97 |
| 150 nm | 0.67 | 0.60 | 0.61 |

At 150 nm the missing part lies below the resolution (r up to about 140 nm): use a longer distance or SESANS. There is no window
for this step yet, and it has not been tried on measured runs.

## SESANS data

*SESANS…* attaches `.ses` files of the same sample and the same filling to the selected curve. SESANS is free of multiple
scattering and reaches micrometres. It is used for

* the **invariant below the first point** of the curve;
* **τ** from the plateau, as a check of the correction and of the normalisation.

SESANS and the scattering curve are transforms of the same function, the projected correlation function. One smooth function is fitted
to the SESANS data and to the first points of the curve ({mod}`pysasfit.pore.projection`). SESANS knows the large structures, the
curve the distances below the shortest spin-echo length. The scale between the two is fitted as well and printed; it should be close
to 1. The curve must reach its plateau, and the shortest spin-echo length should be below about 2/q of the first point: up to there
the invariant was right within 2.5 % in simulations, with 4/q and more it can be wrong by half. The porosity is not calculated from
SESANS alone: the plateau contains φ(1 − φ)Δρ² only together with a correlation length.

This is for isotropic samples. An oriented sample gives a different curve in every direction: see *SESANS in several directions*.

### Files

The SasView format is read, also as Mantid writes it at ISIS, and the older Delft files. pyPOREsas takes from the file
the spin-echo length, G and its error, the wavelength of every point, the thickness (`Thickness`) and the **largest scattering angles on
the detector**: `Theta_zmax` along and `Theta_ymax` across the spin-echo length. With only one angle (or the largest q of a Delft
file) the detector is taken as round. The dialog shows the angles and can replace them.
{func}`pysasfit.core.sesans_io.save_sesans` writes the same format.

### Time of flight

Every spin-echo length then has its own wavelength. For the scattering itself this does not matter, because
$G=\ln P/(\lambda^2 t)$ is a property of the sample. Several files of one sample, e.g. the field settings of the instrument, are
chosen together or added one after the other, and make one curve. The detector and the sample shape are taken into account at every
point with its own wavelength.

### Neutrons that miss the detector

The detector ends at $q_{max}=\frac{4\pi}{\lambda}\sin\frac{\theta_{max}}{2}$, in time of flight at a different q for every point.
What is measured is therefore a Hankel transform that is cut off there
(J. Kohlbrecher and A. Studer, [*J. Appl. Cryst.* **50** (2017) 1395](https://doi.org/10.1107/S1600576717011979)):

$$
\frac{\ln P}{\lambda^2 t}=\frac{1}{2\pi}\int_0^{q_{max}(\lambda)} I(q)\,[J_0(q\delta)-1]\,q\,dq .
$$

SASfit and pySASstudio calculate models in this way. pyPOREsas needs the complete G and adds the missing part of the integral, which
follows from the SANS curve above $q_{max}$.

The formula holds for weak scattering. A neutron that is scattered several times leaves the detector, or stays on it, with the sum
of its deflections. So the cut acts on the multiply scattered intensity, together with the direct beam (A. Kusmin et al.,
[*Nucl. Instrum. Methods A* **856** (2017) 119](https://doi.org/10.1016/j.nima.2016.12.013), eq. C.24). With the share $m_0$ of the
missing neutrons and the sum *m* of their $\cos(q_z\delta)$ this is

$$
e^{\lambda^2t\,[G(\delta)-G(0)]}=(1-m_0)\,P(\delta)+m(\delta),
$$

and this is what pyPOREsas uses, also for rectangular detectors and oriented pores ({func}`pysasfit.core.ms2d.sesans_missed`).
Error of ln P with the first formula, for pores of 100 nm at 8 Å on a round detector of ±5 mrad:

| scatterings per neutron | δ = 30 nm | δ = 100 nm | plateau |
|---|---|---|---|
| 0.2 | 2.5 % | 0.7 % | 0.2 % |
| 0.5 | 6 % | 1.8 % | 0.5 % |
| 1 | 13 % | 4 % | 0.9 % |
| 2 | 27 % | 7 % | 1.7 % |

*Calculate* repeats the correction until nothing changes, before the correction for the sample shape. The edge of the detector is
smeared by 10 % of its size, as by the beam.

How much is missing in total: G as measured divided by the true one, for pores of 100 nm in a sample with 0.2 scatterings at 5 Å
and a detector of ±4.8 × ±6.3 mrad:

| wavelength | δ = 10 nm | plateau |
|---|---|---|
| 2.5 Å | 0.72 | 0.996 |
| 5 Å | 0.49 | 0.98 |
| 8 Å | 0.33 | 0.95 |
| 12 Å | 0.19 | 0.89 |

SasView reads the same angles, but sasmodels 1.1.0 compares them with a largest *q* and leaves G(0) without a limit, so its curves for a
limited detector differ from these.

### Panel *SESANS*

* The table lists the files with their wavelengths, thickness and largest angles, which can be edited. Angle along 0: all neutrons are
  detected; angle across 0: round detector.
* *add neutrons that missed the detector* switches this correction.
* Left plot: data as in the file (open), corrected (filled, coloured by the wavelength) and the fit. Right plot: what is left.
* **G at equal spin-echo length, longest against shortest wavelength** compares the wavelengths where the settings overlap. It must
  be zero within its error. If it is not, the angles of the detector or the sample shape are wrong. A wrong thickness or absolute
  scale does **not** show up here, because it changes G by the same factor at all wavelengths.

In simulations with single neutrons (0.25 to 1 nm in three settings, the same detector, pores of 40 to 400 nm, plates and
cylinders) the porosity is 0.300 to 0.303 instead of 0.30, and the comparison of the wavelengths stays within 0.4 ± 0.5 %. Without the
correction for the detector the porosity is 0.28 to 0.30, and G changes by up to 40 % with the wavelength.

## Oriented pores

*2D…* adds two-dimensional patterns (NXcanSAS from pySASred, `.npz`, text q_x q_y I [dI]) of a sample whose symmetry axis is
**perpendicular to the beam**. The invariant needs the average over all directions in space,

$$
I_0(q) = \int_0^{\pi/2} I(q,\phi)\,\sin\phi\,d\phi,
$$

with φ the angle to the axis, not the average over the detector ring. In the simulated example (pores stretched by 3) the ring
average gives an open porosity of 0.18 instead of 0.30.

* *oriented pores* chooses the axis: long pores scatter across their axis, flat pores along it. **The pattern cannot tell
  which it is**, and the invariants differ; Results prints by how much.
* All contrasts must be measured in the same orientation. A pattern that is not symmetric about the axis is reported: such a
  sample needs several orientations. A tilt of the axis towards the beam cannot be seen.
* *Texture* shows the pattern with the axis, the second Legendre component and $S_{oo}$, $S_{cc}$ along and across the axis: open and
  closed pores each have their own texture.
* The 3D model is oriented too (axis = x of the box), and its report lists the mean chords along and across the axis. The orders
  are limited (`Options.lmax`, 10), so a strong texture comes out weaker than it is: chord ratio 2.2 for a stretch of 3.

### Multiple scattering of oriented samples

*multiple scattering: correct* works for 2D patterns too. The formulas are the same with the two-dimensional transform,
$S(\mathbf r) = \frac{\lambda^2 t}{(2\pi)^2}\int I_{meas}(\mathbf q)\cos(\mathbf q\mathbf r)\,d^2q$, calculated as a Fourier series
in the angle with one Hankel transform (FFTLog) per order ({mod}`pysasfit.core.ms2d`). Every pixel is corrected before the
average over the directions is taken.

* The formulas agree with a random walk of neutrons through a sample stretched by 3 (τ = 0.5 and 2).
* In simulated patterns (stretch 3, noise 2 %) the invariant is right within 2 % up to τ = 2. The counting error in *Results* does
  not contain this.
* Multiple scattering makes a pattern rounder at a given q. The texture of the corrected pattern is that of the sample.
* The first ring must lie on the plateau of the curve, as for isotropic samples; otherwise add SESANS data.

### SESANS in several directions

With the pattern selected, *SESANS…* asks for the **direction of the spin-echo length** in the frame of the pattern (from q_x
towards q_y) and adds the file to those already there. The symmetry axis must be perpendicular to the beam, as for the
pattern; the sample is rotated about the beam between the measurements. At least two different angles to the axis are needed;
0, 30, 60 and 90° are a good choice.

All curves and the first rings of the pattern are fitted together, with $g(\delta,\chi)=\sum_n g_n(\delta)\cos n\chi$ and
$I(q,\psi)=\sum_n I_n(q)\cos n\psi$ (angles to the axis, n even). $g_n$ and $I_n$ are Hankel transforms of order n of each other. The
curves share the same plateau, whatever the direction. The average over all directions in space is
$\sum_n I_n/(1-n^2)$; it gives the invariant below the first ring, and all orders give the pattern there, which the correction for
multiple scattering needs. In the simulated example (pores of 60 nm stretched by 3, τ = 1) the invariant is right within 2 %; without
SESANS it is 40 % too large.

The size of the detector is taken into account in every direction. For samples that are not flat plates see *Sample shape*.

### Sample shape

SESANS files are reduced as if every neutron crossed the same thickness. In a cylinder, or a box seen over its edges, the
thickness differs from place to place, and the sloped surface refracts the beam. Both change the polarisation:

$$P(\delta)=\frac{\langle T\,e^{\lambda^2 t\,[G(\delta)-G(0)]}\cos(\lambda\,\Delta\rho\,\delta\,\partial t/\partial e)\rangle}{\langle T\rangle},$$

averaged over the beam, with the path length *t*, its slope along the spin-echo length, the attenuation *T* and the difference
Δρ between the mean SLD of the sample and that of its surroundings.

The panel **Sample shape** describes the body (slab, box or cylinder), its tilt, the beam and the SLDs. Lengths are in mm.

* **correct the SESANS curves for it**: *Calculate* solves the formula for G at every point, in the direction of the curve. The
  file must contain the wavelength and the thickness that were used for its G. Points where the shape leaves no information are
  dropped; *Results* tells how many.
* The SLD of the sample is calculated for every curve from the solid, the pore filling and the porosity if the field is empty.
* The lower fields and the plots are for **planning**: path lengths with the beam, P(δ) with a flat plate and the refraction alone
  for comparison, and the scatterings per neutron and the loss by refraction against the orientation. Open circles: a part of
  the beam misses the sample. *from Results* takes the scattering and the correlation length of the first curve.
* With a shorter wavelength in the first field of *plan for λ* the plots are for **time of flight**: δ grows as λ², up to the
  largest one at the longest wavelength. With the largest angles of the *detector* P(δ) is also drawn as this detector sees it.
  *as measured* takes wavelengths, detector and largest δ from the SESANS data.

What to remember for an experiment:

* A flat plate does not refract at any tilt; its path is t/cos(tilt), and it gets narrower for the beam.
* The refraction of a cylinder does not depend on its diameter. It grows with λ, δ and Δρ, and it acts across the axis only, so
  a cylinder looks textured even if the material is not. A narrow beam in the middle or a matching liquid around it helps.
* With several scatterings per neutron little polarisation is left, and the correction becomes uncertain.

The frame is that of the 2D patterns (x = q_x, y = q_y). For other directions of the spin-echo length the sample is turned and
the beam stays, *width* along and *height* across the spin-echo length. The sample is homogeneous, the beam is uniform with sharp
edges. The multiple-scattering correction of SANS curves does not use the shape: it takes the thickness in *Analysis*.
In the simulated example (*Coarse pores, SESANS on a cylinder*) the porosity is 0.30 with the correction and below 0.2 without.

## 3D model

At every q the intensity is a parabola in $\rho_o$; its coefficients are the partial structure factors of the open
pores $S_{oo}$ and of the closed pores $S_{cc}$ (panel *Partials*). Without closed pores, (I − B)/contrast² must be the same
curve for all fillings: a direct test of the assumptions.

*Build 3D model* cuts a Gaussian random field with the correlation of $S_{oo}$ at the open porosity (the method of
{doc}`../morph/index`) and places the closed pores with a second field from $S_{cc}$ inside the solid, never touching an open
pore. *one field* uses two cuts of a single field instead. The porosity of the model can be replaced, e.g. by the value
of mercury intrusion. The report compares the contrast that the absolute scale of every curve asks for with the
expected one. Export: VTK (0 solid, 1 open, 2 closed), TIFF stack, NumPy.

The result is **one representative structure**: scattering fixes the volumes and pair correlations, not the connectivity
or the shape of the pores.

## Pore analysis

Scattering does not fix how the pores are connected. *Pore analysis* calculates three quantities of the 3D model that depend on
it, so that the model can be compared with other measurements:

* **mercury intrusion**: share of the open pores that mercury has entered against the throat diameter, with the pressure
  (Washburn, 0.485 N/m, 130°; Preferences). *measured diameter* draws your own value;
* **pore size distribution**: diameter of the largest sphere that fits into the pores at every point. Wide pores behind narrow
  throats are large here and small in the mercury curve;
* **tortuosity** φ/(D_eff/D₀) along x, y and z, from the diffusion equation on the voxels.

The first two use [PoreSpy](https://porespy.org) (J. Gostick et al., *J. Open Source Softw.* **4** (2019) 1296). It is not
installed with pySASfit:

    pixi add --feature morph "porespy>=3.3" "dask>=2025.1"  # with pixi, in the pySASfit folder
    pip install "porespy>=3.3"                              # otherwise, or the extra pore-analysis

(PoreSpy needs dask; without the second entry pixi may take an old version, which does not work with NumPy 2.) Without PoreSpy the
panel gives the tortuosity only.

**An endless sample.** The box of the model is periodic and only a few pores wide. If mercury entered at its faces, as in the
examples of PoreSpy, nearly every pore would be close to an entrance: for the glass below the median diameter would come out 13 to
20 % too large, the diameter at a quarter of the volume 30 to 50 %. Here mercury enters from the network that runs through the
whole periodic sample. The first step of the curve is steeper than for a large sample, because the box contains few pores. If the
open pores form no such network, mercury cannot enter.

**Voxels.** Throats are only a few voxels wide. With *fine voxels* the voxels are divided along the same surface until the box
has 256 per edge (Preferences); this takes about a minute and 3.5 GB of memory. The diameters are good to about one of these
voxels. The steps of the voxels hinder the diffusion (tortuosity 7 % too large with 256 voxels per edge, 13 % with 128). This
error is proportional to the voxel size, so the tortuosity is calculated for two sizes and extrapolated. Different realisations
of the same glass differ by about 5 % in all three quantities.

The diffusion solver is part of pyPOREsas. With the boundary conditions of `porespy.simulations.tortuosity_fd` (fixed concentrations
on two faces, closed side walls) it gives the same numbers to five digits; that function needs OpenPNM in addition.

For CPG20 with φ = 0.31 mercury passes throats of 11 nm in the model (mercury measurement: 16 nm), the median pore size is 17 nm
and the tortuosity 3.3 to 3.7. The real glass has wider throats than a cut Gaussian field with the same scattering.

## Example: porous glass

*File → Examples → Porous glass CPG20* loads the air-filled and the D₂O-filled curve of a controlled pore glass, digitised
from M. Dahl et al., *RSC Adv.* **14** (2024) 28272
([doi 10.1039/D4RA04090B](https://doi.org/10.1039/D4RA04090B)); the files are in
`examples/pores`. Mercury intrusion gives a porosity of 0.314 and a pore diameter of 16 nm.

* pyPOREsas: φ = 0.245 ± 0.062 (scale error 15 %, the deviation the authors state), pore size 4φ/(S/V) = 19 nm.
* With the invariants of the paper, averaged over two instruments: φ = 0.31. The invariant of the air-filled glass
  differs by ±20 % between the instruments; this limits the result.
* A 3D model with φ = 0.31 describes both curves (rms of ln I 0.05 and 0.09).
* The glasses with 50 and 100 nm pores give only half of the mercury porosity (D₂O curves, SLD of the solid 3.47): 0.19 and 0.19
  instead of 0.38 and 0.44, with τ = 0.23 and 0.40. The correction for multiple scattering does not explain this: 0.16 and 0.16 for
  data divided by T, 0.22 and 0.23 for data per neutron that is not absorbed.

The other examples are simulated: *Seven H₂O/D₂O contrasts with closed pores* (φ open 0.30, closed 0.05), *Multiple scattering*
(φ 0.35), *Coarse pores with SESANS data*, *Coarse pores, time-of-flight SESANS in three settings* and *Coarse pores, SESANS on a
cylinder* (φ 0.30), *Oriented pores* (φ open 0.30, closed 0.05) and *Oriented coarse pores* (φ 0.30, τ = 1, SESANS in four directions).

## From Python

```python
from pysasfit.pore import Curve, Options, Sesans, analyse
from pysasfit.pore.model3d import build

curves = [Curve.load("CPG20_air.dat", rho=0.0, background=0.0),
          Curve.load("CPG20_D2O.dat", rho=6.36, background=0.0)]
# SESANS of the same sample: curves[0].sesans = Sesans.join([Sesans.load(f) for f in ("run1.ses", "run2.ses")])
res = analyse(curves, Options(q_porod=0.5, scale_error=0.15, wavelength=0.6, thickness=0.12))
print(res.report())
structure = build(res, n=128, phi_open=0.31)
print(structure.report())

from pysasfit.pore.analysis import analyse_pores     # mercury curve and pore sizes need PoreSpy
print(analyse_pores(structure).report())
```

*Copy Python* writes such a script for the curves and settings of the window. `.pores` files (File → Save series) are JSON
and are read by {func}`pysasfit.pore.load_series`.

```{toctree}
:maxdepth: 1

api
```
