# pySASscout: model search

```{image} ../pySASfit-logo-bundle/logos/pySASscout/svg/pySASscout-light.svg
:alt: pySASscout
:height: 56px
:class: only-light
```

```{image} ../pySASfit-logo-bundle/logos/pySASscout/svg/pySASscout-dark.svg
:alt: pySASscout
:height: 56px
:class: only-dark
```

pySASscout answers "which model could describe this curve?". It proposes combinations of form factor, size
distribution and structure factor, fits each of them to the data and ranks them with a criterion that penalises
parameters.

The result is a **ranking, not a proof**. Several models often fit equally well, and a model that is not among the
candidates is not found. The Akaike weights, the warnings and the notes say how clear the answer is.

```bash
pysasfit-scout-gui [data file]        # the window (also the tab pySASscout of pysasfit-gui)
pysasfit-scout data.dat               # the ranking on the command line
```

```{image} ../_static/scout/window.png
:alt: pySASscout window
```

*The test curve of SASfit (`examples/studio/data/test.dat`, two populations of spheres on a flat background): one
population of spheres is not enough, two with a lognormal distribution each describe the data (χ²/dof = 1.15).*

## In the window

1. **Load data…**: a text file with the columns q, I, σ and, if known, σ_q (the [q resolution](#q-resolution)).
   *q min* and *q max* restrict the range that is used.
2. **Features** (optional, fast): what the curve says without a model, and a check of the data
   ([Features](#features-and-data-check)).
3. **Candidates**: the form factors to try, with or without a size distribution, the structure factor, and
   *contributions up to* for mixtures.
4. **Search** fits all candidates in the background. **Stop** ends the search; the candidates fitted until then are
   ranked.
5. **Ranking**: a click on a row shows the curve and the residuals (*Fit*) and the parameters with their
   uncertainties and warnings (*Details*).

*File → Save protocol (JSON)* writes the options with the seed, the versions, a hash of the data, the features and all
candidates with their curves. *Save ranking (text)* writes the ranking with all details, *Copy Python code* a script
of the search ({doc}`../python_code`). Nothing is calculated when the window opens; the last curve and settings are
restored.

## The candidates

| name | SASfit function | fitted | size distribution over | structure factor |
|---|---|---|---|---|
| `sphere` | `ff_sphere` | R | R | yes |
| `core-shell` | `ff_spherical_shell_iii` | R, dR, contrast of the core | R | yes |
| `hollow-sphere` | `ff_hollow_sphere` | R, dR | R | yes |
| `spheroid` | `ff_spheroid_R` | R_polar, R_equatorial | – | – |
| `cylinder` | `ff_cylinder` | R, L | – | – |
| `rod` | `ff_rod` (thin rod) | L | – | – |
| `disc` | `ff_disc` (thin disc) | R | – | – |

The size distribution is the LogNorm distribution `sd_LogNorm`, the structure factor the hard-sphere one in the
Percus–Yevick approximation, `sq_HardSphere`. That makes 10 candidates, 16 with the structure factor.
`pysasfit-scout --list` prints the list.

* The contrast of a homogeneous particle is fixed at 1 (core-shell: that of the shell), because the curve only
  determines the product of contrast and particle number: the scale factor, or N of the size distribution, takes it up.
* **Structure factor**: *if the data suggest one* tries it when the curve has a maximum before the first form-factor
  minimum or falls towards low q. With a size distribution it is used in the local monodisperse approximation, with
  the interaction radius following the size of every particle; without one, the interaction radius is fitted.
* Lengths come out in the reciprocal unit of q.

Without the compiled SASfit libraries, or with *Python reference functions* ticked, the same functions are calculated
in Python. The results agree, the search takes longer.

## q resolution

A smeared form factor looks like that of a size distribution: for spheres, a resolution of σ_q/q = 5 % and a size
distribution 5 % wide give practically the same curve. pySASscout therefore folds the resolution into every model.
Choose it under *resolution* on the panel:

* **4th column of the file (σ_q)**: the standard deviation at every point, as pySASred writes it (Qdev). A file that
  has the column gets it used. If yours holds FWHM values, tick *Settings → Preferences → pySASscout → 4th column is a
  FWHM*.
* **constant σ_q/q**: for files without the column. A rough value is better than none: a wavelength spread Δλ/λ of
  10 % (FWHM) alone gives σ_q/q = 4 %.
* **none**: no smearing.

An example, simulated spheres of R = 60 without any size distribution, measured with σ_q/q = 4 … 16 %:

| | best model | χ²/dof |
|---|---|---|
| with the 4th column | monodisperse, R = 60.01 ± 0.01 | 0.73 |
| without | LogNorm distribution, s = 0.041 | 0.91 |

Without the resolution the wrong model fits just as well. A note says so when the best model has a narrow size
distribution (s < 0.15) and no resolution was used.

The values are taken as they are, they are not fitted. If they are too large, the minima of every model are too
shallow and nothing fits; if they are too small, a narrow size distribution takes up the rest. So a width close to
σ_q/q does not prove a size distribution.

The kernel is the Rician one of the other tools, on a q grid that follows the width of the resolution
({class}`~pysasfit.core.resolution.PointResolution`). The background is not smeared. Every model is calculated at about
three times as many q values, so a search takes two to three times as long.

## How a candidate is fitted

The start values come from the features. With a usable Guinier range, lengths are searched within a factor of 4 of
the start value, otherwise (and always in mixtures) over the whole range the data resolve, about 1/q_max to 2π/q_min.

Form factors with minima give a χ² with many local minima, so every candidate is fitted from several start points.
*starts* (8) of them are tried first; the number is doubled until the best minimum has been reached twice with
χ²/dof < 2, up to *starts at most* (64; a quarter of it with a size distribution). The scale factors and the constant
background are linear parameters and are solved exactly at every step. The *seed* fixes the start points: the same
seed gives the same result.

**Mixtures** (*contributions up to* 2 or 3): the best three candidates are each extended by every form factor that is
ticked, with and without a size distribution. The further contribution is accepted if the criterion drops by at least 6. No mixture
is tried if one contribution already describes the data (χ²/dof < 1.3 without systematic residuals).

## Reading the ranking

With n data points, k fitted parameters and χ² = Σ ((fit − data)/σ)²:

* **AICc** = χ² + 2k + 2k(k + 1)/(n − k − 1), the default, or **BIC** = χ² + k ln n, which penalises parameters more.
  Only differences count.
* **weight**: the Akaike weight exp(−Δ/2), normalised to 1 over all candidates, with Δ the distance to the best one.
  If several candidates have a weight of 0.05 or more, a note calls them comparably plausible.
* **from**: *fit*, or *store* for a fit taken from the [results store](#results-store).

| warning | meaning |
|---|---|
| poor fit | χ²/dof > 3 |
| systematic residuals | the signs of the residuals change too rarely (runs test, p < 0.01): the model misses a feature of the curve |
| … is at a bound | the fit wants to leave the range that is searched |
| … is not determined by the data | the uncertainty is larger than the value |
| … are not determined separately | correlation above 0.98 |
| … is zero | this contribution is not needed |
| the best minimum was reached from one start point only | repeat with more starts |

If even the best candidate has χ²/dof > 5, the note *unknown case* says that the curve is outside the candidate space
or the error bars are too small.

**The error bars matter.** The criteria take σ literally: with errors that are too small every difference in χ² is too
large, and models with too many parameters win. *Features* compares the scatter of neighbouring points with the stated
σ; *error bars: scaled to the scatter (auto)* multiplies σ by that ratio if it is above 1.5.

## Features and data check

| feature | determined from |
|---|---|
| Rg, I(0) | weighted Guinier fit on q Rg < 1.3, the range found iteratively |
| slopes at low and high q | d ln I / d ln q of the first tenth and the last fifth of the points (0 globular, −1 rod, −2 disc; −4 Porod) |
| form-factor minima, interference peak | extrema of the smoothed curve |
| background | mean of the last points if the curve is flat there; the start value of the fitted constant |
| scatter / stated error | every point against the line through its neighbours; 1 = consistent |

## Results store

Every fit and every search is written to a folder (*Results store* on the panel; by default `scout_store` next to the
preferences file) and reused: repeating a search, continuing a stopped one or adding candidates only fits what is new.
A stored fit is used only if the curve, the q range, the resolution, the candidate, the fit settings and the SASfit
build are the same.

* *Load last result* shows the last search of this curve and q range without fitting; *Info…* lists the curves in
  the store.
* Untick *reuse stored fits* to fit everything again.
* The folder is set under *Settings → Preferences → pySASscout* ({doc}`../preferences`). It can be moved, and two
  stores are merged by copying one into the other.

## Command line

```bash
pysasfit-scout examples/studio/data/test.dat --forms sphere --sq never --components 2
```

| option | |
|---|---|
| `--forms KEY …`, `--no-distribution`, `--sq auto\|always\|never` | the candidates |
| `--components N` | mixtures of up to N contributions |
| `--q-min`, `--q-max`, `--q-scale` | q range; factor on q (0.1: 1/nm → 1/Å) |
| `--resolution auto\|none\|X`, `--dq-fwhm` | q resolution: the 4th column (default), none, or a constant σ_q/q (`5%`); the values are FWHM |
| `--criterion aicc\|bic`, `--error-scale X\|auto`, `--no-background` | ranking, error bars, background |
| `--starts`, `--max-starts`, `--seed`, `--jobs`, `--time-limit` | the fits; `--jobs` worker processes |
| `--features`, `--list` | only the features; the candidate space |
| `--top N`, `--json FILE` | number of candidates shown in detail; write the protocol |
| `--store [DIR]`, `--refit`, `--store-info` | use the results store (the command line does so only on request) |
| `--reference` | Python reference functions |

## Python

```python
from pysasfit import scout

result = scout.search("examples/studio/data/test.dat",       # or (q, I, sigma[, dq])
                      forms=["sphere"], structure_factor="never", max_components=2)
print(result.text())              # features, ranking, parameters and warnings
result.save("test_scout.json")    # the protocol

best = result.best                # parameters, errors, chi2_red, weight, warnings
model = result.model(0)           # the fitted model as a pysasfit.studio ModelFunction
```

The q resolution is taken from `dq` or the 4th column of the file; `resolution=0.05` sets a constant σ_q/q,
`resolution=None` switches it off, and any object of {mod}`pysasfit.core.resolution` (a slit, for example) can be
given.

With `jobs=` above 1 the script needs the usual `if __name__ == "__main__":` on Windows, because the candidates are
fitted in worker processes.

**More candidates.** Any form factor of the SASfit catalogue or its Python ports can be registered, with the
parameters to fit. `"size"` parameters are lengths: the number is a factor on the typical size of the data.

```python
from pysasfit.scout import FormSpec, Par, register_form

register_form(FormSpec("box", "ff_py_ba_box",
                       (Par("L", "size", 2.0), Par("W", "size", 1.0), Par("H", "size", 0.5)),
                       fixed=(("eta", 1.0),), label="box"))
result = scout.search("data.dat", forms=["sphere", "cylinder", "box"])
```

`register_distribution` and `register_structure_factor` work in the same way ({doc}`api`).

## Limits

* **Noise in a flat background** can look like form-factor minima and an interference peak. Structure factors are then
  tried for nothing, which costs time; the test curve above is an example. Set the structure factor to *never* or cut
  the range with *q max*.
* The background is a constant. Subtract a power law first, or fit it in pySASstudio.
* The window has no button that hands a model to pySASstudio. Enter the functions and values of *Details* there, or
  continue in Python with `result.model(0)`. The pySASstudio window takes the q resolution from the 4th column by itself;
  a constant σ_q/q has to be set there again (*Resolution* box).

The API reference is {doc}`api` (also listed under {doc}`../api/index`).
