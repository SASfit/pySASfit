# Building models

## Contributions

A model is a **mixture**: I(q) = Σ<sub>i</sub> scale<sub>i</sub> · I<sub>i</sub>(q) + background (+ A·q<sup>−α</sup>).
Each contribution I<sub>i</sub> is built from up to three functions.

```{literalinclude} ../../examples/studio/02_mixture_model.py
:language: python
:start-after: "# --8<-- [start:model]"
:end-before: "# --8<-- [end:model]"
```

| part | function | role |
|---|---|---|
| form factor | `ff_…` | the shape; one of its parameters can be *distributed* |
| size distribution | `sd_…` | weight N(x) of that parameter; its amplitude N is the scale |
| structure factor | `sq_…` | interaction between the particles |

Without a size distribution the contribution is monodisperse and multiplied by its scale. With a size
distribution the scale is fixed to 1 because N is the scale.

## Structure-factor approaches

With a size distribution and a structure factor the *approach* decides how they are combined (SASfit manual,
chapter 4.1):

- **monodisperse:** S(q) · ∫N P dx;
- **decoupling:** ∫N P dx + (∫N F dx)²/∫N dx · (S − 1);
- **local monodisperse (lma):** ∫N P S(q; R<sub>V</sub>(x)) dx.

```{literalinclude} ../../examples/studio/02_mixture_model.py
:language: python
:start-after: "# --8<-- [start:variants]"
:end-before: "# --8<-- [end:variants]"
```

## Background

The background is the first tab of the contributions, **0: background**. It is not a contribution: it has no size
distribution, no structure factor and no scale, is not smeared by the resolution, is added after multiple scattering
(MSAS) and is the offset of G(δ) with SESANS.

:::{figure} ../_static/studio/background_tab.png
:alt: the background tab
:width: 60%

The background tab with a solid-angle and transmission correction of the background.
:::

- `background` is a constant. The rows `bg.A` and `bg.alpha` add a power law A·q<sup>−α</sup> (α starts at 4, the
  Porod value); with A = 0 it is off. *background on* switches constant and power law off without losing their values
  (they then leave the fit table).
- **Correction factor C(q)** (optional): the solid angle and transmission correction of a flat detector
  (`sq_py_solid_angle_correction`: λ, T₀) or the flat-panel correction (`sq_py_flat_panel_correction`: λ,
  T₀ of sample and flat-field scatterer, D<sub>sample</sub>, D<sub>flat</sub>), see their reference sheets. Both are 1
  at q = 0. *applied to* chooses

  | applied to | model |
  |---|---|
  | the background | I = Σ scale<sub>i</sub> I<sub>i</sub> + C(q)·(background + A q<sup>−α</sup>) |
  | the whole model | I = C(q)·(Σ scale<sub>i</sub> I<sub>i</sub> + background + A q<sup>−α</sup>) |

  "the whole model" is meant for data whose reduction did not apply the correction. λ is in the length unit of 1/q
  (nm for q in 1/nm). The parameters of C(q) are not fitted unless their box is ticked: they are known from the
  measurement and, free, correlate strongly with the background. With SESANS no correction is applied.

With several data sets the kind of correction and *applied to* are the same for all, its parameter values (e.g. the
transmission) belong to each data set like the background. Constant and power law stay linear parameters with a
correction (variable projection solves them exactly). In the plot the background (times C) is the dashed grey line.

## Switching contributions off, subtracting them from the data

Every contribution tab has two boxes at the top; the background tab has the same two.

- **on**: unticked, the contribution is left out of the model, the plot and the fit table. Its values stay, and so
  does its number, so the fit names of the other contributions (`1.ff.R`, `scale.2`, …), constraints and projects
  are not affected. The tab title ends in "(off)".
- **subtract from data** (display only): the plot shows every data set also *minus* the ticked contributions and,
  if ticked, the background — open symbols in the colour of the data set, with the same error bars, labelled e.g.
  "sample.dat − c1, background". The dashed curve is the model without them, so the open symbols can be compared with
  it. Ticked tabs end in "−". The fit always uses the measured data.

:::{figure} ../_static/studio/subtract_from_data.png
:alt: data minus a contribution
:width: 70%

Filled symbols: the data; open symbols: the data minus contribution 1 and the background; dashed: the model of
contribution 2 alone.
:::

The subtracted parts are those drawn as dotted contribution curves: the single scattering with MSAS, the
transformed contributions with SESANS (none with P/P0), times C(q) when a background correction applies to the
whole model. Subtracted points ≤ 0 cannot be shown on a logarithmic I axis; the status line says how many.
*File → Export subtracted data…* writes q, I − subtracted, σ, σ_q and I of every data set to a text file. The 4th column
is the q resolution, as in every data file (0: not known), so the file can be loaded again; until 2026-12-25 it was I.

## Integration of the size distribution

The x integral uses Gauss–Legendre nodes on the support of N(x), or SASfit's integrators. *Settings →
Integration…* sets the number of nodes and tolerances. **Check nodes** in the Fit dock compares the result for
increasing node numbers and proposes the smallest sufficient one; **Profile model** shows where the time of one
evaluation goes. See the [reference](../studio.md#faster-fits-dfo-ls-variable-projection-cache-coarse-to-fine-fixed-grid).

## Own functions

Python functions can be registered as plugins and then appear in the menus like SASfit's own; see {doc}`extending`.
