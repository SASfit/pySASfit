---
html_theme.sidebar_secondary.remove: true
---

# pySASfit

```{image} pySASfit-logo-bundle/logos/pySASfit/svg/pySASfit-light.svg
:alt: pySASfit
:height: 90px
:class: only-light
```

```{image} pySASfit-logo-bundle/logos/pySASfit/svg/pySASfit-dark.svg
:alt: pySASfit
:height: 90px
:class: only-dark
```

**Python tools for small-angle scattering (SANS/SAXS) from the SASfit project**, in one installable package
`pysasfit`: from the raw detector data (reduction with exact error propagation) to models, fits and inversions.
Every tool can be used from a script and from a Qt GUI; `pysasfit-gui` opens all of them as tabs of one window
({doc}`launcher`).

```bash
pip install -e ".[gui,sasred,toolbox]"      # from a checkout of github.com/SASfit/pySASfit
pysasfit-gui
```

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} pySASred: SANS reduction
:link: sasred/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pySASred/svg/pySASred-light.svg
:alt: pySASred
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pySASred/svg/pySASred-dark.svg
:alt: pySASred
:height: 40px
:class: card-icon only-dark
```

SINQ SANS-I raw data to I(q) with exact first-order propagation of every uncertainty source: run table, beam
centre, suggested and drawn masks, live radial average, NXcanSAS output with covariance and error budget.
:::

:::{grid-item-card} pySASstudio: models and fits
:link: studio_manual/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pySASstudio/svg/pySASstudio-light.svg
:alt: pySASstudio
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pySASstudio/svg/pySASstudio-dark.svg
:alt: pySASstudio
:height: 40px
:class: card-icon only-dark
```

SASfit's plugin and libsasfit model functions via ctypes, combined into mixtures, plotted and fitted in an
interactive explorer (`pysasfit-explorer`) with several optimisers and saved projects. Manual with screenshots
and Python examples, plus the reference.
:::

:::{grid-item-card} pySLDprofile: SLD profiles
:link: sldprofile/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pySLDprofile/svg/pySLDprofile-light.svg
:alt: pySLDprofile
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pySLDprofile/svg/pySLDprofile-dark.svg
:alt: pySLDprofile
:height: 40px
:class: card-icon only-dark
```

Radial scattering-length-density profiles ρ(r) of spheres, cylinders and lamellae: direct Bayesian estimation
(Hansen 2016) or Glatter's two-step route.
:::

:::{grid-item-card} pyINVersion: size distribution / p(r)
:link: inversion/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pyINVersion/svg/pyINVersion-light.svg
:alt: pyINVersion
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pyINVersion/svg/pyINVersion-dark.svg
:alt: pyINVersion
:height: 40px
:class: card-icon only-dark
```

Fredholm inversion: size distributions and pair-distance distributions with EM, MaxEnt, Tikhonov, SVD, ARLS,
Bayesian-evidence IFT and splines.
:::

:::{grid-item-card} pyOZsolver: Ornstein–Zernike
:link: oz/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pyOZsolver/svg/pyOZsolver-light.svg
:alt: pyOZsolver
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pyOZsolver/svg/pyOZsolver-dark.svg
:alt: pyOZsolver
:height: 40px
:class: card-icon only-dark
```

OZ solvers and 24 closures, polydisperse and multicomponent structure factors, SAS models, analytic references,
fitting.
:::

:::{grid-item-card} pyTOOLbox: small helpful tools
:link: toolbox/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pyTOOLbox/svg/pyTOOLbox-light.svg
:alt: pyTOOLbox
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pyTOOLbox/svg/pyTOOLbox-dark.svg
:alt: pyTOOLbox
:height: 40px
:class: card-icon only-dark
```

Formerly pySASbox. A local HDF5 / NeXus viewer in the spirit of myHDF5 (tree, search, line plots, heatmaps with true pixel aspect,
NeXus default plots) and the metadata lister for run ranges.
:::

:::{grid-item-card} pySASmorph: 3D morphology
:link: morph/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pySASmorph/svg/pySASmorph-light.svg
:alt: pySASmorph
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pySASmorph/svg/pySASmorph-dark.svg
:alt: pySASmorph
:height: 40px
:class: card-icon only-dark
```

Representative 3D two-phase structures from SAXS/SANS data (clipped Gaussian random fields, the SAXSMorph
method): γ(r), g(r), voxel structure, its scattering, S/V and connectivity; VTK/HDF5/TIFF export, 3D view.
:::

:::{grid-item-card} pySCAtter: scattering patterns
:link: scatter/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pySCAtter/svg/pySCAtter-light.svg
:alt: pySCAtter
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pySCAtter/svg/pySCAtter-dark.svg
:alt: pySCAtter
:height: 40px
:class: card-icon only-dark
```

1D and 2D patterns of particles (spheres to superballs, core/shell, chains), lattices (lamellae to gyroid) and
orientation distributions with the hypergeometric algorithms of Wagener & Förster; fits to pySASred 1D and 2D data.
:::

:::{grid-item-card} pySEBpolymers: linked sub-units
:link: seb/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pySEBpolymers/svg/pySEBpolymers-light.svg
:alt: pySEBpolymers
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pySEBpolymers/svg/pySEBpolymers-dark.svg
:alt: pySEBpolymers
:height: 40px
:class: card-icon only-dark
```

Form factors of micelles, stars, dendrimers, bottle brushes and other structures built from linked Gaussian
chains, rods, spheres, shells, disks and cylinders (SEB / Svaneborg–Pedersen formalism), drawn in a graphical
designer; 3D sketch, fits to 1D data.
:::

:::{grid-item-card} pyATsas: the ATSAS programs
:link: atsas/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pyATsas/svg/pyATsas-light.svg
:alt: pyATsas
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pyATsas/svg/pyATsas-dark.svg
:alt: pyATsas
:height: 40px
:class: card-icon only-dark
```

AUTORG, DATGNOM, GNOM, CRYSOL and DAMMIF of an ATSAS installation (installed separately, own licence) on
pySASfit curves, with plots and a results table; starts PRIMUS, CHROMIXS, PEAK with the selected curve.
:::

:::{grid-item-card} pyDENsity: electron-density maps
:link: density/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pyDENsity/svg/pyDENsity-light.svg
:alt: pyDENsity
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pyDENsity/svg/pyDENsity-dark.svg
:alt: pyDENsity
:height: 40px
:class: card-icon only-dark
```

Low-resolution electron-density maps from SAXS/SANS curves with DENSS (Grant 2018; installed separately): single
maps and averages with FSC resolution, isosurfaces and slices.
:::

:::{grid-item-card} pyDENSSmulti: maps from several contrasts
:link: densitymulti/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pyDENSSmulti/svg/pyDENSSmulti-light.svg
:alt: pyDENSSmulti
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pyDENSSmulti/svg/pyDENSSmulti-dark.svg
:alt: pyDENSSmulti
:height: 40px
:class: card-icon only-dark
```

3D maps from SANS contrast variation (and SAXS): volume fractions of the components through the contrast matrix
(match points, H/D exchange), or a DENSS-Multiple-type averaged SLD map; own DENSS-type iteration.
:::

:::{grid-item-card} pySLDcalculator: scattering length densities
:link: sld/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pySLDcalculator/svg/pySLDcalculator-light.svg
:alt: pySLDcalculator
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pySLDcalculator/svg/pySLDcalculator-dark.svg
:alt: pySLDcalculator
:height: 40px
:class: card-icon only-dark
```

SLD of materials and biomolecules for neutrons and X-rays (energy dependent across absorption edges): molecular
volume, contrast, excess scattering length, H/D exchange and match points.
:::

:::{grid-item-card} pySASscout: model search
:link: scout/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pySASscout/svg/pySASscout-light.svg
:alt: pySASscout
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pySASscout/svg/pySASscout-dark.svg
:alt: pySASscout
:height: 40px
:class: card-icon only-dark
```

Proposes combinations of form factor, size distribution and structure factor for a measured curve, fits them and
ranks them (AICc or BIC, Akaike weights, warnings); mixtures, results store.
:::

:::{grid-item-card} pyCADsas: scattering from CAD models
:link: cad/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pyCADsas/svg/pyCADsas-light.svg
:alt: pyCADsas
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pyCADsas/svg/pyCADsas-dark.svg
:alt: pyCADsas
:height: 40px
:class: card-icon only-dark
```

STL and STEP models: 3D view, orientation-averaged I(q) and 2D patterns with Wuttke's exact polyhedron form
factor; voids, touching bodies, four ways of reading STEP (OCP, FreeCAD, step2stl, another Python).
:::

:::{grid-item-card} pyPOREsas: porosity
:link: pore/index
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pyPOREsas/svg/pyPOREsas-light.svg
:alt: pyPOREsas
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pyPOREsas/svg/pyPOREsas-dark.svg
:alt: pyPOREsas
:height: 40px
:class: card-icon only-dark
```

Open and closed porosity from the scattering invariant and SANS contrast variation, with an error budget; 3D pore
structure from the same curves.
:::

:::{grid-item-card} The launcher
:link: launcher
:link-type: doc

```{image} pySASfit-logo-bundle/logos/pySASfit/svg/pySASfit-light.svg
:alt: pySASfit
:height: 40px
:class: card-icon only-light
```

```{image} pySASfit-logo-bundle/logos/pySASfit/svg/pySASfit-dark.svg
:alt: pySASfit
:height: 40px
:class: card-icon only-dark
```

All tools as tabs of one window; every tab can be detached into its own window and attached again.
:::

:::{grid-item-card} Preferences
:link: preferences
:link-type: doc

Every numerical setting that is not on the panels, with its factory value and an explanation.
:::

:::{grid-item-card} API reference
:link: api/index
:link-type: doc

Signatures and docstrings of all modules, generated from the source.
:::
::::

## Documents built separately

| document                                                            | source                                    | build                                       |
| ------------------------------------------------------------------- | ----------------------------------------- | ------------------------------------------- |
| OZ report (ozLib/ozGUI documentation and multicomponent supplement) | `docs/oz/latex/ozGUI_ozLib_report.tex`    | `sh build_report.sh` in `docs/oz/latex`     |
| OZ manuscript                                                       | `docs/oz/latex/manuscript/manuscript.tex` | `sh build.sh` in `docs/oz/latex/manuscript` |
| inversion report (PDF of the inversion pages)                       | `docs/inversion/report_build/`            | `make latexpdf` there                       |

`docs/oz/latex/REVIEW.md` lists what in the report and manuscript no longer matches the code. Internal working
notes from the pyOZgui development are in `docs/oz/notes/`.

```{toctree}
:hidden:
:maxdepth: 2

Installation <installation>
Launcher <launcher>
Axis conventions <conventions>
pySASred <sasred/index>
pySASstudio <studio_manual/index>
pySLDprofile <sldprofile/index>
pyINVersion <inversion/index>
pyOZsolver <oz/index>
pySASmorph <morph/index>
pySCAtter <scatter/index>
pySEBpolymers <seb/index>
pyATsas <atsas/index>
pyDENsity <density/index>
pyDENSSmulti <densitymulti/index>
pySLDcalculator <sld/index>
pySASscout <scout/index>
pyCADsas <cad/index>
pyPOREsas <pore/index>
pyTOOLbox <toolbox/index>
Preferences <preferences>
Copy Python code <python_code>
API <api/index>
```
