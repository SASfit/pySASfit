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

```{image} pySASfit-logo-bundle/menu-icons/pySASred/pySASred-menu.svg
:alt: pySASred
:height: 40px
:class: card-icon
```

SINQ SANS-I raw data to I(q) with exact first-order propagation of every uncertainty source: run table, beam
centre, suggested and drawn masks, live radial average, NXcanSAS output with covariance and error budget.
:::

:::{grid-item-card} pySASstudio: models and fits
:link: studio_manual/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pySASstudio/pySASstudio-menu.svg
:alt: pySASstudio
:height: 40px
:class: card-icon
```

SASfit's plugin and libsasfit model functions via ctypes, combined into mixtures, plotted and fitted in an
interactive explorer (`pysasfit-explorer`) with several optimisers and saved projects. Manual with screenshots
and Python examples, plus the reference.
:::

:::{grid-item-card} pySLDprofile: SLD profiles
:link: sldprofile/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pySLDprofile/pySLDprofile-menu.svg
:alt: pySLDprofile
:height: 40px
:class: card-icon
```

Radial scattering-length-density profiles ρ(r) of spheres, cylinders and lamellae: direct Bayesian estimation
(Hansen 2016) or Glatter's two-step route.
:::

:::{grid-item-card} pyINVersion: size distribution / p(r)
:link: inversion/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pyINVersion/pyINVersion-menu.svg
:alt: pyINVersion
:height: 40px
:class: card-icon
```

Fredholm inversion: size distributions and pair-distance distributions with EM, MaxEnt, Tikhonov, SVD, ARLS,
Bayesian-evidence IFT and splines.
:::

:::{grid-item-card} pyOZsolver: Ornstein–Zernike
:link: oz/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pyOZsolver/pyOZsolver-menu.svg
:alt: pyOZsolver
:height: 40px
:class: card-icon
```

OZ solvers and 24 closures, polydisperse and multicomponent structure factors, SAS models, analytic references,
fitting.
:::

:::{grid-item-card} pyTOOLbox: small helpful tools
:link: toolbox/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pyTOOLbox/pyTOOLbox-menu.svg
:alt: pyTOOLbox
:height: 40px
:class: card-icon
```

Formerly pySASbox. A local HDF5 / NeXus viewer in the spirit of myHDF5 (tree, search, line plots, heatmaps with true pixel aspect,
NeXus default plots) and the metadata lister for run ranges.
:::

:::{grid-item-card} pySASmorph: 3D morphology
:link: morph/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pySASmorph/pySASmorph-menu.svg
:alt: pySASmorph
:height: 40px
:class: card-icon
```

Representative 3D two-phase structures from SAXS/SANS data (clipped Gaussian random fields, the SAXSMorph
method): γ(r), g(r), voxel structure, its scattering, S/V and connectivity; VTK/HDF5/TIFF export, 3D view.
:::

:::{grid-item-card} pySCAtter: scattering patterns
:link: scatter/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pySCAtter/pySCAtter-menu.svg
:alt: pySCAtter
:height: 40px
:class: card-icon
```

1D and 2D patterns of particles (spheres to superballs, core/shell, chains), lattices (lamellae to gyroid) and
orientation distributions with the hypergeometric algorithms of Wagener & Förster; fits to pySASred 1D and 2D data.
:::

:::{grid-item-card} pySEBpolymers: linked sub-units
:link: seb/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pySEBpolymers/pySEBpolymers-menu.svg
:alt: pySEBpolymers
:height: 40px
:class: card-icon
```

Form factors of micelles, stars, dendrimers, bottle brushes and other structures built from linked Gaussian
chains, rods, spheres, shells, disks and cylinders (SEB / Svaneborg–Pedersen formalism), drawn in a graphical
designer; 3D sketch, fits to 1D data.
:::

:::{grid-item-card} pyATsas: the ATSAS programs
:link: atsas/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pyATsas/pyATsas-menu.svg
:alt: pyATsas
:height: 40px
:class: card-icon
```

AUTORG, DATGNOM, GNOM, CRYSOL and DAMMIF of an ATSAS installation (installed separately, own licence) on
pySASfit curves, with plots and a results table; starts PRIMUS, CHROMIXS, PEAK with the selected curve.
:::

:::{grid-item-card} pyDENsity: electron-density maps
:link: density/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pyDENsity/pyDENsity-menu.svg
:alt: pyDENsity
:height: 40px
:class: card-icon
```

Low-resolution electron-density maps from SAXS/SANS curves with DENSS (Grant 2018; installed separately): single
maps and averages with FSC resolution, isosurfaces and slices.
:::

:::{grid-item-card} pyDENSSmulti: maps from several contrasts
:link: densitymulti/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pyDENSSmulti/pyDENSSmulti-menu.svg
:alt: pyDENSSmulti
:height: 40px
:class: card-icon
```

3D maps from SANS contrast variation (and SAXS): volume fractions of the components through the contrast matrix
(match points, H/D exchange), or a DENSS-Multiple-type averaged SLD map; own DENSS-type iteration.
:::

:::{grid-item-card} pySLDcalculator: scattering length densities
:link: sld/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pySLDcalculator/pySLDcalculator-menu.svg
:alt: pySLDcalculator
:height: 40px
:class: card-icon
```

SLD of materials and biomolecules for neutrons and X-rays (energy dependent across absorption edges): molecular
volume, contrast, excess scattering length, H/D exchange and match points.
:::

:::{grid-item-card} pyCADsas: scattering from CAD models
:link: cad/index
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pyCADsas/pyCADsas-menu.svg
:alt: pyCADsas
:height: 40px
:class: card-icon
```

STL and STEP models: 3D view, orientation-averaged I(q) and 2D patterns with Wuttke's exact polyhedron form
factor; voids, touching bodies, four ways of reading STEP (OCP, FreeCAD, step2stl, another Python).
:::

:::{grid-item-card} The launcher
:link: launcher
:link-type: doc

```{image} pySASfit-logo-bundle/menu-icons/pySASfit/pySASfit-menu.svg
:alt: pySASfit
:height: 40px
:class: card-icon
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

| document | source | build |
|---|---|---|
| OZ report (ozLib/ozGUI documentation and multicomponent supplement) | `docs/oz/latex/ozGUI_ozLib_report.tex` | `sh build_report.sh` in `docs/oz/latex` |
| OZ manuscript | `docs/oz/latex/manuscript/manuscript.tex` | `sh build.sh` in `docs/oz/latex/manuscript` |
| inversion report (PDF of the inversion pages) | `docs/inversion/report_build/` | `make latexpdf` there |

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
pyCADsas <cad/index>
pyTOOLbox <toolbox/index>
Preferences <preferences>
Copy Python code <python_code>
API <api/index>
```
