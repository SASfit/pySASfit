# pyCADsas  (pysasfit.cad)

Small-angle scattering from CAD models: reads STL and STEP, shows the model, and computes the orientation-averaged
I(q) or a 2D detector pattern with Wuttke's exact polyhedron form factor.

**Documentation:** [user guide](docs/cad/pycadsas.md) · [bodies, SLDs, overlaps](docs/cad/pycadsas_bodies.md) · [examples with pictures](docs/cad/pycadsas_examples.md)

Start: tab "pyCADsas" of the launcher, `pysasfit-cad [model.stl|model.step]` or `python -m pysasfit.cad [model]`.
Command line (no window):  `python -m pysasfit.cad info|view|calc|pattern FILE ...`;
`python -m pysasfit.cad readers [FILE.step]` lists (and tries) the ways of reading STEP files.

Dependencies beyond pySASfit: `trimesh`, `networkx` (`pip install .[cad]`); `numba` (much faster); for STEP files
OpenCASCADE, see below.

## Window

Same layout as the other tools: detachable panels **Input**, **Model** (3D view: drag = rotate, wheel = zoom,
click = select a body, Reset view / key r; display mode, outline, SLD colours), **I(q)** (I in 1/cm or P(q)),
**2D pattern** (colour map from the common list, decades), **Slice** (cross sections, see below), **Bodies & SLDs** and **Model info** (size,
volume, R_g, bodies, voids, warnings, which STEP reader was used). View menu: show/hide panels,
panel border, arrange, reset layout. File: Open model (Ctrl+O, or drop a file), Reload (F5), Save I(q), Save figure
of the active panel, Copy Python code (Ctrl+Shift+C). Settings: Preferences (page pyCADsas) and STEP readers….
The last session (inputs, SLDs, colour maps, panel layout) is restored; nothing is calculated before a Calculate button.

## Reading STEP files

STEP needs OpenCASCADE. Any one of four readers is enough; *automatic* (default) uses the first that works:

| reader      | what is needed                                                                                                                                                                                                                                                              |
| ----------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `ocp`       | the module `OCP` in the Python that runs pySASfit: pip package `cadquery-ocp` or conda-forge package `ocp` (`conda install -c conda-forge cadquery ocp`). pyCADsas uses OCP directly; `cadquery` itself is not needed, and without OCP it does not work.                    |
| `converter` | `step2stl(.exe)`: `sh cpp/build_step2stl.sh` in the MSYS2 UCRT64 shell (needs `mingw-w64-ucrt-x86_64-opencascade`, `gcc`). The OpenCASCADE DLLs of MSYS2 are put on its PATH, so it also works when pySASfit is started from a shortcut.                                    |
| `freecad`   | any FreeCAD installation (Windows installer, MSYS2 package, conda). `FreeCADCmd` is found in the usual places (Program Files\FreeCAD*\bin, PATH, `<msys2>/ucrt64/bin`, conda environments). It runs in FreeCAD's own Python, so a different Python version does not matter. |
| `python`    | another Python with OCP, e.g. a conda environment with `ocp` / `cadquery`. Conda environments under the home folder (anaconda3, miniconda3, miniforge3, .conda, …) are found automatically and run without activation (their `Library\bin` DLL folder is put on the PATH).  |

Settings → Preferences → pyCADsas chooses the reader and the paths (`cad.step.reader`, `cad.step.freecad`,
`cad.step.converter`, `cad.step.python`, `cad.step.timeout`). The environment variables `PYCADSAS_FREECAD`,
`PYCADSAS_STEP_CONVERTER` and `PYCADSAS_STEP_PYTHON` are used when a path there is empty. Settings → STEP
readers… shows what is found and reads the current file with each of them. When all fail, the error message lists
why each reader failed.

STEP coordinates come out in mm. With unit "nm", 1 mm in the drawing is 1 nm.

## Solids, voids and touching bodies

Every closed surface is oriented as the divergence theorem needs it. A solid points outward. The inner wall of a
hollow particle points into the void, so the void is subtracted.

* The orientation written in the file is kept where it is consistent. STEP solids with voids and STL files from
  CAD programs carry it.
* Corrected automatically, and reported in Model info:
  * a file written inside out;
  * a separate body written inside out (a void outside every solid would mean negative density);
  * a surface wound inconsistently: the majority of its area wins; without a clear majority, nesting depth
    decides (outermost = solid, inside one surface = void, …).
* Within one body, parts that touch along a face are one closed surface: shared faces cancel, and the mesh counts
  as closed (trimesh's `is_watertight` rejects this case). Separate bodies (STEP solids, STL blocks) are kept
  apart, each with its own SLD.

## Bodies and scattering length densities

Panel **Bodies & SLDs** lists the bodies of the model and their voids (cavities).

* **Body** = a solid of a STEP file (name from the assembly / product, with the assembly placements applied) or a
  `solid name … endsolid` block of an ASCII STL file. In a binary STL every separate closed solid surface is a body;
  bodies that touch along a face can only be told apart when the file keeps them apart (STEP, ASCII STL blocks).
* **SLD** (10⁻⁶ Å⁻²) per body, per void (empty = filled with the solvent) and of the solvent. Double-click a name
  or an SLD to edit it; *Set SLD of selection* sets several at once. The check box shows or hides a body.
* Scattering: F(q) = Σ_k (ρ_inside,k − ρ_outside,k) F_k(q) over the closed surfaces k (Wuttke's form factor of the
  volume each encloses). No boolean operation is needed:
  * a body inside another body (a core drawn inside a full sphere) **replaces** the SLD of its container there;
  * a body in a void sits in the solvent (or in the SLD given to the void);
  * touching bodies keep their own SLDs.
* I(q) = φ/V ⟨|F|²⟩ with V the material volume of all bodies; P(q) = ⟨|F|²⟩ / F(0)²; R_g is that of the excess
  SLD (undefined at the match point, F(0) = 0).

**3D view.** The colour of every body comes from its SLD through the colour map chosen above the view (*SLD
colours*): equal SLDs, equal colours; a legend gives name and SLD. Select bodies in the table, or click one in the
view (the table follows). *Display*:

* *all opaque*;
* *selection opaque, others transparent* (x-ray view: shows where an inner part sits);
* *selection only*;
* *all transparent* (the selection a little stronger).

*outline* draws the edges and the silhouette of the selection in magenta on top of everything, so it can be found
also inside or behind other bodies.

**Hidden bodies take no part.** A body whose check box is off is left out of the view and of the calculation, as
if the file contained only the shown bodies. All the SLD rules then act on the shown bodies alone:

* a body inside a hidden container sits in the region around that container (solvent or the next shown body);
* the common parts that involve a hidden body drop out, so priorities and averaging act among the shown bodies
  only;
* I(q), F(0), R_g, the material volume and the colour range follow;
* Copy Python code writes `P.set_visible([...])`.

**Slice panel.** It shows the cross section of the model in a plane, with the SLD exactly as the calculation uses
it (solvent + Σ c_k χ_k), so voids, nested bodies, priorities and hidden bodies all show up:

* normal x, y or z of the model, or *⟂ beam* (the detector plane of the 2D pattern orientation);
* position with the slider or in nm;
* same colours as the 3D view;
* white = outside the particle;
* body outlines, with the selection in magenta;
* the pointer readout gives the SLD under the cursor.

The plane is shown as an amber frame in the Model panel. Python: `s = M.slice(normal=(0, 0, 1), offset=0.0,
n=300)`, then `plt.imshow(s["rho"], origin="lower", extent=s["extent"])`.

Python: `M = cad.load_model(file)`, `M.solvent = 0.5`, `M.set_sld([1, 4])` (or `{"core": 4}`),
`M.set_void_sld([None])`, then `cad.intensity_1d(M, q, phi=0.01, drho=1)`; *Copy Python code* writes exactly this.

### Overlapping bodies: artefact or real, priorities

When two bodies overlap partly (neither lies inside the other), the Bodies panel says so after loading
(sampled on a few points). **Check overlaps** computes the common parts, and the table lists each one with:

* volume, mean thickness 2V/A and a verdict;
* the SLD there;
* ✓ = resolve it with the priorities.

Select a row to see the common part in red in the Model panel. It shows best with *selection opaque, others
transparent*.

**Tessellation artefact or real?**

* **B-rep (STEP files, exact).** OpenCASCADE computes the common part of the CAD solids themselves. If they only
  touch (a ball sitting in a spherical pocket, a pin in a hole of the same radius), the volume is 0. The overlap of
  their meshes then comes only from tessellating curved faces separately: *touching (B-rep volume 0)*.
* **manifold3d (meshes, STL).** Tessellation slivers appear as very thin common parts. Anything thinner than *artefact
  if thinner than* counts as an artefact. The default is 2 × STEP tolerance × size of the model; change it in the
  panel.
* **Sampling.** Used when neither engine is available: it gives penetration depths only and cannot resolve anything.

Artefacts are not resolved by default (their effect on I(q) is negligible for thickness ≪ 1/q_max). Tick ✓ to
resolve one anyway.

**Priorities (column *priority*, integer, default 0).** In a common part:

* the body with the highest priority sets the SLD;
* bodies with equal highest priority share the mean of their SLDs, also when three or more bodies overlap.

Exactly: with e(T) the excess SLD wanted in the region covered by exactly the bodies T,

    F = Σ_b e_b F_b + Σ_{|S|≥2} g(S) F_{∩S},   g(S) = Σ_{T⊆S} (−1)^{|S|−|T|} e(T)

(inclusion–exclusion over the common parts, computed up to four bodies). The material volume then counts every
region once. A common part that is not resolved keeps the old behaviour: the SLDs add up there.

**Engines** (*automatic* takes the first that works):

* *B-rep*: OCP in this Python, STEP files only;
* *manifold3d*: `pip install manifold3d`; wheels exist for python.org and conda Pythons, not for MSYS2;
* *other Python*: the Python of Preferences → pyCADsas (e.g. a conda environment with `ocp` and/or `manifold3d`);
  it runs `overlaps.py` there;
* *sampling*.

Python: `cad.io.find_overlaps(M, file, engine="auto")`, `M.set_priority([0, 0, 1])`, `M.overlaps[i].include`.

**Curved surfaces** (STEP) are tessellated: the result is a polyhedron. The STEP tolerance and angle control how
fine it is.

Files in the existing tree

| changed                                                                     |                                                                 |
| --------------------------------------------------------------------------- | --------------------------------------------------------------- |
| src/pysasfit/__init__.py                                                    | sub-package `cad` listed                                        |
| src/pysasfit/gui/launcher.py                                                | TOOLS entry, description; preferences page `cad` (`_TOOL_KEYS`) |
| src/pysasfit/resources/__init__.py                                          | TOOLS / WORDMARKS / TOOL_COLOURS entries for pyCADsas           |
| src/pysasfit/core/settings_schema.py, settings_help.py, docs/preferences.md | page pyCADsas (`cad.step.*`)                                    |
| pyproject.toml                                                              | extras `cad`, `cad-step`; script `pysasfit-cad`                 |

| new                                                       |                                                                                               |
| --------------------------------------------------------- | --------------------------------------------------------------------------------------------- |
| src/pysasfit/cad/                                         | the package (formfactor, polyhedron, bodies, io, viewer, cli, gui, step_to_stl, cpp/step2stl) |
| src/pysasfit/resources/{icons,menu-icons,logos}/pyCADsas/ | logo files                                                                                    |
| tools/make_pycadsas_logo.py                               | regenerates the logo                                                                          |
| tests/test_cad.py, tests/test_cad_gui.py                  | tests                                                                                         |
| examples/                                                 | plate_with_hole.stl, box_with_pin.step                                                        |

Method, units, accuracy notes: see the module docstrings of formfactor.py, polyhedron.py and io.py.
