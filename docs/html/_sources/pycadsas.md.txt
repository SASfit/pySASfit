# pyCADsas: small-angle scattering from CAD models

`pysasfit.cad` reads a CAD model (STL or STEP), shows it, and computes

* the **orientation-averaged intensity I(q)** of dilute, homogeneous particles, and
* the **2D detector pattern** of one fixed orientation,

with J. Wuttke's exact form factor of a polyhedron (J. Appl. Cryst. 54 (2021), "Numerically stable form factor of any
polygon and polyhedron"). The result is exact for the polyhedron; curved CAD surfaces are first tessellated (see
"STEP files").

Contents: [Start](#start) · [Units](#units-read-this-first) · [Window](#the-window) · [Command line](#command-line) ·
[Python](#python) · [Preparing a model](#preparing-a-model) · [STEP files](#step-files) · [Method](#method-and-conventions) ·
[Accuracy](#accuracy-and-validation) · [Limits](#limits) · [Troubleshooting](#troubleshooting) · [Files](#files-and-tests)

## Start

| How | |
|---|---|
| launcher | tab "pyCADsas" of the pySASfit launcher |
| window | `python -m pysasfit.cad [model.stl\|model.step]` |
| command line | `python -m pysasfit.cad info\|view\|calc\|pattern FILE [options]` |
| Python | `import pysasfit.cad as cad` |

Needs, besides pySASfit: `trimesh` and `networkx`. Optional: `numba` (much faster, runs in parallel over the q vectors; without
it a vectorised numpy version is used; `PYCADSAS_NO_NUMBA=1` switches numba off) and, for STEP files, OpenCASCADE (see
[STEP files](#step-files)). Examples: `examples/plate_with_hole.stl` (nm), `examples/box_with_pin.step` (mm).

## Units: read this first

Lengths inside pyCADsas are **nanometres**, q is in nm⁻¹. The coordinates of a CAD file have no unit of their own, so you
say which unit they are in: window "Coordinates in" (nm, Å, µm, mm, m), command line `--unit`, Python `unit=`; an extra
factor ("× factor", `--scale`, `scale=`) multiplies on top.

* **The default is nm**, for STL and STEP alike. A STEP file is read in the millimetres that OpenCASCADE hands out, so a
  STEP file drawn in mm needs the unit **mm**. `box_with_pin.step` is 40 mm wide: with "nm" it is a 40 nm particle, with
  "mm" it is 4·10⁷ nm. The summary under the model shows volume and bounding box; check them after loading.
* After changing a unit or tolerance press **Reload** (F5).

## The window

Left: controls. Right: tabs **Model**, **I(q)**, **2D pattern**. Drop a file on the window or use File ▸ Open. Nothing
is calculated before a Calculate button is pressed; calculations run in the background and can be cancelled (the Cancel
button of the status bar). The last session (file and all settings) is restored at the next start unless a file is given.

**Model**

| Control | Meaning |
|---|---|
| Open…, Reload | read a file; read it again with the settings below |
| Coordinates in, × factor | [units](#units-read-this-first) |
| STEP tolerance | tessellation tolerance of curved faces, relative to the bounding-box diagonal (default 10⁻³) |
| STEP angle / rad | largest angle between neighbouring facets (default 0.1) |
| text field | summary: vertices, triangles → planar faces, boundary edges; V, surface, R<sub>g</sub>, bounding box; warnings (not watertight, several bodies) |

**Contrast**: volume fraction φ (window default 0.01) and contrast Δρ in 10⁻⁶ Å⁻² (default 1). They only scale the
absolute intensity: I = φ Δρ² ⟨|F|²⟩/V (see [Method](#method-and-conventions)).

**I(q), orientation average**: "range from the size of the particle" sets q<sub>min</sub> = 0.05/r<sub>max</sub> and
q<sub>max</sub> = 30/r<sub>max</sub> (r<sub>max</sub> = largest distance of a vertex from the centre of mass), otherwise
q min / q max (nm⁻¹) are free; "points" log-spaced values; "max. quadrature order" is the cap of the orientation
quadrature (default 300; a warning appears if it limits q, see [Method](#method-and-conventions)); "plot" chooses
I(q) in cm⁻¹ or P(q) = ⟨|F|²⟩/V². **Calculate I(q)**.

**2D pattern (one orientation)**: angles α (about z), β (about y), γ (about x); the rotation is R = R<sub>z</sub>(α)
R<sub>y</sub>(β) R<sub>x</sub>(γ), γ applied first. "Show model in this orientation" turns the particle in the Model view; the
colour triad is the laboratory frame with the **beam along z**. q max (auto: 12/r<sub>max</sub>), pixels and the colour
range in decades are the detector settings. **Calculate 2D pattern**.

**Model view**: drag = rotate, wheel = zoom, key `r` = reset the view. It is a small software renderer (no OpenGL).

**File menu**: Save I(q) as text (columns q [nm⁻¹], I [cm⁻¹], P(q); the header has φ, Δρ, V, R<sub>g</sub>), Save figure of the
visible tab (PNG, PDF, SVG), and **Copy Python code**, a script that repeats the calculation with the current settings.

## Command line

`python -m pysasfit.cad COMMAND FILE [options]`. All commands print the geometry summary first.

| Command | Does |
|---|---|
| `info` | summary only |
| `view` | the 3D model (`--save FILE.png` writes the figure instead of opening a window) |
| `calc` | orientation-averaged I(q) |
| `pattern` | 2D pattern for one orientation |

| Option | Commands | Meaning (default) |
|---|---|---|
| `--unit {A,nm,um,mm,m}` | all | unit of the file coordinates (nm) |
| `--scale X` | all | extra factor, nm per coordinate unit |
| `--deflection X`, `--angular X` | all | STEP tessellation: relative tolerance (1e-3), angle in rad (0.1) |
| `--qmin`, `--qmax`, `--nq` | calc | nm⁻¹; 0 = automatic 0.05/r<sub>max</sub> and 30/r<sub>max</sub>; points (200) |
| `--phi`, `--drho` | calc, pattern | volume fraction (**1**; the window starts at 0.01), contrast in 10⁻⁶ Å⁻² (1) |
| `--max-order N` | calc | cap of the quadrature order (300) |
| `--out FILE` | calc | write q, I(q), P(q) as text |
| `--save FILE`, `--no-plot` | calc | save the report figure (png/pdf/svg); no window |
| `--qmax`, `--n`, `--euler A B G`, `--save` | pattern | half width (0 = 12/r<sub>max</sub>), pixels (256), angles in degrees, file |

```
python -m pysasfit.cad calc --unit mm examples/box_with_pin.step --phi 0.01 --out iq.txt --no-plot
python -m pysasfit.cad pattern examples/plate_with_hole.stl --euler 0 20 0 --save pattern.png
```

## Python

```python
import numpy as np
import pysasfit.cad as cad

P = cad.load("part.stl", unit="mm")                    # Polyhedron, lengths in nm
print(P.summary())                                     # P.volume, P.surface, P.rg, P.rmax, P.n_faces, ...

q = np.geomspace(0.05 / P.rmax, 30 / P.rmax, 200)      # 1/nm
I = cad.intensity_1d(P, q, phi=0.01, drho=1.0)         # 1/cm; also max_order=, use_numba=, progress=
P_q = cad.powder_average(P, q) / P.volume**2           # form factor P(q), P(0) = 1

R = cad.rotation_matrix(0, 20, 0)                      # Rz(alpha) Ry(beta) Rx(gamma), degrees
g = np.linspace(-0.5, 0.5, 256)
qx, qy = np.meshgrid(g, g)
I2 = cad.intensity_2d(P, qx, qy, rotation=R)           # 1/cm, beam along z

F = cad.amplitude(P, np.array([[0.1, 0.0, 0.0]]))      # complex F(q) in nm^3 for q vectors (N, 3)
```

`cad.load(path, scale=None, unit=None, deflection=1e-3, angular=0.1, merge_coplanar=True)` accepts `.stl`, `.step`, `.stp`.
`Polyhedron.from_mesh(vertices, triangles)` builds one from any triangle mesh (vertices in nm). `powder_average(...,
progress=cb)` calls `cb(i, n)` before each q value and stops with `InterruptedError` if it returns False.

## Preparing a model

* The surface must be **closed** (watertight) with consistent orientation; small holes are filled and normals fixed
  automatically, but a mesh that is still open gives a warning and wrong results. The summary shows "WARNING: mesh is not
  watertight".
* **One file = one particle with one scattering length density.** Several separate solids are summed with the same
  contrast; where they overlap the volume counts **twice**, and a solid inside another one adds to it, it does not replace
  it. A warning is shown for a file with more than one body. Model hollow particles as one solid with a cavity (inner surface with inward normals; the summary reports
  "N cavity(ies)"), parts that only touch are fine. Do not fuse parts that are meant to have different SLDs. Details and how to check for overlaps:
  [Bodies, SLDs and overlaps](pycadsas_bodies.md). Per-body SLDs and an assembly hierarchy are planned (not implemented).
* STL has no units and no curved surfaces: export with a fine enough tessellation for the smallest feature you need
  (the scattering sees the polyhedron, it does not know the original curve).
* A particle's position in the file does not matter (everything is taken relative to its centre of mass); its orientation
  does for the 2D pattern.

## STEP files

STEP is tessellated by OpenCASCADE into triangles; the particle is then the polyhedron of those triangles. Tolerance
(relative to the bounding-box diagonal, default 10⁻³) and angle (0.1 rad) control how well curves are approximated; reduce
them for round particles at high q and look at the face and edge counts in the summary. Tessellation error is a
geometry error (a sphere becomes an inscribed polyhedron), not a calculation error.

Three ways to read STEP, tried in this order:

1. **`cadquery-ocp`** in the same Python (`pip install cadquery-ocp`). No wheel exists for MSYS2/MinGW Python.
2. **`step2stl`**, a small stand-alone program (`pysasfit/cad/cpp/step2stl.cpp`) built against the installed
   OpenCASCADE. In an MSYS2 UCRT64 shell:
   ```
   pacman -S mingw-w64-ucrt-x86_64-opencascade mingw-w64-ucrt-x86_64-gcc
   cd src/pysasfit/cad/cpp && sh build_step2stl.sh        # writes ../step2stl.exe
   ```
   It is found automatically (next to `io.py`, in `cpp/`, or on the PATH); `PYCADSAS_STEP_CONVERTER` names another path.
3. **`PYCADSAS_STEP_PYTHON`**: the path of a Python interpreter that has `cadquery-ocp`; `step_to_stl.py` then converts the
   file in that interpreter (`python step_to_stl.py in.step out.stl [deflection [angular]]` also works on its own).

Or convert to STL yourself (FreeCAD, CAD Assistant, ...). `step2stl` and `step_to_stl.py` write millimetres.

## Method and conventions

**Form factor.** F(q) = ∫<sub>V</sub> e<sup>i q·r</sup> dV, evaluated with the divergence theorem: for a closed polyhedron with
outward face normals n<sub>f</sub>

    F(q) = −i/q² Σ_f (q·n_f) F_f(q),    F_f(q) = −i/q∥² Σ_j q·(e_j × n_f) sinc(q·e_j/2) e^{i q·c_j},   q∥² = q² − (q·n_f)²

where e<sub>j</sub> and c<sub>j</sub> are the boundary edge vectors and mid points of face f. Adjacent coplanar triangles are merged into one
planar face (edges shared inside a face cancel), so a face with a hole is handled without an explicit outline. The
unstable limits are replaced by Taylor expansions: q∥ r<sub>face</sub> < 2·10⁻³ (face expansion, second order in q) and
q r<sub>max</sub> < 10⁻³ (whole body: V − ½ qᵀQq with Q the second moment). Everything is relative to the centre of mass.

**Orientation average.** ⟨|F(q)|²⟩ over all orientations is a spherical product quadrature: Gauss–Legendre in cos θ times
equidistant azimuths, on the upper hemisphere (|F(−q)|² = |F(q)|²). |F|² is band-limited in spherical harmonics at about
2 q r<sub>max</sub>, so the order is L = ⌈2 q r<sub>max</sub>⌉ + 8 and the quadrature is exact for it ("spectrally accurate"). The
cap `max_order` (default 300) limits the work: above q = (max_order − 8)/(2 r<sub>max</sub>) a warning says the average is no
longer converged; raise the cap. The automatic q range (30/r<sub>max</sub>) needs order 68.

**Absolute scale.** I(q) = (φ/V) Δρ² ⟨|F|²⟩ with Δρ in Å⁻² (1 Å⁻² = 100 nm⁻²) and 1 nm⁻¹ = 10⁷ cm⁻¹: I [cm⁻¹] =
10⁷ φ (Δρ·10⁻⁴)² ⟨|F|²⟩/V, with Δρ in 10⁻⁶ Å⁻² as entered. P(q) = ⟨|F|²⟩/V² (P(0) = 1). The particles are dilute and
identical (no structure factor, no size distribution); both can be added with the structure-factor and size-distribution
tools of pySASstudio.

**2D pattern.** Small-angle limit: the detector is the plane q<sub>z</sub> = 0 with the beam along z, I(q<sub>x</sub>, q<sub>y</sub>) = (φ/V)
Δρ² |F(q<sub>x</sub>, q<sub>y</sub>, 0)|². The particle is rotated by R = R<sub>z</sub>(α) R<sub>y</sub>(β) R<sub>x</sub>(γ) (r → R r, evaluated as F(Rᵀq)).

**Implementation.** `polyhedron.py` (mesh → faces, edges, moments), `formfactor.py` (amplitude, quadrature, scaling),
numba kernels in `formfactor.py` (parallel over q vectors). The kernel evaluates exp(ix) as complex(sin(x+π/2), sin(x)):
the usual cos/sin pair is turned by LLVM into a call of `sincos`, which the C runtime of MSYS2/MinGW lacks.

## Accuracy and validation

Checked in `tests/test_cad.py`:

| Test | Compared with | Agreement |
|---|---|---|
| box amplitude, 400 random q (0.01 … 30 nm⁻¹), numba and numpy | analytic box form factor | rtol 10⁻⁸ |
| orientation average of a box | independent quadrature | rtol 10⁻⁶ |
| Guinier: initial slope | R<sub>g</sub> from the second moment | 10⁻⁵ |
| sphere (fine tessellation) | analytic sphere | ≤ 2 % / 2·10⁻³ (limited by the tessellation) |
| convex body | voxel integration | 3 % |
| absolute scale of a sphere at q → 0 | φ Δρ² V ·10⁷ | 10⁻⁶ |
| special directions, q → 0, translation and rotation invariance, merged = triangulated faces, face with a hole | — | exact / numerical noise |

## Limits

* Closed, homogeneous, single-SLD particle; overlaps count twice (see above). No core–shell or multi-material models yet.
* Dilute, identical particles; no interference between particles, no polydispersity (use the studio's tools).
* The orientation average assumes randomly oriented particles; oriented ensembles are not covered (the 2D pattern is
  one orientation only).
* Cost grows with the number of faces and edges and with q r<sub>max</sub> (quadrature points ∝ (q r<sub>max</sub>)²). Reduce the
  tessellation or the q range for very detailed models; the calculation can be cancelled.
* 2D pattern in the small-angle limit (flat q plane, no Ewald-sphere curvature).

## Troubleshooting

| Symptom | Cause / remedy |
|---|---|
| "Reading STEP files needs OpenCASCADE …" | none of the [three ways](#step-files) is set up |
| the model is 10⁶ times too small or large | wrong unit; STEP from CAD is usually **mm** |
| "mesh is not watertight" | open or self-intersecting STL: repair it in the CAD/mesh program |
| "N separate bodies are treated as ONE particle" | see [Preparing a model](#preparing-a-model) |
| "orientation quadrature capped …" | raise "max. quadrature order" or lower q max |
| crash of Qt windows during a calculation (older versions) | fixed: the Python garbage collector is paused while a worker runs |
| `LLVM ERROR: Symbol not found: sincos` (MSYS2) | fixed in the numba kernels (see Implementation); update `formfactor.py` |
| build error `M_PI` for `step2stl` | the build script sets `-std=gnu++17 -D_USE_MATH_DEFINES`; use `build_step2stl.sh` |

## Files and tests

```
src/pysasfit/cad/  __init__.py     public API (load, Polyhedron, amplitude, powder_average, intensity_1d/2d, ...)
                   io.py           STL/STEP reading, units, converter lookup
                   polyhedron.py   mesh -> planar faces, boundary edges, moments
                   formfactor.py   Wuttke form factor, orientation quadrature, absolute scale
                   viewer.py       software-rendered 3D view, I(q) and pattern plots
                   cli.py, __main__.py   command line        gui.py   the window / launcher tab
                   step_to_stl.py, cpp/step2stl.cpp, cpp/build_step2stl.sh   STEP converters
tests/test_cad.py, tests/test_cad_gui.py     examples/   plate_with_hole.stl, box_with_pin.step
```

Planned: assemblies with per-body SLDs (nested bodies replace the SLD of their container; partial overlaps by priority
with a boolean cut), see [Bodies, SLDs and overlaps](pycadsas_bodies.md).
