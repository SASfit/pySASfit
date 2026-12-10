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

Needs, besides pySASfit: `trimesh` and `networkx`. Optional: `manifold3d` (overlaps of STL bodies), `numba` (much faster, runs in parallel over the q vectors; without
it a vectorised numpy version is used; `PYCADSAS_NO_NUMBA=1` switches numba off) and, for STEP files, OpenCASCADE (see
[STEP files](#step-files)). Examples: `examples/plate_with_hole.stl` (nm), `examples/box_with_pin.step` (mm); a tour with pictures: [examples](pycadsas_examples.md).

## Units: read this first

Lengths inside pyCADsas are **nanometres**, q is in nm⁻¹. The coordinates of a CAD file have no unit of their own, so you
say which unit they are in: window "Coordinates in" (nm, Å, µm, mm, m), command line `--unit`, Python `unit=`; an extra
factor ("× factor", `--scale`, `scale=`) multiplies on top.

* **The default is nm**, for STL and STEP alike. A STEP file is read in the millimetres that OpenCASCADE hands out, so a
  STEP file drawn in mm needs the unit **mm**. `box_with_pin.step` is 40 mm wide: with "nm" it is a 40 nm particle, with
  "mm" it is 4·10⁷ nm. The summary under the model shows volume and bounding box; check them after loading.
* After changing a unit or tolerance press **Reload** (F5).

## The window

The window is made of docks that you can move, tab together, float and hide (menu **View**); the layout is remembered.
Pictures and a step-by-step tour: [examples](pycadsas_examples.md).

| Dock | Contents |
|---|---|
| **Input** | *Model*: Open…, Reload (F5), units, ×factor, STEP tolerance and angle, the STEP reader in use. *Concentration*: volume fraction φ. *I(q)*: q range (automatic from the size of the particle, or fixed), points, quadrature cap, Calculate I(q). *2D pattern*: orientation α, β, γ, q range, pixels, decades, Calculate 2D pattern |
| **Model** | shaded 3D view (drag = rotate, wheel = zoom, click = select a body, `r` or *Reset view* = reset). *Display* (all opaque, selection opaque and the others transparent, selection only, all transparent), *outline* of the selection, *SLD colours* (colour map). Tick *Show model in this orientation* (Input) to see the particle as in the 2D pattern, beam along z |
| **Bodies & SLDs** | bodies and voids with their SLD, priority and volume, the solvent SLD, the overlap check. [Details](pycadsas_bodies.md) |
| **Model info** | the summary: bodies, voids, volume, F(0), R<sub>g</sub>, bounding box, warnings, corrections of the orientation |
| **Slice** | cross section of the model with the SLD of the calculation; shows cavities and inner bodies. [Details](pycadsas_bodies.md#the-slice) |
| **I(q)** and **2D pattern** | the results; the I(q) tab can show I(q) in cm⁻¹ or P(q) |

Nothing is calculated before a *Calculate* button is pressed; a long calculation runs in the background and can be
cancelled. **File → Copy Python code** writes a script that repeats exactly what the window does (file, units, SLDs,
priorities, overlap check, q range, orientation). **Settings → Preferences → pyCADsas** and **Settings → STEP
readers…** set and test the STEP readers.

The contrast is not entered as one number: every body has its own SLD in **Bodies & SLDs** (in units of 10⁻⁶ Å⁻²), and
so has the solvent. A file with one body and solvent SLD 0 behaves like the old "Δρ" box: its SLD is Δρ.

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
| `--step-reader {auto,ocp,converter,freecad,python}` | all | how a STEP file is read (auto) |
| `--qmin`, `--qmax`, `--nq` | calc | nm⁻¹; 0 = automatic 0.05/r<sub>max</sub> and 30/r<sub>max</sub>; points (200) |
| `--phi`, `--drho` | calc, pattern | volume fraction (**1**; the window starts at 0.01), contrast in 10⁻⁶ Å⁻² (1) |
| `--max-order N` | calc | cap of the quadrature order (300) |
| `--out FILE` | calc | write q, I(q), P(q) as text |
| `--save FILE`, `--no-plot` | calc | save the report figure (png/pdf/svg); no window |
| `--qmax`, `--n`, `--euler A B G`, `--save` | pattern | half width (0 = 12/r<sub>max</sub>), pixels (256), angles in degrees, file |

The command line treats the file as **one homogeneous particle** (`--drho` is its contrast); bodies with their own SLDs,
void SLDs, priorities and slices are in the window and in Python (`cad.load_model`).

```
python -m pysasfit.cad calc --unit mm examples/box_with_pin.step --phi 0.01 --out iq.txt --no-plot
python -m pysasfit.cad pattern examples/plate_with_hole.stl --euler 0 20 0 --save pattern.png
```

## Python

```python
import numpy as np
import pysasfit.cad as cad

M = cad.load_model("part.stl", unit="mm")              # Model: bodies with their own SLDs, lengths in nm
print(M.summary())                                     # bodies, voids, volume, F(0), Rg, warnings
M.solvent = 0.0                                        # SLDs in 1e-6 A^-2
M.set_sld([2.0, 5.0])                                  # list in body order, or {"core": 5.0}
M.set_void_sld([None])                                 # None = the void is filled with solvent

q = np.geomspace(0.05 / M.rmax, 30 / M.rmax, 200)      # 1/nm
I = cad.intensity_1d(M, q, phi=0.01, drho=1.0)         # 1/cm; also max_order=, use_numba=, progress=
P_q = cad.powder_average(M, q) / M.forward**2          # P(q), P(0) = 1 (F(0) = sum of SLD x volume)

R = cad.rotation_matrix(0, 20, 0)                      # Rz(alpha) Ry(beta) Rx(gamma), degrees
g = np.linspace(-0.5, 0.5, 256)
qx, qy = np.meshgrid(g, g)
I2 = cad.intensity_2d(M, qx, qy, rotation=R)           # 1/cm, beam along z

s = M.slice(normal=(0, 0, 1), offset=0.0, n=300)       # SLD in a plane: s["rho"], s["extent"], s["segments"]
```

* `drho` multiplies the SLDs of the model, so leave it at 1 (the default) when the SLDs are set per body.
* `cad.load(path, ...)` returns one homogeneous `Polyhedron` instead (one SLD, `drho` is its contrast): the
  simplest case and what the command line uses. `Polyhedron.from_mesh(vertices, triangles)` builds one from any
  triangle mesh (vertices in nm).
* `cad.io.find_overlaps(M, path)`, `M.set_priority([0, 1])`, `M.set_visible([True, False])`: see
  [Bodies, SLDs and overlaps](pycadsas_bodies.md#python).
* `cad.amplitude(M, q)` is the complex F(q) in nm³ × 10⁻⁶ Å⁻² for q vectors (N, 3).
* `powder_average(..., progress=cb)` calls `cb(i, n)` before each q value and stops with `InterruptedError` if it
  returns False.

## Preparing a model

* The surface must be **closed** (watertight). Small holes are filled automatically, but a mesh that is still open
  gives a warning and wrong results ("WARNING: mesh is not watertight").
* **Hollow particles**: draw the cavity as an inner surface. Its orientation is taken from the file (STEP solids and
  STL from CAD programs carry it right); the window lists it as a *void* of the body and subtracts it. A file written
  inside out, or with the opposite convention throughout (outer surface pointing inwards, voids outwards), is
  corrected and reported in *Model info*.
* **Several materials**: keep the parts as separate bodies (separate STEP solids, `solid name … endsolid` blocks of an
  ASCII STL, or separate closed surfaces of a binary STL) and give each its SLD. A body inside another **replaces**
  the SLD of its container; bodies that touch keep their own SLDs. Do not fuse parts that are meant to have different
  SLDs. Partly overlapping bodies are detected; resolve them with priorities. All of it in
  [Bodies, SLDs and overlaps](pycadsas_bodies.md).
* STL has no units and no curved surfaces: export with a fine enough tessellation for the smallest feature you need
  (the scattering sees the polyhedron, it does not know the original curve).
* A particle's position in the file does not matter (everything is taken relative to its centre of mass); its orientation
  does for the 2D pattern.

## STEP files

STEP is tessellated by OpenCASCADE into triangles; the particle is then the polyhedron of those triangles. Tolerance
(relative to the bounding-box diagonal, default 10⁻³) and angle (0.1 rad) control how well curves are approximated; reduce
them for round particles at high q and look at the face and edge counts in the summary. Tessellation error is a
geometry error (a sphere becomes an inscribed polyhedron), not a calculation error.

Four ways to read STEP (Settings → Preferences → pyCADsas chooses; *automatic* tries them in this order):

1. **`ocp`**: OpenCASCADE in the same Python (`pip install cadquery-ocp`, or conda-forge `ocp`). No wheel exists for
   MSYS2/MinGW Python.
2. **`converter`**: the small program `step2stl` (`pysasfit/cad/cpp/step2stl.cpp`) built against the installed
   OpenCASCADE: in an MSYS2 UCRT64 shell `pacman -S mingw-w64-ucrt-x86_64-opencascade mingw-w64-ucrt-x86_64-gcc`, then
   `cd src/pysasfit/cad/cpp && sh build_step2stl.sh`. `PYCADSAS_STEP_CONVERTER` names another path.
3. **`freecad`**: any FreeCAD installation (`FreeCADCmd` is looked for in the usual places;
   `PYCADSAS_FREECAD` names another).
4. **`python`**: another Python with OCP, e.g. a conda environment (`PYCADSAS_STEP_PYTHON`); conda environments in the
   home folder are found automatically.

*Settings → STEP readers…* shows what is found and tests each reader on the current file; the complete description
is in the README. Or convert to STL yourself (FreeCAD, CAD Assistant, …). STEP coordinates come out in mm.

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

**GPU (optional).** `gpu.py` evaluates the same sums with CuPy on an NVIDIA GPU, one thread per q vector
(`conda install -c conda-forge cupy`; CuPy brings the CUDA runtime, only the NVIDIA driver must be installed).
Choose it under *Preferences → pyCADsas → Calculation* (`cad.compute.backend`: cpu, auto, cupy) or in Python:

```python
cad.set_backend("cupy")            # "auto": the GPU for large calculations if usable; "cpu": numba (default)
cad.set_backend("cupy", "single")  # float32 edge terms, accumulated in double (GeForce cards)
print(cad.backend_info())
```

The 2D pattern sends all pixels of a block to the GPU at once; for I(q) the directions of several |q| values go
into one launch. Launches are kept short (about 1.5·10⁸ edge terms each) because Windows resets a display GPU
whose kernel runs longer than about 2 s. Whether the GPU pays off depends on the card: GeForce/RTX cards compute
double precision 32–64 times slower than single, so a many-core CPU with numba can be as fast in double precision;
there `single` helps (deviation about 10⁻⁶ of the maximum intensity in the tests, double precision below
q r<sub>max</sub> = 3 where the face sums cancel strongly). Measure on your computer:

```
python -m pysasfit.cad.gpu 512 4      # 512 x 512 pattern of a test body with 4 icosphere subdivisions
```

It prints the time of numpy (small sizes only), numba, CuPy double and CuPy single and their deviation from the
first. The kernel source is plain C apart from its CUDA entry point; `tests/test_cad_gpu.py` compiles it with the C
compiler and compares it with numpy, so it is checked also on computers without a GPU.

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

* Every body is homogeneous (one SLD); radial or continuous SLD profiles are modelled with several bodies. Partly
  overlapping bodies need the overlap check and priorities (up to four bodies in a common part).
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
| "seem to overlap partly" in *Model info* | run *Check overlaps*; see [Bodies, SLDs and overlaps](pycadsas_bodies.md#overlapping-bodies) |
| "No body is shown" | all check boxes in *Bodies & SLDs* are off (hidden bodies do not scatter) |
| "orientation quadrature capped …" | raise "max. quadrature order" or lower q max |
| crash of Qt windows during a calculation (older versions) | fixed: the Python garbage collector is paused while a worker runs |
| `LLVM ERROR: Symbol not found: sincos` (MSYS2) | fixed in the numba kernels (see Implementation); update `formfactor.py` |
| build error `M_PI` for `step2stl` | the build script sets `-std=gnu++17 -D_USE_MATH_DEFINES`; use `build_step2stl.sh` |

## Files and tests

```
src/pysasfit/cad/  __init__.py     public API (load, Polyhedron, amplitude, powder_average, intensity_1d/2d, ...)
                   io.py           STL/STEP reading, units, converter lookup
                   polyhedron.py   mesh -> planar faces, boundary edges, moments, orientation of the surfaces
                   bodies.py       Model: bodies, voids, SLDs, priorities, overlaps, slices
                   overlaps.py     common parts of overlapping bodies (OpenCASCADE or manifold3d)
                   formfactor.py   Wuttke form factor, orientation quadrature, absolute scale, backend choice
                   gpu.py          optional CuPy (GPU) kernel of the form factor, benchmark
                   viewer.py       software-rendered 3D view, I(q) and pattern plots
                   cli.py, __main__.py   command line        gui.py   the window / launcher tab
                   step_to_stl.py, cpp/step2stl.cpp, cpp/build_step2stl.sh   STEP converters
tests/test_cad.py, tests/test_cad_gui.py, tests/test_cad_gpu.py     examples/   plate_with_hole.stl, box_with_pin.step
tools/cad_screenshots.py                     renews the pictures of these pages
```
