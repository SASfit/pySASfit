# pyCADsas: bodies, scattering length densities and overlaps

A CAD file can hold more than one material: a core in a shell, a hollow particle, a pin in a plate. pyCADsas
treats the file as a set of **bodies**, each with its own scattering length density (SLD), in a solvent. This page
explains what a body is, how the SLDs combine, what happens where bodies overlap, and how to see the result.
Worked examples with pictures: [examples](pycadsas_examples.md). Back to the [user guide](pycadsas.md).

## What is a body

The model consists of **closed surfaces**. Each encloses a volume and is one of:

* the outside of a **solid**, normals pointing out of the material;
* the wall of a **void** (cavity), normals pointing into the void.

Surfaces are nested: the *parent* of a surface is the smallest surface that encloses it. A **body** is a solid with the
voids that belong to it. Where the bodies come from:

| File | Bodies |
|---|---|
| STEP | every solid of the file, named from the assembly or product, with the assembly placements applied |
| ASCII STL | every `solid name … endsolid` block |
| binary STL, or an ASCII STL with a single block | every separate closed solid surface; bodies that touch along a face cannot be told apart, because the file does not keep them apart |

The orientation of each surface is taken from the file where it is consistent, and corrected otherwise (a file written
inside out, or with the opposite convention throughout, a body written inside out, an inconsistently wound
surface). Corrections are reported in *Model info*. A cavity in the file therefore stays a cavity: the **box with
a cavity** of the examples has volume 20³ − 8³ = 7488 nm³ and "1 voids".

## Scattering length densities

SLDs are in 10⁻⁶ Å⁻². Every body has one, every void has one (empty = filled with solvent), and the solvent has one.
Double-click an SLD in **Bodies & SLDs** to edit it, or select rows and use *Set SLD of selection*.

The amplitude is a sum over the surfaces k, each weighted with the **change of SLD** across it:

    F(q) = Σ_k ( ρ_inside(k) − ρ_outside(k) ) · F_k(q) · e^{i q·d_k}

where F_k is Wuttke's form factor of the volume the surface encloses and d_k its position. This needs no boolean
operation, and it gives the rules you would expect:

* **A body inside another body replaces the SLD of its container there.** A core of 5 drawn inside a matrix of 2 is
  5 inside the core and 2 around it, not 7. (The example *core in box* has F(0) = 2·7488 + 5·512 = 17536.)
* **A body in a void** sits in the solvent, or in the SLD given to the void (air, a filling).
* **Touching bodies** keep their own SLDs. A core that fills the cavity of a shell is the usual core–shell particle.
* **Hidden bodies take no part.** Unchecking a body removes it from the view and from the calculation, as if the file
  held only the shown bodies; a body inside a hidden container then sits in the region around the container.

From these, I(q) = φ/V ⟨|F|²⟩ with V the material volume of the bodies that are shown; the window also reports
F(0) = Σ SLD·volume and P(q) = ⟨|F|²⟩/F(0)², and R<sub>g</sub> of the excess SLD (undefined at the match point where F(0)
= 0). With solvent SLD 0 the SLD of a body is its contrast.

## The Bodies & SLDs panel

* **Table**: one row per body (check box = shown, name, colour, SLD, priority, volume of its material), its voids
  below it with their volumes. Names can be edited.
* **Solvent SLD** above the table.
* **Colours** come from the SLD through the colour map of the Model panel (default CET-L20): equal SLDs, equal
  colours, and a legend shows name and SLD. Click a body in the 3D view and the table follows (and the other way round).
* **Display** in the Model panel: *all opaque*, *selection opaque, others transparent* (shows where an inner part
  sits), *selection only*, *all transparent*; *outline* draws the selection in magenta on top of everything.
* After a change of SLDs nothing is recalculated until you press *Calculate*; the status line says so.

## Overlapping bodies

Two bodies that overlap partly (neither lies inside the other) have a common part that would count for both: with the
SLDs added, the overlap would scatter with ρ₁ + ρ₂ instead of one of them. When a file is loaded the panel says that
bodies *seem to overlap* (a sample of points); **Check overlaps** computes the common parts, and lists each one with
its volume, its mean thickness 2V/A, a verdict and the SLD that applies there.

### Artefact or real?

* **STEP, exact (OpenCASCADE):** the common part of the CAD solids themselves is computed. Solids that only touch
  (a ball in a spherical pocket of the same radius) have common volume 0; the overlap of their *meshes* then comes only
  from tessellating curved faces separately: *touching (B-rep volume 0)*, an artefact.
* **STL (manifold3d):** tessellation slivers show up as very thin common parts. Anything thinner than *artefact if thinner
  than* is an artefact (default 2 × STEP tolerance × size of the model; editable).
* **Sampling:** if no engine is available you get penetration depths only; nothing can be resolved.

Artefacts are not resolved by default; their effect on I(q) is negligible for a thickness much smaller than 1/q<sub>max</sub>.
The check box in the overlap table resolves one anyway, or leaves a real one unresolved (then the SLDs add up there).

### Priorities

The **priority** column holds an integer (default 0). In a common part:

* the body with the highest priority sets the SLD;
* bodies with equal highest priority share the mean of their SLDs, also for three or more bodies.

The example *overlap* has two boxes A (SLD 2) and B (SLD 5) that overlap in 720 nm³:

| setting | SLD in the common part | material volume | F(0) |
|---|---|---|---|
| overlap not resolved | 2 + 5 = 7 (adds up) | 3456 nm³ (counted twice) | 12096 |
| resolved, equal priority | 3.5 | 2736 nm³ | 9576 |
| resolved, priority B higher | 5 | 2736 nm³ | 10656 |

Exactly: with e(T) the excess SLD wanted in the region covered by exactly the bodies T,

    F = Σ_b e_b F_b + Σ_{|S|≥2} g(S) F_{∩S},   g(S) = Σ_{T⊆S} (−1)^{|S|−|T|} e(T)

(inclusion–exclusion over the common parts, up to four bodies). The material volume then counts every region once.

### Engines

*Automatic* takes the first that works: **B-rep** (OCP in this Python, STEP files only), **manifold3d** (`pip install
manifold3d`; wheels exist for python.org and conda Pythons, not for MSYS2), **other Python** (the Python of
Preferences → pyCADsas, running `overlaps.py` there), **sampling**.

## The slice

The **Slice** dock shows a cross section with the SLD exactly as the calculation uses it (solvent + Σ c_k χ_k), so
voids, nested bodies, priorities and hidden bodies all show up:

* normal x, y or z of the model, or *⟂ beam* (the detector plane of the 2D-pattern orientation);
* position by slider or in nm; the plane is drawn as an amber frame in the Model panel (*plane in 3D*);
* same colour scale as the 3D view; the region outside the particle is drawn with the *solvent SLD* of the Bodies & SLDs
  panel (default 0), so matrix, voids filled with solvent and the surroundings share one colour. Untick *solvent* to
  leave the outside white; outlines of the bodies, the selection in magenta;
* the pointer readout gives the SLD under the cursor ("(solvent)" outside the particle).

A cavity cannot be seen from outside; the slice is the way to check that it is where you meant it to be.

## Python

```python
import pysasfit.cad as cad

M = cad.load_model("part.step", unit="mm")
M.solvent = 0.0
M.set_sld([2.0, 5.0])                         # list in body order, or {"shell": 2.0, "core": 5.0}
M.set_void_sld([None])                        # voids in the order of M.voids(); None = solvent
M.set_visible([True, True])
engine, notes = cad.io.find_overlaps(M, "part.step", engine="auto")   # fills M.overlaps
M.set_priority([0, 1])
M.overlaps[0].include = True                  # resolve this overlap

I = cad.intensity_1d(M, q, phi=0.01)          # drho = 1: the SLDs are the contrasts
s = M.slice(normal=(0, 0, 1), offset=0.0)     # plt.imshow(s["rho"], origin="lower", extent=s["extent"])
```

*File → Copy Python code* writes this for the current state of the window.

## Checklist for a CAD model

1. Export bodies **separately** if they have different SLDs (STEP solids, STL blocks); do not fuse them.
2. Make a cavity an inner surface; check *Model info* for "voids" and the volume.
3. Load, set the units, read volume and bounding box in *Model info*.
4. Set the SLDs; look at the *Slice* in two directions.
5. If *Model info* warns about overlaps: *Check overlaps*, then priorities for the real ones.
6. Calculate.
