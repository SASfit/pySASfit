# pyCADsas: bodies, scattering length densities and overlaps

> **Status.** Today pyCADsas treats **everything in a file as one particle with one scattering length density (SLD)**.
> Sections 1 to 3 describe what happens now and how to get several SLDs *today* with a short Python recipe (checked
> against analytic results, see [tests](#tests)). Sections 4 to 6 are the **planned** per-body SLDs, priorities and the
> window for them: a specification, **not implemented yet**. Back to the [user guide](pycadsas.md).

Contents: [1 Quantities](#1-the-quantities) · [2 What happens now](#2-what-happens-now) · [3 Several SLDs today (Python)](#3-several-slds-today-python-recipe) ·
[4 Planned: bodies and priorities](#4-planned-bodies-slds-and-priorities) · [5 Planned: the window](#5-planned-the-window) ·
[6 Planned: overlaps and tolerances](#6-planned-overlaps-touching-slivers-and-reports) · [7 Preparing the CAD model](#7-preparing-the-cad-model)

## 1 The quantities

* A **body** is one closed solid (one connected, watertight surface). A STEP file can hold many; an STL file is one mesh,
  which may consist of several disconnected bodies (the summary says "N separate bodies"). A closed inner surface whose
  normals point into the void is a **cavity**, not a body (the summary says "N cavity(ies)").
* Every body b has a scattering length density ρ<sub>b</sub> (unit 10⁻⁶ Å⁻²; tools to compute it from composition are in
  the pySASfit SLD tools) and the surrounding **solvent** has ρ<sub>s</sub>. Only the **contrast** matters:
  Δρ<sub>b</sub> = ρ<sub>b</sub> − ρ<sub>s</sub>. A hole filled with solvent has Δρ = 0.
* The amplitude of the particle is F(q) = Σ<sub>b</sub> Δρ<sub>b</sub> F(R<sub>b</sub>)(q), where R<sub>b</sub> is the region of space that
  belongs to body b and F(R) = ∫<sub>R</sub> e<sup>i q·r</sup> dV is the polyhedron form factor of that region. Regions must not
  overlap: every point has exactly one SLD. The intensity is I = (φ/V<sub>p</sub>) ⟨|F|²⟩ with V<sub>p</sub> the total volume of the
  bodies, in the units of the [guide](pycadsas.md#method-and-conventions).

The whole difficulty of overlapping CAD solids is to decide **which SLD a point belongs to** where two solids cover it.

## 2 What happens now

All surfaces of the file are summed with **one** Δρ: F = Δρ Σ<sub>b</sub> F(V<sub>b</sub>), the V<sub>b</sub> being the bodies as drawn.

| Situation in the CAD file | Result today |
|---|---|
| single solid (also with holes, voids, concave) | correct |
| solids that only touch (shared or coincident faces) | correct: volumes add, nothing twice |
| solid with a **cavity**: inner closed surface with normals pointing into the void | correct: volume = outer − cavity, no warning |
| inner surface with **outward** normals (a core drawn inside) | counted as a second body, see the next row |
| solid B **inside** solid A (core in a full solid) | B's volume is **added** to A's: density 2 inside B, not "B instead of A" |
| partial overlap of A and B | the overlap region counts **twice** |
| bodies meant to have different SLDs | not possible (one Δρ) |

**Several surfaces in one body** (for example a large sphere with several small spheres inside): the orientation of
each closed surface is judged relative to the outermost surface of its nest. If the outermost surface has inward
normals, the whole file uses the opposite convention and all its surfaces are turned around first. After that an inner
surface with inward normals is a cavity and one with outward normals is a second body that adds its volume. Checked for
a sphere with five inner spheres in both conventions, as cavities and as inclusions (`test_sphere_with_several_inner_spheres`,
volume and amplitude).

The orientation of each closed surface is taken from the file: an inner surface with inward normals is a cavity, one
with outward normals is a body. Inside-out solids elsewhere are turned around automatically. The summary under the model
and the status line warn when a file contains more than one body; they cannot tell touching bodies from overlapping
ones. (Before this was handled, a cavity was wrongly turned outward and counted as extra material.)

## 3 Several SLDs today: Python recipe

For a handful of bodies that do **not overlap** (a core and a shell that only touch, or a shell with a real cavity that
is filled by the core body) the amplitudes simply add. Load each body from its own file in the same CAD coordinates, give
it its contrast, and sum with the phase of the body's position:

```python
import numpy as np
import pysasfit.cad as cad
from pysasfit.cad import formfactor as ff

# (file, contrast in 1e-6 A^-2); all files in the same coordinate system and unit
parts = [("shell.stl", 4.0), ("core.stl", 1.5)]
bodies = [(cad.load(f, unit="nm"), d) for f, d in parts]

def amplitude(q, R=None):
    """F(q) = sum_b drho_b exp(i q.r_b) F_b(q); r_b = centre of mass of body b in the common frame (P.offset)."""
    F = 0
    for P, drho in bodies:
        off = P.offset if R is None else R @ P.offset          # R: orientation (3x3), None = as drawn
        F = F + drho * np.exp(1j * (q @ off)) * ff.amplitude(P, q, rotation=R)
    return F

# orientation average at |q| = 0.4 nm^-1 with the quadrature of the module (order L)
qm, L = 0.4, 60
dirs, w = ff._sphere_rule(L)
F2 = np.dot(w, np.abs(amplitude(qm * dirs)) ** 2)               # <|F|^2> in nm^6 (10^-6 A^-2)^2 -> see below
V = sum(P.volume for P, _ in bodies)
I = 1e7 * 0.01 * (1e-4) ** 2 * F2 / V                           # cm^-1 for phi = 0.01, drho in 1e-6 A^-2
```

Notes:
* `P.offset` is the position of the body's centre of mass in the file; a `Polyhedron` stores its vertices relative to it.
  The phase factor e<sup>i q·offset</sup> puts the bodies back to their relative positions. Forgetting it gives wrong interference.
* **Nested bodies without cutting.** If body B lies completely inside body A (A is a full solid, no cavity), use the
  difference of contrasts: F = ρ<sub>A</sub>' F<sub>A</sub> + (ρ<sub>B</sub>' − ρ<sub>A</sub>') F<sub>B</sub>, with ρ' the contrasts to the solvent. Check
  that B is really inside A; this is the planned container rule (4.2) done by hand.
* This is orientation averaging of the whole assembly: use the **same** q directions for all bodies (as above).
* The window, `calc` and `pattern` commands do not do this yet; only the Python route does.

## 4 Planned: bodies, SLDs and priorities

### 4.1 Rules

1. Every body has a name, an SLD (or a contrast), a **priority** (an integer; the list order) and an *included* flag.
2. A point covered by several bodies belongs to the one with the **highest priority**. Region of body b:
   R<sub>b</sub> = V<sub>b</sub> minus the union of all bodies with higher priority.
3. F = Σ<sub>b</sub> (ρ<sub>b</sub> − ρ<sub>s</sub>) F(R<sub>b</sub>). A body with ρ<sub>b</sub> = ρ<sub>s</sub> acts as a *void*: it cuts a hole and adds nothing.
4. Bodies that only touch need no cut.

### 4.2 Fully nested bodies: no geometry operation

If body B lies completely inside body A, give B the higher priority; then R<sub>A</sub> = V<sub>A</sub> − V<sub>B</sub>, R<sub>B</sub> = V<sub>B</sub> and

    F = (ρ_A − ρ_s) F(V_A) + (ρ_B − ρ_A) F(V_B)

so the inner body *replaces* the SLD of its container and only the two original polyhedra are needed. This is exact and
the default for core–shell and onion-like models (also for chains of nesting, each body relative to its container). The
program decides "completely inside" by a point test of the vertices of B and a check that no face of B crosses a face of A.

### 4.3 Partial overlaps: a Boolean cut

If A and B overlap only partly, the user marks which one wins (priority). The loser's region is V<sub>A</sub> minus V<sub>B</sub>, a new
closed polyhedron computed with a mesh Boolean (manifold3d, or OpenCASCADE for STEP); then

    F = (ρ_A − ρ_s) F(V_A \ V_B) + (ρ_B − ρ_s) F(V_B)

The cut result has planar faces wherever the inputs had them, so the form factor stays exact; curved parts are the
tessellation of the STEP model as before. With three or more bodies the cuts are applied in priority order.

### 4.4 Solvent and what is "inside"

The solvent is everything outside all bodies and is the reference (Δρ = 0). A cavity inside a body that is not filled by
another body is solvent-filled; a cavity that is *not* open to the solvent but contains another medium is modelled as a
body with that medium's SLD and the higher priority.

### 4.5 Output

I(q) = (φ/V<sub>p</sub>) ⟨|F|²⟩ with V<sub>p</sub> = Σ<sub>b</sub> V(R<sub>b</sub>), the volume of all particle regions (not of the solvent). The
report lists V(R<sub>b</sub>) for every body so that the user can check the partition: Σ V(R<sub>b</sub>) must equal the volume of the union.

## 5 Planned: the window

A **Bodies** group replaces the single contrast box; the model view colours the bodies.

```
 Bodies                                        Solvent SLD  [ 9.4 ] 1e-6 A^-2
 ┌────┬─────┬───────────┬────────┬─────────┬──────────┬────────────────────┐
 │ ✓  │  #  │ name      │ SLD    │ contrast│ volume   │ status             │
 ├────┼─────┼───────────┼────────┼─────────┼──────────┼────────────────────┤
 │ ✓  │  1  │ core      │  3.0   │ −6.4    │ 2.1e3 nm³│ inside shell       │
 │ ✓  │  2  │ shell     │  1.5   │ −7.9    │ 8.4e3 nm³│ overlaps core ⚠    │
 │ ☐  │  3  │ cap       │  6.0   │ −3.4    │ 0.3e3 nm³│ excluded           │
 └────┴─────┴───────────┴────────┴─────────┴──────────┴────────────────────┘
   [↑] [↓] priority    [Merge bodies with equal SLD]    [Overlap report…]
```

* Columns: include checkbox, priority (move with ↑ ↓ or drag; row 1 has the highest priority), name (from the STEP
  product tree or "body k"), SLD (editable), contrast to the solvent (calculated), volume V(R<sub>b</sub>) after cutting, status.
* Selecting a row highlights the body in the **Model** view; each body has its own colour, an *Opacity* slider makes
  the container transparent so that inner bodies are visible, "explode" shows the bodies apart.
* **Status** values: *ok*, *touching*, *inside X* (container rule), *overlaps X* (needs a cut: the priority decides),
  *negligible overlap* (below the tolerance, treated as touching), *failed* (cut failed, see 6).
* **Merge bodies with equal SLD** fuses touching or overlapping bodies of equal SLD into one (reduces the face count).
* "Contrast (dilute, homogeneous particles)" keeps φ; Δρ is replaced by the table. With one body the window behaves as
  today (one SLD, Δρ = ρ − ρ<sub>s</sub>).
* **Overlap report…** opens the list of all pairs: intersection volume, relative to the smaller body, and what the program did.
* Sessions, *Copy Python code* and the `info` / `calc` command line get the same table (`--body NAME=SLD`,
  `--priority NAME,NAME,…`, `--solvent SLD`).

## 6 Planned: overlaps, touching, slivers and reports

* **Tolerance.** A pair whose intersection volume is below an adjustable fraction of the smaller body (default 10⁻⁶) is
  treated as touching: no cut, no warning. An overlap of volume δV changes the amplitude by at most |Δρ| δV at every q, so
  a thin sliver is irrelevant as long as its thickness t ≪ 1/q<sub>max</sub> (t ≈ 10⁻³ nm is harmless up to a few nm⁻¹; 0.5 nm is not).
* **Coincident faces.** Boolean cuts are the numerically delicate step when faces coincide. Touching bodies are never
  cut, only added, which is why the rule above skips them. A failed cut leaves the pair marked *failed*; the calculation
  does not start until the pair is resolved (priority change, tolerance, or a repaired model).
* **Unresolved partial overlaps** are reported and can be rejected; the program never silently counts a volume twice.
* **Curved surfaces** are tessellated (STEP tolerance and angle); coincident curved faces of two STEP bodies tessellate
  differently and produce slivers: raise the tolerance of the overlap test slightly or model the interface once.

## 7 Preparing the CAD model

Valid today and with the planned bodies:

* Model each material as its **own closed solid**. Do not fuse parts that are meant to have different SLDs.
* Prefer **touching** to overlapping: a shell with a real cavity and a core that exactly fills it, instead of a core drawn
  into a full solid. Touching needs no cut.
* If an inner body must lie in a container, make it **completely inside** (not poking out): the container rule is exact
  and fast.
* Use the CAD program's interference check to find overlaps before export: CATIA clash analysis, AutoCAD `INTERFERE`,
  FreeCAD Part ▸ Boolean ▸ *Common*, Fusion 360 *Interference*.
* Give the parts meaningful names in the CAD file; STEP keeps them for the body list.
* Export every body in the **same coordinate system and unit**; position matters for the interference between bodies.

## Tests

Cavities, inside-out surfaces and an island inside a cavity are checked in `tests/test_cad.py` (`test_cavity_is_a_void`,
`test_core_with_outward_normals_adds`, `test_inside_out_bodies_are_turned_around`, `test_island_in_a_cavity`).

The Python recipe of section 3 is checked in `tests/test_cad.py::test_assembly_recipe`: two touching boxes with equal
contrast reproduce the single merged box (also rotated), and a box core in a box shell reproduces the analytic
amplitude ρ<sub>A</sub>(F<sub>A</sub> − F<sub>B</sub>) + ρ<sub>B</sub> F<sub>B</sub>, both to 10⁻¹⁵ relative.
