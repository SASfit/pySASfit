# pyCADsas: examples with pictures

The pictures on this page are made by `tools/cad_screenshots.py` with the real window and small example models, so
they can be renewed after a change of the GUI:

```bash
python tools/cad_screenshots.py            # writes docs/_static/cad/*.png
```

(The overlap example needs `manifold3d`.) The models are STL files in nm; set **Coordinates in** to `nm`. Back to the
[user guide](pycadsas.md) · [bodies, SLDs and overlaps](pycadsas_bodies.md).

## 1 The window

```{image} ../_static/cad/window_empty.png
:alt: pyCADsas window without a model
:width: 100%
```

Open a file with **Open…** or drop it on the window. Left: the **Input** dock; in the middle the **Model** view with
the **Bodies & SLDs** and **Model info** tabs below; right the **Slice**, **I(q)** and **2D pattern** tabs. Docks can be
moved, floated and hidden (View menu).

## 2 A hollow particle

A cube of 20 nm with a cubic cavity of 8 nm, drawn as an inner surface with normals pointing into the void:

```{image} ../_static/cad/bodies_box_with_cavity.png
:alt: box with a cavity
:width: 100%
```

*Bodies & SLDs* lists one body with one void; the volume is 20³ − 8³ = 7488 nm³. The cavity is not visible from
outside. The **Slice** shows it:

```{image} ../_static/cad/slice_box_with_cavity.png
:alt: slice through the box with the cavity
:width: 100%
```

The colour is the SLD (here 1 in the material; the solvent, 0, fills the void and the surroundings alike). Press
**Calculate I(q)**:

```{image} ../_static/cad/iq_box_with_cavity.png
:alt: I(q) of the box with a cavity
:width: 100%
```

### Several cavities

A sphere of radius 10 nm with five spherical cavities of 1.5 nm: one body, five voids, volume 4082.7 nm³. The slice at
z = 0 cuts two of them.

```{image} ../_static/cad/slice_sphere_with_cavities.png
:alt: slice through a sphere with cavities
:width: 100%
```

## 3 Core and shell: two bodies

The ASCII STL has two blocks, `shell` (outer sphere of 10 nm with an inner surface of 6 nm) and `core` (sphere of 6 nm).
Set the SLDs in *Bodies & SLDs*: shell 2, core 5, solvent 0. The core is selected here: *selection opaque, others
transparent* and the magenta outline show it inside the shell.

```{image} ../_static/cad/bodies_core_shell.png
:alt: core and shell
:width: 100%
```

```{image} ../_static/cad/slice_core_shell.png
:alt: slice through the core and the shell
:width: 100%
```

```{image} ../_static/cad/iq_core_shell.png
:alt: I(q) of the core-shell particle
:width: 100%
```

## 4 A body inside another body

Matrix (SLD 2) with an inclusion (SLD 5) drawn inside it, not touching the wall. The inclusion **replaces** the SLD of
the matrix there: 5 inside, 2 around, not 7. F(0) = 2·7488 + 5·512 = 17536, the volume 8000 nm³.

```{image} ../_static/cad/slice_core_in_box.png
:alt: slice through the matrix with an inclusion
:width: 100%
```

## 5 Overlapping bodies and priorities

Two cubes of 12 nm, A (SLD 2) and B (SLD 5), shifted by 7 nm so that they overlap in 5 × 12 × 12 = 720 nm³. After
loading, the panel says that they seem to overlap partly. **Check overlaps** computes the common part:

```{image} ../_static/cad/bodies_overlap_checked.png
:alt: overlap list
:width: 100%
```

The list shows volume 720 nm³, thickness 2.73 nm, *real overlap*, and the SLD there: 3.5, the mean of 2 and 5 because
the priorities are equal. Without the check mark the SLDs would add (7) and the volume count twice (3456 nm³). Give
B the priority 1 and the common part takes the SLD of B:

```{image} ../_static/cad/slice_overlap_priority.png
:alt: slice through the overlapping bodies with priorities
:width: 100%
```

## 6 A 2D pattern

A cylinder (radius 5 nm, length 30 nm) tilted by β = 30°, γ = 20°; *Show model in this orientation* draws it as the
detector sees it (beam along z):

```{image} ../_static/cad/pattern_cylinder.png
:alt: 2D pattern of a tilted cylinder
:width: 100%
```

## 7 Accuracy

A 64-sided prism with the volume of a cylinder of 30 nm length, compared with the analytic cylinder form factor. The
deviation is below 10⁻⁴ over the whole range; for real models the tessellation of curved surfaces is the main source of
difference (scattering is that of the polyhedron).

```{image} ../_static/cad/accuracy_cylinder.png
:alt: pyCADsas against the analytic cylinder
:width: 70%
```
