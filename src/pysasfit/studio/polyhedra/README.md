# pysasfit.studio.polyhedra

Hard-polyhedron form factors (14 shapes of BornAgain / libformfactor) for pySASstudio.

**License: GNU General Public License v3 or later.** This package is a Python/numpy port of
[libformfactor](https://jugit.fz-juelich.de/mlz/libformfactor) (Copyright Forschungszentrum Juelich GmbH 2022,
Scientific Computing Group at MLZ; author Joachim Wuttke) and therefore a derivative work under the GPL. The rest of
pySASfit is BSD-3-Clause; the host code only loads this package if it is present (`ports/__init__.py`), so it can
be removed or left out of a distribution without affecting the rest. Put the GPL-3.0 text next to this file as
`LICENSE-GPL-3.0.txt` (it is the `LICENSE` file of libformfactor).

Citation: J. Wuttke, *Numerically stable form factor of any polygon and polyhedron*, J. Appl. Cryst. 54, 580-587
(2021), doi:10.1107/S1600576721001710; G. Pospelov et al., J. Appl. Cryst. 53, 262-276 (2020) (BornAgain).

Contents

* `_core.py`   Edge, Face, Polyhedron, Prism, Box (vectorised over q, real or complex)
* `_shapes.py` factories of the 14 shapes (`FACTORIES`), centred at the centre of mass
* `_orient.py` oriented complex amplitude, isotropic averages over orientations
* `_catalog.py` further standard polyhedra with the same method (below); `_catalog_data.py`, `_seeds1-3.py`: seeds
* `specs.py`   registration as `ff_ba_<shape>` (random orientation) and `ff_ba_<shape>_oriented` (complex amplitude)

Validated against a C++ build of libformfactor 0.5.2: see `tests/studio/test_polyhedra.py`.

## Further standard polyhedra (`_catalog.py`)

Every solid is a function of its own with its own menu entry, no selector parameter: `ff_ba_plat_<name>`,
`ff_ba_arch_<name>`, `ff_ba_cat_<name>`, `ff_ba_j<nn>_<name>`, `ff_ba_kp_<name>`, `ff_ba_<prism|antiprism|bipyramid|
trapezohedron>_<triangular..dodecagonal>` and (below) `ff_ba_mc_<name>`, each with its `_oriented` variant. The
factories in `_catalog.py` (`archimedean(n, edge)`, `catalan`, `johnson`, `platonic`, `kepler_poinsot`, `prism_n`, ...)
still take the solid number `n` and are what the registered functions call.

| group | solids | size parameters |
|---|---|---|
| Platonic (from exact coordinates, golden-ratio formulas) | 5 | edge `a` |
| Archimedean | 13 | edge `a` |
| Catalan (duals) | 13 | shortest edge `a` |
| Johnson | 92 | edge `a` |
| Kepler-Poinsot | 4 | edge `a` of the star faces |
| prisms, antiprisms, bipyramids | n = 3..12 each | base edge `a`, height `H` |
| trapezohedra | n = 3..12 | ring radius `R`, apex distance `H` |

Menu (pySASstudio function picker, level of "py plugin ports"): `BornAgain` (the 14 BornAgain shapes), `Polyhedra`
(Platonic, Archimedean, Catalan, Johnson/J1-J6 ..., Kepler-Poinsot, Prisms, Antiprisms, Bipyramids, Trapezohedra, and the
McCooey categories), `SasView` (by category). A function names its menu place in `group = "menu:Top/Sub/..."`; the
oriented variants are in a last submenu `oriented`.

## Solids from D. McCooey's Visual Polyhedra (`_mccooey.py`)

The pages are (c) David I. McCooey, all rights reserved. **Nothing of them is part of this package or of the
repository**; every user downloads them once into their own cache folder (`%LOCALAPPDATA%\pysasfit\mccooey`, or
`$PYSASFIT_MCCOOEY_DIR`):

    python -m pysasfit.studio.polyhedra._mccooey_fetch                      # download (~900 pages, ~15 min) and build
    python -m pysasfit.studio.polyhedra._mccooey_fetch --from-folder <dir>  # build from a copy of the html files

The download honours robots.txt, identifies itself, makes one request per second, stays on dmccooey.com and keeps each
page once (gzipped, ~9 MB). `mccooey_index.json` and `mccooey_data.json.gz` are built from the cached pages; restart
pySASstudio to get the solids in the menu. (`import_mccooey.py` is superseded and can be deleted.)

It adds about 670 solids with exact coordinates and given faces (self-intersecting uniform polyhedra and duals,
truncated / rectified / chamfered / biscribed / canonical / propello solids, geodesic polyhedra, toroids, self-dual
polyhedra, the laevo and dextro Archimedean and Catalan solids) as `ff_ba_mc_<name>`; the size parameter is the shortest
edge. Not imported: solids already in the catalogue, one-sided surfaces (hemi-polyhedra: no inside) and solids with more
than 2000 vertices. Solids without net volume (positive and negative winding cancel, e.g. the great
dirhombicosidodecahedron) have `<F>(0) = 0` and are centred at the vertex mean. Without the cache the package works
without these solids.

The cost of an orientation average grows with the number of faces and with (q R)^2: solids with ~1500 vertices need
minutes for a curve out to large qR.

## Lab-frame view (`view.py`)

    from pysasfit.studio.polyhedra.view import show, save
    show("ff_ba_mc_dodecadodecahedron_oriented", a=1.0, alpha_deg=20, beta_deg=35, psi=30)

Draws the particle turned by the Euler angles (ZYZ) in the lab frame of the experiment (beam along +z, detector plane x-y,
q at angle psi in the detector plane). Needs matplotlib.

Geometry: the exact unit-edge coordinates of the Archimedean and Johnson solids are not tabulated. A rough seed
(1e-3, rounded from the vertex lists of G. W. Hart's Virtual Polyhedra, whose author permits non-commercial use of
the mathematical descriptions) is refined by Newton iteration to machine precision with all faces regular and planar,
and checked (Euler characteristic, convexity). The Catalan solids are the polar duals of the Archimedean solids.
Inversion (Ci) and two-fold face (S2) symmetries are detected automatically and halve the work.

Kepler-Poinsot solids have self-intersecting faces. The method gives the amplitude of the winding-number density
(density 2 at the centre of a pentagram, ...); volumes are density-weighted. A uniform-density envelope is not
implemented.

Validation (`tests/studio/test_polyhedra_catalog.py`): all 118 solids agree with libformfactor (C++, topology
without symmetry flags) to better than 2e-12 V; volume vs. convex hull, unit edges, regular faces, Hermitian
symmetry.
