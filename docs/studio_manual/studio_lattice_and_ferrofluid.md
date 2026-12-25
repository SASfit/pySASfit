# pySASstudio: lattice and ferrofluid structure factors (Python plugins)

Two structure-factor plugins for the model explorer of pySASstudio, both written as *Python plugins*
(`sasstudio_<name>.py`) so that they can be used in 1D fits and in the 2D map panel:

| Menu | Entry | Function name | Source |
|---|---|---|---|
| Python plugins \| scatter | Lattice (pySCAtter) | `sq_lattice` | `studio/lattice_sq.py`, `studio/plugins/sasstudio_lattice.py` |
| Python plugins \| ferrofluid | Ferrofluid, saturated (Hayter-Pynn MSA) | `sq_hayter_pynn` | `studio/hayter_pynn.py`, `studio/plugins/sasstudio_hayter_pynn.py` |

## Installation

1. Unpack the archive into the pySASfit source tree.
2. `python tools\patch_studio_plugin_menu.py src\pysasfit\studio` (changes `headers.py`, `functions.py`,
   `param_row.py`, `contribution_panel.py`, `groups.py`, `explorer.py`, `picker.py`; backups `*.bak`; safe to run again).
   It adds: plugin files in the function menus, menu placement by `GROUP`, choice parameters as combo boxes, and F3
   pictures for plugins.
3. Copy `studio/plugins/sasstudio_lattice.py` and `sasstudio_hayter_pynn.py` to `~/.pysasfit/studio_plugins/`
   (or a folder listed in the environment variable `PYSASFIT_STUDIO_PLUGINS`).
4. Delete older `sasstudio_lattice_powder.py`, `sasstudio_lattice_oriented.py`, `sasstudio_lattice_fibre.py` there.

## Lattice (pySCAtter): `sq_lattice`

S(q) = 1 + (Z(q) - 1) G(q), computed with the engine of pySCAtter (`pysasfit.scatter.engine`): lattice factor Z
(average 1 over reciprocal space) and Debye-Waller factor G = exp(-(sigma_DW ā q)^2), with sigma_DW the relative
root-mean-square displacement in units of the nearest-neighbour distance ā (SASfit / Förster et al. 2005, as
pySCAtter since 2026-12-13). Until 2026-12-24 this page gave exp(-sigma_DW^2 q^2 / 3) with sigma_DW in nm; values of
that form convert as sigma_DW = sigma / (√3 ā). With the decoupling
approximation of the studio this is pySCAtter's I = <P>[1 + beta (Z - 1) G]; the powder case agrees with pySCAtter to
machine precision. Lattices, peak shapes and orientations are chosen **by name** (combo boxes); the names are those of
pySCAtter. The stored parameter value is the index into the list, so saved projects depend on the list order.

### Parameters

| Parameter | Meaning |
|---|---|
| `lattice` | pySCAtter lattice: Lamellae, hexagonally / square packed cylinders, centred rectangular, BCC, FCC, HCP, SC, BCT, Gyroid, OBDD, Plumber's nightmare, Fd3m, orthorhombic |
| `a, b, c`, `alpha, beta, gamma` | unit cell (nm, degrees); only those used by the lattice matter. Lamellae: `a` is the repeat distance |
| `D` | domain size (nm); peak width delta = 4/D |
| `peak_shape`, `peak_par` | Lorentzian, Gaussian, mod. 1/2 Lorentzian, Pseudo-Voigt, Pearson VII, Gamma, anisotropic Gaussian; `peak_par` = eta (%) for Pseudo-Voigt, exponent for Pearson VII, nu for Gamma |
| `broadening` | Debye-Scherrer (delta = 4/D) or paracrystal (delta = 4/D + sigma_DW^2 ā q^2) |
| `sigma_DW` | relative Debye-Waller displacement (units of ā, default 0.05, range 0 … 1); also the paracrystal distortion |
| `hkl_max` | highest Miller index |
| `orientation` | see below |
| `u, v, w` | zone axis (oriented) or fibre axis (fibre about the field) |
| `psi_zone`, `D_psi` | oriented: rotation about the zone axis (deg); azimuthal domain size (nm) of the arcs |
| `psi_H` | fibre about the field: direction of the field on the detector (deg) |
| `psi` | direction of q on the detector; **set by the 2D map panel**, leave 0 for 1D curves |
| `npsi` | fibre: number of rotations for peak shapes other than Gaussian |

### Orientations and frame

Frame of pySCAtter: beam along **x**, detector plane (y horizontal, z vertical); q = |q| (0, cos psi, sin psi).

* **isotropic (powder)**: Debye-Scherrer rings, S(|q|); identical to pySCAtter "isotropic".
* **oriented: zone axis along the beam**: one domain with [uvw] along the beam, turned by `psi_zone` about it;
  reflections are azimuthal arcs of width 4/`D_psi`; S depends on psi.
* **fibre texture (rotation about the field axis)**: [uvw] along the field axis (direction `psi_H` in the detector
  plane), random rotation about it, e.g. chains along a magnetic field packed hexagonally. Gaussian peaks are
  averaged analytically (exact); other shapes numerically (`npsi`). The peak form is that of the Crystal class, not
  the CrystalScatter form of the oriented option.
* **fiber pattern (rotation about the beam)**: pySCAtter's "fiber pattern": the lattice, unrotated as in pySCAtter
  (cell c axis, rod axis, along the beam), averaged about the beam. Independent of psi, a pure S(q); only reflections
  with G along the beam ~ 0 reach the detector plane. u, v, w are ignored.

Lamellae: the layer normal is the cell axis a. Zone axis [001] puts the normal in the detector plane. The powder
average has Bragg orders at q = 2 pi n / a of equal weight (powder factor (2 pi/q)^(d-1) of Förster et al. 2005 with
d = 1, as SASfit; the 1/q^2 Lorentz factor of a lamellar powder belongs to the form factor of the layers).

### F3: 3D view in the instrument frame

Press **F3** with the mouse over a picker button, or over the part of the model panel you want (form factor or size
distribution group: the form factor's picture; structure-factor group: the structure factor's; elsewhere in the panel: the
tab that is shown), or over an entry in the open menu. Without a mouse position F3 acts on the picker with the keyboard
focus. The pictures use the *current* parameters, also the polyhedron picture of a form factor (sizes, Euler angles). The
lattice view is a window like the one for polyhedra:

* left: the oriented crystal (unit cells with lattice points as spheres, rods or layers; a bicontinuous surface for
  Gyroid/OBDD/Plumber's nightmare if scikit-image is installed), the beam (+x), the detector plane with y and z,
  the cell vectors a, b, c (red, green, blue), and the field axis for the fibre option;
* right: the reflections the plugin evaluates on the detector: spots of one domain, powder rings, fibre pairs about
  the field axis (G parallel along the axis, +-G perpendicular), or rings for the beam fibre;
* controls: cells per direction, `psi_zone`, `psi_H`, check boxes for particles / cell edges / detector plane / axes;
  the mouse rotates the 3D view.

**Form factor in the picture.** F3 on the structure-factor button also passes the form factor of the same contribution
(name and current parameters). If the form factor has a picture it is drawn at every lattice point in its true size:
polyhedra (libformfactor functions, e.g. `ff_py_ba_box_oriented`) with their Euler angles `alpha_deg, beta_deg,
gamma_deg` as the F3 view of the form factor shows them, and spheres (`ff_py_sphere`, radius R). The frame is that of
the lattice view: the polyhedra frame (beam z) is turned to beam = x. The particle orientation is that of the
form-factor parameters in the laboratory frame, independent of the lattice (the studio treats both as independent in the
decoupling approximation); non-oriented polyhedra are drawn with Euler angles 0. For other form factors, and for rods,
layers and bicontinuous lattices (Lamellae, cylinders, Gyroid, ...), the generic drawing is used: spheres of 0.3 of the
nearest-neighbour distance, rods, layers or the surface.

The dihedral angle of the pyramids and of the bipyramid (`ff_py_ba_pyramid3`, `_pyramid4`, `_pyramid6`,
`_bipyramid4`) is `dihedral_deg`. Until 2026-12-24 it was called `alpha_deg`, like the Euler angle of the oriented
versions. Projects and scripts with the old name still work; only projects with an *oriented* pyramid saved before
that date do not contain the dihedral angle (two parameters had the same name): set it again after loading
(default 70°).

Python: `from pysasfit.studio.lattice_view import show, draw`;
`show(lattice=6, a=20.0, orientation=1, u=0, v=0, w=1)`; `draw(...)` returns a matplotlib figure for saving.

### Python use

```python
from pysasfit.studio import lattice_sq as ls
q = np.linspace(0.05, 1.0, 500)
S = ls.lattice_sq(q, lattice=ls.LATTICE_NAMES.index("FCC (Fm3m)"), a=20.0, D=300.0,
                  peak_shape=ls.PEAK_NAMES.index("Gaussian"), orientation=0)
```

### Limits

* Index-valued parameters (lattice, peak shape, ...) are not fitted; the fit check box is hidden for them.
* Peak shapes Gamma and anisotropic Gaussian use the Crystal class; for 1D/2D lattices some shapes cannot be normalised
  and raise an error.
* "Fibre about the beam" uses the lattice in pySCAtter's own orientation (no zone-axis choice).

## Ferrofluid (Hayter-Pynn MSA): `sq_hayter_pynn`

Structure factor of a **magnetically saturated** ferrofluid: hard spheres with a central point dipole, all moments
parallel to the field (J. B. Hayter and R. Pynn, Phys. Rev. Lett. 49, 1103 (1982), mean spherical approximation).
S = 1 + rho [h0 + h2 P2(cos phi)] depends on the angle phi between q and the field; chains along the field give a
sharper, higher first peak for q parallel to H than perpendicular to it. Implementation: `studio/hayter_pynn.py`
(Percus-Yevick hard spheres at the effective packing fractions eta_k = eta H_k, the dipolar coupling from the
condition q2 - q1 = 16 eta mu*^2 (a1 - a2); see the module docstring). Checked against Fig. 1 of the paper.

| Parameter | Meaning |
|---|---|
| `R` | hard-sphere radius (nm) |
| `eta` | volume fraction (0 < eta < 0.5) |
| `mu2` | reduced dipole moment mu*^2 = mu^2 / (kT sigma^3), sigma = 2R; 0 gives Percus-Yevick hard spheres |
| `psi`, `psi_H` | direction of q (set by the 2D map) and of the field on the detector; cos phi = cos(psi - psi_H) |
| `use_cos_phi`, `cos_phi` | for 1D curves: fixed cos of the angle (1 parallel, 0 perpendicular) |

Limits: fully aligned moments only (beta mu H >> 1); the MSA is unreliable for strong coupling (mu*^2 well above
about 5), where a "no solution" error can occur at low eta; use for spheres only (decoupling approximation).
No pseudo-crystalline order of real cobalt ferrofluids is described by this theory; for that use the lattice plugin.

## Plugin mechanism (for developers)

* `Plugin type ...: sq` in the docstring decides the role (ff / sq / sd); file `sasstudio_<name>.py` becomes `sq_<name>`.
* `GROUP = "menu:Top/Sub"` puts the entry into that menu path; without GROUP: "Python plugins".
* `PARAMETERS`: tuples `(name, description, default, (lo, hi))`; a fifth element, a list of names, makes the
  parameter a choice (combo box, the value is the index).
* A parameter called `psi` / `psi_deg` marks the function as anisotropic for the 2D map; `vectorized = True` allows
  array evaluation.
* F3 pictures: `pysasfit.studio.previews.register(name, fn)`; `fn(vector)` or `fn(vector, context)` gets the current
  parameter vector and `context = {"ff": (form-factor name, vector)}` of the same contribution. The lattice view is
  registered built in (cannot be replaced). Form-factor meshes: `lattice_view.particle_from_ff(name, vector)`.

## Tests

`tests/test_lattice_sq.py` (parity with the engine, peak positions, six spots, fibre average, lamellae),
`tests/test_lattice_view.py` (all lattices and orientations draw; geometry), `tests/test_studio_plugin_menu.py`
(menu paths, combo boxes, peak shape changes the curve, F3 with the current parameters and the form factor), `tests/test_hayter_pynn.py`.
