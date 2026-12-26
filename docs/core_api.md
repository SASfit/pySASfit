# Shared infrastructure: `pysasfit.core`

Used by several tools: data loading, instrumental resolution, background models, the preferences and project files.

## Data loading

```{eval-rst}
.. automodule:: pysasfit.core.io
   :members:
```

## SESANS files

```{eval-rst}
.. automodule:: pysasfit.core.sesans_io
   :members: load_sesans, save_sesans, is_sesans_file, SESANSData
```

## Hankel transforms

One module for all tools: SESANS and multiple scattering in pySASstudio, pyPOREsas and the two-dimensional core
{mod}`pysasfit.core.ms2d`. `pysasfit.studio.hankel` is the same module under its older name. The strategy and its numbers are set in
pySASstudio, *Settings → Integration… → Hankel transform*.

```{eval-rst}
.. automodule:: pysasfit.core.hankel
   :members: SESANSTransform, MSASTransform, make_transform, rule, weights, on_grid, reciprocal, near_zero, hankel_weights,
      log_grid, sphere_sesans, defaults, set_defaults
```

### Polynomial pieces and the choice of the Q points

```{eval-rst}
.. automodule:: pysasfit.core.hankel_pieces
   :members: choose, weights, nodes, grid, moments, j0m1, Estimate
```

## Instrumental resolution

All tools use the same pinhole operator (Rician kernel by default, Gaussian as an option) on a q grid that follows the
width of the resolution (`smearing_matrix`). `Resolution` takes the values of dq at the data points; `PointResolution`
also knows their q and interpolates, so that a model can be smeared at any other q. The grid must resolve the oscillations
of the form factor as well, so tell them the radius of the particles (`size`) if it is large. The windows do that, and a
{class}`~pysasfit.studio.model.ModelFunction` takes it from its parameters.

```{eval-rst}
.. automodule:: pysasfit.core.resolution
   :members:
```

## Background models

```{eval-rst}
.. automodule:: pysasfit.core.background
   :members:
```

## Preferences

The settings themselves are listed, with explanations, in {doc}`preferences`.

```{eval-rst}
.. automodule:: pysasfit.core.settings
   :members: get, values, set_value, reset, save, load, settings_path, tools, sections
```

## Projects and last session

```{eval-rst}
.. automodule:: pysasfit.core.project
   :members: save_project, load_project, upgrade, session_path, forget_session, control_state, restore_controls, FORMAT_VERSION, ProjectError

.. automodule:: pysasfit.core.project_gui
   :members: ProjectMixin
```

## Detachable panels

```{eval-rst}
.. automodule:: pysasfit.core.docking
   :members: DockMixin, PanelWindow, plot_panel, small_toolbar
```

## Detachable tabs

Used by the launcher and by pyTOOLbox (see {doc}`launcher`).

```{eval-rst}
.. automodule:: pysasfit.core.tabs
   :members: DetachableTabWidget, DragOutTabBar
```

## Colour scales of detector images

```{eval-rst}
.. automodule:: pysasfit.core.colorscale
   :members:
```

## Colour maps

The colour maps offered in the colour-map menus of pySASred, pyTOOLbox, pySCAtter, pyCADsas and the pySASstudio 2D
map; the default is CET-L20 (`colormaps.DEFAULT`, `colormaps.default()`); see {doc}`conventions` for when to use
which.

```{eval-rst}
.. automodule:: pysasfit.core.colormaps
   :members: register, get, names, is_diverging, fill_combo

.. automodule:: pysasfit.core.colormap_data
```

## Wrapping control bars

```{eval-rst}
.. automodule:: pysasfit.core.flowlayout
   :members:
```

## Accelerators: Numba and the GPU

`pysasfit.core.accel` (Numba, all CPU cores: `HAVE_NUMBA`, `batched_solve`, `parallel_map`, `n_workers`) and
`pysasfit.core.gpu` (CuPy): `gpu.available()` says whether a GPU can be used and why not, `gpu.use_gpu(work)`
applies the preference `numerics.gpu.backend` (auto from 64³ elements, cpu, cupy), and `gpu.ops(on_gpu)` gives
the array module and the FFT, Gaussian-filter and labelling functions of NumPy/SciPy or CuPy/cupyx with one
interface. `pysasfit.core.numba_special` holds compiled J₀, J₁ and 2J₁(x)/x (Cephes) for the kernels.
`PYSASFIT_NO_NUMBA=1` and `PYSASFIT_NO_GPU=1` switch them off.
