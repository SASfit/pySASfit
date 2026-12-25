# Installation

## With pixi (any platform)

[pixi](https://pixi.sh) builds the whole environment from `pixi.toml` and `pixi.lock` in the repository:
Python, Qt and the compiled packages from conda-forge, pySASfit itself editable from the source folder. No
compiler, MSYS2 or SASfit binaries are needed.

```bash
cd pySASfit
pixi run gui                 # launcher with all tools (default environment, with OpenCASCADE for STEP files)
pixi run -e dev test         # test suite
pixi run -e gpu gui          # + CuPy: pyCADsas on an NVIDIA GPU (Windows/Linux; needs only the NVIDIA driver)
pixi run -e full gui         # + PyVista window, SasView models, docs tools
pixi run -e docs docs        # build this documentation
pixi shell                   # a shell in the default environment
```

The environments are combinations of the features in `pixi.toml`, which mirror the extras of `pyproject.toml`.
After changing dependencies run `pixi lock` and commit `pixi.lock`.

### Distributable packs

`pixi-pack` turns an environment into one self-extracting file per platform, for computers without pixi or
without network access:

```bash
pixi run pack-win            # dist/pysasfit-<version>-win-64.ps1
pixi run pack-linux          # dist/pysasfit-<version>-linux-64.sh
pixi run pack-mac            # dist/pysasfit-<version>-osx-arm64.sh and -osx-64.sh
pixi run pack-all            # all four
pixi run pack-gpu            # the gpu environment for Windows and Linux with CUDA 13
```

All packs can be built on one computer. `tools/pack.py` first builds pySASfit as a wheel (pure Python, one for
every platform) and injects it, since pixi-pack cannot bundle the editable source install. On the target computer
run the `.ps1` (PowerShell) or `.sh` file; it unpacks into `./env`, and `env\python -m pysasfit.gui.launcher`
(Windows) or `env/bin/python -m pysasfit.gui.launcher` starts the launcher.

## With pip

```bash
cd pySASfit
pip install -e ".[gui,dev]"     # library + PySide6/matplotlib GUIs + pytest
pip install -e ".[gui,oz]"      # + optional OZ dependencies (sundials4py, mpmath, bumps, mixscatter, openpyxl)
pip install -e ".[gui,fit,export]"  # + studio: optional optimisers (nlopt, bumps, iminuit, cma, DFO-LS), Excel export
pip install -e ".[gui,sasred]"  # + pySASred: SANS reduction (h5py, pyyaml)
pip install -e ".[gui,toolbox]"  # + pyTOOLbox: HDF5 viewer and metadata lister (h5py, openpyxl)
pip install -e ".[gui,scatter]"  # + pySCAtter: mpmath for the excluded-volume chain (h5py for 2D NXcanSAS data)
pip install -e ".[gui,pore,pore-analysis]"  # + pyPOREsas: 3D panel; PoreSpy for the mercury curve and pore sizes of the 3D model
pip install -e .                # library only (numpy, scipy)
pip install -e ".[docs]"        # Sphinx, MyST and the theme, to build this documentation
```

Python ≥ 3.10, numpy ≥ 2.0, scipy ≥ 1.10.

**Windows with MSYS2:** use the **UCRT64** environment; MINGW64 no longer has PySide6. PyPI has no PySide6 or VTK
wheels for MSYS2's Python, so install Qt from pacman, then the rest with pip:

```bash
pacman -S mingw-w64-ucrt-x86_64-pyside6 mingw-w64-ucrt-x86_64-qt6-svg
python -m pip install -e ".[gui,sasred,toolbox]"   # with the same python that runs pySASfit
```

Without `qt6-svg` the tools stop with "DLL load failed while importing QtSvg". PyVista (the optional separate 3D
window of pySASmorph) needs VTK, which MSYS2's Python cannot get from PyPI; the 3D panel in the window works
without it.

`pysasfit.studio` also needs the compiled SASfit libraries, which are not kept in git. Copy them once:

```bash
pysasfit-studio install-binaries <SASstudio folder or unpacked SASfit release>
```

## Optional accelerators: Numba and CuPy

Both are optional; without them every tool computes the same results with NumPy/SciPy, only slower.

* **Numba** (`pip install numba`, conda-forge `numba`, MSYS2 `mingw-w64-ucrt-x86_64-python-numba`): compiled
  kernels on all CPU cores in pySCAtter (boxes, superball, super-ellipsoid tables, Schulz kernel), the
  pySASstudio ports (sheared objects, superhelices, carved triaxial shell, spheroid with two size distributions,
  superellipsoid / supershape / super-toroid helix of the oriented primitive objects),
  pyDENSSmulti (per-voxel least squares), pySASfitInversion (EM / MaxEnt loops), pyCADsas and the batched OZ
  solves. `PYSASFIT_NO_NUMBA=1` switches it off (for comparisons).
* **CuPy** (`pixi run -e gpu ...`, or `conda install -c conda-forge cupy`; needs an NVIDIA GPU and its driver;
  AMD GPUs on Linux with the ROCm build of CuPy): pyCADsas (own setting *pyCADsas → Calculation*), the grid
  calculations of pyDENSSmulti and SASmorph and the node sums of the slow oriented primitive objects in
  pySASstudio (setting *Shared numerics → Calculation on the GPU*, by default on the GPU from 64³ grid points or
  node terms when one is usable). Everything runs in double precision: fast on data-centre GPUs (A100, H100,
  MI series), 1/32 to 1/64 of single precision on consumer cards. Apple GPUs (Metal) have no double precision.
  `python -m pysasfit.core.gpu` says whether the GPU can be used. DENSS (pyDENsity) brings its own GPU option;
  pyDENsity offers it when CuPy works in the Python that runs DENSS. `PYSASFIT_NO_GPU=1` keeps everything on
  the CPU.

## Programs

| command | opens |
|---|---|
| `pysasfit-gui [datafile \| project.pysasfit]` | all tools as tabs of one window ({doc}`launcher`) |
| `pysasfit-sasred [raw-data folder]` | pySASred, SANS data reduction |
| `pysasfit-toolbox [file.hdf …]` | pyTOOLbox, HDF5 viewer, metadata lister, merging of curves, 1D and 2D data |
| `pysasfit-sldprofile [datafile \| project.pysasfit]` | SLD profile |
| `pysasfit-inversion [datafile \| project.pysasfit]` | size distribution / p(r) |
| `pysasfit-oz` | Ornstein–Zernike tabs |
| `pysasfit-morph [datafile …]` | pySASmorph, 3D morphologies from I(q) |
| `pysasfit-scatter` | pySCAtter, scattering patterns of particles and ordered structures |
| `pysasfit-seb [datafile]` | pySEBpolymers, form factors of linked sub-units |
| `pysasfit-atsas [datafile …]` | pyATsas, the ATSAS programs (installed separately) |
| `pysasfit-density [datafile …]` | pyDENsity, electron-density maps with DENSS (installed separately) |
| `pysasfit-densitymulti [datafile …]` | pyDENSSmulti, 3D maps from several contrasts |
| `pysasfit-sld [formula -d density]` | pySLDcalculator; with a formula or sequence the values on the command line ({doc}`sld/index`) |
| `pysasfit-scout-gui [datafile]` | pySASscout, model search; `pysasfit-scout datafile` on the command line ({doc}`scout/index`) |
| `pysasfit-cad [model.stl \| model.step]` | pyCADsas; `info`, `calc`, `pattern`, … on the command line ({doc}`cad/index`) |
| `pysasfit-pore [series.pores \| datafile …]` | pyPOREsas, porosity from the invariant and contrast variation ({doc}`pore/index`) |
| `pysasfit-explorer [ff_sphere]` | studio model explorer with fit panel (also `pysasfit-studio explore`) |
| `pysasfit-studio` | studio command line (`list`, `search`, `info`, `eval`, `tree`, `status`, `new-plugin`, ...) |
| `python run_gui.py [datafile]` | the launcher without installing (finds `./src` itself) |

Without a file argument the tools reopen their last session (SLD profile and size distribution: data, panel
settings, last result and, for the SLD profile, the window layout; pySASred: folder, beam centre, mask, bins,
units and layout; pyTOOLbox: the open files; the launcher: which tools are detached); **Settings → Forget last
session** starts empty.
**File → Save project… / Open project…** keep a piece of work in a versioned `*.pysasfit` file (see the GUI pages
of the two tools and `pysasfit.core.project` in {doc}`core_api`).

Numerical settings that are not on the main panels are under **Settings → Preferences…**; see
{doc}`preferences`.

## Building this documentation

```bash
pip install -e ".[docs]"
python -m sphinx -b html docs docs/_build/html      # or: cd docs; make html  (make.bat html on Windows)
```

Open `docs/_build/html/index.html`. The API pages are generated from the docstrings at build time; optional
dependencies (PySide6, SUNDIALS, bumps, …) are mocked, so they need not be installed.
