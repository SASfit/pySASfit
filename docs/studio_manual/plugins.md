# Own functions and SasView plugin models

pySASstudio offers two ways to add model functions beyond the SASfit plugins and their Python ports:

- **Python plugins** of your own. The plugin wizard writes one file holding one or several form factors, structure
  factors and size distributions, together with tests and a data sheet.
- **SasView plugin models**: sasmodels model files, for example from the
  [SasView model marketplace](https://marketplace.sasview.org). pySASstudio loads them unchanged, so the same file
  keeps working in SasView.

Both appear in the function menus of the model explorer right after they are written or downloaded. Their entries
are in the **Plugins** menu (in the pySASfit launcher too).

| Plugins menu | |
|---|---|
| New plugin… | the plugin wizard |
| Edit plugin… | open a plugin the wizard wrote (`sasstudio_<name>.wizard.json`) |
| Reload plugins (Ctrl+Shift+R) | read the plugin files again after editing them; files that fail to load are listed |
| Open Python plugin folder | `~/.pysasfit/studio_plugins` |
| SasView marketplace… | list the marketplace models and download them |
| Add SasView plugin model file… | copy model files (`.py` with its `.c` sources) into the SasView plugin folder |
| Open SasView plugin folder | `~/.pysasfit/sasview_plugins` |

## The plugin wizard

:::{figure} ../_static/studio/plugin_wizard.png
:alt: plugin wizard
:width: 100%

The plugin wizard. Left: the functions of the plugin. Middle: the selected function, its parameters and its
formulas. Right: a preview for the default parameters, redrawn while you type.
:::

**Plugin.** Enter a label and a name. The name is a Python name; the file is called `sasstudio_<name>.py`. You can
also give the author, the menu place, a description and references (one per line). The default menu place is
`Python plugins/<label>`; a path such as `My lab/Micelles` makes its own submenus. The default folder is
`~/.pysasfit/studio_plugins`, which pySASstudio always searches. Other folders must be listed in
`PYSASFIT_STUDIO_PLUGINS`.

**Functions.** *Add* creates a form factor P(q), a structure factor S(q) or a size distribution N(x). Each function
has a name (with the prefix `ff_`, `sq_` or `sd_`), a label for the menus and a one-line brief. Its parameters are
p[0], p[1], … in the order of the table. Each has a name (a Python name, used in the formulas), a meaning, a unit, a
default and a domain [lower, upper]; leave lower or upper empty for no limit.

**Options of form factors:**

- *amplitude F(q)*: needed by the decoupling approximation with a structure factor.
- *volume V*: needed by the local monodisperse approximation and by volume-weighted size distributions.
- *anisotropic*: adds a parameter `psi` (degrees), the direction of Q on the detector, Q = q (cos ψ, sin ψ, 0).
  The formula may then use `psi` (in radians), `qx` and `qy`. This option is also available for structure factors.

**Formulas.** A formula is a numpy expression in `q` (`x` for a size distribution) and the parameter names. You can
use:

- numpy functions (`exp`, `sqrt`, `sin`, `where`, …, or `np.<name>`);
- `scipy.special` functions (`j1`, `erf`, `gamma`, …);
- four helpers that stay accurate at x → 0:

| helper | definition |
|---|---|
| `sinx_x(x)` | sin(x)/x |
| `sph_amp(x)` | 3 (sin x − x cos x)/x³, the amplitude of a homogeneous sphere |
| `cyl_amp(x)` | 2 J₁(x)/x, the cross-section amplitude of a cylinder |
| `debye(u)` | 2 (e^−u + u − 1)/u², the Gaussian coil, with u = (q R_g)² |

Write powers as `**`. The wizard checks each formula as you type and lists the problems below the editor; *Write
plugin* stays disabled until there are none.

**Conventions.** These are the SASfit conventions, the same as for the SASfit plugins:

- P(q) = (Δη V F(q))² is the intensity of one particle, so a number density N gives I = N P.
- S(q → ∞) = 1.
- ∫ N(x) dx = N for a size distribution with a parameter `N`.

**Skeletons.** If a formula is left empty, the wizard writes a commented skeleton instead. Its body raises
`NotImplementedError` until you complete it in an editor. After editing, choose *Plugins › Reload plugins*. A
function that needs integrals, special cases or a lookup table is written this way.

**Write plugin** creates these files in the plugin folder:

| file | content |
|---|---|
| `sasstudio_<name>.py` | the plugin: a list `FUNCTIONS` with one entry per function |
| `sasstudio_<name>.wizard.json` | the description, so the wizard can open the plugin again (*Edit plugin…*) |
| `tests/test_<name>.py` | pytest checks, see below |
| `docs/<name>.md`, `docs/<name>.html`, `docs/fig/*.png` | a data sheet per function: formula (as LaTeX if sympy is installed), parameter table, plot for the defaults, references |

The tests check that the values are finite and that P(q) ≥ 0 and N(x) ≥ 0. They also check S(10³) ≈ 1, ∫ N dx = N,
P = F² for an isotropic amplitude, V > 0, and finite values for ψ = 0°, 45° and 90°. Run them with
`pytest tests/test_<name>.py` in the plugin folder, and extend them as needed. Tests of skeletons fail until the
function is written.

F1 on a function of the plugin opens its data sheet (`docs/<name>.html`).

The plugin file is ordinary Python and can be edited freely. When the wizard is asked to write a plugin again, it
compares the file with what it wrote last time. If the file was edited by hand, it warns before replacing it.

## Using existing functions (reparametrising)

A plugin can call any function pySASstudio offers: SASfit plugins and built-ins, Python ports, SasView models,
SasView plugin models and functions of other plugins. Typical use: an existing model with other parameters, e.g. a
sphere given by its volume instead of its radius.

:::{figure} ../_static/studio/plugin_wizard_uses.png
:alt: plugin wizard with an existing function
:width: 100%

A sphere given by its volume V. The SasView sphere is used under the short name `sphere`; intensity and amplitude
call it with the radius computed from V.
:::

1. Under **Existing functions used** (left), *Add…* opens a list of all functions. Search by name, label, collection
   or parameter (e.g. `sphere shell`), choose one or several. Each gets a short name (`ff_sphere` → `sphere`); double-click
   it to rename it.
2. Select it and press **Insert call**. A call with all parameters of the existing function by name goes into the
   formula field you used last, e.g. `sphere(q, R=R, eta=eta)`. Replace the values by expressions in your parameters:
   `sphere(q, R=(3*V/(4*pi))**(1/3), eta=eta)`. The arrow of the button inserts `sphere.amplitude(q, …)` or
   `sphere.volume(x, …, dist=0)` instead.
3. Parameters that you leave out keep the defaults of the existing function; parameters can also be given in order,
   `sphere(q, R, eta)`.

The wizard writes the loading code: every existing function becomes a line

```python
sphere = _Uses('ff_sphere')  # Sphere: R, eta
```

after the helper functions. `_Uses` loads the function at the first call, not when the menus read the plugin file,
so a plugin still appears if, for example, the SASfit library or sasmodels is not ready yet. Amplitude, volume and ψ
are not taken over automatically: pass them on in the amplitude and volume formulas (`sphere.amplitude(q, …)`) and
as `psi=degrees(psi)` for anisotropic functions (in the formulas ψ is in radians, the functions take degrees). The data sheet lists the functions used.

## The plugin file

`templates/python_plugin_multi.py` shows the format:

```python
PLUGIN = {"name": "my_models", "label": "My models", "author": "", "version": "0.1", "references": []}
GROUP = "menu:Python plugins/My models"         # menu place

PARAMETERS_ff_my_sphere = [  # (name, meaning, default, (lower, upper), unit) of p[0], p[1], ...
    ("R", "radius", 10.0, (0.0, inf), "nm"),
    ("eta", "scattering contrast", 1.0, (-inf, inf), "nm^-2"),
]

def ff_my_sphere(q, p):
    R, eta = (p[0], p[1])
    return _shaped((eta*4/3*pi*R**3*sph_amp(q*R))**2, q)

ff_my_sphere.vectorized = True     # q is an array

FUNCTIONS = [
    {"name": "ff_my_sphere", "label": "Homogeneous sphere", "brief": "...",
     "parameters": PARAMETERS_ff_my_sphere, "intensity": ff_my_sphere,
     "amplitude": ff_my_sphere_amplitude, "volume": ff_my_sphere_volume},
]
```

The function signatures are:

- `intensity(q, p)` and `amplitude(q, p)`, where `p` is the full parameter vector (50 entries);
- `volume(x, p, dist)`, which returns the volume with parameter number `dist` replaced by `x`.

The single-function files of `pysasfit-studio new-plugin` (`templates/python_plugin.py`) still work. A function name
that already belongs to a SASfit function or to another plugin is not registered; *Reload plugins* reports it.

## SasView plugin models

pySASstudio searches these folders for sasmodels model files:

1. the folders in `PYSASFIT_SASVIEW_PLUGINS`;
2. the folders in the setting `sasview_plugin_dirs`;
3. `~/.pysasfit/sasview_plugins`, where the marketplace dialog downloads to;
4. SasView's own `~/.sasview/plugin_models`. Set the setting `sasview_own_plugins` to `false` to skip it.

Every model becomes `ff_sv_plugin_<model>` (`sq_sv_plugin_<model>` for structure factors) in the menu *SasView ›
plugin models › <category>*. The `plugin_` in the name keeps a plugin model from replacing a library model with the
same name. The conventions are those of the library models of SasView (see {doc}`models`):

- P = (Δρ V F)², the intensity of one particle;
- the length unit follows the q unit of the explorer;
- SLDs are in 10⁻⁶ Å⁻².

Models with a C kernel (a `.py` file whose `source` lists `.c` files next to it) work as well: sasmodels compiles
the C code when the model is first used and keeps the library in `~/.sasmodels/compiled_models`.

- **Windows:** nothing to install. sasmodels ≥ 1.1 brings the TinyCC compiler (package `tccbox`) and uses it.
  TinyCC compiles fast but hardly optimises; `SAS_COMPILER=mingw` uses gcc of MSYS2 instead, for faster kernels.
- **Linux, macOS:** the system compiler `cc` (gcc or clang) is used; on macOS install it with
  `xcode-select --install`. The TinyCC of `tccbox` does not replace it there.

`pysasfit-studio plugins` shows which compiler is used.

The models of SasView's *Add/Multiply* editor (`model_info = load_model_info("sphere+cylinder")`) are loaded as
well. A file that fails to load is skipped. *Reload plugins* and `pysasfit-studio plugins` show why.

**Models written for another sasmodels version.** Some marketplace models list C files that the installed sasmodels
does not have. pySASstudio supplies them in `~/.pysasfit/sasview_compat` (written on first use; the environment
variable `PYSASFIT_SASVIEW_COMPAT` moves the folder), see `pysasfit.studio.sasview_compat`:

- `lib/kron.c`, `lib/lookup_sin.c`, `lib/lookup_cos.c` of the `*_high_res` models (sasmodels pull request #608, in
  no released sasmodels): Gauss–Legendre rules of 2 … 32768 points, generated to full double precision. These
  models run on the CPU only.
- `lib/sph_j1c.c`, `libsas_gamma.c`, `magnetic_functions.c`: old names of `lib/sas_3j1x_x.c`, `lib/sas_gamma.c` and
  `lib/magnetic_functions.c`, with the old `sph_j1c` and `MAG_VEC(x, y, z)`.
- A source listed in a subfolder (`integration/…`) is also found next to the model file, where the download puts
  it.

Errors in the model files themselves remain: `core_shell_bicelle_high_res.c` defines `bicelle_kernel` twice and
`core_shell_ellipsoid_high_res_integration.c` begins with `##include` (December 2026). The `*_high_res` models
choose the number of quadrature points from a fitted formula that uses only 2 points for qL ≲ 2. Then
`cylinder_high_res` is 0.7 % off at small q, and `ellipsoid_high_res` is 0.8 % off at qR_e = 200. The SASfit
functions of the same shapes (`ff_cylinder`, `ff_cylshell2`, `ff_spheroid_R`) integrate adaptively and agree with
independent quadratures to about 10⁻¹².

**Marketplace.** *Plugins › SasView marketplace…* reads the model list of marketplace.sasview.org, with these
controls:

- category, filter and *verified only*;
- the model page text and file list for the selected model;
- *Download selected*, which downloads its `.py`, `.c` and `.h` files.

The marketplace has no programming interface; the dialog reads its web pages (`pysasfit.studio.marketplace`).
Contributed models are not checked by the SasView team unless marked as verified.

From the command line:

```bash
pysasfit-studio marketplace                       # list: id, name, category, author, verified
pysasfit-studio marketplace --category sphere
pysasfit-studio marketplace --download 176 180    # into ~/.pysasfit/sasview_plugins
pysasfit-studio marketplace --repair             # HTML pages saved by downloads before 2026-12-23 -> model files
pysasfit-studio plugins                           # what was found, and the files that failed to load
pysasfit-studio plugin-wizard [sasstudio_<name>.wizard.json]
```

In Python:

```python
from pysasfit.studio import plugin_template as pt, marketplace, sasmodels_bridge

P = pt.Parameter
plugin = pt.Plugin("my_models", label="My models", functions=[
    pt.Function("ff", "coil", parameters=[P("I0", "", "cm^-1", 1.0, 0.0), P("Rg", "", "nm", 10.0, 0.0)],
                intensity="I0*debye((q*Rg)**2)")])
pt.write(plugin)                                   # ~/.pysasfit/studio_plugins

marketplace.download(176)                          # a marketplace model by its id
sasmodels_bridge.register_plugin_models(reload=True)
```
