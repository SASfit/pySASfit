# studio manual

```{image} ../pySASfit-logo-bundle/logos/pySASstudio/svg/pySASstudio-light.svg
:alt: pySASstudio
:height: 56px
:class: only-light
```

```{image} ../pySASfit-logo-bundle/logos/pySASstudio/svg/pySASstudio-dark.svg
:alt: pySASstudio
:height: 56px
:class: only-dark
```

The **studio** tools give you the model functions of SASfit (form factors, structure factors, size distributions,
peaks) in Python: you can plot them, combine them into models, fit them to data and save the result. You can work
interactively in the **model explorer** (`pysasfit-explorer`) or from a script. This manual is a guided tour; the
complete description of every option is in the {doc}`reference <../studio>` and the signatures are in the
{doc}`API pages <../studio_api>`.

- {doc}`getting_started`: install, check the libraries, a first plot and a first fit.
- {doc}`explorer`: windows and docks, parameter rows, sliders, data, saving a session.
- {doc}`models`: mixtures, size distributions, structure factors, background, integration.
- {doc}`fitting`: bounds, constraints, priors, optimisers, global search, speed-ups.
- {doc}`sesans_msas`: SESANS data (`.ses`) and multiple small-angle scattering (SASfit's transform).
- {doc}`polarisation`: polarised neutrons – magnetic models and what a data set measured (I+, I−, flipper off/on, …).
- {doc}`python_ports`: Python ports of SASfit C plugins and their comparison with the C code.
- {doc}`sasfit_bugs` and {doc}`sasfit_numerics`: errors and numerical problems found in the SASfit C code, and their fixes.
- {doc}`functions/index`: reference sheets of the model functions – sketch, mathematics, parameters, plots, references.
- {doc}`results`: Result tab, correlations, Excel, CSV, summary figure, size distributions.
- {doc}`scripting`: Python examples for functions, models, the fitting engine and the export.
- {doc}`extending`: own functions, SasView adapter, where things are found.
- {doc}`plugins`: the plugin wizard (own form factors, structure factors and size distributions), SasView plugin models and the SasView marketplace.
- {doc}`studio_lattice_and_ferrofluid`: the lattice (pySCAtter) structure-factor plugin, the ferrofluid Hayter–Pynn plugin and the F3 3D view.

```{toctree}
:maxdepth: 2

getting_started
explorer
models
fitting
sesans_msas
polarisation
python_ports
sasfit_bugs
sasfit_numerics
tool_crosschecks
functions/index
results
scripting
extending
plugins
studio_lattice_and_ferrofluid
Reference <../studio>
```

## About the pictures and examples

The screenshots in this manual are made by `tools/studio_screenshots.py` from the test data set of SASfit
(`examples/studio/data/SASfitTestData`), so they can be renewed after a change of the GUI:

```bash
python tools/studio_screenshots.py
```

`python tools/release.py` does this as one step of a release (tests, screenshots, HTML documentation, package), so
these pictures always show the current GUI. Four pictures need more preparation than the script does and are taken
by hand: the background tab and the data with a contribution subtracted ({doc}`models`), and the two pictures of the
plugin wizard ({doc}`plugins`). `BY_HAND` in the script says what each of them shows; take them again when that part
of the GUI has changed.

The code examples are the scripts in `examples/studio/` (`01_evaluate_functions.py` … `05_open_explorer.py`). They are
included into the pages from those files, so what you read is what runs; `tests/studio/test_examples.py` checks
that they are valid and, when the SASfit libraries are installed, runs them.
