"""pySASstudio plugin: Example plugin

Example of a multi-function plugin: a Gaussian coil and an Ornstein-Zernike structure factor. Copy it to sasstudio_<name>.py in ~/.pysasfit/studio_plugins, or let the plugin wizard (Plugins › New plugin…) write one.

Author:
Functions: ff_example_coil, sq_example_oz

Written by the pySASstudio plugin wizard on (template). Edit it freely; the wizard reads the description from
sasstudio_PLUGIN_NAME.wizard.json next to this file and warns before it overwrites a file edited by hand.
Location: a folder of pysasfit.studio.paths.python_plugin_dirs(), e.g. ~/.pysasfit/studio_plugins.
"""

import numpy as np

inf = np.inf

PLUGIN = {'name': 'PLUGIN_NAME', 'label': 'Example plugin', 'author': '', 'version': '0.1', 'references': []}
GROUP = 'menu:Python plugins/Example plugin'  # menu place: 'menu:Top/Sub'


def _shaped(value, x):
    """``value`` as a float array of the shape of ``x`` (a formula may not depend on x)."""
    x = np.asarray(x, float)
    return np.broadcast_to(np.asarray(value, float), np.broadcast(x, value).shape).astype(float)


def debye(u):
    """2 (exp(-u) + u - 1) / u^2 with u = (q Rg)^2: Gaussian coil, 1 at u = 0."""
    u = np.asarray(u, float)
    small = np.abs(u) < 1e-4
    us = np.where(small, 1.0, u)
    return np.where(small, 1.0 - u / 3.0 + u**2 / 12.0, 2.0 * (np.expm1(-us) + us) / us**2)


# ----------------------------------------------------------------------------------------------------
# ff_example_coil: Gaussian coil (example) (form factor)
PARAMETERS_ff_example_coil = [  # (name, meaning, default, (lower, upper), unit) of p[0], p[1], ...
    ('I0', 'forward scattering', 1.0, (0.0, inf), 'cm^-1'),
    ('Rg', 'radius of gyration', 10.0, (0.0, inf), 'nm'),
]


def ff_example_coil(q, p):
    """P(q) of Gaussian coil (example). Debye function"""
    I0, Rg = (p[0], p[1])
    return _shaped(I0*debye((q*Rg)**2), q)


ff_example_coil.vectorized = True


# ----------------------------------------------------------------------------------------------------
# sq_example_oz: Ornstein-Zernike (example) (structure factor)
PARAMETERS_sq_example_oz = [  # (name, meaning, default, (lower, upper), unit) of p[0], p[1], ...
    ('S0', 'S(0)', 2.0, (0.0, inf), ''),
    ('xi', 'correlation length', 3.0, (0.0, inf), 'nm'),
]


def sq_example_oz(q, p):
    """S(q) of Ornstein-Zernike (example)."""
    S0, xi = (p[0], p[1])
    return _shaped(1 + (S0 - 1)/(1 + (q*xi)**2), q)


sq_example_oz.vectorized = True


FUNCTIONS = [
    {
        "name": 'ff_example_coil',
        "label": 'Gaussian coil (example)',
        "brief": 'Debye function',
        "parameters": PARAMETERS_ff_example_coil,
        "intensity": ff_example_coil,
        "amplitude": None,
        "volume": None,
    },
    {
        "name": 'sq_example_oz',
        "label": 'Ornstein-Zernike (example)',
        "brief": '',
        "parameters": PARAMETERS_sq_example_oz,
        "intensity": sq_example_oz,
        "amplitude": None,
        "volume": None,
    },
]
