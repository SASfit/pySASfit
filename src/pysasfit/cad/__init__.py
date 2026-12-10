"""pyCADsas - SAS from CAD models (STL/STEP) via Wuttke's exact polyhedron form factor."""
from .polyhedron import Polyhedron
from .io import load, load_model, read_stl, read_step
from .bodies import Model, Body, Surface
from .formfactor import (amplitude, powder_average, intensity_1d, intensity_2d,
                         to_cm1, rotation_matrix, HAVE_NUMBA, set_backend, get_backend, backend_info)

__version__ = "0.1.0"
__all__ = ["Polyhedron", "Model", "Body", "Surface", "load", "load_model", "read_stl", "read_step", "amplitude",
           "powder_average",
           "intensity_1d", "intensity_2d", "to_cm1", "rotation_matrix", "HAVE_NUMBA", "set_backend", "get_backend",
           "backend_info"]
