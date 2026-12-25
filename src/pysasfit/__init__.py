"""pySASfit -- Python tools for small-angle scattering from the SASfit project.

Sub-packages
------------
core        shared infrastructure: data loading, instrumental resolution
            (Rician/Gaussian pinhole, slit), background models
sldprofile  direct Bayesian estimation of radial scattering-length-density
            profiles (Hansen 2016)
inversion   Fredholm inversion: size distributions and p(r) (EM, maxent,
            Tikhonov, Bayesian evidence, ...)
studio      the SASfit plugin functions (form factors, structure factors,
            size distributions) via ctypes, models and fitting (from SASstudio)
scout       pySASscout: model search -- proposes and ranks form factor, size
            distribution and structure factor for a measured curve
oz          Ornstein-Zernike solvers, closures, polydisperse structure
            factors and SAS models, with a Qt GUI (from pyOZgui)
sasred      SANS data reduction for SINQ SANS-I with exact error propagation,
            with a Qt GUI (pySASred)
morph       pySASmorph: representative 3D two-phase morphologies from SAS data
            (clipped Gaussian random fields, SAXSMorph method), with a Qt GUI
pore        pyPOREsas: open and closed porosity from the scattering invariant and
            SANS contrast variation, 3D pore structure, with a Qt GUI
atsas       pyATsas: the ATSAS programs (installed separately) from Python and
            as a launcher tab (Guinier, p(r), CRYSOL, DAMMIF, PRIMUS ...)
density     pyDENsity: electron-density maps with DENSS (installed separately),
            as a launcher tab
densitymulti pyDENSSmulti: 3D maps from several contrasts (SANS contrast
            variation, SANS + SAXS), own DENSS-type iteration, as a launcher tab
seb         pySEBpolymers: form factors of structures of linked sub-units
            (chains, rods, spheres, shells, ...; SEB / Svaneborg-Pedersen formalism)
cad         pyCADsas: SAS from CAD models (STL/STEP files): displays the model and
            computes I(q) and 2D patterns with Wuttke's exact polyhedron form factor
toolbox     pyTOOLbox, small helpful tools: HDF5 viewer (in the spirit of myHDF5)
            and metadata lister for the raw data files (formerly ``sasbox``)
gui         common Qt launcher (``pysasfit-gui``)

Sub-packages are imported lazily, so ``import pysasfit`` stays cheap and the
GUI dependencies are only needed for the GUIs.
"""

import importlib

__version__ = "0.2.0"

_SUBPACKAGES = ("core", "sldprofile", "inversion", "studio", "scout", "oz", "sasred", "morph", "toolbox", "atsas", "density", "densitymulti", "seb", "cad", "pore", "gui")

__all__ = list(_SUBPACKAGES)


def __getattr__(name):
    if name in _SUBPACKAGES:
        return importlib.import_module(f"{__name__}.{name}")
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
