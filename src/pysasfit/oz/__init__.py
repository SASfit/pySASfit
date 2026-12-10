"""pysasfit.oz -- Ornstein-Zernike toolkit (from pyOZgui).

Closures, iterative OZ solvers (Picard, Anderson, MDIIS, Biggs-Andrews, scipy,
SUNDIALS KINSOL), polydisperse / multicomponent structure factors and small-angle
scattering models, analytic references (MSA, RMSA, Robertus adhesive spheres,
Gazzillo), fitting, and a Qt GUI (``pysasfit-oz``, or the "Ornstein-Zernike" tab
of ``pysasfit-gui``).

The modules keep their pyOZgui names, e.g.::

    from pysasfit.oz import ozLib
    res = ozLib.solve(potential="HardSphere", phi=0.3, closure="Percus-Yevick")

Optional dependencies: ``pip install pysasfit[oz]``. The analytic references
(rmsaWrapper, oneYukawaWrapper, rfaWrapper, orpaWrapper) use the Python ports
of the SASfit plugins by default and need no compiled code. The stand-alone C
libraries (librmsa, liboneyukawa, liborpa, librfa; sources in ``extern/oz`` of
the repository) are an optional cross-check, see ``_clib.py``.
"""

__version__ = "0.1.0"
