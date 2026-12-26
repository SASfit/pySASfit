"""pyPOREsas: porosity from the scattering invariant and from SANS contrast variation.

    from pysasfit.pore import Curve, Options, analyse
    curves = [Curve.load("air.dat", rho=0.0, background=0.0), Curve.load("d2o.dat", rho=6.36, background=0.0)]
    res = analyse(curves, Options(model="open"))
    print(res.report())

* :mod:`~pysasfit.pore.core`: invariants with Porod tail and flat background, open and closed porosity from a
  contrast series, error budget (statistics, Porod window, absolute scale), multiple-scattering estimate
* :mod:`~pysasfit.pore.msas`: correction of the curves for multiple scattering (patterns: :mod:`pysasfit.core.ms2d`)
* :mod:`~pysasfit.pore.openbeam`: single scattering from runs without beam stop, for a broadened direct beam
* :mod:`~pysasfit.pore.sesans`: SESANS data for the invariant below the first point and for tau, also from time-of-flight
  instruments, with the limited size of the detector
* :mod:`~pysasfit.pore.projection`: the fit behind it, one function for SESANS and the first points of the scattering curve
* :mod:`~pysasfit.pore.texture`: two-dimensional patterns of oriented pores
* :mod:`~pysasfit.pore.model3d`: partial structure factors and a representative 3D pore structure
* :mod:`~pysasfit.pore.analysis`: mercury intrusion, pore sizes and tortuosity of the 3D structure (PoreSpy, optional)
* :mod:`~pysasfit.pore.series`: series files (``.pores``), the example data and simulated series
* :mod:`~pysasfit.pore.gui`: the pyPOREsas window (``pysasfit-pore``, launcher tab)

Units: q in 1/nm, I in 1/cm, scattering length densities (SLD) in 1e10 cm^-2 (= 1e-6 Å^-2), lengths in nm.
"""

from .core import Curve, Invariant, Options, Result, analyse, d2o_sld, invariant, multiple_scattering
from .msas import single_scattering
from .openbeam import merge_runs, open_beam
from .series import (
    example_path,
    load_series,
    save_series,
    simulated_coarse_pores,
    simulated_cylinder,
    simulated_multiple_scattering,
    simulated_series,
    simulated_texture,
    simulated_texture_sesans,
    simulated_time_of_flight,
)
from .sesans import Sesans, SesansSet

__all__ = ["Curve", "Options", "Result", "Invariant", "analyse", "invariant", "multiple_scattering", "d2o_sld",
           "load_series", "save_series", "example_path", "simulated_series", "Sesans", "SesansSet", "single_scattering",
           "open_beam", "merge_runs",
           "simulated_multiple_scattering", "simulated_coarse_pores", "simulated_cylinder", "simulated_texture",
           "simulated_texture_sesans", "simulated_time_of_flight"]
