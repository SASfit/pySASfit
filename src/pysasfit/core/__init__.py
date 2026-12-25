"""Shared infrastructure for all pysasfit tools.

io          ``load_data`` -- q, I, sigma [, dq] text files (pyOZgui ``loadCurve`` conventions)
resolution  pinhole resolution with Rician (default) or Gaussian kernel -- the same
            operator as pyOZgui -- plus slit smearing and user matrices; PointResolution:
            the same kernel on a q grid that follows its width
background  constant, power-law, Ornstein-Zernike and user-function backgrounds,
            linear or nonlinear parameters
"""

from . import background, io, resolution
from .background import Background, BackgroundTerm, Constant, FunctionTerm, OrnsteinZernike, PowerLaw
from .io import load_data
from .resolution import (
    GaussianResolution,
    MatrixResolution,
    NoResolution,
    PointResolution,
    Resolution,
    RicianResolution,
    SlitResolution,
)

__all__ = [
    "io",
    "resolution",
    "background",
    "load_data",
    "Resolution",
    "PointResolution",
    "RicianResolution",
    "GaussianResolution",
    "SlitResolution",
    "MatrixResolution",
    "NoResolution",
    "Background",
    "BackgroundTerm",
    "Constant",
    "PowerLaw",
    "OrnsteinZernike",
    "FunctionTerm",
]
