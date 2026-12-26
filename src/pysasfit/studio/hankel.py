"""The Hankel transforms of pySASstudio live in :mod:`pysasfit.core.hankel`, where all tools use them. This name stays valid: it is
the same module object, so that settings made through either name hold everywhere."""

import sys

from ..core import hankel as _hankel

sys.modules[__name__] = _hankel
