"""Start the pySASfit launcher without installing: python run_gui.py [datafile]"""

import os
import sys

try:
    import pysasfit  # noqa: F401
except ImportError:
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))

try:
    from pysasfit.studio.polyhedra import _mccooey_fetch
    _mccooey_fetch
except ImportError:
    print('fetch did not work')
from pysasfit.gui.launcher import main

if __name__ == "__main__":
    sys.exit(main())
