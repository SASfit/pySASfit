"""STEP reader "freecad": names from the assembly structure, placements of sub-assemblies, surfaces-only parts.
Runs only where FreeCAD's console program is found (FreeCADCmd; PYCADSAS_FREECAD or the usual places)."""
import os
import subprocess

import numpy as np
import pytest

from pysasfit.cad import io

FC = io._find_freecad()
pytestmark = pytest.mark.skipif(not (FC and os.path.isfile(FC)), reason="FreeCAD (FreeCADCmd) not found")

MAKE = r'''
import os, FreeCAD, Part, Import
doc = FreeCAD.newDocument("asm")
a = doc.addObject("Part::Feature", "Housing"); a.Label = "Housing"; a.Shape = Part.makeBox(10, 10, 10)
b = doc.addObject("Part::Feature", "Pin"); b.Label = "Pin"
b.Shape = Part.makeCylinder(1, 20, FreeCAD.Vector(5, 5, -5))
grp = doc.addObject("App::Part", "SubAssy"); grp.Label = "SubAssy"
c = doc.addObject("Part::Feature", "Ball"); c.Label = "Ball"; c.Shape = Part.makeSphere(2)
grp.addObject(c); grp.Placement = FreeCAD.Placement(FreeCAD.Vector(30, 0, 0), FreeCAD.Rotation())
d = doc.addObject("Part::Feature", "Skin"); d.Label = "Skin"
d.Shape = Part.makeBox(3, 3, 3, FreeCAD.Vector(50, 0, 0)).Shells[0]
doc.recompute()
Import.export([a, b, grp, d], OUT)
os._exit(0)
'''


def test_freecad_reader_names_and_placements(tmp_path):
    step = tmp_path / "asm.step"
    script = tmp_path / "make.py"
    script.write_text(f"OUT = {str(step)!r}\n" + MAKE)
    subprocess.run([FC, str(script)], capture_output=True, timeout=300, env=io._run_env(FC), cwd=tmp_path)
    assert step.is_file()
    V, T, ids, names = io.read_step_bodies(str(step), reader="freecad")
    assert names == ["Housing", "Pin", "Ball", "Skin (surfaces)"]
    box = {n: (V[np.unique(T[ids == k])].min(0), V[np.unique(T[ids == k])].max(0)) for k, n in enumerate(names)}
    np.testing.assert_allclose(box["Housing"][1], [10, 10, 10], atol=1e-6)
    np.testing.assert_allclose(box["Ball"][0], [28, -2, -2], atol=0.05)            # placement of the sub-assembly
    np.testing.assert_allclose(box["Skin (surfaces)"][0], [50, 0, 0], atol=1e-6)
