"""Text files are written with an explicit encoding, and data files are read whatever their encoding is.

Without an encoding Python takes the code page of the computer. On Windows (cp1252) it has no σ, φ or ⁻¹: writing such a text
fails there, but not on Linux, where the code page is UTF-8. The sources are read here, so the mistake shows on every system."""
import ast
import os

import numpy as np
import pytest

import pysasfit
from pysasfit.core.io import load_data
from pysasfit.core.sesans_io import is_sesans_file, load_sesans

ROOT = os.path.dirname(os.path.abspath(pysasfit.__file__))


def _files():
    for folder, dirs, files in os.walk(ROOT):
        dirs[:] = [d for d in dirs if d not in ("__pycache__", "help_html", "headers")]
        for f in sorted(files):
            if f.endswith(".py") and f[:-3].isidentifier():     # not explorer-1.py, a copy made by the file synchronisation
                yield os.path.relpath(os.path.join(folder, f), ROOT).replace(os.sep, "/")


def _mode(call, position):
    """The mode of an ``open`` call (None: not a constant)."""
    for k in call.keywords:
        if k.arg == "mode":
            return k.value.value if isinstance(k.value, ast.Constant) else None
    if len(call.args) > position:
        a = call.args[position]
        return a.value if isinstance(a, ast.Constant) and isinstance(a.value, str) else None
    return "r"


def text_files_without_encoding(source):
    """(line, call) of every text file that is opened for writing without an encoding."""
    out = []
    for n in ast.walk(ast.parse(source)):
        if not isinstance(n, ast.Call) or any(k.arg in ("encoding", None) for k in n.keywords):
            continue
        method = isinstance(n.func, ast.Attribute)
        name = n.func.attr if method else getattr(n.func, "id", "")
        if name == "open":
            owner = ast.unparse(n.func.value) if method else ""
            mode = _mode(n, 0 if method and owner not in ("io", "codecs") else 1)
            bad = mode is not None and "b" not in mode and any(c in mode for c in "wax+")
        elif name in ("NamedTemporaryFile", "TemporaryFile"):
            mode = _mode(n, 0)
            bad = mode not in (None, "r") and "b" not in mode
        elif name == "write_text":
            bad = len(n.args) < 2
        else:
            bad = name in ("savetxt", "FileHandler")
        if bad:
            out.append((n.lineno, ast.unparse(n)[:80]))
    return out


def test_the_check_finds_the_mistake():
    bad = ["open(p, 'w')", "p.open('w')", "open(p, mode='a')", "np.savetxt(p, a, header=h)", "p.write_text(t)",
           "NamedTemporaryFile('w', suffix='.txt')"]  # fmt: skip
    good = ["open(p)", "open(p, 'wb')", "p.open('rb')", "open(p, 'w', encoding='utf-8')", "np.savetxt(p, a, encoding='utf-8')",
            "p.write_text(t, encoding='utf-8')", "p.write_text(t, 'utf-8')", "NamedTemporaryFile(suffix='.txt')",
            "zipfile.ZipFile(p, 'w')", "h5py.File(p, 'w')"]  # fmt: skip
    assert all(text_files_without_encoding(s) for s in bad)
    assert not any(text_files_without_encoding(s) for s in good)


def test_text_files_have_an_encoding():
    found, n = [], 0
    for n, file in enumerate(_files(), 1):
        with open(os.path.join(ROOT, file), encoding="utf-8") as fh:
            found += [f"{file}, line {i}: {call}" for i, call in text_files_without_encoding(fh.read())]
    assert n > 100 and not found, "\n" + "\n".join(found)


@pytest.mark.parametrize("encoding", ["utf-8", "utf-8-sig", "cp1252", "utf-16"])
def test_units_in_every_encoding(tmp_path, encoding):
    """µm in the titles of a SESANS file; before, it was understood in the code page of the computer only."""
    text = "Thickness [cm]: 0.2\r\nspin echo length [µm]\twavelength [Å]\tpolarisation\terror polarisation\r\n"
    p = tmp_path / "a.ses"
    p.write_bytes((text + "1\t5\t0.9\t0.01\r\n2\t5\t0.8\t0.01\r\n").encode(encoding))
    d = load_sesans(p, length_unit="nm")
    np.testing.assert_allclose(d.delta, [1000, 2000])
    np.testing.assert_allclose(d.wavelength, 0.5)
    assert is_sesans_file(p)


@pytest.mark.parametrize("encoding", ["utf-8", "utf-8-sig", "cp1252", "utf-16"])
def test_no_data_point_is_lost(tmp_path, encoding):
    """A byte order mark in front of the first number made its line unreadable."""
    p = tmp_path / "a.dat"
    p.write_bytes("0.1 3 0.1\r\n0.2 2 0.1\r\n# q in Å\r\n0.3 1 0.1\r\n".encode(encoding))
    np.testing.assert_allclose(load_data(p)[0], [0.1, 0.2, 0.3])
