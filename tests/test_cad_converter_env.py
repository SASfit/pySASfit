"""The step2stl converter finds the MinGW OpenCASCADE DLLs from any Python (MSYS2, pixi, conda)."""
import os
import sys

from pysasfit.cad import io as cio


def _occt_dir(root, sub="ucrt64"):
    d = root / sub / "bin"
    d.mkdir(parents=True)
    (d / cio._MINGW_OCCT_MARK).write_bytes(b"")
    return str(d)


def test_msys2_dll_folder_is_found_from_another_python(tmp_path, monkeypatch):
    msys = tmp_path / "msys64"
    found = _occt_dir(msys)
    (msys / "mingw64" / "bin").mkdir(parents=True)                  # no OpenCASCADE there: not added
    monkeypatch.setattr(cio, "_MSYS2_ROOTS", (str(msys),))
    monkeypatch.setattr(sys, "base_prefix", str(tmp_path / "pixi_env"))  # a non-MSYS2 Python
    monkeypatch.delenv("MSYSTEM_PREFIX", raising=False)
    monkeypatch.delenv("PYCADSAS_STEP_DLL_PATH", raising=False)
    exe = tmp_path / "cad" / "step2stl.exe"
    exe.parent.mkdir()
    exe.write_bytes(b"")
    dirs = cio._converter_dll_dirs(str(exe))
    assert dirs == [str(exe.parent), found]
    env = cio._run_env(str(exe), own_dlls=True)
    assert env["PATH"].split(os.pathsep)[:2] == dirs


def test_explicit_dll_path_and_msys2_python(tmp_path, monkeypatch):
    extra = tmp_path / "occt"
    extra.mkdir()
    prefix = tmp_path / "ucrt64"
    (prefix / "bin").mkdir(parents=True)
    (prefix / "bin" / cio._MINGW_OCCT_MARK).write_bytes(b"")
    monkeypatch.setattr(cio, "_MSYS2_ROOTS", ())
    monkeypatch.setattr(sys, "base_prefix", str(prefix))                # MSYS2's own Python
    monkeypatch.setenv("PYCADSAS_STEP_DLL_PATH", f'"{extra}"')
    dirs = cio._converter_dll_dirs(str(tmp_path / "step2stl.exe"))
    assert dirs == [str(tmp_path), str(extra), str(prefix / "bin")]


def test_no_error_dialogs_is_harmless():
    with cio._NoErrorDialogs() as guard:
        pass
    assert guard is not None
    assert "PYCADSAS_STEP_DLL_PATH" in cio._explain(0xC0000135)
