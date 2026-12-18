@echo off
REM Build librmsa.dll for use by ../rmsaWrapper.py, using the same
REM MinGW/GSL toolchain already used elsewhere in this project (e.g.
REM robertus_shs). Run this from an MSYS2 MinGW64 shell (or adjust
REM paths/compiler name for whatever toolchain you use for the other
REM C plugins in this repo).
REM
REM Produces librmsa.dll one level up (next to rmsaWrapper.py), where
REM the wrapper looks for it.
gcc -shared -O2 -o ..\librmsa.dll rmsa.c polyroots.c rmsa_physical.c -I. -lgsl -lgslcblas -lm
echo Done. librmsa.dll written to ..\librmsa.dll
