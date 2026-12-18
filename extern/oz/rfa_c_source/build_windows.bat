@echo off
REM Build librfa.dll for use by ../rfaWrapper.py, using the same
REM MinGW/GSL toolchain already used elsewhere in this project (e.g.
REM robertus_shs, or RMSA/Yukawa's own build_windows.bat). Run this
REM from an MSYS2 MinGW64 shell.
gcc -shared -O2 -o ..\librfa.dll rfa_piecewise.c -I. -lgsl -lgslcblas -lm
echo Done. librfa.dll written to ..\librfa.dll
