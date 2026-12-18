@echo off
REM Build liborpa.dll for use by ../orpaWrapper.py, using the same
REM MinGW/GSL toolchain already used elsewhere in this project. Run
REM this from an MSYS2 MinGW64 shell.
gcc -shared -O2 -o ..\liborpa.dll sw_nonlinear_orpa_core.c squarewell_common.c -I. -lgsl -lgslcblas -lm
echo Done. liborpa.dll written to ..\liborpa.dll
