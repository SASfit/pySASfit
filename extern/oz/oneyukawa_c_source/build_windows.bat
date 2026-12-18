@echo off
REM Build liboneyukawa.dll for use by ../oneYukawaWrapper.py, using the
REM same MinGW toolchain already used elsewhere in this project (e.g.
REM robertus_shs, or the RMSA library's own build_windows.bat). Run
REM this from an MSYS2 MinGW64 shell.
REM
REM Unlike the RMSA library, this one needs no external dependency
REM (no GSL) -- everything (the Jenkins-Traub polynomial solver, the
REM FFT) is self-contained C in this same directory.
REM
REM Produces liboneyukawa.dll one level up (next to oneYukawaWrapper.py),
REM where the wrapper looks for it.
gcc -shared -O2 -o ..\liboneyukawa.dll 2Y_OneYukawa.c 2Y_cpoly.c 2Y_utility.c 2Y_PairCorrelation.c -I. -lm
echo Done. liboneyukawa.dll written to ..\liboneyukawa.dll
