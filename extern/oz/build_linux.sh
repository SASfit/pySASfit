#!/bin/sh
# Build the OZ helper libraries for Linux/macOS next to the wrapper modules in
# src/pysasfit/oz (where rmsaWrapper.py & co. look for them). Needs gcc and GSL
# (Debian/Ubuntu: apt install libgsl-dev). Windows: see the build_windows.bat files.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=$(cd "$HERE/../../src/pysasfit/oz" && pwd)
EXT=so; [ "$(uname)" = "Darwin" ] && EXT=dylib
cd "$HERE/rmsa_c_source" && gcc -shared -fPIC -O2 -o "$OUT/librmsa.$EXT" rmsa.c polyroots.c rmsa_physical.c -I. -lgsl -lgslcblas -lm
cd "$HERE/oneyukawa_c_source" && gcc -shared -fPIC -O2 -w -o "$OUT/liboneyukawa.$EXT" 2Y_OneYukawa.c 2Y_cpoly.c 2Y_utility.c 2Y_PairCorrelation.c -I. -lm
cd "$HERE/orpa_c_source" && gcc -shared -fPIC -O2 -o "$OUT/liborpa.$EXT" sw_nonlinear_orpa_core.c squarewell_common.c -I. -lgsl -lgslcblas -lm
cd "$HERE/rfa_c_source" && gcc -shared -fPIC -O2 -o "$OUT/librfa.$EXT" rfa_piecewise.c -I. -lgsl -lgslcblas -lm
echo "built lib{rmsa,oneyukawa,orpa,rfa}.$EXT in $OUT"
