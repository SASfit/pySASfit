#!/bin/sh
# Build step2stl; run it from any MSYS2 shell, it uses /ucrt64 (override with PREFIX=/mingw64 etc.)
# Needs: pacman -S mingw-w64-ucrt-x86_64-opencascade mingw-w64-ucrt-x86_64-gcc
# Build step2stl in the MSYS2 UCRT64 shell (pacman -S mingw-w64-ucrt-x86_64-opencascade mingw-w64-ucrt-x86_64-gcc).
# Links every OpenCASCADE toolkit library that is installed, so it does not depend on how the toolkits are named
# in the OpenCASCADE version at hand.
set -e
PREFIX=${PREFIX:-/ucrt64}
cd "$(dirname "$0")"
LIBS=$(ls "$PREFIX"/lib/libTK*.dll.a "$PREFIX"/lib/libTK*.so "$PREFIX"/lib/*/libTK*.so 2>/dev/null \
       | sed -e 's#.*/lib\(TK[A-Za-z0-9_]*\)\..*#-l\1#' | sort -u | tr '\n' ' ')
INC=${OCC_INCLUDE:-$PREFIX/include/opencascade}
OUT=${1:-../step2stl}
CXX=${CXX:-$PREFIX/bin/g++}          # the compiler of the same prefix as the libraries (UCRT64 libs need the UCRT64 g++)
[ -x "$CXX" ] || CXX=g++
"$CXX" -O2 -std=c++17 step2stl.cpp -o "$OUT" -I"$INC" -L"$PREFIX/lib" $LIBS -Wl,--as-needed
echo "built $OUT"
