#!/bin/sh
# Builds the solver: sh src/build.sh [output file]. Needs a C++17 compiler and zlib. macOS and Linux.
cd "$(dirname "$0")" || exit 1
CXX="${CXX:-c++}"; OUT="${1:-geoseam}"
case "$(uname -m)" in arm64|aarch64) N="-mcpu=native";; *) N="-march=native";; esac
F="-std=c++17 -O3 -ffast-math -fno-finite-math-only -Wall"
$CXX $F $N -o "$OUT" main.cpp -lz 2>/dev/null || $CXX $F -o "$OUT" main.cpp -lz
