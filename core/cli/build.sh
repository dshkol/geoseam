#!/bin/sh
# Builds the command line: sh core/cli/build.sh [output file]. Needs a C++14 compiler and zlib. macOS and Linux.
cd "$(dirname "$0")" || exit 1
"${CXX:-c++}" -std=c++14 -O2 -Wall -pthread -o "${1:-geoseam}" main.cpp ../src/geoseam.cpp -lz
