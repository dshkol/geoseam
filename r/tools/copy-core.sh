#!/bin/sh
# Copies the C++ core from ../src into the package, which must build alone. Run after every change to the core.
cd "$(dirname "$0")/.." && cp ../src/*.h ../src/*.cpp src/
