#!/bin/bash
# Fetches the sources (about 400 MB) and builds the 18 maps in study/maps/built. Needs curl, unzip, Python with numpy and
# scipy, and R with sf, spdep and terra. The two census maps need a free Census key in CENSUS_API_KEY.
set -e; cd "$(dirname "${BASH_SOURCE[0]}")/.."; PY="${PYTHON:-python3}"
[ "$1" = built-only ] || { bash maps/fetch_files.sh; "$PY" maps/fetch_tables.py; }
mkdir -p maps/raw/x
for f in election ncovr oaxaca; do unzip -oq "maps/raw/geoda/$f.zip" -d maps/raw/x; done
for f in il ga az pa; do unzip -oq "maps/raw/shapes/${f}_tract.zip" -d "maps/raw/x/${f}_tract"; done
Rscript maps/shapes.R
"$PY" maps/build.py
