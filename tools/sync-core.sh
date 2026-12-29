#!/bin/sh
# The R and Python packages must each build alone, so each holds a copy of the C++ in core/src.
#   sh tools/sync-core.sh           copies core/src into r/ and python/; run it after every change to core/
#   sh tools/sync-core.sh --check   changes nothing; fails and lists the differences if a copy is out of date
cd "$(dirname "$0")/.." || exit 1
if [ "$1" = --check ]; then
  t=$(mktemp -d) || exit 1; trap 'rm -rf "$t"' EXIT
  mkdir "$t/r"; cp r/src/*.h r/src/*.cpp "$t/r/"; rm -f "$t/r/glue.cpp" "$t/r/RcppExports.cpp"
  ok=0
  diff -r core/src "$t/r" || ok=1
  diff -r core/src python/core/src || ok=1
  [ $ok = 0 ] || echo "A copy differs from core/src. Run: sh tools/sync-core.sh"
  exit $ok
fi
for f in r/src/*.h r/src/*.cpp; do
  case "$f" in */glue.cpp|*/RcppExports.cpp) ;; *) rm -f "$f" ;; esac
done
cp core/src/*.h core/src/*.cpp r/src/
rm -rf python/core; mkdir -p python/core/src
cp core/src/*.h core/src/*.cpp python/core/src/
