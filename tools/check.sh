#!/bin/sh
# Every check of both packages, side by side: sh tools/check.sh
# Needs a C++ compiler, R with devtools, and a Python (PYTHON=... to choose one) with the packages listed under
# [build-system], dependencies and the group "test" in python/pyproject.toml, and with cmake.
# Everything is built in a temporary folder, away from the network. Logs are kept there if something fails.
cd "$(dirname "$0")/.." || exit 1
root=$PWD; t=$(mktemp -d) || exit 1; py=${PYTHON:-python3}

(cd "$t" && "$py" -B -m pytest -q -p no:cacheprovider "$root/core/tests") > "$t/core.log" 2>&1 & core=$!

# The package is built as others get it: the source archive first, then a wheel from that archive alone. The build system
# is called directly, so nothing is fetched, and the cmake and ninja of this Python are used if there are none elsewhere.
PATH=$PATH:$("$py" -c 'import sysconfig; print(sysconfig.get_path("scripts"))'); export PATH
missing=$("$py" -c '
import importlib.util, shutil, sys
names = "geopandas libpysal matplotlib nanobind numpy pandas pytest scikit_build_core scipy shapely".split()
gone = [n for n in names if importlib.util.find_spec(n) is None] + ["cmake"] * (shutil.which("cmake") is None)
print(*gone + ["Python 3.12 or later"] * (sys.version_info < (3, 12)), sep=", ")')
build() {
  if [ -n "$missing" ]; then echo "$py cannot build or test the Python package. Missing: $missing"; return 1; fi
  mkdir "$t/python-src" "$t/dist" "$t/sdist"
  git ls-files -co --exclude-standard python | while read -r f; do [ -f "$f" ] && echo "$f"; done | tar cf - -T - | tar xf - --strip-components 1 -C "$t/python-src"
  (cd "$t/python-src" && "$py" -c 'from scikit_build_core.build import build_sdist; build_sdist("../dist")') &&
  tar xzf "$t"/dist/*.tar.gz --strip-components 1 -C "$t/sdist" &&
  (cd "$t/sdist" && "$py" -c 'from scikit_build_core.build import build_wheel; build_wheel("../dist")') &&
  "$py" -m zipfile -e "$t"/dist/*.whl "$t/lib"
}
(build && cd "$t" && PYTHONPATH="$t/lib${PYTHONPATH:+:$PYTHONPATH}" "$py" -B -m pytest -q -rs -p no:cacheprovider "$t/python-src/tests") > "$t/python.log" 2>&1 & python=$!

# Not in the background: a shell makes background jobs deaf to interrupts, and one of the tests interrupts a search.
(cd "$t" && R CMD build "$root/r" &&
 _R_CHECK_CRAN_INCOMING_=false _R_CHECK_FORCE_SUGGESTS_=false NOT_CRAN=true R CMD check --as-cran geoseam_*.tar.gz &&
 ! grep -E '^Status: .*(ERROR|WARNING|NOTE)' geoseam.Rcheck/00check.log) > "$t/r.log" 2>&1; r=$?

bad=0
wait "$core"; core=$?; wait "$python"; python=$?
# Both packages as just built, on the same maps.
if [ "$python" = 0 ] && [ -d "$t/geoseam.Rcheck/geoseam" ]; then
  PYTHONPATH="$t/lib${PYTHONPATH:+:$PYTHONPATH}" R_LIBS="$t/geoseam.Rcheck${R_LIBS:+:$R_LIBS}" "$py" -B tools/against_r.py > "$t/both.log" 2>&1; both=$?
else echo "Not run, because one of the packages was not built or failed." > "$t/both.log"; both=1; fi
for x in "core $core" "python $python" "r $r" "both $both"; do
  name=${x% *}
  if [ "${x#* }" = 0 ]; then echo "$name: passed. $(grep -E 'passed|^Status|^All' "$t/$name.log" | tail -1)"
  else echo "$name: FAILED, see $t/$name.log"; tail -15 "$t/$name.log"; bad=1; fi
done
[ $bad = 1 ] || rm -rf "$t"
exit $bad
