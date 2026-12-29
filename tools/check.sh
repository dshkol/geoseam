#!/bin/sh
# Every check of both packages, side by side: sh tools/check.sh
# Needs a Python with pytest, numpy, scipy, setuptools, and pip or uv (PYTHON=... to choose one), R with devtools, and a C++14 compiler.
# Everything is built in a temporary folder, away from the network. Logs are kept there if something fails.
cd "$(dirname "$0")/.." || exit 1
root=$PWD; t=$(mktemp -d) || exit 1; py=${PYTHON:-python3}

(cd "$t" && "$py" -B -m pytest -q -p no:cacheprovider "$root/core/tests") > "$t/core.log" 2>&1 & core=$!

install() {
  if "$py" -m pip --version > /dev/null 2>&1; then "$py" -m pip install -q --no-deps --no-index --no-build-isolation --target "$t/lib" "$t/python-src"
  else uv pip install -q --offline --python "$(command -v "$py")" --no-deps --no-build-isolation --target "$t/lib" "$t/python-src"; fi
}
(mkdir "$t/python-src" && git ls-files -co --exclude-standard python | tar cf - -T - | tar xf - --strip-components 1 -C "$t/python-src" && install &&
 cd "$t" && PYTHONPATH="$t/lib" "$py" -B -m pytest -q -p no:cacheprovider "$t/python-src/tests") > "$t/python.log" 2>&1 & python=$!

# Not in the background: a shell makes background jobs deaf to interrupts, and one of the tests interrupts a search.
(cd "$t" && R CMD build "$root/r" &&
 _R_CHECK_CRAN_INCOMING_=false _R_CHECK_FORCE_SUGGESTS_=false NOT_CRAN=true R CMD check --as-cran geoseam_*.tar.gz &&
 ! grep -E '^Status: .*(ERROR|WARNING|NOTE)' geoseam.Rcheck/00check.log) > "$t/r.log" 2>&1; r=$?

bad=0
wait "$core"; core=$?; wait "$python"; python=$?
for x in "core $core" "python $python" "r $r"; do
  name=${x% *}
  if [ "${x#* }" = 0 ]; then echo "$name: passed. $(grep -E 'passed|^Status' "$t/$name.log" | tail -1)"
  else echo "$name: FAILED, see $t/$name.log"; tail -15 "$t/$name.log"; bad=1; fi
done
[ $bad = 1 ] || rm -rf "$t"
exit $bad
