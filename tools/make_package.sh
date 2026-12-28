#!/bin/bash
# Assemble the stand-alone package "gvec_fast" (C backend for pygvec) from this source tree.
# usage: make_package.sh <destination dir>
# The package contains the C sources, the Python backend, install.sh, run_fast.sh, README.md and a self-test case with
# reference output of Fortran GVEC v1.5.1 (the pygvec-level expected values are produced here with the Fortran backend
# of the installed pygvec).
# Environment (defaults in tests/env.sh):
#   GVEC_PY               Python with pygvec 1.5.1 (Fortran backend)
#   GVEC_SELFTEST_CASE    case directory with input/ and ref/ shipped as the self-test (default $GVEC_REF/$GVEC_CASE)
#   REUSE_EXPECTED        existing package directory whose expected values are copied instead of recomputed
set -e
G=$(cd "$(dirname "$0")/.." && pwd)
source "$G/tests/env.sh"
D=$1; [ -n "$D" ] || { echo "usage: make_package.sh <destination dir>"; exit 2; }
PY=$GVEC_PY
R=${GVEC_SELFTEST_CASE:-$GVEC_REF/$GVEC_CASE}
[ -d "$R/input" ] && [ -d "$R/ref" ] || { echo "self-test case not found: $R (needs input/ and ref/)"; exit 1; }
mkdir -p "$D/src" "$D/python/gvec_cbackend" "$D/selftest/case/input" "$D/selftest/case/ref"
cp "$G"/src/*.c "$G"/src/*.h "$D/src/"
cp "$G"/python/gvec_cbackend/{__init__,__main__,hook}.py "$D/python/gvec_cbackend/"
cp "$G"/package/python/sitecustomize.py "$D/python/"
# the development fall-back ~/gvec_c_build must not exist in the package (it could pick up a stale library)
sed -i -e '/Path.home() \/ "gvec_c_build" \/ "libgvec_c.so",/d' \
       -e 's#The library is found via ``GVEC_C_LIB`` or ``~/gvec_c_build/libgvec_c.so``.#The library is found via ``GVEC_C_LIB`` or in the ``lib`` directory of the package.#' \
       "$D/python/gvec_cbackend/__init__.py"
grep -q 'gvec_c_build' "$D/python/gvec_cbackend/__init__.py" && { echo "ERROR: gvec_c_build still referenced in the packaged backend"; exit 1; }
cp "$G"/package/{CMakeLists.txt,install.sh,run_fast.sh,README.md} "$D/"
cp "$G"/package/gitignore "$D/.gitignore"
cp "$G"/package/check_backend.py "$G"/package/select_demo.py "$D/"
[ -f "$G/package/FAST_MODE.md" ] && cp "$G/package/FAST_MODE.md" "$D/"     # project usage guide (development tree only)
cp "$G"/package/selftest/{selftest.sh,compare_outputs.py,py_check.py,py_run.py,mp_check.py} "$D/selftest/"
cp "$G/LICENSE-GVEC.txt" "$D/LICENSE-GVEC.txt" 2>/dev/null || cp "$G/upstream_v151/LICENSE.txt" "$D/LICENSE-GVEC.txt"
[ -f "$G/LICENSE" ] && cp "$G/LICENSE" "$D/LICENSE"
cp "$R"/input/* "$D/selftest/case/input/"
cp "$R"/ref/parameter.ini "$D/selftest/case/ref/"
cp "$R"/ref/*.nc "$D/selftest/case/ref/" 2>/dev/null || true
for f in "$R"/ref/*_State_*.dat "$R"/ref/logMinimizer_*.csv; do
  case $(basename "$f") in restart*) ;; *) cp "$f" "$D/selftest/case/ref/" ;; esac
done
# normalise line endings and permissions
find "$D" -type f \( -name '*.sh' -o -name '*.py' -o -name '*.c' -o -name '*.h' -o -name '*.txt' -o -name '*.md' -o -name '*.ini' -o -name 'CMakeLists.txt' \) -exec sed -i 's/\r$//' {} +
chmod +x "$D"/*.sh "$D"/selftest/*.sh
# expected values from the Fortran backend (pygvec default); REUSE_EXPECTED=<existing package dir> copies them instead
# of recomputing (they do not depend on the destination, only on the self-test case)
if [ -n "$REUSE_EXPECTED" ] && [ -f "$REUSE_EXPECTED/selftest/case/expected.json" ] && [ -d "$REUSE_EXPECTED/selftest/case/ref_py" ]; then
  echo "== reusing expected values from $REUSE_EXPECTED"
  [ "$(cd "$REUSE_EXPECTED" && pwd)" == "$(cd "$D" && pwd)" ] || { cp "$REUSE_EXPECTED/selftest/case/expected.json" "$D/selftest/case/"; rm -rf "$D/selftest/case/ref_py"; cp -r "$REUSE_EXPECTED/selftest/case/ref_py" "$D/selftest/case/"; }
else
  W=$(mktemp -d)
  echo "== expected values with the Fortran backend"
  OMP_NUM_THREADS=1 $PY "$D/selftest/py_check.py" "$D/selftest/case" "$W" --make-expected
  OMP_NUM_THREADS=1 $PY "$D/selftest/py_run.py" "$D/selftest/case" "$W" --make-expected
  rm -rf "$W"
fi
# version stamp: assembly date and a hash of the C and Python sources (identical sources give the same hash)
SH=$(cd "$D" && cat src/*.c src/*.h python/gvec_cbackend/*.py | md5sum | cut -c1-12)
printf 'gvec_fast\nassembled: %s\nsource hash: %s\nself-test case: %s\n' "$(date '+%Y-%m-%d %H:%M')" "$SH" "$(basename "$R")" > "$D/VERSION"
echo "package assembled in $D ($(du -sh "$D" | cut -f1)), source hash $SH"
