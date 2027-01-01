#!/bin/bash
# Run all C-port tests against the Fortran v1.5.1 references. Exit code = number of failed groups.
# Paths and defaults: tests/env.sh (GVEC_BUILD, GVEC_REF, GVEC_PY, GVEC_F_BUILD, ...). Groups that need something that
# is not available here (the Fortran GVEC build for the unit-level comparisons, gfortran) are reported as SKIP.
T=$(cd "$(dirname "$0")" && pwd)
G=$(cd "$T/.." && pwd)
source "$T/env.sh"
fails=0; skips=0
run() {
  name=$1; shift
  out=$("$@" 2>&1); rc=$?
  summary=$(echo "$out" | grep -E 'dumps within' | tail -1); [ -n "$summary" ] || summary=$(echo "$out" | tail -1)
  if [ $rc -eq 0 ]; then echo "PASS  $name: $summary"
  elif [ $rc -eq $GVEC_SKIP ]; then skips=$((skips+1)); echo "SKIP  $name: $(echo "$out" | grep -m1 '^SKIP' | cut -c7-)"
  else fails=$((fails+1)); echo "FAIL  $name"; echo "$out" | tail -15; fi
}
# The build directory must be configured from this source tree (cmake refuses a cache from another copy of the project)
# and with GVEC_FAST_GEMM=OFF (the default): the bit-identity tests need the exact build.
BUILD=$GVEC_BUILD
export GVEC_C_EXE=$BUILD/gvec_c GVEC_C_LIB=$BUILD/libgvec_c.so
echo "=== build (cmake, $BUILD); reference cases: $GVEC_REF"
cmake -S "$G" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release -DGVEC_FAST_GEMM=OFF > "$GVEC_TMP/gvec_c_cmake.log" 2>&1 && \
  cmake --build "$BUILD" -j4 > "$GVEC_TMP/gvec_c_build.log" 2>&1 && echo "PASS  build" || { echo "FAIL  build"; tail -20 "$GVEC_TMP/gvec_c_build.log"; fails=$((fails+1)); }
run "number formatting vs gfortran"            bash "$T/run_fmt_test.sh"
run "parameter parser replay (all cases)"      bash "$T/run_readin_test.sh"
run "parameter parser edge cases vs Fortran"   bash "$T/run_edge_test.sh"
run "state file round trip"                    bash "$T/run_state_test.sh" 1
run "minimizer CSV rewrite"                    bash "$T/run_csv_test.sh"
run "netCDF reader vs Fortran and python"      bash "$T/run_nc_test.sh"
run "radial grid/basis vs Fortran"             bash "$T/run_sbase_test.sh"
run "Fourier/tensor basis vs Fortran"          bash "$T/run_fbase_test.sh"
run "radial profiles vs Fortran"               bash "$T/run_profiles_test.sh"
run "coordinate maps 1, 20, 21 vs Fortran"     bash "$T/run_hmap_test.sh"
run "end-to-end runs vs Fortran reference"     bash "$T/run_e2e_test.sh"
run "pygvec C backend vs Fortran backend"      bash "$T/run_pygvec_test.sh"
run "Boozer transform vs Fortran backend"      bash "$T/run_boozer_test.sh"
[ -d "$GVEC_REF/ellipstell_lowres" ] && run "Boozer transform, coordinate map 1"      bash "$T/run_boozer_test.sh" ellipstell_lowres
echo "=== $fails failed group(s), $skips skipped"
exit $fails
