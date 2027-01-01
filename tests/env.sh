# Common settings of the test and tool scripts (sourced, not run). Every value can be set from the environment, or in
# an optional file tests/env.local.sh (sourced first; for local defaults, not part of the repository).
#   GVEC_REF      reference cases <case>/{input,ref[,omp8]} (default: testcases/ of this tree)
#   GVEC_PY       Python with pygvec 1.5.1 (Fortran backend): ~/gvec_env/bin/python if present, else python3
#   GVEC_BUILD    CMake build directory of this tree (default ~/gvec_c_build)
#   GVEC_F_BUILD  serial Fortran GVEC v1.5.1 build with lib/libGVEC.a and include/ (unit-level comparison tests;
#                 default ~/gvec_v151/build_serial). The tests that need it are skipped when it is missing.
#   GVEC_TMP      scratch directory (default ${TMPDIR:-/tmp})
#   GVEC_CASE     the case used by the pygvec and Boozer tests (default axisNB_QH_nfp7)
#   PYGVEC_CASES  cases of the pygvec evaluation test (default $GVEC_CASE, plus ellipstell_lowres if present)
#   E2E_CASES     cases of the end-to-end test (default: every case in GVEC_REF with input/ and ref/)
_GVEC_TREE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
[ -f "$_GVEC_TREE/tests/env.local.sh" ] && source "$_GVEC_TREE/tests/env.local.sh"
: "${GVEC_REF:=$_GVEC_TREE/testcases}"
if [ -z "$GVEC_PY" ]; then
  if [ -x "$HOME/gvec_env/bin/python" ]; then GVEC_PY=$HOME/gvec_env/bin/python; else GVEC_PY=$(command -v python3); fi
fi
: "${GVEC_BUILD:=$HOME/gvec_c_build}"
: "${GVEC_F_BUILD:=$HOME/gvec_v151/build_serial}"
: "${GVEC_TMP:=${TMPDIR:-/tmp}}"
: "${GVEC_CASE:=axisNB_QH_nfp7}"
if [ -z "$PYGVEC_CASES" ]; then   # the default case, plus a coordinate map 1 case if the reference set has one
  PYGVEC_CASES=$GVEC_CASE; [ -d "$GVEC_REF/ellipstell_lowres" ] && PYGVEC_CASES="$PYGVEC_CASES ellipstell_lowres"
fi
export GVEC_REF GVEC_PY GVEC_BUILD GVEC_F_BUILD GVEC_TMP GVEC_CASE PYGVEC_CASES
# system BLAS/LAPACK/netCDF-Fortran used to link the Fortran test drivers (Debian/Ubuntu multiarch path by default)
: "${GVEC_SYSLIB:=/usr/lib/x86_64-linux-gnu}"
# exit code of a test that cannot run here (missing Fortran build or compiler); run_all.sh reports it as SKIP
GVEC_SKIP=77
need_fortran_build() {
  [ -f "$GVEC_F_BUILD/lib/libGVEC.a" ] || { echo "SKIP: no Fortran GVEC v1.5.1 build at GVEC_F_BUILD=$GVEC_F_BUILD"; exit $GVEC_SKIP; }
}
need_gfortran() { command -v gfortran > /dev/null || { echo "SKIP: gfortran not found"; exit $GVEC_SKIP; }; }
# default end-to-end cases: E2E_CASES, else every case in GVEC_REF with input/ and ref/
default_cases() {
  if [ -n "$E2E_CASES" ]; then echo "$E2E_CASES"
  else (cd "$GVEC_REF" && for d in */; do [ -d "$d/input" ] && [ -d "$d/ref" ] && printf '%s ' "${d%/}"; done); fi
}
