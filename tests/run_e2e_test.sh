#!/bin/bash
# End-to-end test: run the C port on the v1.5.1 reference cases ($GVEC_REF/<case>/{input,ref}) and compare with the
# stored Fortran outputs: same set of state files (so the same iteration count), state files within 1e-12, minimizer
# CSV within 1e-9 (runtime column skipped), filtered stdout identical.
# usage: run_e2e_test.sh [case...]   (default: see default_cases in tests/env.sh; E2E_CASES overrides)
T=$(cd "$(dirname "$0")" && pwd)
G=$(cd "$T/.." && pwd)
source "$T/env.sh"
PY=$GVEC_PY
EXE=${GVEC_C_EXE:-$GVEC_BUILD/gvec_c}
CASES=${*:-${E2E_CASES:-$(default_cases)}}
W=$GVEC_TMP/gvec_e2e_test
filt() {
  sed -E -e 's/Sys date : .*/Sys date : <date>/' -e 's/\[ *[0-9.]+ sec *\]/[ <t> sec ]/g' -e 's/took \[ *[0-9.]+ sec\]/took [ <t> sec]/' \
         -e 's/\[ *[0-9.]+ msec\/iteration/[ <t> msec\/iteration/' -e 's/[0-9]+\.[0-9]+E[-+][0-9]+,  [0-9.E+-]+, *$//' "$1" | \
  grep -vE 'GIT_BRANCH|CMAKE-OPTION|THIS IS AN OUTPUT OF THE GVEC OPTIONS|GVEC C PORT|GVEC DUMP LAYER|iterations: '
}
bad=0; n=0
for c in $CASES; do
  n=$((n+1)); R=$GVEC_REF/$c/ref; D=$W/$c
  rm -rf $D; mkdir -p $D; cp "$GVEC_REF/$c/input"/* $D/
  RS=""; [ -f $D/restart.dat ] && RS=restart.dat
  ( cd $D && OMP_NUM_THREADS=1 nice -n ${E2E_NICE:-19} $EXE parameter.ini $RS > stdout.txt 2>&1 ); rc=$?
  msg=""
  [ $rc -eq 0 ] || msg="$msg rc=$rc"
  ref_files=$(cd $R && ls *_State_*.dat logMinimizer_*.csv 2>/dev/null | grep -v '^restart' | sort)
  out_files=$(cd $D && ls *_State_*.dat logMinimizer_*.csv 2>/dev/null | sort)
  [ "$ref_files" == "$out_files" ] || msg="$msg file-set[ref: $(echo $ref_files) | c: $(echo $out_files)]"
  worst=""
  for f in $ref_files; do
    [ -f $D/$f ] || continue
    case $f in *.csv) tol=1e-9 ;; *) tol=1e-12 ;; esac
    r=$($PY $G/tools/compare.py $R/$f $D/$f --rtol $tol --atol 1e-14 2>&1)
    echo "$r" | head -1 | grep -q '^OK' || msg="$msg $f:$(echo "$r" | head -2 | tail -1)"
    worst="$worst $(echo "$r" | head -1 | grep -oE '[0-9.]+e[-+][0-9]+$')"
  done
  filt $R/stdout.txt > $D/f.log; filt $D/stdout.txt > $D/c.log
  nd=$(diff $D/f.log $D/c.log | grep -c '^[<>]')
  # a case with a file ROUNDING (e.g. coordinate map 20, see testcases/README.md) matches at rounding level: its states
  # and CSV must still be within the tolerances above, the printed log may differ in the last digits
  note=""
  if [ $nd -ne 0 ]; then
    if [ -f "$GVEC_REF/$c/ROUNDING" ]; then note=", log differs in the last digits on $nd lines (rounding-level case)"
    else msg="$msg stdout-diff=$nd lines"; fi
  fi
  if [ -z "$msg" ]; then echo "OK    $c  (max rel diff:$worst$note)"; else echo "FAIL  $c:$msg"; bad=$((bad+1)); fi
done
echo "e2e: $((n-bad)) of $n cases match the Fortran reference"
exit $bad
