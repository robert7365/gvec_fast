#!/bin/bash
# Boozer transform of the C backend against the Fortran pygvec on a reference state; everything must be bit-identical:
#  1. get_boozer (raw lambda/nu DOFs), get_boozer_angles, evaluate_boozer_list_tz_all, evaluate_sfl(sfl="boozer")
#     for the cases sc, cos, edge, nore (tests/p6_boozer_eval.py; the default case "def" with 1255 modes takes minutes
#     in Fortran: B_CASES=sc,cos,edge,nore,def,one runs all six)
#  2. 4000 random start points of the 2D Newton search for three bases (tests/p6_newton_stress.py)
#  3. error handling and object lifetime (tests/p6_boozer_errors.py): output identical
# usage: run_boozer_test.sh [case]   (default $GVEC_CASE). Library: GVEC_C_LIB (default $GVEC_BUILD/libgvec_c.so)
T=$(cd "$(dirname "$0")" && pwd); G=$(cd "$T/.." && pwd)
source "$T/env.sh"
C=${1:-$GVEC_CASE}
export GVEC_C_LIB=${GVEC_C_LIB:-$GVEC_BUILD/libgvec_c.so}
PY=$GVEC_PY
W=$GVEC_TMP/gvec_p6/$C
fails=0
bash $G/tools/p6_boozer_case.sh $C both ${B_CASES:-sc,cos,edge,nore} > $GVEC_TMP/gvec_p6_case.log 2>&1
out=$($PY $T/p6_cmp.py $W/f.npz $W/c.npz 2>&1); rc=$?
if [ $rc -eq 0 ] && echo "$out" | grep -qE ', 0 differ,'; then echo "OK    Boozer arrays: $(echo "$out" | head -1)"
else fails=$((fails+1)); echo "FAIL  Boozer arrays"; echo "$out" | head -12; fi
rm -f $W/sf.n
bash $G/tools/p6_stress.sh $C both 4000 > $GVEC_TMP/gvec_p6_stress.log 2>&1
if grep -q '^TOTAL differing values: 0$' $GVEC_TMP/gvec_p6_stress.log && ! grep -q DIFFERENT $GVEC_TMP/gvec_p6_stress.log; then
  echo "OK    Boozer angle search: $(grep -c 'bit-identical' $GVEC_TMP/gvec_p6_stress.log) DOF arrays and all angle results bit-identical"
else fails=$((fails+1)); echo "FAIL  Boozer angle search"; tail -15 $GVEC_TMP/gvec_p6_stress.log; fi
out=$(bash $G/tools/p6_errors.sh $C 2>&1)
if echo "$out" | grep -q '^IDENTICAL'; then echo "OK    Boozer error handling and lifetime: $(echo "$out" | grep '^IDENTICAL')"
else fails=$((fails+1)); echo "FAIL  Boozer error handling"; echo "$out" | head -12; fi
echo "boozer: $((3-fails)) of 3 checks pass"
exit $fails
