#!/bin/bash
# Boozer transform of one reference state on the Fortran and the C pygvec backend; compare.
# usage: p6_boozer_case.sh <case> [which: f|c|both] [boozer cases, comma list]
# Environment: GVEC_C_LIB (default $GVEC_BUILD/libgvec_c.so); paths from tests/env.sh
T=$(cd "$(dirname "$0")" && pwd); G=$(dirname "$T")
source "$G/tests/env.sh"
C=${1:-$GVEC_CASE}; WHICH=${2:-both}; CASES=$3
W=$GVEC_TMP/gvec_p6/$C; mkdir -p $W
[ -f $W/parameter.ini ] || cp "$GVEC_REF/$C/ref"/* $W/
SF=$(ls $W/*_State_*.dat | grep -v restart | sort | tail -1)
PY=$GVEC_PY
export OMP_NUM_THREADS=1 GVEC_C_LIB=${GVEC_C_LIB:-$GVEC_BUILD/libgvec_c.so}
cd $W
if [ "$WHICH" != c ]; then
  s=$(date +%s); $PY $G/tests/p6_boozer_eval.py $W/parameter.ini $SF $W/f.npz $CASES > $W/f.log 2>&1
  echo "Fortran rc=$? $(( $(date +%s) - s )) s: $(tail -1 $W/f.log)"
fi
if [ "$WHICH" != f ]; then
  s=$(date +%s); PYTHONPATH=$G/python $PY -m gvec_cbackend $G/tests/p6_boozer_eval.py $W/parameter.ini $SF $W/c.npz $CASES > $W/c.log 2>&1
  echo "C rc=$? $(( $(date +%s) - s )) s: $(tail -1 $W/c.log)"
fi
[ "$WHICH" == both ] && $PY $G/tests/p4_cmp.py $W/f.npz $W/c.npz --rtol 1e-12
exit 0
