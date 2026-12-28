#!/bin/bash
# Newton stress test of the Boozer angle search, Fortran and/or C. usage: p6_stress.sh <case> [f|c|both] [npoints]
# Environment: GVEC_C_LIB (default $GVEC_BUILD/libgvec_c.so); paths from tests/env.sh
T=$(cd "$(dirname "$0")" && pwd); G=$(dirname "$T")
source "$G/tests/env.sh"
C=${1:-$GVEC_CASE}; WHICH=${2:-both}; N=${3:-4000}
W=$GVEC_TMP/gvec_p6/$C; mkdir -p $W
[ -f $W/parameter.ini ] || cp "$GVEC_REF/$C/ref"/* $W/
SF=$(ls $W/*_State_*.dat | grep -v restart | sort | tail -1)
PY=$GVEC_PY
export OMP_NUM_THREADS=1 GVEC_C_LIB=${GVEC_C_LIB:-$GVEC_BUILD/libgvec_c.so}
cd $W
[ "$WHICH" != c ] && [ ! -f $W/sf.npz -o "$N" != "$(cat $W/sf.n 2>/dev/null)" ] && { $PY $G/tests/p6_newton_stress.py $W/parameter.ini $SF $W/sf.npz $N > $W/sf.log 2>&1; echo $N > $W/sf.n; tail -1 $W/sf.log; }
[ "$WHICH" != f ] && { PYTHONPATH=$G/python $PY -m gvec_cbackend $G/tests/p6_newton_stress.py $W/parameter.ini $SF $W/sc.npz $N > $W/sc.log 2>&1; tail -1 $W/sc.log; }
[ "$WHICH" == both ] || [ "$WHICH" == c ] && $PY $G/tests/p6_newton_cmp.py $W/sf.npz $W/sc.npz
exit 0
