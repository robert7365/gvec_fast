#!/bin/bash
# Evaluate one reference state with the Fortran and the C pygvec backend and compare.
# usage: p4_eval_case.sh <case> [p4_cmp.py options]      (last *_State_*.dat in $GVEC_REF/<case>/ref; GVEC_C_LIB chooses
#                                                          the library; paths from tests/env.sh)
G=$(cd "$(dirname "$0")/.." && pwd)
source "$G/tests/env.sh"
C=${1:-$GVEC_CASE}
W=$GVEC_TMP/gvec_p4/$C; rm -rf $W; mkdir -p $W
cp "$GVEC_REF/$C/ref"/* $W/
SF=$(ls $W/*_State_*.dat | grep -v restart | sort | tail -1)
PY=$GVEC_PY
export OMP_NUM_THREADS=1 PYTHONPATH=$G/python
cd $W
nice -n 19 $PY $G/tests/p4_eval.py $W/parameter.ini $SF $W/f.npz > $W/f.log 2>&1; echo "Fortran rc=$? $(tail -1 $W/f.log)"
nice -n 19 $PY -m gvec_cbackend $G/tests/p4_eval.py $W/parameter.ini $SF $W/c.npz > $W/c.log 2>&1; echo "C rc=$? $(tail -1 $W/c.log)"
$PY $G/tests/p4_cmp.py $W/f.npz $W/c.npz ${@:2}
