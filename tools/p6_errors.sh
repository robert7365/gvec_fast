#!/bin/bash
# Boozer error paths and lifetime on both backends; the printed lines must be identical. usage: p6_errors.sh [case]
# Environment: GVEC_C_LIB (default $GVEC_BUILD/libgvec_c.so); paths from tests/env.sh
T=$(cd "$(dirname "$0")" && pwd); G=$(dirname "$T")
source "$G/tests/env.sh"
C=${1:-$GVEC_CASE}
W=$GVEC_TMP/gvec_p6/$C; mkdir -p $W
[ -f $W/parameter.ini ] || cp "$GVEC_REF/$C/ref"/* $W/
SF=$(ls $W/*_State_*.dat | grep -v restart | sort | tail -1)
PY=$GVEC_PY
export OMP_NUM_THREADS=1 GVEC_C_LIB=${GVEC_C_LIB:-$GVEC_BUILD/libgvec_c.so}
cd $W
$PY $G/tests/p6_boozer_errors.py $W/parameter.ini $SF > $W/err_f.txt 2> $W/err_f.log; echo "Fortran rc=$?"
PYTHONPATH=$G/python $PY -m gvec_cbackend $G/tests/p6_boozer_errors.py $W/parameter.ini $SF > $W/err_c.txt 2> $W/err_c.log; echo "C rc=$?"
if diff $W/err_f.txt $W/err_c.txt > $W/err.diff; then echo "IDENTICAL ($(wc -l < $W/err_f.txt) lines)"; else echo "DIFFERENT:"; cat $W/err.diff; fi
echo "---- C output"; cat $W/err_c.txt
