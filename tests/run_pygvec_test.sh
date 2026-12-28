#!/bin/bash
# pygvec C backend vs the installed pygvec (Fortran _libpygvec.so) on the same states:
#  - every gvec.lib._state primitive and the project quantities (tests/p4_eval.py), required within 1e-12
#  - error handling: exception types/messages and recovery identical (tests/p4_errors.py)
# usage: run_pygvec_test.sh [case...]   (default $PYGVEC_CASES, see tests/env.sh)
T=$(cd "$(dirname "$0")" && pwd)
G=$(cd "$T/.." && pwd)
source "$T/env.sh"
PY=$GVEC_PY
export OMP_NUM_THREADS=1 PYTHONPATH=$G/python
fails=0; n=0
for c in ${@:-$PYGVEC_CASES}; do
  n=$((n+1))
  out=$(bash $G/tools/p4_eval_case.sh $c --rtol 1e-12 2>&1); rc=$?
  line=$(echo "$out" | grep -E '^[0-9]+ arrays:')
  if [ $rc -eq 0 ]; then echo "OK    $c: $line"; else fails=$((fails+1)); echo "FAIL  $c"; echo "$out" | tail -12; fi
done
W=$GVEC_TMP/gvec_p4err; rm -rf $W; mkdir -p $W
$PY $T/p4_errors.py $W/f "$GVEC_REF/$GVEC_CASE/ref" > $W/f.txt 2> $W/f.err
$PY -m gvec_cbackend $T/p4_errors.py $W/c "$GVEC_REF/$GVEC_CASE/ref" > $W/c.txt 2> $W/c.err
n=$((n+1))
if diff -q $W/f.txt $W/c.txt > /dev/null && diff -q $W/f.err $W/c.err > /dev/null && [ -s $W/c.txt ]; then
  echo "OK    error handling: output identical ($(wc -l < $W/c.txt) lines)"
else
  fails=$((fails+1)); echo "FAIL  error handling"; diff $W/f.txt $W/c.txt | head; tail -5 $W/c.err
fi
echo "pygvec backend: $((n-fails)) of $n checks pass"
exit $fails
