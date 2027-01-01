#!/bin/bash
# Dump-level comparison of one GVEC example: instrumented Fortran ($GVEC_DBG/build_serial/bin/gvec) against the C port,
# both with GVEC_DUMP_DIR, then the dumps are compared array by array (first differing dumps are listed in program order).
#   bash dump_compare.sh <example case> [dump iterations, default 0,1,2]
# Environment: GVEC_UPSTREAM (default ~/gvec_v151), GVEC_DBG (default ~/gvec_dbg), GVEC_BUILD, GVEC_TMP.
G=$(cd "$(dirname "$0")/.." && pwd)
source "$G/tests/env.sh"
UP=${GVEC_UPSTREAM:-$HOME/gvec_v151}; DBG=${GVEC_DBG:-$HOME/gvec_dbg}
C=$1; IT=${2:-0,1,2}
[ -x $DBG/build_serial/bin/gvec ] || { echo "no instrumented Fortran build at $DBG (tools/build_dbg.sh)"; exit 1; }
W=$GVEC_TMP/gvec_dumpcmp/$C; rm -rf $W; mkdir -p $W/f $W/c $W/fd $W/cd
for d in f c; do cp -L $UP/test-CI/examples/$C/* $W/$d/; sed -i -E 's/^(\s*hmap_nvisu\s*=\s*)[0-9]+/\1-1/' $W/$d/parameter.ini; done
( cd $W/f && GVEC_DUMP_DIR=$W/fd GVEC_DUMP_ITERS=$IT OMP_NUM_THREADS=1 $DBG/build_serial/bin/gvec parameter.ini > stdout.txt 2>&1 ); echo "Fortran rc=$?"
( cd $W/c && GVEC_DUMP_DIR=$W/cd GVEC_DUMP_ITERS=$IT OMP_NUM_THREADS=1 $GVEC_BUILD/gvec_c parameter.ini > stdout.txt 2>&1 ); echo "C rc=$?"
"$GVEC_PY" "$G/tools/gvecdump.py" compare $W/fd $W/cd --rtol 1e-12 --atol 1e-14 > $W/cmp.txt
echo "dumps: $(grep -c '^OK' $W/cmp.txt) OK of $(grep -c . $W/cmp.txt), bit-identical: $(grep '^OK' $W/cmp.txt | grep -cE 'norm-rel  0.00e\+00|int array equal')"
grep -v '^OK' $W/cmp.txt | head -20
echo "--- not bit-identical (sorted by name, with iteration tag)"
grep '^OK' $W/cmp.txt | grep -vE 'norm-rel  0.00e\+00|int array equal' | cut -c1-150 | head -${3:-40}
