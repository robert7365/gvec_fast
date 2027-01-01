#!/bin/bash
# gvec.run of a GVEC example on the Fortran backend, the C backend, and the C backend with GVEC_FAST_ZETA=1; compare.
#   usage: compare_pygvec_run.sh <example> [maxiter]       (example from $GVEC_UPSTREAM/test-CI/examples with a parameter.toml)
T=$(cd "$(dirname "$0")" && pwd); G=$(dirname "$T"); source "$G/tests/env.sh"
UP=${GVEC_UPSTREAM:-$HOME/gvec_v151}
EX=$UP/test-CI/examples/$1; N=${2:-100}
export OMP_NUM_THREADS=1 GVEC_C_LIB=$GVEC_BUILD/libgvec_c.so
W=$GVEC_TMP/gvec_pyrun/$1; mkdir -p $W
PYTHONPATH= "$GVEC_PY" "$T/compare_pygvec_run.py" $EX $W/f $N 2>&1 | tail -1
GVEC_BACKEND=c PYTHONPATH=$G/python "$GVEC_PY" "$T/compare_pygvec_run.py" $EX $W/c $N 2>&1 | tail -1
GVEC_FAST_ZETA=1 GVEC_BACKEND=c PYTHONPATH=$G/python "$GVEC_PY" "$T/compare_pygvec_run.py" $EX $W/z $N 2>&1 | tail -1
"$GVEC_PY" - <<EOF
import json, numpy as np
d = {k: json.load(open("$W/%s/summary.json" % k)) for k in "fcz"}
def rel(a, b):
    a, b = np.array(a), np.array(b)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(a)), 1e-300))
for name, k in (("C vs Fortran", "c"), ("C + GVEC_FAST_ZETA vs Fortran", "z")):
    print(name, {q: "%.1e" % rel(d["f"][q], d[k][q]) for q in ("vacuum_magnetic_well_depth", "D_Merc", "iota", "beta_avg", "I_tor", "V", "aspect_ratio")})
EOF
cmp <(cd $W/f/run && cat *_State_*.dat 2>/dev/null | md5sum) <(cd $W/c/run && cat *_State_*.dat 2>/dev/null | md5sum) && echo "state files of C and Fortran runs: identical" || echo "state files differ"
