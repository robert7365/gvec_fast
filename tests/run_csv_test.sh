#!/bin/bash
# Byte-identical rewrite of all reference logMinimizer CSV files.
T=$(cd "$(dirname "$0")" && pwd); S=$T/../src
source "$T/env.sh"
W=$GVEC_TMP/gvec_c_csv; mkdir -p $W
gcc -O2 -std=c11 -Wall -Wextra -I"$S" "$T/test_csv.c" "$S/csvlog.c" "$S/ffmt.c" "$S/gvec_util.c" -lm -o $W/test_csv || exit 1
$W/test_csv $(ls "$GVEC_REF"/*/ref/logMinimizer_*.csv "$GVEC_REF"/*/omp8/logMinimizer_*.csv 2>/dev/null)
