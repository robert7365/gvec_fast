#!/bin/bash
# Byte-identical read/write round trip of all reference state files (and of the files in GVEC_EXTRA_STATES, a directory
# searched for further *_State_*.dat files, at most 40).
# usage: run_state_test.sh [number of summary lines to print, default 6]
T=$(cd "$(dirname "$0")" && pwd); S=$T/../src
source "$T/env.sh"
W=$GVEC_TMP/gvec_c_state; mkdir -p $W
gcc -O2 -std=c11 -Wall -Wextra -I"$S" "$T/test_state.c" "$S/statefile.c" "$S/ffmt.c" "$S/gvec_util.c" -lm -o $W/test_state || exit 1
files=$(ls "$GVEC_REF"/*/ref/*_State_*.dat "$GVEC_REF"/*/omp8/*_State_*.dat 2>/dev/null
        [ -n "$GVEC_EXTRA_STATES" ] && find "$GVEC_EXTRA_STATES" -name "*_State_*.dat" | head -40)
$W/test_state $files | tail -${1:-6}
exit ${PIPESTATUS[0]}
