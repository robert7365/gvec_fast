#!/bin/bash
# usage: dump_where.sh <example case> <dump file names...>   (after dump_compare.sh / dump_first_diff.sh for that case)
T=$(cd "$(dirname "$0")" && pwd); G=$(dirname "$T"); source "$G/tests/env.sh"
C=$1; shift; W=$GVEC_TMP/gvec_dumpcmp/$C
for n in "$@"; do "$GVEC_PY" "$T/dump_where.py" $W/fd $W/cd $n 10; done
