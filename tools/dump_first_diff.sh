#!/bin/bash
# First dump iteration at which Fortran and C differ, and the arrays that differ there (in the order of the program).
#   bash dump_first_diff.sh <example case> <dump iterations, comma list>
T=$(cd "$(dirname "$0")" && pwd); G=$(dirname "$T"); source "$G/tests/env.sh"
C=$1; IT=$2
TMPF=$(mktemp -u "$GVEC_TMP/dfd.XXXXXX")
bash "$T/dump_compare.sh" $C $IT 0 > $TMPF.log 2>&1
W=$GVEC_TMP/gvec_dumpcmp/$C
head -4 $TMPF.log
grep '^OK' $W/cmp.txt | grep -vE 'norm-rel  0.00e\+00|int array equal' | sed -E 's/^OK +([^ ]+)\.it0*([0-9]+)\.bin +norm-rel +([0-9.e+-]+).*/\2 \1 \3/' | sort -n -k1,1 > $TMPF.txt
first=$(head -1 $TMPF.txt | cut -d' ' -f1)
if [ -z "$first" ]; then echo "all dumps bit-identical"; else
  echo "first differing iteration: $first; arrays there (name norm-rel):"; awk -v f=$first '$1==f {print "   " $2 "  " $3}' $TMPF.txt | head -${3:-40}
  echo "iterations with differences: $(cut -d' ' -f1 $TMPF.txt | sort -un | tr '\n' ' ')"
fi
rm -f $TMPF.*
