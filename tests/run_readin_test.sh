#!/bin/bash
# Replay every reference case's parameter reads with the C parser and diff the table / ignored lines.
T=$(cd "$(dirname "$0")" && pwd); S=$T/../src
source "$T/env.sh"
W=$GVEC_TMP/gvec_c_readin; mkdir -p $W
gcc -O2 -std=c11 -Wall -Wextra -ffp-contract=off -I"$S" "$T/test_readin.c" "$S/readin.c" "$S/ffmt.c" "$S/gvec_util.c" -lm -o $W/test_readin || exit 1
filt() { grep -E '^ \| |^ +\| |^ \|- |^-{132}$| THE FOLLOWING INI-FILE PARAMETERS WERE IGNORED' "$1" | grep -vE '^ \| Reading from file|10%       20%' ; }
fail=0
for d in "$GVEC_REF"/*/ref; do
  c=$(basename "$(dirname "$d")")
  (cd "$d" && "$W/test_readin" parameter.ini stdout.txt > $W/$c.c.txt 2> $W/$c.err)
  filt "$d/stdout.txt" > $W/$c.f.lines
  filt "$W/$c.c.txt"   > $W/$c.c.lines
  if diff -q $W/$c.f.lines $W/$c.c.lines > /dev/null; then
    printf "OK   %-26s %4d lines identical (%s)\n" $c $(wc -l < $W/$c.f.lines) "$(cat $W/$c.err)"
  else
    fail=1; printf "DIFF %-26s (%s)\n" $c "$(cat $W/$c.err)"; diff $W/$c.f.lines $W/$c.c.lines | head -12
  fi
done
exit $fail
