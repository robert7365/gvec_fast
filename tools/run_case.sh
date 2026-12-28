#!/bin/bash
# Run one reference case: run_case.sh <case> <exe> <outdir> [threads]
# Copies $GVEC_REF/<case>/input to <outdir>, runs "<exe> parameter.ini [restart.dat]", prints wall time.
source "$(cd "$(dirname "$0")/.." && pwd)/tests/env.sh"
c=$1; exe=$2; out=$3; th=${4:-1}
in=$GVEC_REF/$c/input
rm -rf "$out"; mkdir -p "$out"; cp -r "$in"/. "$out"/
cd "$out" || exit 1
args="parameter.ini"; [ -f restart.dat ] && args="$args restart.dat"
s=$(date +%s.%N)
OMP_NUM_THREADS=$th "$exe" $args > stdout.txt 2>&1; rc=$?
e=$(date +%s.%N)
it=$(grep -oE '#ITERATIONS= *[0-9]+' stdout.txt | tail -1 | grep -oE '[0-9]+$')
printf "%-26s %-8s th=%-2s rc=%d iters=%-6s %8.2f s\n" "$c" "$(basename "$(dirname "$(dirname "$exe")")")" "$th" $rc "${it:-?}" "$(echo "$e - $s" | bc)"
