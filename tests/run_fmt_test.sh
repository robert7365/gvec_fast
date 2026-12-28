#!/bin/bash
# Build the gfortran golden generator and the C formatter test, run the comparison.
set -e
T=$(cd "$(dirname "$0")" && pwd); S=$T/../src
source "$T/env.sh"; need_gfortran
W=$GVEC_TMP/gvec_c_fmt; mkdir -p $W; cd $W
gfortran -O2 -fdefault-real-8 -fdefault-double-8 "$T/fmt_golden.f90" -o fmt_golden
./fmt_golden
gcc -O2 -std=c11 -ffp-contract=off -I"$S" "$T/test_fmt.c" "$S/ffmt.c" -lm -o test_fmt
./test_fmt fmt_values.bin fmt_golden.txt
