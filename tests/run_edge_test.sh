#!/bin/bash
# Edge cases: Fortran ReadInTools (linked from the v1.5.1 build) vs the C parser, identical calls; diff full output.
T=$(cd "$(dirname "$0")" && pwd); S=$T/../src
source "$T/env.sh"; need_gfortran; need_fortran_build
B=$GVEC_F_BUILD; L=$GVEC_SYSLIB
W=$GVEC_TMP/gvec_c_edge; mkdir -p $W; cp "$T/edge.ini" $W/; cd $W
gfortran -fdefault-real-8 -fdefault-double-8 -fbackslash -ffree-line-length-0 -O2 -I$B/include "$T/edge_f.f90" \
  $B/lib/libGVEC.a $L/liblapack.so $L/libblas.so $L/libnetcdff.so -o edge_f || exit 1
gcc -O2 -std=c11 -Wall -I"$S" "$T/edge_c.c" "$S/readin.c" "$S/ffmt.c" "$S/gvec_util.c" -lm -o edge_c || exit 1
./edge_f > f.txt 2>&1; echo "fortran rc=$?"
./edge_c > c.txt 2>&1; echo "c rc=$?"
if diff f.txt c.txt > d.txt; then echo "IDENTICAL output ($(wc -l < f.txt) lines, $(grep -c '^VAL' f.txt) values)"; else echo "DIFFERENCES:"; cat d.txt | head -40; exit 1; fi
