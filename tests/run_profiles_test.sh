#!/bin/bash
# Radial profiles (polynomial, bspline, cubic spline interpolation, antiderivatives, rho/rho2 derivatives):
# Fortran GVEC v1.5.1 (driver linked to libGVEC.a) vs C port.
# usage: run_profiles_test.sh [flags]   flags: C optimisation flags (default: same as the Fortran build)
T=$(cd "$(dirname "$0")" && pwd); S=$T/../src; TOOLS=$T/../tools
source "$T/env.sh"; need_gfortran; need_fortran_build
B=$GVEC_F_BUILD; L=$GVEC_SYSLIB
W=$GVEC_TMP/gvec_c_profiles; rm -rf $W; mkdir -p $W/f $W/c
CFLAGS=${1:-"-O3 -march=native -ffp-contract=fast -fopenmp-simd -DGVEC_LIBMVEC"}
FFLAGS="-fdefault-real-8 -fdefault-double-8 -fbackslash -ffree-line-length-0 -O3 -march=native -finline-functions"
LIBS="$B/lib/libGVEC.a $L/liblapack.so $L/libblas.so $L/libnetcdff.so"
cd $W
gfortran $FFLAGS -c "$TOOLS/dbg_dump.F90" -o dump.o || exit 1
gfortran $FFLAGS -I$B/include -I. "$T/profiles_f.f90" dump.o $LIBS -o profiles_f || exit 1
gcc -std=gnu11 $CFLAGS -Wall -Wextra -I"$S" "$T/profiles_c.c" "$S/profiles.c" "$S/readin.c" "$S/bspline.c" "$S/linalg.c" \
  "$S/gvec_util.c" "$S/ffmt.c" $L/liblapack.so $L/libblas.so -lmvec -lm \
  -o profiles_c || exit 1
GVEC_DUMP_DIR=$W/f OMP_NUM_THREADS=1 ./profiles_f > f.log 2>&1 || { tail -20 f.log; exit 1; }
./profiles_c $W/f $W/c > c.log 2>&1 || { tail -20 c.log; exit 1; }
echo "C flags: $CFLAGS"
"$GVEC_PY" "$TOOLS/gvecdump.py" compare $W/f $W/c --rtol 1e-12 --atol 1e-14 > cmp.txt; rc=$?
n=$(grep -c . cmp.txt); nok=$(grep -c '^OK' cmp.txt)
exact=$(grep '^OK' cmp.txt | grep -cE 'norm-rel  0.00e\+00|int array equal')
echo "$nok of $n dumps within 1e-12 (norm-relative), $exact bit-identical"
grep -v '^OK' cmp.txt | head -20
grep '^OK' cmp.txt | grep -vE 'norm-rel  0.00e\+00|int array equal' | sort -k4 -g | tail -8
exit $rc
