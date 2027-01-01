#!/bin/bash
# Coordinate maps which_hmap=21 (G-frame netCDF), 20 (Frenet) and 1 (torus R,Z): Fortran GVEC v1.5.1 vs C port.
# usage: run_hmap_test.sh [flags]   flags: C optimisation flags (default: same as the Fortran build)
T=$(cd "$(dirname "$0")" && pwd); S=$T/../src; TOOLS=$T/../tools
source "$T/env.sh"; need_gfortran; need_fortran_build
B=$GVEC_F_BUILD; L=$GVEC_SYSLIB
W=$GVEC_TMP/gvec_c_hmap; rm -rf $W; mkdir -p $W/f $W/c
CFLAGS=${1:-"-O3 -march=native -ffp-contract=fast -fopenmp-simd -DGVEC_LIBMVEC"}
FFLAGS="-fdefault-real-8 -fdefault-double-8 -fbackslash -ffree-line-length-0 -O3 -march=native -finline-functions"
LIBS="$B/lib/libGVEC.a $L/liblapack.so $L/libblas.so $L/libnetcdff.so"
cd $W
# map 21: the G-frame file of hr_conv (development cases) or of the first hmap 21 case; map 20: the Frenet example
if [ -f "$GVEC_REF/hr_conv/input/Gframe.nc" ]; then NC=$GVEC_REF/hr_conv/input/Gframe.nc
else
  for p in "$GVEC_REF"/*/input/parameter.ini; do
    grep -qiE '^\s*which_hmap\s*=\s*21' "$p" || continue
    NC=$(dirname "$p")/$(grep -iE '^\s*hmap_ncfile\s*=' "$p" | head -1 | sed -E 's/^[^=]*=\s*//; s/\s*!.*//; s/\s+$//'); break
  done
fi
FR=$GVEC_REF/frenet_QH_nfp7_untwisted/input/parameter.ini
[ -f "$NC" ] && [ -f "$FR" ] || { echo "need a which_hmap=21 case and frenet_QH_nfp7_untwisted in $GVEC_REF"; exit 1; }
cp "$NC" Gframe.nc
printf 'which_hmap = 21\nhmap_ncfile = Gframe.nc\n' > h21.ini
printf 'which_hmap = 1\nnfp = 3\n' > h1.ini
sed -E 's/hmap_nvisu *= *-?[0-9]+/hmap_nvisu = -1/' "$FR" > h20.ini
gfortran $FFLAGS -c "$TOOLS/dbg_dump.F90" -o dump.o || exit 1
gfortran $FFLAGS -I$B/include -I. "$T/hmap_f.f90" dump.o $LIBS -o hmap_f || exit 1
gcc -std=gnu11 $CFLAGS -ffp-contract=off -Wall -I"$S" -c "$S/gemm.c" -o gemm.o || exit 1  # no FMA: bit-identical to netlib DGEMM
gcc -std=gnu11 $CFLAGS -Wall -Wextra -I"$S" "$T/hmap_c.c" gemm.o "$S/hmap.c" "$S/fbase.c" "$S/sbase.c" "$S/bspline.c" "$S/linalg.c" \
  "$S/ncfile.c" "$S/readin.c" "$S/gvec_util.c" "$S/ffmt.c" $(pkg-config --cflags --libs netcdf) \
  $L/liblapack.so $L/libblas.so -lmvec -lm -o hmap_c || exit 1
for w in 21 20 1; do
  GVEC_DUMP_DIR=$W/f OMP_NUM_THREADS=1 ./hmap_f h$w.ini $w > f$w.log 2>&1 || { echo "Fortran $w failed"; tail -20 f$w.log; exit 1; }
  ./hmap_c h$w.ini $w $W/f $W/c > c$w.log 2>&1 || { echo "C $w failed"; tail -20 c$w.log; exit 1; }
done
echo "C flags: $CFLAGS"
"$GVEC_PY" "$TOOLS/gvecdump.py" compare $W/f $W/c --rtol 1e-12 --atol 1e-14 > cmp.txt; rc=$?
n=$(grep -c . cmp.txt); nok=$(grep -c '^OK' cmp.txt)
exact=$(grep '^OK' cmp.txt | grep -cE 'norm-rel  0.00e\+00|int array equal')
echo "$nok of $n dumps within 1e-12 (norm-relative), $exact bit-identical"
grep -v '^OK' cmp.txt | head -20
grep '^OK' cmp.txt | grep -vE 'norm-rel  0.00e\+00|int array equal' | sort -k4 -g | tail -30
exit $rc
