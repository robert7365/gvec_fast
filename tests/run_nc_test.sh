#!/bin/bash
# netCDF reader tests, on the G-frame files (hmap_ncfile) of all reference cases with which_hmap = 21:
#  1. Fortran t_ncfile (GVEC v1.5.1 library) vs C reader: dims + raw memory of the G-frame arrays, both transpose modes
#     (skipped without the Fortran build)
#  2. C reader vs python netCDF4: all numeric variables, names, shapes, value hashes (raw, transpose=0)
T=$(cd "$(dirname "$0")" && pwd); S=$T/../src
source "$T/env.sh"
B=$GVEC_F_BUILD; L=$GVEC_SYSLIB
W=$GVEC_TMP/gvec_c_nc; mkdir -p $W
NCF=$(pkg-config --cflags --libs netcdf)
FORTRAN=0
if command -v gfortran > /dev/null && [ -f "$B/lib/libGVEC.a" ]; then
  gfortran -fdefault-real-8 -fdefault-double-8 -fbackslash -ffree-line-length-0 -O2 -I$B/include "$T/nc_f.f90" \
    $B/lib/libGVEC.a $L/liblapack.so $L/libblas.so $L/libnetcdff.so -o $W/nc_f || exit 1
  FORTRAN=1
fi
gcc -O2 -std=c11 -Wall -I"$S" "$T/nc_c.c" "$S/ncfile.c" "$S/gvec_util.c" "$S/ffmt.c" $NCF -lm -o $W/nc_c || exit 1
gcc -O2 -std=c11 -Wall -I"$S" "$T/test_nc.c" "$S/ncfile.c" "$S/gvec_util.c" "$S/ffmt.c" $NCF -lm -o $W/test_nc || exit 1
# G-frame files of the hmap 21 cases, one per distinct content
files=$(for p in "$GVEC_REF"/*/input/parameter.ini; do
          grep -qiE '^\s*which_hmap\s*=\s*21' "$p" || continue
          f=$(grep -iE '^\s*hmap_ncfile\s*=' "$p" | head -1 | sed -E 's/^[^=]*=\s*//; s/\s*!.*//; s/\s+$//')
          [ -f "$(dirname "$p")/$f" ] && echo "$(md5sum < "$(dirname "$p")/$f" | cut -c1-32) $(dirname "$p")/$f"
        done | sort -u -k1,1 | cut -d' ' -f2-)
[ -n "$files" ] || { echo "no G-frame netCDF files found in $GVEC_REF"; exit 1; }
fail=0
while read -r f; do
  if [ $FORTRAN -eq 1 ]; then
    $W/nc_f "$f" $W/f.bin > /dev/null; $W/nc_c "$f" $W/c.bin
    if cmp -s $W/f.bin $W/c.bin; then echo "OK   Fortran t_ncfile vs C: $(stat -c %s $W/f.bin) bytes identical ($(basename "$f"))"
    else fail=1; echo "DIFF Fortran vs C ($f)"; cmp $W/f.bin $W/c.bin; fi
  fi
  $W/test_nc "$f" > $W/c.txt
  "$GVEC_PY" "$T/nc_walk.py" "$f" > $W/p.txt
  if diff -q $W/c.txt $W/p.txt > /dev/null; then echo "OK   C vs python netCDF4: $(wc -l < $W/c.txt) variables identical ($(basename "$f"))"
  else fail=1; echo "DIFF C vs python ($f)"; diff $W/c.txt $W/p.txt | head -10; fi
done <<< "$files"
[ $FORTRAN -eq 1 ] || echo "(Fortran comparison skipped: no Fortran GVEC build at GVEC_F_BUILD=$B)"
exit $fail
