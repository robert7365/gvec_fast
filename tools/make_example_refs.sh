#!/bin/bash
# Build the public test cases in testcases/<case>/{input,ref,omp8} from the GVEC v1.5.1 examples (test-CI/examples of the
# GVEC repository, MIT license) and reference outputs of the Fortran GVEC v1.5.1 build.
#   GVEC_UPSTREAM  GVEC v1.5.1 checkout (default ~/gvec_v151)
#   GVEC_F_EXE     serial Fortran executable (default $GVEC_UPSTREAM/build_serial/bin/gvec)
#   GVEC_F_OMP_EXE OpenMP Fortran executable, optional (default $GVEC_UPSTREAM/build_omp/bin/gvec); its outputs in omp8/
#                  are the rounding baseline that the CSV and state-file tests also read
#   usage: make_example_refs.sh [output dir]      (default: testcases/ next to tools/)
# The visualisation output of the coordinate maps (hmap_nvisu) is switched off: the C port does not write it.
set -e
T=$(cd "$(dirname "$0")" && pwd)
UP=${GVEC_UPSTREAM:-$HOME/gvec_v151}
SER=${GVEC_F_EXE:-$UP/build_serial/bin/gvec}
OMP=${GVEC_F_OMP_EXE:-$UP/build_omp/bin/gvec}
OUT=${1:-$T/../testcases}
EX=$UP/test-CI/examples
[ -x "$SER" ] || { echo "Fortran executable not found: $SER (set GVEC_F_EXE)"; exit 1; }
[ -d "$EX" ] || { echo "GVEC examples not found: $EX (set GVEC_UPSTREAM)"; exit 1; }
mkdir -p "$OUT"
# case name in testcases/ = example name
CASES="axisNB_QH_nfp7 axisNB_N3_knot axisNB_N2-12 frenet_QH_nfp7_untwisted ellipstell_lowres ellipstell_perturb_legacy ellipstell_iota_pres_bspl analytic_gs_elliptok w7x"
run() {  # exe outdir threads
  rm -rf "$2"; mkdir -p "$2"; cp "$OUT/$c/input"/* "$2"/
  ( cd "$2" && OMP_NUM_THREADS=$3 "$1" parameter.ini > stdout.txt 2>&1 ) || { echo "  run failed: $2"; tail -5 "$2/stdout.txt"; exit 1; }
}
for c in $CASES; do
  d=$OUT/$c/input; rm -rf "$OUT/$c"; mkdir -p "$d"
  cp -L "$EX/$c"/* "$d"/                                   # -L: the netCDF files are links into test-CI/data
  sed -i -E 's/^(\s*hmap_nvisu\s*=\s*)[0-9]+/\1-1/' "$d/parameter.ini"
  run "$SER" "$OUT/$c/ref" 1
  [ -x "$OMP" ] && run "$OMP" "$OUT/$c/omp8" 8
  printf "%-26s %s  %s\n" "$c" "$(grep -oE '#ITERATIONS= *[0-9]+' "$OUT/$c/ref/stdout.txt" | tail -1)" "$(du -sh "$OUT/$c" | cut -f1)"
done
# coordinate map 20 (Frenet frame) agrees at rounding level, not bit for bit (tests/run_e2e_test.sh reads this marker)
echo "coordinate map 20: states within 1e-12, printed log may differ in the last digits" > "$OUT/frenet_QH_nfp7_untwisted/ROUNDING"
GV=$(cd "$UP" && git describe --tags 2>/dev/null || echo "v1.5.1")
cat > "$OUT/README.md" <<EOF
# Test cases

Reference cases for the tests in \`tests/\`. Each case has

- \`input/\`: \`parameter.ini\` and the netCDF file of the coordinate map, from the \`test-CI/examples\` folder of
  [GVEC](https://gitlab.mpcdf.mpg.de/gvec-group/gvec) $GV (MIT license, see \`LICENSE-GVEC.txt\` in the repository
  root). The only change is \`hmap_nvisu = -1\` (no visualisation output; the C port does not write it).
- \`ref/\`: output of the serial Fortran GVEC $GV build (state files, minimizer CSV, stdout).
- \`omp8/\`: the same run with 8 OpenMP threads, as a rounding baseline.

| Case | Coordinate map | Expected agreement of the C port |
|---|---|---|
| \`axisNB_QH_nfp7\` | 21 (axis + frame from netCDF) | bit-identical |
| \`axisNB_N3_knot\` | 21 | bit-identical |
| \`axisNB_N2-12\` | 21 | bit-identical |
| \`frenet_QH_nfp7_untwisted\` | 20 (Frenet frame) | states within 1e-12 (file \`ROUNDING\`) |
| \`ellipstell_lowres\`, \`ellipstell_perturb_legacy\`, \`ellipstell_iota_pres_bspl\`, \`analytic_gs_elliptok\` | 1 (torus, X1 = R, X2 = Z) | bit-identical |
| \`w7x\` | 1, varying pressure and iota polynomials, radial grid type 4 | bit-identical |

Regenerate with \`tools/make_example_refs.sh\` (needs a GVEC $GV checkout and its Fortran build).
EOF
