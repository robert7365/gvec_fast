#!/bin/bash
# Run GVEC v1.5.1 examples with the serial Fortran build and the C port, and compare states and minimizer logs.
#   bash compare_examples.sh [case...]   (default: the examples with which_hmap = 1, which is also the default map, except
#                                         those that start from a VMEC file)
# Environment: GVEC_UPSTREAM (default ~/gvec_v151), GVEC_F_EXE, GVEC_C_EXE (default $GVEC_BUILD/gvec_c), GVEC_TMP,
# EXTRA_ENV (e.g. "GVEC_FAST_ZETA=1" for the C run). Work directory: $GVEC_TMP/gvec_examples.
G=$(cd "$(dirname "$0")/.." && pwd)
source "$G/tests/env.sh"
UP=${GVEC_UPSTREAM:-$HOME/gvec_v151}
FEXE=${GVEC_F_EXE:-$UP/build_serial/bin/gvec}
CEXE=${GVEC_C_EXE:-$GVEC_BUILD/gvec_c}
W=$GVEC_TMP/gvec_examples; mkdir -p $W
EX=$UP/test-CI/examples
if [ $# -gt 0 ]; then CASES="$*"; else
  CASES=$(cd $EX && for d in */; do d=${d%/}; [ -f $d/parameter.ini ] || continue
    if grep -qiE '^\s*which_hmap\s*=' $d/parameter.ini; then grep -qiE '^\s*which_hmap\s*=\s*1\b' $d/parameter.ini || continue; fi   # default map is 1
    grep -qiE '^\s*whichInitEquilibrium\s*=\s*1' $d/parameter.ini && continue   # VMEC initial equilibrium: not ported
    echo $d; done)
fi
for c in $CASES; do
  for v in f c; do
    D=$W/$c/$v; rm -rf $D; mkdir -p $D; cp -L $EX/$c/* $D/
    sed -i -E 's/^(\s*hmap_nvisu\s*=\s*)[0-9]+/\1-1/' $D/parameter.ini
  done
  s=$(date +%s.%N); ( cd $W/$c/f && OMP_NUM_THREADS=1 $FEXE parameter.ini > stdout.txt 2>&1 ); rf=$?; tf=$(echo "$(date +%s.%N) - $s" | bc)
  s=$(date +%s.%N); ( cd $W/$c/c && env OMP_NUM_THREADS=1 $EXTRA_ENV $CEXE parameter.ini > stdout.txt 2>&1 ); rc=$?; tc=$(echo "$(date +%s.%N) - $s" | bc)
  if [ $rc -ne 0 ]; then
    printf "%-44s FAIL rc(fortran)=%d rc(c)=%d: %s\n" $c $rf $rc "$(grep -E 'Message|NotImplemented|Error' $W/$c/c/stdout.txt | head -2 | tr '\n' ' ' | cut -c1-170)"; continue
  fi
  fs=$(cd $W/$c/f && ls *_State_*.dat logMinimizer_*.csv 2>/dev/null | sort | tr '\n' ' '); cs=$(cd $W/$c/c && ls *_State_*.dat logMinimizer_*.csv 2>/dev/null | sort | tr '\n' ' ')
  [ "$fs" == "$cs" ] || { printf "%-44s FAIL file sets differ\n" $c; continue; }
  res=""; ident=1
  for f in $fs; do
    case $f in *.csv) continue ;; esac   # the log has a run-time column
    cmp -s $W/$c/f/$f $W/$c/c/$f || ident=0
  done
  r=$("$GVEC_PY" "$G/tools/p5_norm.py" $W/$c/f $W/$c/c 2>&1 | grep -oE 'ok +[0-9.e+-]+|FAIL|differ' | tr '\n' ' ')
  nst=$(echo $fs | wc -w)
  it=$(grep -oE '#ITERATIONS= *[0-9]+' $W/$c/c/stdout.txt | tail -1 | tr -s ' ')
  printf "%-44s %s files=%d %s | fortran %.1fs, C %.1fs | norm-rel: %s\n" $c "$([ $ident -eq 1 ] && echo 'STATES BIT-IDENTICAL' || echo 'states differ')" $nst "$it" $tf $tc "$r"
done
