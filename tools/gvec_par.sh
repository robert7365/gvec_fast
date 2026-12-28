#!/bin/bash
# Run several GVEC cases in parallel, one single-threaded process per case.
#
# usage: gvec_par.sh [-j JOBS] [-x EXE] case_dir_or_ini [case_dir_or_ini ...]
#   case_dir_or_ini  a directory containing parameter.ini, or a path to an .ini file
#   -j JOBS          concurrent cases (default: number of physical-core-ish slots, see below)
#   -x EXE           GVEC executable (default: ~/gvec_v151/build_serial/bin/gvec, v1.5.1 without OpenMP)
#
# Each case runs in its own directory (the ini's directory) with stdout in gvec_stdout.txt.
# Restarts are not supported here; run gvec directly for those.
JOBS=0
EXE=${GVEC_EXE:-$HOME/gvec_v151/build_serial/bin/gvec}
while getopts "j:x:" o; do
  case $o in j) JOBS=$OPTARG;; x) EXE=$OPTARG;; *) exit 2;; esac
done
shift $((OPTIND-1))
[ $# -ge 1 ] || { sed -n '2,9p' "$0"; exit 2; }
if [ "$JOBS" -le 0 ]; then
  # default: leave 2 logical CPUs free for Windows
  JOBS=$(( $(nproc) - 2 )); [ $JOBS -lt 1 ] && JOBS=1
fi
export OMP_NUM_THREADS=1 EXE
one() {
  t=$1; [ -d "$t" ] && t="$t/parameter.ini"
  d=$(cd "$(dirname "$t")" && pwd); f=$(basename "$t")
  cd "$d" || exit 1
  s=$(date +%s)
  "$EXE" "$f" > gvec_stdout.txt 2>&1; rc=$?
  printf "%-60s rc=%d  %4d s\n" "$d/$f" $rc $(( $(date +%s) - s ))
}
export -f one
printf '%s\n' "$@" | xargs -P "$JOBS" -I{} bash -c 'one "$@"' _ {}
