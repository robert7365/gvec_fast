#!/bin/bash
# Build the instrumented (dump layer, docs/dump_layer.md) GVEC v1.5.1: $GVEC_DBG/build_serial/bin/gvec
# Steps: copy GVEC_UPSTREAM (default ~/gvec_v151) -> GVEC_DBG (default ~/gvec_dbg) once, without build dirs; apply
# tools/patch_dbg.py; cmake configure; build (nice, -j2).
set -e
T="$(cd "$(dirname "$0")" && pwd)"
export GVEC_UPSTREAM=${GVEC_UPSTREAM:-$HOME/gvec_v151} GVEC_DBG=${GVEC_DBG:-$HOME/gvec_dbg}
if [ ! -d "$GVEC_DBG/src" ]; then
  mkdir -p "$GVEC_DBG"
  cd "$GVEC_UPSTREAM"
  for f in $(ls -A); do
    case "$f" in build_*|.git) continue;; esac
    cp -a "$f" "$GVEC_DBG/"
  done
fi
python3 "$T/patch_dbg.py"
cd "$GVEC_DBG"
export OMP_NUM_THREADS=1
if [ ! -f build_serial/CMakeCache.txt ] || [ ! -f build_serial/.dump_glob ]; then
  # the source list is a GLOB: reconfigure once so that src/globals/dump.F90 is found
  nice -n 19 cmake -B build_serial -S . --preset gvec_config_release -DUSE_OPENMP=OFF > build_serial.cmake.log 2>&1 \
    || { tail -30 build_serial.cmake.log; exit 1; }
  touch build_serial/.dump_glob
fi
nice -n 19 cmake --build build_serial -j2 --target gvec > build_serial.log 2>&1 \
  || { grep -n -B2 -A6 "Error" build_serial.log | head -80; tail -20 build_serial.log; exit 1; }
ls -l build_serial/bin/gvec
