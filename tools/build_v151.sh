#!/bin/bash
# Build the Fortran GVEC v1.5.1 reference executables (same preset/flags as the pip build):
#   $GVEC_UPSTREAM/build_omp/bin/gvec     (OpenMP)
#   $GVEC_UPSTREAM/build_serial/bin/gvec  (no OpenMP; its lib/ and include/ are the GVEC_F_BUILD of the tests)
# GVEC_SRC_GIT: clone of https://gitlab.mpcdf.mpg.de/gvec-group/gvec (default ~/gvec_src); the tag v1.5.1 is checked out
# as a detached worktree in GVEC_UPSTREAM (default ~/gvec_v151).
set -e
SRCGIT=${GVEC_SRC_GIT:-$HOME/gvec_src}
UP=${GVEC_UPSTREAM:-$HOME/gvec_v151}
cd "$SRCGIT"
if [ ! -d "$UP/src" ]; then
  git worktree add --detach "$UP" v1.5.1 >/dev/null 2>&1 || git worktree add -f --detach "$UP" v1.5.1
fi
cd "$UP"
git log -1 --format='%H %d'
for v in omp serial; do
  if [ $v = omp ]; then O=ON; else O=OFF; fi
  cmake -B build_$v -S . --preset gvec_config_release -DUSE_OPENMP=$O > build_$v.cmake.log 2>&1
  cmake --build build_$v -j8 --target gvec > build_$v.log 2>&1 || { tail -20 build_$v.log; exit 1; }
  ls -l build_$v/bin/gvec
done
