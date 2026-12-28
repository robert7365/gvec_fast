#!/bin/bash
# Build and install the fast GVEC C backend (run inside WSL / Linux).
#   bash install.sh [--venv <dir>] [--no-hook] [--fast-gemm] [--jobs N]     build, install the switch, run the self-test
#   bash install.sh --uninstall [--venv <dir>]                               remove the switch (the build stays)
# --venv:      Python environment that has pygvec (default ~/gvec_env)
# --no-hook:   do not write the .pth file (then use run_fast.sh or "python -m gvec_cbackend script.py")
# --fast-gemm: FMA in the Fourier-basis products, about 5 % faster, NOT bit-identical to the Fortran code
set -e
PKG=$(cd "$(dirname "$0")" && pwd)
VENV=~/gvec_env; HOOK=1; UN=0; FAST=OFF; JOBS=$(nproc 2>/dev/null || echo 4); [ "$JOBS" -gt 8 ] && JOBS=8
while [ $# -gt 0 ]; do
  case $1 in
    --venv) VENV=$2; shift 2 ;;
    --no-hook) HOOK=0; shift ;;
    --uninstall) UN=1; shift ;;
    --fast-gemm) FAST=ON; shift ;;
    --jobs) JOBS=$2; shift 2 ;;
    *) echo "unknown option $1"; exit 2 ;;
  esac
done
PY=$VENV/bin/python
SP=$($PY -c "import sysconfig; print(sysconfig.get_paths()['purelib'])" 2>/dev/null) || SP=""
# One switch file per package (name from the package path), so that several projects can share one Python environment.
# The older name gvec_cbackend.pth is removed if it belongs to this package.
PTH=$SP/gvec_cbackend_$(printf '%s' "$PKG" | md5sum | cut -c1-8).pth
LEGACY=$SP/gvec_cbackend.pth
drop_legacy() { [ -f "$LEGACY" ] && [ "$(head -1 "$LEGACY")" == "$PKG/python" ] && rm -f "$LEGACY" && echo "   removed old switch file $LEGACY"; return 0; }

if [ $UN -eq 1 ]; then
  if [ -n "$SP" ]; then rm -f "$PTH" && echo "removed $PTH"; drop_legacy; fi
  echo "uninstalled from this package (GVEC_BACKEND=c still works if another gvec_fast package registered its own switch file; the build in $PKG/lib is untouched)"
  exit 0
fi

echo "== 1. checking requirements"
miss=""
for c in gcc cmake pkg-config; do command -v $c > /dev/null || miss="$miss $c"; done
pkg-config --exists netcdf 2>/dev/null || miss="$miss libnetcdf-dev"
[ -e /usr/lib/x86_64-linux-gnu/liblapack.so ] || miss="$miss liblapack-dev"
[ -e /usr/lib/x86_64-linux-gnu/libblas.so ] || miss="$miss libblas-dev"
if [ -n "$miss" ]; then
  echo "missing:$miss"
  echo "install with:  sudo apt install build-essential cmake pkg-config libnetcdf-dev liblapack-dev libblas-dev"
  exit 1
fi
[ -x "$PY" ] || { echo "Python environment not found: $VENV (use --venv <dir>)"; exit 1; }
$PY -c "import gvec" 2>/dev/null || { echo "pygvec is not installed in $VENV"; exit 1; }
echo "   ok; pygvec $($PY -c 'import gvec; print(gvec.__version__)' 2>/dev/null) in $VENV"
BLAS=$(readlink -f /usr/lib/x86_64-linux-gnu/libblas.so.3 2>/dev/null || true)
case "$BLAS" in
  *openblas*|*mkl*|*atlas*|*blis*) echo "   WARNING: libblas.so.3 is $BLAS, not the netlib reference BLAS. Results will not be bit-identical to the Fortran GVEC (rounding level only)." ;;
esac

echo "== 2. building (GVEC_FAST_GEMM=$FAST, $JOBS jobs)"
BUILD=${GVEC_FAST_BUILD:-$HOME/.cache/gvec_fast_build/$(printf '%s' "$PKG" | md5sum | cut -c1-8)}   # one build dir per package
mkdir -p "$BUILD" "$PKG/lib" "$PKG/bin"
cmake -S "$PKG" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release -DGVEC_FAST_GEMM=$FAST > "$BUILD/cmake.log" 2>&1 || { tail -20 "$BUILD/cmake.log"; exit 1; }
cmake --build "$BUILD" -j"$JOBS" > "$BUILD/build.log" 2>&1 || { tail -30 "$BUILD/build.log"; exit 1; }
cp -f "$BUILD/libgvec_c.so" "$PKG/lib/libgvec_c.so"
cp -f "$BUILD/gvec_c" "$PKG/bin/gvec_c"
echo "   built $PKG/lib/libgvec_c.so and $PKG/bin/gvec_c"
grep -E "BLAS:|LAPACK:|WARNING" "$BUILD/cmake.log" | sed 's/^/   /'

if [ $HOOK -eq 1 ]; then
  echo "== 3. installing the GVEC_BACKEND=c switch into $VENV"
  cat > "$PTH" <<EOF
$PKG/python
import os; os.environ.get("GVEC_BACKEND", "").strip().lower() == "c" and __import__("gvec_cbackend.hook")
EOF
  echo "   wrote $PTH"
  drop_legacy
  echo "   default        -> $($PY -c "import gvec, gvec.lib; print(getattr(gvec.lib, 'BACKEND', 'fortran'))")"
  echo "   GVEC_BACKEND=c -> $(GVEC_BACKEND=c $PY -c "import gvec, gvec.lib; print(getattr(gvec.lib, 'BACKEND', 'fortran'))")"
else
  echo "== 3. switch not installed (--no-hook): use run_fast.sh or  python -m gvec_cbackend script.py"
fi

echo "== 4. self-test"
GVEC_FAST_VENV=$VENV bash "$PKG/selftest/selftest.sh" || { echo "SELF-TEST FAILED, see README.md (Troubleshooting)"; exit 1; }
echo
echo "Installed. Use it with:   GVEC_BACKEND=c python your_script.py     (or: bash run_fast.sh your_script.py)"
