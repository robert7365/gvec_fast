#!/bin/bash
# Self-test of the installed C backend. Needs no Fortran GVEC:
#  1. command line run of the shipped case against the stored Fortran GVEC v1.5.1 output
#  2. Python level: pygvec on the C backend loads the shipped state and must reproduce the stored values
#  3. Python level: gvec.run of the shipped case on the C backend (a short minimization)
# Exit code 0 = all checks pass. "bit-identical" is expected on the machine/compiler the references were made on;
# anything below 1e-12 (norm-relative) is accepted.
T=$(cd "$(dirname "$0")" && pwd); PKG=$(dirname "$T")
VENV=${GVEC_FAST_VENV:-${GVEC_VENV:-$HOME/gvec_env}}
PY=$VENV/bin/python
W=${TMPDIR:-/tmp}/gvec_fast_selftest; rm -rf "$W"; mkdir -p "$W/cli"
fails=0
export OMP_NUM_THREADS=1

[ -x "$PKG/bin/gvec_c" ] || { echo "FAIL  bin/gvec_c not built (run install.sh)"; exit 1; }
cp "$T"/case/input/* "$W/cli/"
RS=""; [ -f "$W/cli/restart.dat" ] && RS=restart.dat
( cd "$W/cli" && s=$(date +%s.%N) && "$PKG/bin/gvec_c" parameter.ini $RS > stdout.txt 2>&1; echo $? > rc; echo "$(date +%s.%N) - $s" | bc > secs )
if [ "$(cat "$W/cli/rc")" != "0" ]; then echo "FAIL  command line run rc=$(cat "$W/cli/rc")"; tail -5 "$W/cli/stdout.txt"; fails=$((fails+1))
else
  out=$($PY "$T/compare_outputs.py" "$T/case/ref" "$W/cli") && echo "OK    command line run ($(printf '%.1f' "$(cat "$W/cli/secs")") s): $out" || { echo "FAIL  command line run: $out"; fails=$((fails+1)); }
fi

out=$(GVEC_BACKEND=c GVEC_C_LIB=$PKG/lib/libgvec_c.so PYTHONPATH=$PKG/python $PY "$T/py_check.py" "$T/case" "$W" 2>&1) && echo "OK    pygvec state evaluation: $(echo "$out" | tail -1)" || { echo "FAIL  pygvec state evaluation"; echo "$out" | tail -8; fails=$((fails+1)); }

out=$(GVEC_BACKEND=c GVEC_C_LIB=$PKG/lib/libgvec_c.so PYTHONPATH=$PKG/python $PY "$T/py_run.py" "$T/case" "$W" 2>&1) && echo "OK    gvec.run: $(echo "$out" | tail -1)" || { echo "FAIL  gvec.run"; echo "$out" | tail -8; fails=$((fails+1)); }

out=$(GVEC_BACKEND=c GVEC_C_LIB=$PKG/lib/libgvec_c.so PYTHONPATH=$PKG/python $PY "$T/mp_check.py" 2>&1) && echo "OK    worker processes (multiprocessing spawn and fork) use the C backend" || { echo "FAIL  worker processes do not all use the C backend: $(echo "$out" | tail -2)"; fails=$((fails+1)); }
SP=$($PY -c "import sysconfig; print(sysconfig.get_paths()['purelib'])")
if ls "$SP"/gvec_cbackend*.pth > /dev/null 2>&1; then
  out=$(GVEC_BACKEND=c GVEC_C_LIB=$PKG/lib/libgvec_c.so $PY "$T/mp_check.py" 2>&1) && echo "OK    GVEC_BACKEND=c alone (installed .pth switch), including worker processes" || { echo "FAIL  installed .pth switch: $(echo "$out" | tail -2)"; fails=$((fails+1)); }
fi

[ $fails -eq 0 ] && echo "self-test: all checks pass" || echo "self-test: $fails check(s) FAILED"
exit $fails
