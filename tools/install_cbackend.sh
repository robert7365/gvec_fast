#!/bin/bash
# Install / remove the GVEC_BACKEND=c switch for a Python environment (default ~/gvec_env).
#   install:   bash tools/install_cbackend.sh [python]
#   uninstall: bash tools/install_cbackend.sh --uninstall [python]
# Writes one file, <site-packages>/gvec_cbackend.pth, with two lines: the path of gvec_c/python, and a guarded import
# of gvec_cbackend.hook that only runs when GVEC_BACKEND=c is set. Without the variable nothing changes; the installed
# pygvec package is not modified. The C library is taken from GVEC_C_LIB or ~/gvec_c_build/libgvec_c.so.
set -e
G=$(cd "$(dirname "$0")/.." && pwd)
UN=0; [ "$1" == "--uninstall" ] && { UN=1; shift; }
PY=${1:-~/gvec_env/bin/python}
SP=$($PY -c "import sysconfig; print(sysconfig.get_paths()['purelib'])")
PTH=$SP/gvec_cbackend.pth
if [ $UN -eq 1 ]; then rm -f "$PTH"; echo "removed $PTH"; exit 0; fi
cat > "$PTH" <<EOF
$G/python
import os; os.environ.get("GVEC_BACKEND", "").strip().lower() == "c" and __import__("gvec_cbackend.hook")
EOF
echo "wrote $PTH"
GVEC_BACKEND=c $PY -c "import gvec, gvec.lib; print('GVEC_BACKEND=c ->', getattr(gvec.lib, 'BACKEND', 'fortran'))"
$PY -c "import gvec, gvec.lib; print('default        ->', getattr(gvec.lib, 'BACKEND', 'fortran'))"
