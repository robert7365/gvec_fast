#!/bin/bash
# Run a Python script with pygvec on the fast C backend (no installation of the .pth switch needed).
# usage (Linux or WSL):  bash run_fast.sh <script.py> [args...]
# From Windows:          wsl -- bash <path of the package>/run_fast.sh <script.py> [args...]
# It sets GVEC_BACKEND=c and puts the package on PYTHONPATH (its sitecustomize.py activates the backend in every
# Python process, so also in multiprocessing workers), then runs plain "python <script.py> ...".
# Environment: GVEC_VENV (default ~/gvec_env), OMP_NUM_THREADS (default 1: the C backend is single-threaded, run
# independent cases in parallel instead).
PKG=$(cd "$(dirname "$0")" && pwd)
VENV=${GVEC_VENV:-$HOME/gvec_env}
source "$VENV/bin/activate"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export GVEC_BACKEND=c
export GVEC_C_LIB="${GVEC_C_LIB:-$PKG/lib/libgvec_c.so}"
export PYTHONPATH="$PKG/python${PYTHONPATH:+:$PYTHONPATH}"
exec python "$@"
