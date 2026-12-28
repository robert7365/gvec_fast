"""Print which GVEC backend a Python process gets (no arguments needed).
usage:   GVEC_BACKEND=c python check_backend.py        or    bash run_fast.sh check_backend.py
To check what a launcher script gives, run this file through the launcher in the same way as a job."""
import os

import gvec
import gvec.lib

print("backend:", getattr(gvec.lib, "BACKEND", "fortran"))
print("pygvec:", gvec.__version__)
print("GVEC_BACKEND =", os.environ.get("GVEC_BACKEND", "(not set)"), "| OMP_NUM_THREADS =", os.environ.get("OMP_NUM_THREADS", "(not set)"))
print("library:", getattr(gvec.lib, "__file__", "?"))
