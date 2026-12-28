#!/usr/bin/env python3
"""gvec.run of the shipped case, limited to 200 minimizer iterations, compared with the stored Fortran result.
usage: py_run.py <case_dir> <work_dir> [--make-expected]   (--make-expected: run on the Fortran backend, store the state)"""
import re
import shutil
import sys
import time
from pathlib import Path

import gvec

sys.path.insert(0, str(Path(__file__).resolve().parent))
from compare_outputs import compare_dirs  # noqa: E402

case, work = Path(sys.argv[1]), Path(sys.argv[2])
make = "--make-expected" in sys.argv
run = work / "py_run"
shutil.rmtree(run, ignore_errors=True)
run.mkdir(parents=True)
for f in (case / "input").iterdir():
    shutil.copy(f, run / f.name)
ini = (run / "parameter.ini").read_text()
ini = re.sub(r"maxIter\s*=\s*\d+", "maxIter = 200", ini, flags=re.IGNORECASE)
(run / "parameter.ini").write_text(ini)
rd = run / "out"
rd.mkdir()
for f in run.glob("*.nc"):                                     # netCDF input of the coordinate map
    shutil.copy(f, rd / f.name)
restart = run / "restart.dat"
t = time.time()
r = gvec.run(run / "parameter.ini", restartstate=restart.resolve() if restart.exists() else None, runpath=rd.resolve(),
             quiet=True)
dt = time.time() - t
st = sorted(rd.glob("*_State_final.dat"))[0]
backend = getattr(gvec.lib, "BACKEND", "fortran")
if make:
    dst = case / "ref_py"
    shutil.rmtree(dst, ignore_errors=True)
    dst.mkdir()
    shutil.copy(st, dst / st.name)
    print(f"wrote {dst / st.name} from backend {backend}")
    sys.exit(0)
# the reference file is named *_State_final.dat; compare_dirs looks for *_State_*.dat
ok, msg = compare_dirs(str(case / "ref_py"), str(rd))
print(f"backend {backend}: {dt:.1f} s, {msg}")
sys.exit(0 if ok else 1)
