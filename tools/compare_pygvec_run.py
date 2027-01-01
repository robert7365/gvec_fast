"""gvec.run of a GVEC example (parameter.toml) through pygvec, then evaluate well depth and Mercier terms.
usage: [GVEC_BACKEND=c] python compare_pygvec_run.py <example dir with parameter.toml> <out dir> <maxiter>"""
import json
import os
import shutil
import sys
import time
from pathlib import Path

import numpy as np

import gvec

ex, out, maxiter = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
shutil.rmtree(out, ignore_errors=True)
out.mkdir(parents=True)
for f in ex.iterdir():
    if f.is_file():
        shutil.copy(f, out / f.name)
import re  # noqa: E402

txt = (out / "parameter.toml").read_text()
txt = re.sub(r"(?im)^\s*totaliter\s*=.*$", f"totaliter = {maxiter}", txt)
(out / "parameter.toml").write_text(txt)
t = time.time()
run = gvec.run(out / "parameter.toml", runpath=out / "run", quiet=True)
dt = time.time() - t
st = run.state
ev = st.evaluate("vacuum_magnetic_well_depth", "D_Merc", "iota", "beta_avg", "I_tor", "V", "aspect_ratio",
                 rho=np.linspace(0.1, 0.95, 8), theta="int", zeta="int")
res = {k: np.asarray(ev[k].values).ravel().tolist() for k in ("vacuum_magnetic_well_depth", "D_Merc", "iota", "beta_avg", "I_tor", "V", "aspect_ratio")}
res["backend"] = getattr(gvec.lib, "BACKEND", "fortran")
res["seconds"] = dt
(out / "summary.json").write_text(json.dumps(res))
print(f"backend {res['backend']}: run {dt:.1f} s, well depth {res['vacuum_magnetic_well_depth'][:1]}")
