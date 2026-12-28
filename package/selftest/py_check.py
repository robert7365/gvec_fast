#!/usr/bin/env python3
"""pygvec level check: load the shipped state, evaluate quantities (including the Boozer transform and PEST angles) and
compare with the values stored from the Fortran GVEC v1.5.1 backend.
usage: py_check.py <case_dir> <work_dir>                 compare (backend is chosen by GVEC_BACKEND=c / default Fortran)
       py_check.py <case_dir> <work_dir> --make-expected  write case_dir/expected.json (run on the Fortran backend)"""
import json
import math
import shutil
import sys
from pathlib import Path

import numpy as np

import gvec

case, work = Path(sys.argv[1]), Path(sys.argv[2])
make = "--make-expected" in sys.argv
run = work / "py_check"
shutil.rmtree(run, ignore_errors=True)
shutil.copytree(case / "ref", run)
for f in (case / "input").glob("*.nc"):                       # netCDF input of the coordinate map
    shutil.copy(f, run / f.name)
# the last state file of the reference run (restart files excluded)
states = sorted(p for p in run.glob("*_State_*.dat") if not p.name.startswith("restart"))
state = gvec.load_state(run / "parameter.ini", states[-1])
backend = getattr(gvec.lib, "BACKEND", "fortran")

res = {}
g0 = state.evaluate("vacuum_magnetic_well_depth", "aspect_ratio", "V", "L_axis", "r_minor", "beta_avg",
                    rho="int", theta="int", zeta="int")
for k in ("vacuum_magnetic_well_depth", "aspect_ratio", "V", "L_axis", "r_minor", "beta_avg"):
    res["g0_" + k] = np.asarray(g0[k].values).ravel().tolist()
rho = np.linspace(0.05, 0.98, 12)
ev = state.evaluate("iota", "p", "D_Merc", "dV_dPhi_n", "mod_F_rel_surfavg", rho=rho, theta="int", zeta="int")
for k in ("iota", "p", "D_Merc", "dV_dPhi_n", "mod_F_rel_surfavg"):
    res["ev_" + k] = np.asarray(ev[k].values).ravel().tolist()
th = np.linspace(0, 2 * np.pi, 9, endpoint=False)
ze = np.linspace(0, 2 * np.pi / state.nfp, 6, endpoint=False)
ec = state.evaluate("B", "mod_B", "J", rho=np.array([0.3, 0.8]), theta=th, zeta=ze)
for k in ("B", "mod_B", "J"):
    res["ec_" + k] = np.asarray(ec[k].values).ravel().tolist()
# straight field line coordinates: PEST and Boozer
tz = np.asfortranarray(np.random.default_rng(7).uniform(0, 6, (2, 10)))
res["pest"] = np.asarray(state.get_pest_angles(np.array([0.3, 0.9]), tz)).ravel().tolist()
M, N = state.get_mn_max()
b = state.get_boozer(np.array([0.4, 0.8]), M=M + 1, N=N + 1)
res["booz_angles"] = np.asarray(state.get_boozer_angles(b, tz)).ravel().tolist()
res["booz_la"] = [np.asarray(a).ravel().tolist() for a in state.evaluate_boozer_list_tz_all(b, "LA", [0, 1], tz)]
res["booz_nu"] = [np.asarray(a).ravel().tolist() for a in state.evaluate_boozer_list_tz_all(b, "NU", [0, 1], tz)]
ebz = state.evaluate_sfl("mod_B", rho=[0.5], theta=th, zeta=ze, sfl="boozer", M=M + 1, N=N + 1)
res["booz_modB"] = np.asarray(ebz["mod_B"].values).ravel().tolist()


def flat(v):
    out = []
    for x in v:
        out.extend(flat(x) if isinstance(x, list) else [x])
    return out


if make:
    (case / "expected.json").write_text(json.dumps(res))
    print(f"wrote {case / 'expected.json'} from backend {backend}: {sum(len(flat(v)) for v in res.values())} values")
    sys.exit(0)

exp = json.loads((case / "expected.json").read_text())
worst, nval, ident = 0.0, 0, True
for k, ev_ in exp.items():
    a, b_ = np.array(flat(ev_)), np.array(flat(res[k]))
    if a.shape != b_.shape:
        sys.exit(f"{k}: shape {a.shape} vs {b_.shape}")
    nval += a.size
    if not np.array_equal(a, b_):
        ident = False
        sc = np.max(np.abs(a))
        d = np.max(np.abs(a - b_)) / (sc if sc > 0 else 1.0)
        worst = max(worst, d)
        if not d <= 1e-12:
            sys.exit(f"{k}: max relative difference {d:.2e} > 1e-12")
print(f"backend {backend}: {nval} values, max rel difference {worst:.2e}" + (" (bit-identical)" if ident else ""))
if backend != "c" and "--allow-fortran" not in sys.argv:
    sys.exit("the C backend is not active (GVEC_BACKEND=c)")
