"""Phase 6 (Boozer port): evaluate the Boozer transform of a GVEC state with the current pygvec backend, save to .npz.

usage: python p6_boozer_eval.py <parameter.ini> <statefile> <out.npz>                    (Fortran backend)
       python -m gvec_cbackend p6_boozer_eval.py <parameter.ini> <statefile> <out.npz>   (C backend)
Compare the two files with tests/p4_cmp.py (bit-identical or norm-relative difference per array).

Cases (get_boozer arguments): default (MNfactor 5, relambda), relambda=False, sincos with explicit M,N, rho extremes.
For each: raw DOFs of lambda and nu if the object exposes them, get_boozer_angles (all surfaces and one surface),
evaluate_boozer_list_tz_all for LA and NU, and evaluate_sfl(..., sfl="boozer")."""
import sys
import time
import traceback

import numpy as np

import gvec

pf, sf, outfile = sys.argv[1:4]
res = {}
t0 = time.time()
state = gvec.load_state(pf, sf)
res["backend"] = np.array(getattr(gvec.lib, "BACKEND", "fortran"))
res["nfp"] = np.array(state.nfp)
M_max, N_max = state.get_mn_max()
rng = np.random.default_rng(4321)
tzB = np.asfortranarray(rng.uniform(0, 2 * np.pi, (2, 17)))
tzB[1] /= state.nfp  # one field period
tz_eval = np.asfortranarray(rng.uniform(0, 2 * np.pi, (2, 9)))

cases = {
    "def": dict(rho=np.array([0.2, 0.5, 0.9, 1.0]), kw={}),
    "nore": dict(rho=np.array([0.3, 0.7]), kw=dict(recompute_lambda=False)),
    "sc": dict(rho=np.array([0.4, 0.8]), kw=dict(M=M_max + 1, N=N_max + 1, sincos="sincos")),
    "edge": dict(rho=np.array([1e-4, 0.05, 1.0]), kw=dict(MNfactor=3)),
    "cos": dict(rho=np.array([0.6]), kw=dict(MNfactor=2, sincos="cos")),
    "one": dict(rho=np.array([0.5]), kw={}),
}
only = sys.argv[4].split(",") if len(sys.argv) > 4 else list(cases)
for name in only:
    c = cases[name]
    t = time.time()
    try:
        b = state.get_boozer(c["rho"], **c["kw"])
        res[f"{name}_nrho"] = np.array(b.nrho)
        for attr in ("lambda_", "nu"):  # f90wrap renames the Fortran name "lambda"
            try:
                res[f"{name}_dof_{attr}"] = np.array(getattr(b, attr))
            except Exception:
                pass
        ang = state.get_boozer_angles(b, tzB)
        res[f"{name}_angles_all"] = np.array(ang)
        for r in sorted({0, c["rho"].size - 1}):
            res[f"{name}_angles_rad{r}"] = np.array(state.get_boozer_angles(b, tzB, r))
        rad = np.arange(c["rho"].size)
        for q in ("LA", "NU"):
            out = state.evaluate_boozer_list_tz_all(b, q, rad, tz_eval)
            for k, a in enumerate(out):
                res[f"{name}_eval_{q}_{k}"] = np.array(a)
        # with the full pygvec path: grid in Boozer angles
        th = np.linspace(0, 2 * np.pi, 7, endpoint=False)
        ze = np.linspace(0, 2 * np.pi / state.nfp, 5, endpoint=False)
        if name in ("def", "sc", "one"):
            ev = state.evaluate_sfl("mod_B", "LA", "NU_B", rho=c["rho"][:2] if name == "def" else c["rho"],
                                    theta=th, zeta=ze, sfl="boozer", **c["kw"])
            for v in ("mod_B", "LA", "NU_B", "theta", "zeta"):
                res[f"{name}_sfl_{v}"] = np.asarray(ev[v].values)
        res[f"{name}_ok"] = np.array(1)
    except Exception as e:  # record the failure, keep going
        traceback.print_exc()
        res[f"{name}_ok"] = np.array(0)
        res[f"{name}_err"] = np.array(f"{type(e).__name__}: {e}"[:300])
    print(f"case {name}: {time.time() - t:.2f} s")
res["time"] = np.array([time.time() - t0, 0.0])
np.savez(outfile, **res)
print(f"{res['backend']}: {len(res)} arrays -> {outfile}")
