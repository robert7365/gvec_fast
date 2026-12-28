"""Boozer angle search on many points (the Newton iteration is where 1-ulp differences between builds show up).
usage: python [-m gvec_cbackend] p6_newton_stress.py <parameter.ini> <statefile> <out.npz> [npoints]
Compare two outputs with p6_newton_cmp.py."""
import sys

import numpy as np

import gvec

pf, sf, outfile = sys.argv[1:4]
npts = int(sys.argv[4]) if len(sys.argv) > 4 else 4000
state = gvec.load_state(pf, sf)
M_max, N_max = state.get_mn_max()
rng = np.random.default_rng(99)
res = {"backend": np.array(getattr(gvec.lib, "BACKEND", "fortran"))}
for name, kw, rho in (
    ("sc", dict(M=M_max + 1, N=N_max + 1, sincos="sincos"), np.array([0.3, 0.8])),
    ("sin", dict(M=M_max + 1, N=N_max + 1), np.array([0.5, 1.0])),
    ("cos", dict(MNfactor=2, sincos="cos"), np.array([0.6])),
):
    b = state.get_boozer(rho, **kw)
    tz = np.asfortranarray(rng.uniform(-4 * np.pi, 4 * np.pi, (2, npts)))
    res[f"{name}_tz"] = tz
    res[f"{name}_out"] = np.array(state.get_boozer_angles(b, tz))
    res[f"{name}_lam"] = np.array(b.lambda_)
    res[f"{name}_nu"] = np.array(b.nu)
np.savez(outfile, **res)
print(f"{res['backend']}: saved {outfile}")
