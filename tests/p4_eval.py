"""Phase 4: evaluate a GVEC state with the current pygvec backend and save everything to an .npz file.

usage: python p4_eval.py <parameter.ini> <statefile> <out.npz>          (Fortran backend)
       python -m gvec_cbackend p4_eval.py <parameter.ini> <statefile> <out.npz>   (C backend)

Saves (1) the raw results of every gvec.lib._state primitive on fixed points and (2) derived pygvec quantities
(well depth, aspect ratio, volume, Mercier terms, iota, I_tor, B, J and field-line evaluation in PEST coordinates)."""
import sys
import time

import numpy as np

import gvec
from gvec.lib import _state

pf, sf, outfile = sys.argv[1:4]
res = {}
t0 = time.time()
state = gvec.load_state(pf, sf)
res["backend"] = np.array(getattr(gvec.lib, "BACKEND", "fortran"))

# ------------------------------------------------------------------ (1) primitives
rng = np.random.default_rng(1234)
rho = np.array([0.0, 1e-3, 0.1, 0.37, 0.5, 0.81, 0.99, 1.0])
nt, nz = 7, 5
theta = rng.uniform(0, 2 * np.pi, nt)
zeta = rng.uniform(0, 2 * np.pi, nz)
tz = np.asfortranarray(rng.uniform(0, 2 * np.pi, (2, 11)))
rtz = np.asfortranarray(np.vstack([rng.uniform(0, 1, 13), rng.uniform(0, 2 * np.pi, (2, 13))]))

res["nfp"] = np.array(state.nfp)
for q in ("X1", "X2", "LA"):
    r_GP, r_w, t_n, t_w, z_n, z_w = state.get_integration_points(q)
    res[f"intp_{q}"] = np.concatenate([r_GP, r_w, [t_n, t_w, z_n, z_w]])
    res[f"mn_max_{q}"] = np.array(state.get_mn_max(q))
    res[f"modes_{q}"] = np.array(_state.get_modes(q))
    res[f"mn_ip_{q}"] = np.array(_state.get_mn_ip(q))
    nb = _state.get_s_nbase(q)
    s_ip = np.zeros(nb)
    _state.get_s_ip(q, s_ip)
    res[f"s_ip_{q}"] = s_ip
    for d in (None, "r", "rr", "t", "tt", "z", "zz", "tz", "rt"):
        res[f"tens_{q}_{d}"] = state.evaluate_base_tens(q, d, rho, theta, zeta)
        res[f"ltz_{q}_{d}"] = state.evaluate_base_list_tz(q, d, rho, tz)
    for k, a in enumerate(state.evaluate_base_tens_all(q, rho, theta, zeta)):
        res[f"tens_all_{q}_{k}"] = a
    for k, a in enumerate(state.evaluate_base_list_tz_all(q, rho, tz)):
        res[f"ltz_all_{q}_{k}"] = a
    for k, a in enumerate(state.evaluate_base_list_rtz_all(q, rtz)):
        res[f"lrtz_all_{q}_{k}"] = a
res["sgrid"] = state.get_radial_gridpoints()

# map routines on positions from the solution (rho, theta, zeta grid flattened)
X1 = state.evaluate_base_tens_all("X1", rho[1:], theta, zeta)
X2 = state.evaluate_base_tens_all("X2", rho[1:], theta, zeta)
n = X1[0].size
Z = np.broadcast_to(zeta[None, None, :], X1[0].shape).ravel(order="F").copy()
f = lambda a: np.ascontiguousarray(a.ravel(order="F"))
d1 = {k: f(X1[i]) for i, k in enumerate("q r t z rr rt rz tt tz zz".split())}
d2 = {k: f(X2[i]) for i, k in enumerate("q r t z rr rt rz tt tz zz".split())}
for k, a in enumerate(state.evaluate_hmap(d1["q"], d2["q"], Z, d1["r"], d2["r"], d1["t"], d2["t"], d1["z"], d2["z"])):
    res[f"hmap_{k}"] = a
for k, a in enumerate(state.evaluate_hmap_only(d1["q"], d2["q"], Z)):
    res[f"hmap_only_{k}"] = a
for k, a in enumerate(state.evaluate_hmap_derivs(d1["q"], d2["q"], Z)):
    res[f"hmap_derivs_{k}"] = a
margs = [d1["q"], d2["q"], Z] + [x[k] for k in "r t z rr rt rz tt tz zz".split() for x in (d1, d2)]
for k, a in enumerate(state.evaluate_metric_derivs(*margs)):
    res[f"metric_{k}"] = a
for k, a in enumerate(state.evaluate_jac_h_derivs(d1["q"], d2["q"], Z, d1["r"], d2["r"], d1["t"], d2["t"], d1["z"], d2["z"])):
    res[f"jac_h_{k}"] = a
for q in ("iota", "p", "chi", "Phi"):
    for d in range(0, 3 if q != "chi" else 2):
        res[f"prof_{q}_{d}"] = state.evaluate_profile(q, rho, d)
        res[f"prof2_{q}_{d}"] = state.evaluate_rho2_profile(q, rho**2, d)
res["pest"] = state.get_pest_angles(np.array([0.2, 0.6, 1.0]), tz)
t1 = time.time()

# ------------------------------------------------------------------ (2) project quantities
def keep(prefix, ds, names):
    for k in names:
        res[f"{prefix}_{k}"] = np.asarray(ds[k].values)

g0 = state.evaluate("vacuum_magnetic_well_depth", "aspect_ratio", "V", "L_axis", "r_minor", "beta_avg",
                    rho="int", theta="int", zeta="int")
keep("g0", g0, ["vacuum_magnetic_well_depth", "aspect_ratio", "V", "L_axis", "r_minor", "beta_avg"])
rho_e = np.linspace(0.05, 0.98, 20)
ev = state.evaluate("iota", "p", "D_Merc", "D_Merc_Shear", "D_Merc_Curr", "D_Merc_Well", "D_Merc_Geod", "dV_dPhi_n",
                    "mod_F_rel_surfavg", "shear", rho=rho_e, theta="int", zeta="int")
keep("ev", ev, ["iota", "p", "D_Merc", "D_Merc_Shear", "D_Merc_Curr", "D_Merc_Well", "D_Merc_Geod", "dV_dPhi_n",
                "mod_F_rel_surfavg", "shear"])
eI = state.evaluate("I_tor", rho=rho_e, theta="int", zeta="int")
keep("eI", eI, ["I_tor"])
th = np.linspace(0, 2 * np.pi, 16, endpoint=False)
ze = np.linspace(0, 2 * np.pi / state.nfp, 12, endpoint=False)
ec = state.evaluate("J", "B", "mod_B", "dp_dr", "grad_rho", "Jac", "dPhi_dr", "Phi_edge", "pos",
                    rho=np.array([0.2, 0.5, 0.9]), theta=th, zeta=ze)
keep("ec", ec, ["J", "B", "mod_B", "dp_dr", "grad_rho", "Jac", "dPhi_dr", "Phi_edge", "pos"])
es = state.evaluate("pos", "mod_B", rho=1.0, theta=np.linspace(0, 2 * np.pi, 9), zeta=np.linspace(0, 2 * np.pi, 7))
keep("es", es, ["pos", "mod_B"])
# fig8_analysis.py ballooning input: PEST grid along field lines
rr = 0.5
iota = float(state.evaluate("iota", rho=[rr], theta="int", zeta="int").iota.values[0])
zl = np.linspace(-np.pi, np.pi, 33)
alphas = np.linspace(0, 2 * np.pi, 4, endpoint=False)
thP = alphas[:, None] + iota * zl[None, :]
e = state.evaluate_sfl("B", "mod_B", "kappa_B", "grad_rho", "grad_theta_P", "grad_zeta", "dp_dr", "iota", "diota_dr",
                       "B_contra_z", rho=[rr], theta=thP, zeta=np.broadcast_to(zl, thP.shape).copy(), sfl="pest")
keep("sfl", e, ["B", "mod_B", "kappa_B", "grad_rho", "grad_theta_P", "grad_zeta", "dp_dr", "iota", "diota_dr", "B_contra_z"])
t2 = time.time()
res["time"] = np.array([t1 - t0, t2 - t1])
np.savez(outfile, **res)
print(f"{res['backend']}: {len(res)} arrays, primitives {t1 - t0:.2f} s, quantities {t2 - t1:.2f} s -> {outfile}")
