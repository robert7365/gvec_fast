"""Boozer transform: error paths and object lifetime on the current pygvec backend; prints one line per check.
usage: python [-m gvec_cbackend] p6_boozer_errors.py <parameter.ini> <statefile>
The output of the Fortran and the C backend must be identical (tools/p6_errors.sh diffs them).
pygvec unbinds the state when a call fails, which drops its Boozer objects, so every check makes a fresh object."""
import gc
import sys

import numpy as np

import gvec
from gvec.lib import _state

pf, sf = sys.argv[1:3]


def check(name, fn):
    try:
        r = fn()
        print(f"{name}: ok {r if r is not None else ''}")
    except BaseException as e:  # noqa: BLE001
        print(f"{name}: {type(e).__name__}: {str(e).strip()[:160]}")


state = gvec.load_state(pf, sf)
M, N = state.get_mn_max()
rho = np.array([0.3, 0.6])
tz = np.asfortranarray(np.random.default_rng(5).uniform(0, 6, (2, 6)))
kw = dict(M=M + 1, N=N + 1)
nyq = (4 * (M + 1) + 1, 4 * (N + 1) + 1)


def fresh():
    return state.get_boozer(rho, **kw)


def lib_init(mn_nyq, sc, r):
    fresh()  # binds the state
    return _state.init_boozer((M + 1, N + 1), mn_nyq, sc, 1, np.array([r]), True)


check("rho above 1 (python check)", lambda: state.get_boozer(np.array([0.5, 1.2]), **kw))
check("rho below 1e-4 (python check)", lambda: state.get_boozer(np.array([0.0, 0.5]), **kw))
check("M below lambda M", lambda: state.get_boozer(rho, M=M - 1, N=N))
check("bad sincos", lambda: state.get_boozer(rho, sincos="x", **kw))
check("lib init rho=0", lambda: lib_init(nyq, " _sin_", 0.0))
check("lib init rho>1", lambda: lib_init(nyq, " _sin_", 1.5))
check("lib init mn_nyq too small", lambda: lib_init((3, 3), " _sin_", 0.5))
check("lib init bad sin_cos", lambda: lib_init(nyq, "xxxxxxxx", 0.5))
check("lib init ok", lambda: lib_init(nyq, " _sin_", 0.5).nrho)

b = fresh()
check("props", lambda: (b.nrho, b.initialized, b.relambda, b.lambda_.shape, b.nu.shape))
check("angles rad out of range", lambda: state.get_boozer_angles(fresh(), tz, 5))
check("angles bad shape", lambda: state.get_boozer_angles(fresh(), np.zeros((3, 4))))
check("eval bad quantity", lambda: state.evaluate_boozer_list_tz_all(fresh(), "XX", [0], tz))
check("eval rad negative", lambda: state.evaluate_boozer_list_tz_all(fresh(), "LA", [-1], tz))
b = fresh()
check("eval ok", lambda: [a.shape for a in state.evaluate_boozer_list_tz_all(b, "NU", [0, 1], tz)])
check("angles ok", lambda: state.get_boozer_angles(b, tz).shape)
# a far start point: the Newton search must end the same way in both backends (converged or the same abort)
check("angles far start", lambda: np.round(state.get_boozer_angles(b, np.asfortranarray([[100.0, -50.0], [30.0, 7.0]]), 0), 10).tolist())
b = fresh()
# several objects at once, then drop the first, then use the second
b2 = state.get_boozer(np.array([0.5]), **kw)
check("two objects", lambda: (b.nrho, b2.nrho))
del b
gc.collect()
check("second after first deleted", lambda: state.get_boozer_angles(b2, tz).shape)
# re-binding: new state after the old one is gone, with objects from the old one dropped
del b2, state
gc.collect()
state2 = gvec.load_state(pf, sf)
b3 = state2.get_boozer(rho, **kw)
check("new state, new object", lambda: state2.get_boozer_angles(b3, tz).shape)
del b3
gc.collect()
print("done")
