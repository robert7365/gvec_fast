"""Compare two p4_eval.py outputs (Fortran and C backend).
usage: p4_cmp.py <fortran.npz> <c.npz> [--rtol 1e-8] [--show 15]
Per array: bit-identical or max |a-b| / max(|a|) (norm-relative, robust to zeros). Exit 1 if any array exceeds rtol
or keys/shapes differ."""
import argparse
import sys

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("f"); ap.add_argument("c")
ap.add_argument("--rtol", type=float, default=1e-8)
ap.add_argument("--show", type=int, default=15)
a = ap.parse_args()
F, C = np.load(a.f), np.load(a.c)
skip = {"backend", "time"}
keys = sorted((set(F.files) | set(C.files)) - skip)
bad, same, rows = 0, 0, []
for k in keys:
    if k not in F.files or k not in C.files:
        print(f"MISSING {k}"); bad += 1; continue
    x, y = F[k], C[k]
    if x.shape != y.shape:
        print(f"SHAPE {k}: {x.shape} vs {y.shape}"); bad += 1; continue
    if x.dtype.kind not in "fc" :
        ok = np.array_equal(x, y)
        same += ok; bad += not ok
        if not ok: print(f"DIFF {k}: {x} vs {y}")
        continue
    if np.array_equal(x, y, equal_nan=True):
        same += 1; continue
    scale = np.nanmax(np.abs(x)) if x.size else 0.0
    d = np.nanmax(np.abs(x - y)) / (scale if scale > 0 else 1.0)
    rows.append((d, k))
    if not d <= a.rtol:
        bad += 1
rows.sort(reverse=True)
n = len(keys)
print(f"{n} arrays: {same} bit-identical, {len(rows)} differ at rounding level or more, {bad} above rtol={a.rtol:g}")
for d, k in rows[: a.show]:
    print(f"   {k:40s} max rel diff {d:.2e}{'  FAIL' if not d <= a.rtol else ''}")
print(f"time Fortran {F['time']} s, C {C['time']} s")
sys.exit(1 if bad else 0)
