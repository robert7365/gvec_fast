"""Compare two p6_boozer_eval.py outputs (Fortran and C backend) on the arrays present in both.
usage: p6_cmp.py <fortran.npz> <c.npz> [--rtol 1e-12] [--all]
Per array: bit-identical or max|a-b| / max|a|. Exit 1 if a case failed in one of them or an array exceeds rtol."""
import argparse
import sys

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("f"); ap.add_argument("c")
ap.add_argument("--rtol", type=float, default=1e-12)
ap.add_argument("--all", action="store_true", help="list bit-identical arrays too")
a = ap.parse_args()
F, C = np.load(a.f), np.load(a.c)
keys = sorted((set(F.files) & set(C.files)) - {"backend", "time"})
only_c = sorted(set(C.files) - set(F.files) - {"backend", "time"})
bad = same = 0
rows = []
for k in keys:
    x, y = F[k], C[k]
    if x.shape != y.shape:
        print(f"SHAPE {k}: {x.shape} vs {y.shape}"); bad += 1; continue
    if x.dtype.kind not in "fc":
        ok = np.array_equal(x, y)
        same += ok; bad += not ok
        if not ok: print(f"DIFF {k}: {x} vs {y}")
        elif a.all: print(f"same     {k}")
        continue
    if np.array_equal(x, y, equal_nan=True):
        same += 1
        if a.all: print(f"bit-same {k}")
        continue
    scale = np.nanmax(np.abs(x)) if x.size else 0.0
    d = np.nanmax(np.abs(x - y)) / (scale if scale > 0 else 1.0)
    rows.append((d, k))
    bad += not d <= a.rtol
rows.sort(reverse=True)
print(f"{len(keys)} arrays compared: {same} bit-identical, {len(rows)} differ, {bad} above rtol={a.rtol:g}"
      + (f"; only in C: {only_c}" if only_c else ""))
for d, k in rows[:30]:
    print(f"   {k:34s} max rel diff {d:.2e}{'  FAIL' if not d <= a.rtol else ''}")
cases = sorted({k.rsplit("_ok", 1)[0] for k in keys if k.endswith("_ok")})
print("cases:", ", ".join(f"{c}(F={int(F[c + '_ok'])},C={int(C[c + '_ok'])})" for c in cases))
sys.exit(1 if bad else 0)
