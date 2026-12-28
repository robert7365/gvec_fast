"""Compare two p6_newton_stress.py outputs: how many Boozer angle results differ in the last bits, and where.
usage: p6_newton_cmp.py <fortran.npz> <c.npz> [--show 5]"""
import argparse
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("f"); ap.add_argument("c"); ap.add_argument("--show", type=int, default=5)
a = ap.parse_args()
F, C = np.load(a.f), np.load(a.c)
tot_bad = 0
for name in sorted({k.split("_")[0] for k in F.files if k.endswith("_out")}):
    for q in ("lam", "nu"):
        print(f"{name}_{q}: {'bit-identical' if np.array_equal(F[f'{name}_{q}'], C[f'{name}_{q}']) else 'DIFFERENT'}")
    x, y = F[f"{name}_out"], C[f"{name}_out"]
    diff = x != y
    nb = int(diff.sum())
    tot_bad += nb
    ulp = np.abs(x - y) / np.spacing(np.abs(x))
    print(f"{name}_out: {x.size} values, {nb} differ ({100.0 * nb / x.size:.3f} %), max diff {np.abs(x - y).max():.2e}, "
          f"max {np.nanmax(ulp):.1f} ulp")
    idx = np.argwhere(diff)[: a.show]
    tz = F[f"{name}_tz"]
    for c, j, r in idx:
        print(f"   comp {c} point {j} rho-index {r}: F {x[c, j, r]!r} C {y[c, j, r]!r}  start {tz[:, j]}")
print("TOTAL differing values:", tot_bad)
