#!/usr/bin/env python3
"""Compare GVEC outputs of two directories (pure Python, no numpy needed).
usage: compare_outputs.py <reference_dir> <test_dir>
State files (*_State_*.dat): norm-relative difference over all numeric tokens, tolerance 1e-12.
Minimizer log (logMinimizer_*.csv): per column norm-relative difference, tolerance 1e-9; the runtime column is skipped
and the energy-difference columns min_dW, max_dW, sum_dW (differences of two energies, rounding sensitive) use 1e-6.
Prints a one-line summary and exits 1 if a file is missing or a tolerance is exceeded."""
import glob
import math
import os
import re
import sys

NUM = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?$")


def tonum(t):
    return float(t.replace("D", "E").replace("d", "e"))


def state_numbers(path):
    v = []
    for line in open(path):
        for t in line.replace(",", " ").split():
            if NUM.match(t):
                v.append(tonum(t))
    return v


def csv_columns(path):
    rows = []
    for line in open(path):
        parts = [p.strip() for p in line.strip().split(",") if p.strip()]
        if parts and all(NUM.match(p) for p in parts):
            rows.append([tonum(p) for p in parts])
    return rows


def nrel(a, b):
    na = math.sqrt(sum(x * x for x in a))
    d = math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))
    return 0.0 if d == 0.0 else (d / na if na > 0 else float("inf"))


def compare_dirs(ref, tst):
    msgs, worst_state, worst_csv, bad = [], 0.0, 0.0, 0
    files = sorted(glob.glob(os.path.join(ref, "*_State_*.dat")) + glob.glob(os.path.join(ref, "logMinimizer_*.csv")))
    files = [f for f in files if not os.path.basename(f).startswith("restart")]
    if not files:
        return False, "no reference files found in " + ref
    for f in files:
        g = os.path.join(tst, os.path.basename(f))
        if not os.path.exists(g):
            return False, "missing output file " + os.path.basename(f)
        if f.endswith(".csv"):
            a, b = csv_columns(f), csv_columns(g)
            if len(a) != len(b):
                return False, f"{os.path.basename(f)}: {len(a)} rows in the reference, {len(b)} in the result"
            for c in range(len(a[0])):
                if c == 1:  # runtime
                    continue
                tol = 1e-6 if c in (5, 6, 7) else 1e-9
                e = nrel([r[c] for r in a], [r[c] for r in b])
                if c not in (5, 6, 7):
                    worst_csv = max(worst_csv, e)
                if e > tol:
                    bad += 1
                    msgs.append(f"{os.path.basename(f)} column {c}: {e:.2e} > {tol:g}")
        else:
            a, b = state_numbers(f), state_numbers(g)
            if len(a) != len(b):
                return False, f"{os.path.basename(f)}: different number of values"
            e = nrel(a, b)
            worst_state = max(worst_state, e)
            if e > 1e-12:
                bad += 1
                msgs.append(f"{os.path.basename(f)}: {e:.2e} > 1e-12")
    ident = worst_state == 0.0 and worst_csv == 0.0
    summary = f"{len(files)} files, states {worst_state:.2e}, minimizer log {worst_csv:.2e}" + (" (bit-identical)" if ident else "")
    return bad == 0, summary if bad == 0 else "; ".join(msgs[:4])


if __name__ == "__main__":
    ok, s = compare_dirs(sys.argv[1], sys.argv[2])
    print(s)
    sys.exit(0 if ok else 1)
