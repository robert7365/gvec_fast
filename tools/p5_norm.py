#!/usr/bin/env python3
"""Norm-relative difference of GVEC outputs (acceptance rule: states 1e-12, CSV 1e-9, same file set).
usage: p5_norm.py <ref_dir> <test_dir>
State files (*_State_*.dat): ||a-b||_2 / ||a||_2 over all numeric tokens. CSV: max over columns of ||a-b|| / ||a||
(non-numeric columns skipped), also the row counts."""
import glob, os, re, sys
import numpy as np

NUM = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?$")

def nums(path):
    v = []
    for line in open(path):
        for t in line.replace(",", " ").split():
            if NUM.match(t):
                v.append(float(t.replace("D", "E").replace("d", "e")))
    return np.array(v)

def csv_cols(path):
    rows = [l.strip().split(",") for l in open(path) if l.strip() and not l.startswith("#")]
    rows = [r for r in rows if all(NUM.match(x.strip()) for x in r)]
    return np.array([[float(x) for x in r] for r in rows])

ref, tst = sys.argv[1], sys.argv[2]
rc = 0
for f in sorted(glob.glob(os.path.join(ref, "*_State_*.dat")) + glob.glob(os.path.join(ref, "logMinimizer_*.csv"))):
    g = os.path.join(tst, os.path.basename(f))
    if not os.path.exists(g):
        print("MISSING", os.path.basename(f)); rc = 1; continue
    if f.endswith(".csv"):
        a, b = csv_cols(f), csv_cols(g)
        if a.shape != b.shape:
            print("ROWS DIFFER", os.path.basename(f), a.shape, b.shape); rc = 1; continue
        w = 0.0; wc = -1
        for c in range(a.shape[1]):
            if c == 1: continue  # runtime(s)
            na = np.linalg.norm(a[:, c])
            if na == 0: continue
            e = np.linalg.norm(a[:, c] - b[:, c]) / na
            if e > w: w, wc = e, c
        tol = 1e-9
    else:
        a, b = nums(f), nums(g)
        if a.shape != b.shape:
            print("SIZE DIFFERS", os.path.basename(f)); rc = 1; continue
        w = np.linalg.norm(a - b) / np.linalg.norm(a); wc = -1
        tol = 1e-12
    ok = w <= tol
    rc |= (not ok)
    print(f"{'ok  ' if ok else 'FAIL'} {w:9.2e} (tol {tol:.0e}) {os.path.basename(f)}" + (f" col {wc}" if wc >= 0 else ""))
sys.exit(rc)
