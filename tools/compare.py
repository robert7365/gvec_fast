#!/usr/bin/env python3
"""Compare Fortran and C GVEC outputs.

usage: compare.py <fortran_dir> <c_dir> [--rtol 1e-9] [--atol 1e-12]

Compares, with a mixed relative/absolute tolerance:
  * logMinimizer_*.csv  (all columns except runtime)
  * *_State_*.dat       (every numeric token; header and text lines must match)
Exit code 0 if everything matches, 1 otherwise.
"""
import argparse, glob, os, re, sys

NUM = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?$")


def tonum(tok):
    return float(tok.replace("D", "E").replace("d", "e"))


def close(a, b, rtol, atol):
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b))


def cmp_lines(fa, fb, rtol, atol, skip_cols=(), skip_lines=()):
    la, lb = open(fa).read().splitlines(), open(fb).read().splitlines()
    if len(la) != len(lb):
        return [f"{os.path.basename(fa)}: line count {len(la)} vs {len(lb)}"], 0.0
    errs, worst = [], 0.0
    for i, (x, y) in enumerate(zip(la, lb), 1):
        if i in skip_lines:
            continue
        tx = [t for t in re.split(r"[,\s]+", x.strip()) if t]
        ty = [t for t in re.split(r"[,\s]+", y.strip()) if t]
        if len(tx) != len(ty):
            errs.append(f"{os.path.basename(fa)}:{i}: token count differs")
            continue
        for j, (a, b) in enumerate(zip(tx, ty)):
            if j in skip_cols:
                continue
            if NUM.match(a) and NUM.match(b):
                va, vb = tonum(a), tonum(b)
                d = abs(va - vb) / max(abs(va), abs(vb), atol / rtol if rtol else 1.0)
                worst = max(worst, d)
                if not close(va, vb, rtol, atol):
                    errs.append(f"{os.path.basename(fa)}:{i} col {j}: {a} vs {b}")
            elif a != b:
                errs.append(f"{os.path.basename(fa)}:{i} col {j}: '{a}' vs '{b}'")
    return errs, worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fortran_dir"); ap.add_argument("c_dir")
    ap.add_argument("--rtol", type=float, default=1e-9)
    ap.add_argument("--atol", type=float, default=1e-12)
    ap.add_argument("--maxerr", type=int, default=10)
    a = ap.parse_args()
    if os.path.isfile(a.fortran_dir) and os.path.isfile(a.c_dir):
        skip = (1,) if a.fortran_dir.endswith(".csv") else ()
        # state files: skip line 2 (outputLevel,fileID), which depends on the restart chain
        errs, worst = cmp_lines(a.fortran_dir, a.c_dir, a.rtol, a.atol, skip_cols=skip,
                                skip_lines=() if a.fortran_dir.endswith(".csv") else (2,))
        print(f"{'OK  ' if not errs else 'FAIL'} {os.path.basename(a.fortran_dir)} vs "
              f"{os.path.basename(a.c_dir)}  max rel diff {worst:.2e}")
        for e in errs[: a.maxerr]:
            print("   ", e)
        return 1 if errs else 0
    bad = 0
    pairs = [(f, "csv") for f in sorted(glob.glob(os.path.join(a.fortran_dir, "logMinimizer_*.csv")))]
    pairs += [(f, "dat") for f in sorted(glob.glob(os.path.join(a.fortran_dir, "*_State_*.dat")))]
    if not pairs:
        print("no reference files found"); return 1
    for f, kind in pairs:
        g = os.path.join(a.c_dir, os.path.basename(f))
        if not os.path.exists(g):
            print(f"MISSING {os.path.basename(f)}"); bad += 1; continue
        errs, worst = cmp_lines(f, g, a.rtol, a.atol, skip_cols=(1,) if kind == "csv" else ())
        status = "OK  " if not errs else "FAIL"
        print(f"{status} {os.path.basename(f)}  max rel diff {worst:.2e}")
        for e in errs[: a.maxerr]:
            print("   ", e)
        bad += bool(errs)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
