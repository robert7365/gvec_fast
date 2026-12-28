#!/usr/bin/env python3
"""Read and compare GVEC array dumps (format GVECDMP1).

File layout (little endian):
    8 bytes  magic b"GVECDMP1"
    int64    ndim
    int64    dims[ndim]          (Fortran shape, first index fastest)
    int64    dtype               1 = float64, 2 = int64
    data     prod(dims) values in Fortran (column-major) order

Files are named <name>.it<iter:06d>.bin inside a dump directory, listed in index.txt.

usage:
    gvecdump.py list <dir>
    gvecdump.py show <file.bin> [--n 10]
    gvecdump.py compare <ref_dir> <test_dir> [--rtol 1e-12] [--atol 1e-14] [--only PATTERN]
The comparison uses max|a-b| / max(max|a|, atol/rtol) per array (a norm-wise relative error,
robust against entries that are zero in one run and round-off in the other) and also reports the
worst element-wise relative error. Exit code 1 if any array exceeds rtol or is missing / differs in shape.
"""
import argparse
import fnmatch
import os
import struct
import sys

import numpy as np

MAGIC = b"GVECDMP1"


def read(path):
    with open(path, "rb") as f:
        if f.read(8) != MAGIC:
            raise ValueError(f"{path}: bad magic")
        (ndim,) = struct.unpack("<q", f.read(8))
        dims = struct.unpack(f"<{ndim}q", f.read(8 * ndim)) if ndim else ()
        (dtype,) = struct.unpack("<q", f.read(8))
        dt = {1: "<f8", 2: "<i8"}[dtype]
        n = int(np.prod(dims)) if ndim else 1
        data = np.frombuffer(f.read(8 * n), dtype=dt, count=n)
    return data.reshape(dims, order="F") if ndim else data[0]


def files(d):
    return sorted(f for f in os.listdir(d) if f.endswith(".bin"))


def compare(ref_dir, test_dir, rtol, atol, only):
    bad = 0
    names = [f for f in files(ref_dir) if not only or fnmatch.fnmatch(f, only)]
    if not names:
        print("no dump files in", ref_dir)
        return 1
    for f in names:
        g = os.path.join(test_dir, f)
        if not os.path.exists(g):
            print(f"MISSING {f}")
            bad += 1
            continue
        a, b = np.atleast_1d(read(os.path.join(ref_dir, f))), np.atleast_1d(read(g))
        if a.shape != b.shape:
            print(f"SHAPE   {f} {a.shape} vs {b.shape}")
            bad += 1
            continue
        if a.dtype.kind == "i":
            ok = np.array_equal(a, b)
            print(f"{'OK  ' if ok else 'FAIL'}    {f:50s} int array {'equal' if ok else 'DIFFERENT'}")
            bad += not ok
            continue
        floor = atol / rtol if rtol > 0 else np.finfo(float).tiny
        scale = max(np.max(np.abs(a)) if a.size else 0.0, floor)
        dmax = np.max(np.abs(a - b)) if a.size else 0.0
        normrel = dmax / scale
        with np.errstate(divide="ignore", invalid="ignore"):
            el = np.abs(a - b) / np.maximum(np.maximum(np.abs(a), np.abs(b)), max(atol, np.finfo(float).tiny))
        elrel = float(np.nanmax(el)) if a.size and not np.all(np.isnan(el)) else 0.0
        ok = normrel <= rtol and np.all(np.isfinite(b)) == np.all(np.isfinite(a))
        print(f"{'OK  ' if ok else 'FAIL'}    {f:50s} norm-rel {normrel:9.2e}  max elem-rel {elrel:9.2e}  shape {a.shape}")
        bad += not ok
    extra = sorted(set(files(test_dir)) - set(files(ref_dir)))
    if extra:
        print(f"note: {len(extra)} dump files only in {test_dir}, e.g. {extra[:3]}")
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("list"); p.add_argument("dir")
    p = sub.add_parser("show"); p.add_argument("file"); p.add_argument("--n", type=int, default=10)
    p = sub.add_parser("compare"); p.add_argument("ref"); p.add_argument("test")
    p.add_argument("--rtol", type=float, default=1e-12); p.add_argument("--atol", type=float, default=1e-14)
    p.add_argument("--only", default=None)
    a = ap.parse_args()
    if a.cmd == "list":
        for f in files(a.dir):
            x = np.atleast_1d(read(os.path.join(a.dir, f)))
            print(f"{f:50s} shape {x.shape} {x.dtype}")
        return 0
    if a.cmd == "show":
        x = read(a.file)
        x1 = np.ravel(np.atleast_1d(x), order="F")
        print(f"shape {np.shape(x)}, dtype {x1.dtype}, first {a.n} (Fortran order): {x1[:a.n]}")
        if x1.dtype.kind == "f" and x1.size:
            print(f"min {x1.min():.6e} max {x1.max():.6e} norm2 {np.linalg.norm(x1):.6e}")
        return 0
    return compare(a.ref, a.test, a.rtol, a.atol, a.only)


if __name__ == "__main__":
    sys.exit(main())
