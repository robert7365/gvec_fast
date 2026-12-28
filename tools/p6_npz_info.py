#!/usr/bin/env python3
"""Summary of a p6_boozer_eval.py output: ok flags, errors, array shapes. usage: p6_npz_info.py <file.npz> [prefix]"""
import sys
import numpy as np

d = np.load(sys.argv[1])
pre = sys.argv[2] if len(sys.argv) > 2 else ""
for k in sorted(d.files):
    if not k.startswith(pre):
        continue
    a = d[k]
    if k.endswith("_ok") or k.endswith("_err") or k.endswith("_nrho"):
        print(f"{k:34s} {a}")
    else:
        print(f"{k:34s} {str(a.shape):16s} {a.dtype}  min {np.nanmin(a):.4e} max {np.nanmax(a):.4e}" if a.dtype.kind == "f" and a.size else f"{k:34s} {a.shape}")
