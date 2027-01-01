"""Where do two dump arrays differ? usage: dump_where.py <fdir> <cdir> <name.itNNNNNN.bin> [max elements]"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gvecdump as gd  # noqa: E402

fd, cd, name = sys.argv[1:4]
mx = int(sys.argv[4]) if len(sys.argv) > 4 else 12
a, b = gd.read(os.path.join(fd, name)), gd.read(os.path.join(cd, name))
print(name, "shape", a.shape, "max|a| =", np.max(np.abs(a)), "n elements:", a.size)
idx = np.argwhere(a != b)
print("differing elements:", len(idx))
amax = np.max(np.abs(a))
for ix in idx[:mx]:
    t = tuple(ix)
    x, y = a[t], b[t]
    ulp = np.spacing(abs(x)) if x != 0 else float("nan")
    print(f"  {t}: fortran {x!r}  c {y!r}  diff {y - x:.3e}  = {(y - x) / ulp:+.1f} ulp, diff/max|a| = {(y - x) / amax:.2e}")
