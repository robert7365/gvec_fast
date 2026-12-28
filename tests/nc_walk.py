#!/usr/bin/env python3
"""Reference for test_nc.c: same walk and output using netCDF4 (python)."""
import sys

import netCDF4
import numpy as np

FNV0, FNVP = 1469598103934665603, 1099511628211


def fnv(b):
    h = FNV0
    for x in b:
        h ^= x
        h = (h * FNVP) & 0xFFFFFFFFFFFFFFFF
    return h


def walk(g, prefix):
    for name, v in g.variables.items():
        if v.dtype.kind in "SUO":
            continue
        a = np.asarray(v[:].data if np.ma.isMaskedArray(v[:]) else v[:])
        dims = ",".join(str(d) for d in reversed(a.shape))
        if v.dtype.kind == "f":
            h = fnv(np.ascontiguousarray(a, dtype="<f8").tobytes())
            s = f"{prefix}{name} ({dims}) f {h:016x}"
            if a.ndim == 0:
                x = repr(float(a))
                s += f" scalar={float(a):.17g} check={float(a):.17g}"
        else:
            h = fnv(np.ascontiguousarray(a, dtype="<i8").tobytes())
            s = f"{prefix}{name} ({dims}) i {h:016x}"
            if a.ndim == 0:
                s += f" scalar={int(a)} check={int(a)}"
        print(s)
    for gname, sub in g.groups.items():
        walk(sub, f"{prefix}{gname}/")


for f in sys.argv[1:]:
    with netCDF4.Dataset(f) as ds:
        ds.set_auto_mask(False)
        walk(ds, "")
