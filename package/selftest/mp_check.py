#!/usr/bin/env python3
"""Worker processes must use the same backend as the parent (multiprocessing, spawn and fork).
usage: mp_check.py   (run with GVEC_BACKEND=c; prints the backend seen by the parent and by 2 workers per start method)"""
import multiprocessing as mp
import sys


def backend(_):
    import gvec

    return getattr(gvec.lib, "BACKEND", "fortran")


if __name__ == "__main__":
    import gvec

    parent = getattr(gvec.lib, "BACKEND", "fortran")
    seen = {"parent": parent}
    for method in ("spawn", "fork"):
        with mp.get_context(method).Pool(2) as pool:
            seen[method] = sorted(set(pool.map(backend, range(4))))
    print(seen)
    ok = parent == "c" and all(v == ["c"] for k, v in seen.items() if k != "parent")
    sys.exit(0 if ok else 1)
