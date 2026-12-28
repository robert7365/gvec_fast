"""Number of non-bit-identical entries per column (2-D view: first dim x rest) between the Fortran and C dumps
of a test work directory. With -r: per row (first index) instead, i.e. per field of packed records.
usage: dump_coldiff.py [-r] <workdir with f/ and c/> <dump name without .it000000.bin>..."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gvecdump as g
args = sys.argv[1:]
rows = args[0] == '-r'
if rows:
    args = args[1:]
W = args[0]
for nm in args[1:]:
    a = g.read(f'{W}/f/{nm}.it000000.bin'); b = g.read(f'{W}/c/{nm}.it000000.bin')
    a = a.reshape(a.shape[0], -1); b = b.reshape(b.shape[0], -1)
    if rows:
        a, b = a.T, b.T
    out = []
    for d in range(a.shape[1]):
        nd = int(np.count_nonzero(a[:, d] != b[:, d]))
        if nd or not rows:
            out.append(f'{d}:{nd}')
    print(nm, ' '.join(out))
