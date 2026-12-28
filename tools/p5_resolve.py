#!/usr/bin/env python3
"""Resolve sampler_raw.txt (module offsets) to function names with nm. usage: p5_resolve.py <exe> [sampler_raw.txt] [top]"""
import bisect, collections, subprocess, sys

exe = sys.argv[1]
raw = sys.argv[2] if len(sys.argv) > 2 else "sampler_raw.txt"
top = int(sys.argv[3]) if len(sys.argv) > 3 else 25
syms = []
for line in subprocess.run(["nm", "-n", "--defined-only", exe], capture_output=True, text=True).stdout.splitlines():
    p = line.split()
    if len(p) == 3 and p[1] in "tTwW":
        syms.append((int(p[0], 16), p[2]))
addrs = [a for a, _ in syms]
cnt = collections.Counter()
n = 0
for s in open(raw):
    off = int(s, 16)
    i = bisect.bisect_right(addrs, off) - 1
    cnt[syms[i][1] if i >= 0 else "?"] += 1
    n += 1
for name, c in cnt.most_common(top):
    print(f"{c * 0.002:7.2f} s {100.0 * c / n:5.1f} %  {name}")
