#!/usr/bin/env python3
"""Print radial structure (Lagrange radii) of disk/halo components in first & last frame of a run dir."""
import re, sys, pathlib, numpy as np
def load(p):
    t = open(p).read()
    arr = lambda name, nc=1: np.fromstring(re.search(r'Name="%s"[^>]*>\s*(.*?)</DataArray>' % name, t, re.S).group(1), sep=" ").reshape(-1, nc)
    P = np.fromstring(re.search(r'<Points>.*?format="ascii">\s*(.*?)</DataArray>', t, re.S).group(1), sep=" ").reshape(-1, 3)
    return P, arr("component")[:, 0].astype(int), arr("galaxy_id")[:, 0].astype(int)
d = pathlib.Path(sys.argv[1]); fr = sorted(d.glob("frame_*.vtp"))
for f in (fr[0], fr[-1]):
    P, c, g = load(f); P = P - P[c == 0][0]  # centre on galaxy-1 bulge (first)
    r = np.linalg.norm(P, axis=1); Rc = np.hypot(P[:, 0], P[:, 1])
    out = [f.name]
    for name, k in (("disk", 1), ("halo", 2)):
        if (c == k).any(): out.append(f"{name}: r50={np.median(r[c==k]):.2f} r90={np.percentile(r[c==k],90):.2f}")
    print("  ".join(out))
