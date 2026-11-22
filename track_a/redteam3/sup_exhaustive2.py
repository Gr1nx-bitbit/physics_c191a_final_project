"""Exact sup over the wedge t in [pi/8, pi/4] split into sub-wedges (memory), using points_fast.  Usage: m_min m_max [n_sub]"""
import sys, math, time
import numpy as np
from search import *
mmin, mmax = int(sys.argv[1]), int(sys.argv[2])
nsub = int(sys.argv[3]) if len(sys.argv) > 3 else 1
for m in range(mmin, mmax + 1):
    Q = 2 ** m
    t0 = time.time()
    best = (0, None); tot_pts = 0
    edges = np.linspace(math.pi / 8, math.pi / 4, nsub + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        chi = min(11.0, 0.2 * Q * Q)
        while True:
            phi, rho, al, n = points_fast(m, a, b, chi)
            sup, g = sup_cover(phi, rho, al, a, b, chi / Q ** 2)
            if sup is not None:
                break
            chi *= 1.4
        tot_pts += len(phi)
        if sup * Q * Q > best[0]:
            best = (sup * Q * Q, 0.5 * (g[0][0] + g[0][1]) if g else float('nan'))
    print(f"m={m:2d} points={tot_pts:10d} sup E*4^m = {best[0]:8.4f}  worst t = {best[1]:.10f} (t/(pi/8) = {best[1]/(math.pi/8):.6f})   [{time.time()-t0:.0f}s]", flush=True)
