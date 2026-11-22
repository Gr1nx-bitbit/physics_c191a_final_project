"""Exact sup_theta of the true optimal error (exhaustive over all weight vectors) for m = 3..M, wedge t in [pi/8, pi/4]
(equivalent to [0, pi/8] by the verified symmetry t -> pi/4 - t).  Prints sup E*4^m and the worst t, and E*4^m at nearby
adversarial t (multiples of pi/8, near 0 / pi are covered by symmetry)."""
import sys, math, time
import numpy as np
from search import *
mmin, mmax = int(sys.argv[1]), int(sys.argv[2])
for m in range(mmin, mmax + 1):
    Q = 2 ** m
    t0 = time.time()
    chi = min(14.0, 0.2 * Q * Q)
    while True:
        phi, rho, al, n = points(m, math.pi / 8, math.pi / 4, chi)
        sup, g = sup_cover(phi, rho, al, math.pi / 8, math.pi / 4, chi / Q ** 2)
        if sup is not None:
            break
        chi *= 1.5
    tw = 0.5 * (g[0][0] + g[0][1]) if g else float('nan')
    print(f"m={m:2d} points={len(phi):9d} c_hi={chi:5.1f}  sup E*4^m = {sup*Q*Q:8.4f}  worst t = {tw:.9f} (theta={2*tw:.9f}; t/(pi/8) = {tw/(math.pi/8):.6f})   [{time.time()-t0:.0f}s]", flush=True)
