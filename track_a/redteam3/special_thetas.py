"""Target 4: special angles / boundary thresholds / large m.  For the exact point set (points_narrow) at each t, the optimal weight vector n
(M_j = Q/2 - n_j) and E*4^m, for t = k*pi/8 + delta (theta = k*pi/4 + 2 delta) incl. t = 0 ~ pi/4 (invariance t -> t+pi/4 verified in E251),
and the share of optimal vectors that touch the box boundary (M_j in {0, Q}) or have two equal thresholds."""
import math, sys, numpy as np
from search import points_narrow
def best(m, t):
    Q = 2 ** m
    phi, rho, al, n = points_narrow(m, t - 1e-9, t + 1e-9, 14.0)
    ek = np.sqrt(rho + 4 * al * np.sin((phi - t) / 2) ** 2)
    k = int(np.argmin(ek)); return ek[k] * Q * Q, tuple(int(v) for v in n[:, k])
rng = np.random.default_rng(3)
print("special angles: E*4^m at t = pi/4 + d (i.e. theta = 0 + 2d mod pi/2 shifts) and t = pi/8 + d (theta = pi/4 + 2d)")
for m in (6, 9, 12, 15, 18, 19):
    Q = 2 ** m; out = []
    for base, nm in ((math.pi / 4, "pi/4"), (math.pi / 8, "pi/8")):
        for d in (0.0, -1 / Q ** 2, -1 / Q, -1e-9, -1e-3):     # only d<=0 so t stays in [pi/8 - .., pi/4] (the wedge, first quadrant)
            t = base + d
            e, n = best(m, t); out.append(f"{nm}{d:+.0e}:{e:.2f}")
    print(f"m={m}: " + "  ".join(out), flush=True)
print("boundary / equal thresholds among optimal vectors (random t, m = 6..19, 60 each)")
for m in range(6, 20):
    Q = 2 ** m; nb = 0; neq = 0; maxe = 0; nM0 = 0; nMQ = 0; tot = 60
    for t in rng.uniform(math.pi / 8 + 1e-6, math.pi / 4 - 1e-6, tot):
        e, n = best(m, t); M = [Q // 2 - v for v in n]; maxe = max(maxe, e)
        nM0 += any(v == 0 for v in M); nMQ += any(v == Q for v in M); neq += len(set(M)) < 4
    print(f"m={m}: some M_j=0 in {nM0}/{tot}, some M_j=Q in {nMQ}/{tot}, equal thresholds in {neq}/{tot}; max E*4^m {maxe:.2f}", flush=True)
print("large m (double precision, E ~ 1e-13 so phase error eps/E ~ 1e-3: only the order of magnitude is meaningful)")
for m in (20, 21, 22):
    Q = 2 ** m; v = [best(m, t)[0] for t in rng.uniform(math.pi / 8, math.pi / 4, 25)]
    print(f"m={m}: 25 random t: mean {np.mean(v):.3f} max {max(v):.3f}", flush=True)
