"""m = 18, 19: lower bound for sup_theta E*4^m from 3000 random thetas + exact window-sups around the 8 worst, then mpmath re-check of the worst."""
import math, sys, numpy as np, mpmath as mp
from search import points_narrow, sup_cover
from mp_check2 import best_mp
for m in (18, 19):
    Q = 2 ** m; rng = np.random.default_rng(100 + m)
    ts = rng.uniform(math.pi / 8, math.pi / 4, 3000)
    vals = []
    for t in ts:
        phi, rho, al, n = points_narrow(m, t - 1e-9, t + 1e-9, 14.0)
        vals.append(np.sqrt(rho + 4 * al * np.sin((phi - t) / 2) ** 2).min() * Q * Q)
    vals = np.array(vals); top = np.argsort(vals)[::-1][:8]
    print(f"m={m}: 3000 random t: mean {vals.mean():.3f} p99 {np.percentile(vals,99):.3f} max {vals.max():.3f}", flush=True)
    best = (0, None)
    for i in top:
        t = ts[i]; w = 4e-5
        phi, rho, al, n = points_narrow(m, t - w, t + w, 14.0)
        sup, g = sup_cover(phi, rho, al, t - w, t + w, 14.0 / Q ** 2, iters=45)
        if sup is None: print("cover failed"); continue
        tt = 0.5 * (g[0][0] + g[0][1]) if g else t
        print(f"   window around t={t:.6f}: exact window sup {sup*Q*Q:.4f} at t={tt:.9f}", flush=True)
        if sup * Q * Q > best[0]: best = (sup * Q * Q, tt)
    ed, emp, same, n, en = best_mp(m, best[1])
    print(f"m={m}: best window sup (lower bound for the global sup) {best[0]:.4f} at t={best[1]:.9f}; mp E*4^m there {emp*Q*Q:.5f} (double {ed*Q*Q:.5f}), vector n={tuple(int(v) for v in n)}, any |n_j|=Q/2 : {any(abs(int(v))==Q//2 for v in n)}", flush=True)
