"""EXACT sup_theta of the optimal four-type error for large m by tiling the wedge t in [pi/8, pi/4] with narrow windows
(points_narrow: all weight vectors with E <= c_hi/Q^2 in the window) and the interval-cover characterisation, in parallel.
Usage: python sup_parallel.py m width [c_hi] [procs]"""
import sys, math, time
import numpy as np
from multiprocessing import Pool
from search import points_narrow, gaps, sup_cover

m = int(sys.argv[1]); width = float(sys.argv[2])
c_hi = float(sys.argv[3]) if len(sys.argv) > 3 else 11.0
procs = int(sys.argv[4]) if len(sys.argv) > 4 else 12
Q = 2 ** m
T0, T1 = math.pi / 8, math.pi / 4

def local(args):
    a, b, S = args           # S: threshold in units E*Q^2 below which the window is declared harmless
    phi, rho, al, n = points_narrow(m, a, b, c_hi)
    e_hi = c_hi / Q ** 2
    if len(phi) == 0 or gaps(phi, rho, al, e_hi, a, b):
        return (None, a, b, len(phi))
    if S is not None and not gaps(phi, rho, al, S / Q ** 2 * (1 + 1e-9), a, b):
        return (S, a, b, len(phi))          # sup in this window <= S
    sup, g = sup_cover(phi, rho, al, a, b, e_hi, iters=50)
    return (sup * Q * Q, 0.5 * (g[0][0] + g[0][1]) if g else a, b, len(phi))

if __name__ == "__main__":
    t0 = time.time()
    nw = int(round((T1 - T0) / width))
    edges = np.linspace(T0, T1, nw + 1)
    tasks = [(edges[i], edges[i + 1]) for i in range(nw)]
    rng = np.random.default_rng(0)
    with Pool(procs) as pool:
        # pass 1: sample windows fully to get S0
        samp = [tasks[i] for i in rng.choice(nw, size=min(nw, 4 * procs), replace=False)]
        r1 = pool.map(local, [(a, b, None) for a, b in samp])
        if any(r[0] is None for r in r1):
            print("cover failed at c_hi; increase c_hi"); sys.exit(1)
        S0 = max(r[0] for r in r1) * 0.999
        print(f"m={m} windows={nw} pass1 S0={S0:.4f}  ({time.time()-t0:.0f}s)", flush=True)
        res = pool.imap_unordered(local, [(a, b, S0) for a, b in tasks], chunksize=4)
        best = (0, None); npts = 0; fail = 0; done = 0; hist = []
        for r in res:
            done += 1
            if r[0] is None:
                fail += 1; continue
            npts += r[3]
            if r[0] > best[0] + 1e-12 and r[0] > S0 * 1.0000001:
                best = (r[0], r[1])
            if done % max(1, nw // 20) == 0:
                print(f"  {done}/{nw} windows, best so far {max(best[0], S0):.4f}  ({time.time()-t0:.0f}s)", flush=True)
    if fail:
        print("WINDOWS FAILED:", fail)
    sup = max(best[0], S0)
    print(f"m={m}: exact sup E*4^m = {sup:.5f} (>= S0={S0:.4f}; {'window max' if best[1] else 'attained in pass-1 window'}) at t={best[1]}  total points {npts}  [{time.time()-t0:.0f}s]")
