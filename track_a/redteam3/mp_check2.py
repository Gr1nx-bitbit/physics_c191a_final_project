"""High-precision (mpmath, 50 digits) re-evaluation of the OPTIMAL four-type error for m = 12..19 (E252+ target 2).
For each theta: enumerate ALL weight vectors with E <= 14/Q^2 at t (points_narrow, exact point set), evaluate E in double (cancellation-free
rewriting of search.py), take the 40 best, re-evaluate those 40 in mpmath, and report (i) the mp optimum, (ii) double optimum vs mp optimum
(relative), (iii) whether the double argmin was the mp argmin.  Also E^2 = 2 - 2 alpha cos(arg z - t) evaluated NAIVELY in double (the closed
form of E502 (a)) to quantify the cancellation.   usage: mp_check2.py m_lo m_hi ntheta"""
import math, sys
import numpy as np, mpmath as mp
from search import points_narrow
mp.mp.dps = 50
def E_mp(n, Q, t):
    w = mp.e ** (1j * mp.pi / 4)
    z = sum(mp.mpf(int(n[j])) * w ** j for j in range(4)) / (2 * Q)
    r = abs(z); al = 3 * r - 4 * r ** 3
    return mp.sqrt(2 - 2 * al * mp.cos(mp.arg(z) - t))
def E_naive(n, Q, t):
    z = (n[0] + n[1] * np.exp(1j*np.pi/4) + n[2]*1j + n[3]*np.exp(3j*np.pi/4)) / (2 * Q)
    r = abs(z); al = 3 * r - 4 * r ** 3
    return math.sqrt(max(2 - 2 * al * math.cos(np.angle(z) - t), 0))
def best_mp(m, t, K=40):
    Q = 2 ** m
    phi, rho, al, n = points_narrow(m, t - 1e-9, t + 1e-9, 14.0)
    ek = np.sqrt(rho + 4 * al * np.sin((phi - t) / 2) ** 2)
    idx = np.argsort(ek)[:K]
    tm = mp.mpf(t)
    vals = [(E_mp(n[:, k], Q, tm), k) for k in idx]
    emp, kmp = min(vals)
    return float(ek[idx[0]]), float(emp), (kmp == idx[0]), n[:, kmp], float(E_naive(n[:, idx[0]], Q, t))
if __name__ == "__main__":
    mlo, mhi, nt = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    rng = np.random.default_rng(12)
    worst = {12: 0.752853785812537, 14: 0.5203016683, 16: 0.6999151648206243, 18: 0.6483768528366289}
    for m in range(mlo, mhi + 1):
        Q = 2 ** m; ts = list(rng.uniform(math.pi / 8, math.pi / 4, nt))
        if m in worst: ts = [worst[m]] + ts
        rels, same, naive, vals = [], 0, [], []
        for t in ts:
            ed, emp, same_k, n, en = best_mp(m, t)
            rels.append(abs(ed - emp) / emp); same += same_k; naive.append(abs(en - emp) / emp); vals.append(emp * Q * Q)
        w0 = (vals[0] if m in worst else None)
        print(f"m={m}: {len(ts)} thetas; mp E*4^m: mean {np.mean(vals):.3f} max {max(vals):.3f}" + (f" (tabulated worst t: {w0:.5f})" if w0 else "") +
              f"; double(optimum, cancellation-free form) vs mp rel diff max {max(rels):.1e}; double argmin == mp argmin in {same}/{len(ts)}; "
              f"naive closed-form double vs mp rel diff max {max(naive):.1e}", flush=True)
