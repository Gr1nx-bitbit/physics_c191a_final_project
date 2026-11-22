"""High-precision (mpmath, 60 digits) re-evaluation of the true optimal error E*4^m at the exhaustive-search optimum vectors,
m = 12..19: at the worst t found by the exact sups (m=12,14,16) and at random t (all m, incl. 19)."""
import math, sys, numpy as np, mpmath as mp
from search import points_narrow
mp.mp.dps = 60
def E_mp(n, Q, t):
    w = mp.e ** (1j * mp.pi / 4)
    sig = sum(mp.mpf(n[j]) * w ** j for j in range(4))
    z = sig / (2 * Q)
    r = abs(z)
    al = 3 * r - 4 * r ** 3
    return mp.sqrt(2 - 2 * al * mp.cos(mp.arg(z) - t))
def best(m, t):
    Q = 2 ** m
    phi, rho, al, n = points_narrow(m, t - 1e-9, t + 1e-9, 14.0)
    ek = np.sqrt(rho + 4 * al * np.sin((phi - t) / 2) ** 2)
    k = np.argmin(ek)
    return float(ek[k]) * Q * Q, tuple(int(v) for v in n[:, k])
rng = np.random.default_rng(5)
worst = {12: 0.752853785812537, 14: 0.5203016683, 16: 0.6999151648206243}
for m in range(12, 20):
    Q = 2 ** m
    ts = list(rng.uniform(math.pi / 8, math.pi / 4, 150 if m < 19 else 150))
    if m in worst: ts = [worst[m]] + ts
    res = []
    for t in ts:
        e, n = best(m, t)
        res.append((e, t, n))
    top = sorted(res, reverse=True)[:3]
    md = 0
    for e, t, n in top + res[:5]:
        mpe = E_mp(n, Q, mp.mpf(t)) * Q * Q
        md = max(md, abs(float(mpe) - e) / e)
    arr = np.array([r[0] for r in res])
    print(f"m={m}: {len(ts)} thetas: mean E*4^m={arr.mean():.3f} max={arr.max():.3f}  (mpmath-60-digit vs double rel diff at top-3+5: {md:.1e})  E_max={arr.max()/Q/Q:.3e}", flush=True)
