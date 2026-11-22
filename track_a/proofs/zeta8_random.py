import sys, numpy as np
from zeta8_cover import best_error
rng = np.random.default_rng(1)
for m in (10, 12, 14, 16):
    Q = 2 ** m
    n = 4000
    ts = rng.uniform(0, np.pi / 8, n)
    v = np.array([best_error(t, Q)[0] * Q * Q for t in ts])
    ts0 = rng.uniform(0, 0.05, n)
    v0 = np.array([best_error(t, Q)[0] * Q * Q for t in ts0])
    print(f"m={m}  random t in [0,pi/8]: mean {v.mean():.3f} max {v.max():.3f} p99 {np.percentile(v,99):.3f} | t in [0,0.05]: mean {v0.mean():.3f} max {v0.max():.3f}", flush=True)
