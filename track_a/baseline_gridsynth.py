"""Measure gridsynth (Ross-Selinger, via pygridsynth) T-count vs eps on random angles.

Output: baseline_gridsynth.json {eps: {"mean": ..., "max": ..., "n": ...}} and a log2-fit.
For a single-qubit Clifford+T word every T is separated by Cliffords on the same wire,
so T-depth == T-count.
"""
import json
import sys

import mpmath
import numpy as np
from pygridsynth.gridsynth import gridsynth_gates

mpmath.mp.dps = 150
rng = np.random.default_rng(1)
EPS = [10.0 ** -k for k in (2, 3, 4, 6, 8, 10, 12, 15, 20, 30, 40)]
N = int(sys.argv[1]) if len(sys.argv) > 1 else 12

out = {}
for eps in EPS:
    ts = []
    ls = []
    for _ in range(N):
        th = mpmath.mpf(float(rng.uniform(0, 2 * np.pi)))
        w = gridsynth_gates(theta=th, epsilon=mpmath.mpf(eps))
        ts.append(w.count("T"))
        ls.append(len(w))
    out[str(eps)] = dict(mean=float(np.mean(ts)), max=int(np.max(ts)), n=N, len_mean=float(np.mean(ls)))
    print(f"eps={eps:.0e}  T mean={np.mean(ts):7.1f} max={np.max(ts):4d}   3log2(1/eps)={3*np.log2(1/eps):7.1f}", flush=True)

x = np.log2(1 / np.array(EPS))
y = np.array([out[str(e)]["mean"] for e in EPS])
a, b = np.polyfit(x, y, 1)
print(f"fit: T ~ {a:.3f} log2(1/eps) + {b:.2f}")
yl = np.array([out[str(e)]["len_mean"] for e in EPS])
al, bl = np.polyfit(x, yl, 1)
print(f"fit: word length (= total depth) ~ {al:.3f} log2(1/eps) + {bl:.2f}")
json.dump(out, open("baseline_gridsynth.json", "w"), indent=1)
