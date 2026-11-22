"""Resource recount at m = 19 (four-type), m = 35 (two-type via the same builder is NOT available: use redteam/build.py for the single
comparator and the paper circuit), with feed-forward dependency.  usage: res3_run.py"""
import sys, random, math
import numpy as np
import res3
from res3 import metrics
sys.path.insert(0, "../redteam")
m = 19; Q = 1 << m
rng = random.Random(7)
pats = {"worst-all-terms (0,Q-1,Q-1,Q-1)": (0, Q - 1, Q - 1, Q - 1),
        "with M_j=Q (0,Q,Q-1,Q-1)": (0, Q, Q - 1, Q - 1),
        "M_j=Q,0 (Q,0,Q,0)": (Q, 0, Q, 0),
        "equal thresholds": (Q // 3,) * 4,
        "M=(0,0,0,0)": (0,) * 4}
for k in range(4): pats[f"random{k}"] = tuple(rng.randint(0, Q) for _ in range(4))
for name, M in pats.items():
    for fan, pool in ((1, "fifo"), (4, "fifo"), (m, "fifo"), (m, False)):
        if all(v in (0,) for v in M) and False: continue
        try:
            r = metrics(m, M, fan, pool)
        except AssertionError as e:
            print(name, "assert", e); continue
        c = r["counts"]
        print(f"{name:34s} fan={fan:2d} pool={pool!s:5s}: T={r['T']:4d} Tdepth={r['Td']:3d} depth(FF)={r['D']:4d} qubits(peak live)={r['q']:3d} (allocated ids {r['qalloc']})  and={c.get('and',0)}", flush=True)
