"""Compiled resources of the 4-type circuit vs the one-comparator circuit (same compiler settings: Gidney AND, measurement
uncompute, fast merge, spine pruning, tree fan-out).  T-count: structural worst case over thresholds = max over
random + all-ones patterns; depth: max over random thetas.  usage: python resources_zeta8.py m ..."""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "compile"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from core import Cfg
from gates import stats
from build_one import build_one
from build_zeta8 import build_zeta8
from zeta8_cover import best_error
from single_comparator import best_AB

rng = np.random.default_rng(3)
for m in [int(a) for a in sys.argv[1:]]:
    Q = 2 ** m
    rows = []
    for th in rng.uniform(0, 2 * np.pi, 8):
        if m > 22:
            break
        _, ns, _ = best_error(th / 2 % (2 * np.pi), Q)
        Ms = [Q // 2 - n for n in ns]
        rows.append(stats(build_zeta8(m, Ms, Cfg())["circ"], "meas"))
    # structural worst case: thresholds with every ANF term present: M_j bits chosen so c1=c2=c3=1 at every bit -> table (0,1,1,0)? ANF c3 = t00^t01^t10^t11
    Mw = [0, Q - 1, Q - 1, 0]            # bits: (t00,t01,t10,t11)=(0,1,1,0): c0=0,c1=1,c2=1,c3=0 ; add c3 via 11 -> use (0,1,1,1)
    Mw = [0, Q - 1, Q - 1, Q - 1]
    w = stats(build_zeta8(m, Mw, Cfg())["circ"], "meas")
    keys = ("qubits", "t_count", "t_depth", "depth", "toff_depth")
    print(f"zeta8 m={m:2d}: " + "  ".join(f"{k} max-random {max(r[k] for r in rows) if rows else '-'} (worst-pattern {w[k]})" for k in keys), flush=True)
    th = rng.uniform(0, 2 * np.pi, 8)
    rows1 = []
    for t in th:
        e, A, B = best_AB(t, m, radius=2)
        rows1.append(stats(build_one(m, A, B, Cfg())["circ"], "meas"))
    w1 = stats(build_one(m, Q - 1, 0, Cfg())["circ"], "meas")
    print(f"one    m={m:2d}: " + "  ".join(f"{k} max {max(r[k] for r in rows1)} (worst {w1[k]})" for k in keys), flush=True)
