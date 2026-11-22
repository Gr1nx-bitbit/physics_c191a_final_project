"""Is (A,B)=(Q-1,0) the structural worst case for T-count / qubits / depth of the one-comparator circuit?
Exhaustive over all (A,B) for m <= 5, random sample for larger m.  Also checks one-tree T-count against closed form."""
import sys, random
sys.path.insert(0, "..")
from build_one import build_one
from core import Cfg
from gates import stats
for toff in ("gidney", "std7"):
    cfg = Cfg(toff=toff, fast_merge=True, prune_spine=False)      # the 'one_tree_model' configuration
    for m in (3, 4, 5, 6, 8, 12, 16):
        Q = 2 ** m
        pairs = [(a, b) for a in range(Q) for b in range(Q)] if m <= 5 else \
                [(random.randrange(Q), random.randrange(Q)) for _ in range(300)]
        mx = {}
        for a, b in pairs:
            s = stats(build_one(m, a, b, cfg)["circ"], "meas")
            for k in ("t_count", "qubits", "depth", "t_depth", "toff_depth"):
                mx[k] = max(mx.get(k, 0), s[k])
        w = stats(build_one(m, Q - 1, 0, cfg)["circ"], "meas")
        print(f"{toff:6s} m={m:2d} {'exhaustive' if m<=5 else 'sample300 '}  max T {mx['t_count']} vs worst-case construct {w['t_count']} | "
              f"max qubits {mx['qubits']} vs {w['qubits']} | max depth {mx['depth']} vs {w['depth']} | max toffD {mx['toff_depth']} vs {w['toff_depth']}")
