"""Crossover with gridsynth using COMPILED resource counts (instead of resource_model.py).
For each address width m: eps(m) = 2.05 / 2^m (single-comparator error constant, E_sup*2^m <= ~1.96; for the paper
circuit with its lattice: 2.85 / 2^m is used for paper rows).  Compiled counts use random threshold bit patterns
(max over NR draws) so that m is not limited by float precision.  gridsynth baseline: fit of E012.
usage: python crossover_measured.py"""
import sys, math, random, json
sys.path.insert(0, "..")
import resource_model as RM
from build_one import build_one
from core import Cfg
from gates import stats

NR = 4
ms = [8, 12, 16, 20, 24, 28, 32, 35, 40, 48, 56, 64, 80, 96, 128, 160, 192, 256]
cfgs = {"gidney": Cfg(toff="gidney", fast_merge=True, prune_spine=True),
        "gidney_czlast": Cfg(toff="gidney", fast_merge=True, prune_spine=True, cz_last=True),
        "std7": Cfg(toff="std7", fast_merge=True, prune_spine=True)}
rows = []
random.seed(1)
for m in ms:
    Q = 2 ** m
    eps = 2.05 / Q
    gs = RM.gridsynth(eps)
    rec = dict(m=m, log10_eps=math.log10(eps), gs_t=gs["t_count"], gs_depth=gs["total_depth"])
    for name, cfg in cfgs.items():
        st = [stats(build_one(m, random.randrange(Q), random.randrange(Q), cfg)["circ"], "meas") for _ in range(NR)]
        w = stats(build_one(m, Q - 1, 0, cfg)["circ"], "meas")
        rec[name] = dict(t_depth=max(s["t_depth"] for s in st), t_depth_sync=max(s["t_depth_sync"] for s in st),
                         depth=max(s["depth"] for s in st), depth_sync=max(s["depth_sync"] for s in st),
                         t_count_worst=w["t_count"], qubits=max(s["qubits"] for s in st))
    rows.append(rec)
    g = rec["gidney"]
    print(f"m={m:3d} eps=1e{rec['log10_eps']:.1f}  gridsynth T/depth {gs['t_count']:.0f}/{gs['total_depth']:.0f} | compiled gidney "
          f"T-depth {g['t_depth']}-{g['t_depth_sync']}  depth {g['depth']}-{g['depth_sync']}  Tcount(worst) {g['t_count_worst']} "
          f"qubits {g['qubits']}", flush=True)
json.dump(rows, open("results_crossover.json", "w"), indent=1)
