"""Measure compiled resources (ASAP depth, T-depth, T-count, qubits) of all compiled variants for a range of m
and compare with track_a/resource_model.py at the same m.   usage: python resources.py [m values ...]
Resource-only: no simulation here (check_one.py / check_paper.py verify correctness for m <= 8..12).
Counts depend slightly on theta (bit pattern of the thresholds): report max and mean over NTH random angles.
"""
import sys, json, math
sys.path.insert(0, "..")
import numpy as np
import resource_model as RM
from single_comparator import best_AB
from verify_block import tight_ns
from build_one import build_one
from build_paper import build_paper
from core import Cfg
from gates import stats

NTH = 12
KEYS = ("qubits", "toff_depth", "t_count", "t_depth", "depth", "t_depth_sync", "depth_sync", "n_compute_toff", "n_uncompute_toff")

# (name, builder, kwargs, model Config)
def variants():
    from dataclasses import replace
    C = RM.Config
    V = []
    for tof, tname in (("std7", "std7"), ("gidney", "gidney")):
        V += [
            (f"paper_as_written/{tname}", "paper", "seq", dict(toff=tof, fast_merge=False, prune_spine=False, drop_e0=False),
             C("as_written", toffoli=tname, prune=True)),
            (f"paper_parallel/{tname}", "paper", "par", dict(toff=tof, fast_merge=False, prune_spine=False, drop_e0=False),
             C("parallel", parallel=True, toffoli=tname, prune=True)),
            (f"paper_persist/{tname}", "paper", "persist", dict(toff=tof, fast_merge=False, prune_spine=False, drop_e0=False),
             C("par+persist+prune", parallel=True, persist=True, prune=True, toffoli=tname)),
            (f"paper_persist_fm/{tname}", "paper", "persist", dict(toff=tof, fast_merge=True, prune_spine=False, drop_e0=False),
             C("all+fast_merge", parallel=True, persist=True, prune=True, fast_merge=True, toffoli=tname)),
            (f"paper_best/{tname}", "paper", "persist", dict(toff=tof, fast_merge=True, prune_spine=True, drop_e0=True),
             None),
            (f"one_tree_model/{tname}", "one", None, dict(toff=tof, fast_merge=True, prune_spine=False),
             C("NEW one_tree", parallel=True, persist=True, prune=True, fast_merge=True, tight_m=True, variant="one_tree",
               toffoli=tname)),
            (f"one_tree_best/{tname}", "one", None, dict(toff=tof, fast_merge=True, prune_spine=True), None),
            (f"one_tree_nofan/{tname}", "one", None, dict(toff=tof, fast_merge=True, prune_spine=True, fanout="none"), None),
            (f"one_tree_czlast/{tname}", "one", None, dict(toff=tof, fast_merge=True, prune_spine=True, cz_last=True), None),
        ]
    return V


def compile_stats(kind, var, kw, m, thetas):
    rows = []
    for th in thetas:
        cfg = Cfg(**kw)
        if kind == "one":
            e, A, B = best_AB(th, m, radius=2)
            b = build_one(m, A, B, cfg)
        else:
            ns = [int(v) for v in tight_ns(th, m)]
            b = build_paper(m, ns, cfg, var)
        rows.append(stats(b["circ"], "meas"))
    return rows


def worst_stats(kind, var, kw, m):
    """Structural worst case for T-count: all threshold bits 1 (every L-AND present) and A_j != B_j at every
    leaf (one comparator: (A, B) = (Q-1, 0); paper: M = Q-3, Q-2, Q-1).  Not necessarily reachable by one angle."""
    Q = 2 ** m
    cfg = Cfg(**kw)
    b = build_one(m, Q - 1, 0, cfg) if kind == "one" else build_paper(m, [Q - 3, 1, 1, 1], cfg, var)
    return stats(b["circ"], "meas")


def model_row(cfgm, m):
    saved = RM.address_bits
    RM.address_bits = lambda eps, tight, variant="paper": m
    try:
        r = RM.model(1e-10, cfgm)
    finally:
        RM.address_bits = saved
    return r


if __name__ == "__main__":
    ms = [int(a) for a in sys.argv[1:]] or [4, 5, 6, 7, 8, 12, 16, 24, 32, 35, 38]
    rng = np.random.default_rng(2)
    out = {}
    for m in ms:
        thetas = rng.uniform(0, 4 * np.pi, NTH)
        for name, kind, var, kw, cfgm in variants():
            rows = compile_stats(kind, var, kw, m, thetas)
            rec = {k: dict(max=max(r[k] for r in rows), mean=float(np.mean([r[k] for r in rows])),
                           min=min(r[k] for r in rows)) for k in KEYS}
            w = worst_stats(kind, var, kw, m)
            rec["worst"] = {k: w[k] for k in KEYS}
            if cfgm is not None:
                mr = model_row(cfgm, m)
                rec["model"] = {k: mr[k] for k in ("qubits", "toff_depth", "t_count", "t_depth", "total_depth", "toff_count")}
            out[f"{name}|{m}"] = rec
            mod = rec.get("model", {})
            print(f"m={m:2d} {name:28s} qubits {rec['qubits']['max']:4d} (model {mod.get('qubits','-')}) "
                  f"Tcount {rec['t_count']['max']:6d} w{rec['worst']['t_count']} ({mod.get('t_count','-')}) "
                  f"Tdepth {rec['t_depth']['max']:4d} ({mod.get('t_depth','-')}) "
                  f"depth {rec['depth']['max']:5d} ({mod.get('total_depth','-')}) "
                  f"Toffdepth {rec['toff_depth']['max']:3d} ({mod.get('toff_depth','-')}) "
                  f"[no-hoist: Tdepth {rec['t_depth_sync']['max']} depth {rec['depth_sync']['max']}]", flush=True)
    json.dump(out, open("results_resources.json", "w"), indent=1)
