"""Summaries for the ledger: model-vs-compiled ratios, depth-per-Toffoli-layer regression, crossover points.
Reads results_resources.json and results_crossover.json (run resources.py and crossover_measured.py first)."""
import json, math
import numpy as np
R = json.load(open("results_resources.json"))
X = json.load(open("results_crossover.json"))
print("== compiled / model ratios (compiled = max over 12 angles for depth/qubits, structural worst case for T-count)")
print("variant                         m   qubits  T-count(worst)  Toff-depth  T-depth  depth(hoist) depth(no-hoist)")
for m in (8, 20, 35, 38):
    for name in ("paper_as_written", "paper_parallel", "paper_persist", "paper_persist_fm", "one_tree_model"):
        for tof in ("gidney", "std7"):
            r = R[f"{name}/{tof}|{m}"]; mod = r["model"]
            f = lambda a, b: f"{a:6d}/{b:<6d}={a/b:4.2f}"
            print(f"{name+'/'+tof:30s} {m:3d} {r['qubits']['max']/mod['qubits']:6.2f} {r['worst']['t_count']/mod['t_count']:8.3f} "
                  f"{r['toff_depth']['max']/mod['toff_depth']:10.2f} {r['t_depth']['max']/mod['t_depth']:8.2f} "
                  f"{r['depth']['max']/mod['total_depth']:8.2f} {r['depth_sync']['max']/mod['total_depth']:10.2f}")
print("\n== total depth vs Toffoli-layer count, least squares  depth = a*toff_depth + b  (m >= 9)")
for name in ("one_tree_best", "one_tree_model", "paper_best", "paper_persist_fm"):
    for tof in ("gidney", "std7"):
        ms = [m for m in (9, 10, 12, 14, 16, 20, 24, 28, 32, 35, 36, 38, 40)]
        xs = [R[f"{name}/{tof}|{m}"]["toff_depth"]["max"] for m in ms]
        for key in ("depth", "depth_sync", "t_depth", "t_depth_sync"):
            ys = [R[f"{name}/{tof}|{m}"][key]["max"] for m in ms]
            A = np.vstack([xs, np.ones(len(xs))]).T
            c, *_ = np.linalg.lstsq(A, np.array(ys, float), rcond=None)
            res = np.max(np.abs(np.array(ys) - A @ c))
            print(f"{name+'/'+tof:26s} {key:13s} = {c[0]:5.2f} * toff_depth + {c[1]:6.1f}   (max resid {res:.1f})")
print("\n== crossover with gridsynth (compiled one-comparator, gidney AND, random thresholds, eps = 2.05/2^m)")
for key, gs, lab in (("depth", "gs_depth", "total depth, hoisted target prep"), ("depth_sync", "gs_depth", "total depth, no hoisting"),
                     ("t_depth", "gs_t", "T-depth, hoisted"), ("t_depth_sync", "gs_t", "T-depth, no hoisting")):
    first = None
    for r in X:
        if r["gidney"][key] < r[gs]:
            first = r; break
    last_lose = [r for r in X if r["gidney"][key] >= r[gs]]
    print(f"{lab:36s}: first sampled m with compiled < gridsynth: "
          f"{'none' if first is None else str(first['m'])+' (eps 1e%.1f)' % first['log10_eps']}; "
          f"largest sampled m with compiled >= gridsynth: {'none' if not last_lose else str(last_lose[-1]['m'])+' (eps 1e%.1f)' % last_lose[-1]['log10_eps']}")
print("\n== like-for-like at m=35 (gidney AND, best compiled variants; T-count = structural worst case)")
for name in ("paper_as_written", "paper_best", "one_tree_best", "one_tree_czlast"):
    r = R[f"{name}/gidney|35"]
    print(f"{name:20s} qubits {r['qubits']['max']:4d}  T {r['worst']['t_count']:5d}  T-depth {r['t_depth']['max']:3d}-{r['t_depth_sync']['max']:3d}  "
          f"depth {r['depth']['max']:5d}-{r['depth_sync']['max']:5d}  Toff-depth {r['toff_depth']['max']}")
