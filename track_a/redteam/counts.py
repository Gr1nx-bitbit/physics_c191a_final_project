"""Independent resource counts from explicit gate lists (ASAP scheduled) vs. track_a/resource_model.py.
Usage: python counts.py [eps_exp ...]   (default 10)"""
import sys, math, random, os
from dataclasses import replace
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from circ import *
import build
from build import *
import resource_model as rm

def measure(circ, al, style):
    comp = compile_circ(circ, style)
    c = counts(circ)
    n_tof = c.get("and", 0) + c.get("andd", 0) + c.get("ccx", 0)
    return dict(qubits_peak=al.peak, qubits_alloc=al.n, tof=n_tof, tof_depth=toffoli_depth(circ),
                T=tcount(comp), Td=t_depth(comp), D=total_depth(comp))

def rand_thr(m, rng, ones=False):
    Q = 2 ** m
    if ones:
        return (Q - 1, Q - 1, Q - 1)
    return tuple(sorted(rng.randrange(1, Q) for _ in range(3)))

def run(eps_exp=10, ntrial=3, seed=0):
    eps = 10.0 ** (-eps_exp)
    rng = random.Random(seed)
    rows = []
    cfgs = [
        # name, model config, builder kwargs
        ("paper as written (std Toffoli, amm)", rm.CONFIGS[0], dict(kind="paper", persist=False, fast=False, style="std", comp="amm")),
        ("paper all fixes (std Toffoli, amm)", rm.CONFIGS[5], dict(kind="paper", persist=True, fast=True, style="std", comp="amm")),
        ("paper all fixes (Gidney AND)", rm.CONFIGS[5], dict(kind="paper", persist=True, fast=True, style="gidney", comp="gidney")),
        ("one comparator (std Toffoli, amm)", rm.CONFIGS[7], dict(kind="one", style="std", comp="amm")),
        ("one comparator (Gidney AND)", rm.CONFIGS[7], dict(kind="one", style="gidney", comp="gidney")),
    ]
    for name, cfg, kw in cfgs:
        tof = "gidney" if kw["comp"] == "gidney" else "std7"
        mod = rm.model(eps, replace(cfg, toffoli=tof))
        m = mod["m"]
        res = []
        for trial in range(ntrial):
            if kw["kind"] == "paper":
                thr = rand_thr(m, rng, ones=(trial == 0))
                circ, al = build_amp_paper(m, thr, kw["style"], kw["persist"], kw["fast"])
            else:
                Q = 2 ** m
                A = Q - 1 if trial == 0 else rng.randrange(1, Q)
                B = 0 if trial == 0 else rng.randrange(1, Q)   # trial 0: all leaves non-Clifford (A_j != B_j)
                circ, al = build_amp_one(m, A, B, kw["style"], True)
            res.append(measure(circ, al, kw["comp"]))
        rows.append((name, m, mod, res))
    return rows

if __name__ == "__main__":
    for ee in [int(a) for a in sys.argv[1:]] or [10]:
        print(f"\n=== eps = 1e-{ee} ===")
        for name, m, mod, res in run(ee):
            print(f"{name}: m={m}")
            print(f"   model : qubits {mod['qubits']:5d}  Toffolis {mod['toff_count']:5d}  Toffoli depth {mod['toff_depth']:4d}  T {mod['t_count']:6d}  T-depth {mod['t_depth']:4d}  depth {mod['total_depth']}")
            for r in res:
                print(f"   built : qubits {r['qubits_peak']:5d}  Toffolis {r['tof']:5d}  Toffoli depth {r['tof_depth']:4d}  T {r['T']:6d}  T-depth {r['Td']:4d}  depth {r['D']}")
