"""Quantify the effect of the classical feed-forward dependency (fcz waits for its measurement) on total depth."""
from circ import *
from build import *

def sched_nodep(circ):
    free = {}; d = 0
    for g in expand_mu(circ):
        k = g[0]
        if k == "bar":
            t0 = max([free.get(q, 0) for q in g[1:]] + [0])
            for q in g[1:]: free[q] = t0
            continue
        if k == "fcz":
            qs, wait = g[1:3], ()          # NO dependency on the measured qubit
        else:
            qs, wait = g[1:], ()
        t0 = max([free.get(q, 0) for q in qs] + [0]) + 1
        for q in qs: free[q] = t0
        d = max(d, t0)
    return d

for m in (35, 38):
    Q = 2 ** m
    for name, (circ, al) in {"one (Q-1,0)": build_amp_one(m, Q - 1, 0, "gidney", True),
                              "paper persist+fast": build_amp_paper(m, (Q-1, Q-1, Q-1), "gidney", True, True)}.items():
        comp = compile_circ(circ, "gidney")
        print(f"m={m} {name:22s} depth with feed-forward dependency {total_depth(comp):4d}   ignoring it {sched_nodep(comp):4d}")
