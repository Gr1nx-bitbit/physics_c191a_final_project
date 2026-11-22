"""Shows that track_b/exact_channels.py:layers() emits 'layers' in which one wire carries two gates
(single-qubit gate on wire v, then a CNOT whose partner is v, because the CNOT loop allows v < w that was
already assigned idle/H/T). Counts valid vs invalid configs on n wires, and re-counts channels with only valid layers."""
import sys, math
sys.path.insert(0, "../../../track_b")
import itertools
import numpy as np
import exact_channels as ec   # import only (no edits); __main__ guarded

def raw_configs(n):
    res = []
    def rec(w, used, acc):
        if w == n:
            res.append(acc); return
        if w in used:
            rec(w + 1, used, acc); return
        rec(w + 1, used, acc)
        rec(w + 1, used, acc + [("1", w)])
        rec(w + 1, used, acc + [("1", w)])
        for v in range(n):
            if v != w and v not in used:
                rec(w + 1, used | {w, v}, acc + [("c", w, v)])
    rec(0, frozenset(), [])
    return res

for n in (2, 4):
    cfgs = raw_configs(n)
    bad = 0
    for acc in cfgs:
        wires = []
        for g in acc:
            wires += list(g[1:])
        if len(wires) != len(set(wires)):
            bad += 1
    print(f"n={n}: E009 layer configs (before dedupe by unitary) = {len(cfgs)}, with a wire used twice = {bad}")
print("module layers(2) returned", len(ec.layers(2)), "matrices; layers(4):", len(ec.layers(4)))
# a valid depth-1 layer set has 11 configs on 2 wires and 201 on 4 wires (H,T,CNOT):
