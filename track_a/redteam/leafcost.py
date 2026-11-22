"""Isolate costs: beta fan-out + leaf Toffoli layer of the one-comparator variant (A_j != B_j everywhere)
vs the same circuit with A=B (no fan-out, no leaf Toffoli; NOT a correct synthesis circuit, timing only)."""
from circ import *
from build import *
for m in (12, 35, 68, 334):
    Q = 2 ** m
    res = {}
    for name, (A, B) in {"A!=B (worst)": (Q - 1, 0), "A=B (timing only)": (Q - 1, Q - 1)}.items():
        circ, al = build_amp_one(m, A, B, "gidney", False)
        comp = compile_circ(circ, "gidney")
        res[name] = (toffoli_depth(circ), t_depth(comp), total_depth(comp), al.peak)
    print(m, res)
