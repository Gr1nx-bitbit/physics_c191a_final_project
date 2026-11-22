"""Ablation of the 'obvious optimizations' using ASAP-scheduled explicit gate lists (not the resource model).
Everything at m=38 (paper rounding, eps=1e-10) with all-ones thresholds (worst case for gate count).
Usage: python ablation.py [m]"""
import sys
from circ import *
from build import *
import build

m = int(sys.argv[1]) if len(sys.argv) > 1 else 38
Q = 2 ** m
thr = (Q - 1, Q - 1, Q - 1)

def row(name, circ, al, style):
    comp = compile_circ(circ, style)
    c = counts(circ)
    tof = c.get("and", 0) + c.get("andd", 0) + c.get("ccx", 0)
    print(f"{name:58s} tof_depth {toffoli_depth(circ):4d}  Toffolis {tof:5d}  T {tcount(comp):6d}  T-depth {t_depth(comp):4d}  depth {total_depth(comp):5d}  qubits {al.peak}")

print(f"m={m}")
for style, comp_style in (("std", "amm"), ("gidney", "gidney")):
    print(f"-- Toffoli style: {comp_style}")
    for skip in (False, True):
        build.skip_E = skip
        for persist, fast, label in ((False, False, "as written (3 sequential comparators, no copy)"),
                                     (True, False, "persist trees, no E_hi copy (pipelined only)"),
                                     (True, True, "persist trees + CNOT copy of E_hi ('fast merge')")):
            circ, al = build_amp_paper(m, thr, style, persist, fast)
            row(f"{label}, skip_unused_E={skip}", circ, al, comp_style)
build.skip_E = True
