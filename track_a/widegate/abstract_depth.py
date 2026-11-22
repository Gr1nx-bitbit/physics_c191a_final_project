"""Wide-gate-model depth (every gate, Clifford or not, one layer; and/andd/mcx/fan/par one layer each) of
(a) the built binary circuits (redteam, Lemma 3 style) and (b) our Lemma 4 circuits, for the same worst-case thresholds.
Also the count of Toffoli-type layers only."""
import sys, math, json
sys.path.insert(0, "../redteam")
import circ as rc
import build as rb
from wg import *

def binary_abs(variant, m):
    Q = 1 << m
    if variant == "paper":
        c, al = rb.build_amp_paper(m, (Q - 1, Q - 1, Q - 1), "gidney", True, False, False)
    else:
        c, al = rb.build_amp_one(m, Q - 1, 0, "gidney", False, False)
    return rc.total_depth(c, 1), rc.toffoli_depth(c), al.peak

def wide_abs(variant, m, k, merge="neg", r0="single"):
    Q = 1 << m
    if variant == "paper":
        c, al, bs = build_amp_paper(m, (Q - 1,) * 3, k, True, merge=merge, r0=r0)
    else:
        c, al, bs = build_amp_one(m, Q - 1, 0, k, merge=merge, r0=r0)
    w = wide_metrics(c, al)
    return w["depth_all"], w["depth_wide"], w["qubits_peak"], w["max_mcx_controls"], w["max_fan_targets"]

if __name__ == "__main__":
    ms = [int(a) for a in sys.argv[1:]] or [16, 35, 68, 168, 335, 700, 1400]
    rows = []
    for m in ms:
        for v in ("paper", "one"):
            b = binary_abs(v, m)
            line = f"{v:5s} m={m:5d} binary: layers(all gates)={b[0]} toffoli-layers={b[1]} q={b[2]} | "
            for k in (1, 2, 3, 4):
                w = wide_abs(v, m, k)
                line += f"k={k}: {w[0]}/{w[1]} (q={w[2]}, ctl<={w[3]}) "
                rows.append(dict(variant=v, m=m, k=k, wide=w, binary=b))
            print(line, flush=True)
    json.dump(rows, open("abstract_depth.json", "w"))
