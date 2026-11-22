"""Cost of the wide-gate Corollary 1 circuits, in the wide-gate model and compiled to Clifford+T.
Usage: python costs.py [m ...]   (default 35 68 168 335 = eps 1e-10, 1e-20, 1e-50, 1e-100 for c ~ 2)
Worst-case thresholds (all ones: every threshold bit set), as in redteam/metrics.py."""
import sys, json, os
from wg import *
from compile_wg import *

def one_case(variant, m, k, merge, r0, bsel=None):
    Q = 1 << m
    if variant == "paper":
        circ, al, bs = build_amp_paper(m, (Q - 1, Q - 1, Q - 1), k, True, merge=merge, r0=r0, bs=bsel)
    else:
        circ, al, bs = build_amp_one(m, Q - 1, 0, k, merge=merge, r0=r0, bs=bsel)
    wm = wide_metrics(circ, al)
    flat, ntot = compile_wide(circ, al.n)
    res, g, s = cost(flat, al.peak, ntot)
    anc = ancilla_peak(flat, al.n)
    return dict(variant=variant, m=m, k=k, merge=merge, r0=r0, bs=bs, wide=wm, compiled=res, anc_peak=anc,
                qubits_model=al.peak + anc)

if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    ks = (2, 3, 4) if "--nok1" in sys.argv else (1, 2, 3, 4)
    r0s = ("single",) if "--single" in sys.argv else ("single", "tree")
    ms = [int(a) for a in args] or [35, 68, 168, 335]
    out = []
    for m in ms:
        for variant in ("paper", "one"):
            for merge in ("neg", "xor"):
                for k in ks:
                    for r0 in r0s:
                        r = one_case(variant, m, k, merge, r0)
                        out.append(r)
                        w, c = r["wide"], r["compiled"]
                        print(f"{variant:5s} m={m:3d} {merge} k={k} r0={r0:6s} bs={r['bs']} | wide: layers={w['depth_all']} wideL={w['depth_wide']} "
                              f"maxctl={w['max_mcx_controls']} maxfan={w['max_fan_targets']} q={w['qubits_peak']} | Gidney: T={c['gidney']['T']} Td={c['gidney']['Td']} "
                              f"D={c['gidney']['D']} D10={c['gidney']['D10']} q~{r['qubits_model']} | AMM: Td={c['amm']['Td']} D={c['amm']['D']}", flush=True)
    json.dump(out, open("costs_%s%s.json" % ("_".join(map(str, ms)), "_nok1" if "--nok1" in sys.argv else ""), "w"))
