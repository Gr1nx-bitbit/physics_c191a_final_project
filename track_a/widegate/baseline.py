"""Built binary-tree baselines (redteam/build.py, Lemma 3 style, persisted trees, no E_hi copy) at the same m, plus this
directory's own binary hierarchy (b = 2 at every level) as an infrastructure cross-check.
Metrics identical to costs.py: Gidney AND compile, T, T-depth (hoisted), total depth (feed-forward dependency, meas = 1/10 layers)."""
import sys, math, json
sys.path.insert(0, "../redteam")
import circ as rc
import build as rb
import wg
from compile_wg import *
from costs import one_case

def red_case(variant, m, reuse):
    Q = 1 << m
    if variant == "paper":
        circ, al = rb.build_amp_paper(m, (Q - 1, Q - 1, Q - 1), "gidney", True, False, reuse)
    else:
        circ, al = rb.build_amp_one(m, Q - 1, 0, "gidney", False, reuse)
    comp = rc.compile_circ(circ, "gidney")
    amm = rc.compile_circ(circ, "amm") if False else None
    return dict(T=rc.tcount(comp), Td=rc.t_depth(comp), D=rc.total_depth(comp, 1), D10=rc.total_depth(comp, 10),
                Td_nohoist=rc.t_depth(rc.compile_nohoist(circ)), qubits=al.peak,
                std_Td=rc.t_depth(rc.compile_circ(circ, "amm")), std_D=rc.total_depth(rc.compile_circ(circ, "amm"), 1),
                tof_depth=rc.toffoli_depth(circ))

if __name__ == "__main__":
    ms = [int(a) for a in sys.argv[1:]] or [35]
    res = []
    for m in ms:
        ell = math.ceil(math.log2(m))
        for variant in ("paper", "one"):
            for reuse in (True, False):
                r = red_case(variant, m, reuse)
                res.append(dict(src="redteam", variant=variant, m=m, reuse=reuse, **r))
                print(f"redteam {variant:5s} m={m} reuse={reuse!s:5}: T={r['T']} Td={r['Td']} D={r['D']} D10={r['D10']} q={r['qubits']} tofdepth={r['tof_depth']} | std: Td={r['std_Td']} D={r['std_D']}", flush=True)
            for merge in ("neg", "xor"):
                r = one_case(variant, m, ell, merge, "tree", bsel=[2] * ell)
                c = r["compiled"]
                res.append(dict(src="ours_bin", variant=variant, m=m, merge=merge, T=c["gidney"]["T"], Td=c["gidney"]["Td"], D=c["gidney"]["D"], D10=c["gidney"]["D10"],
                                qubits=r["qubits_model"], std_Td=c["amm"]["Td"], std_D=c["amm"]["D"], layers=r["wide"]["depth_all"]))
                print(f"ours-bin {variant:5s} m={m} {merge}: T={c['gidney']['T']} Td={c['gidney']['Td']} D={c['gidney']['D']} D10={c['gidney']['D10']} q~{r['qubits_model']} layers={r['wide']['depth_all']} | std: Td={c['amm']['Td']} D={c['amm']['D']}", flush=True)
    json.dump(res, open("baseline_%s.json" % "_".join(map(str, ms)), "w"))
