"""E906 appendix (idea only, modelled): U = Rz H Rz H Rz with the comparator work of rotation i+1 started while rotation i is still acting
on the system qubit.  The ONLY dependency between consecutive rotations is the system qubit, so (unlimited ancillas, three separate
register sets) rotation i+1 can start (t_last - t_first) after rotation i, where t_first / t_last are the times at which the built
circuit first starts / last finishes a gate on the system qubit (ASAP schedule of the real gate list).
   D_seq  = 3 D + 2 H layers
   D_ovl  = 3 D + 2 - 2 (D - (t_last - t_first))       (best case; ignores any routing / fan-out contention between the register sets)
Gate count and fault locations are unchanged (3x one rotation); ancilla qubits x3 (they run concurrently).
Times are measured with unit-layer latencies (wmeas = 1) and with SC-LS (d=31) / SC-PBC (d=31) code-cycle latencies.
usage: python appendix_three_rz.py -> out_appendix.txt"""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
import gatelists as G
import hw as HW
import sched
from sched import FREE, BAR, MEAS

def touch_window(low, w, sys_ids):
    free = {}
    t_first, t_last, D = None, 0.0, 0.0
    for k, qs, ws in low:
        if k == FREE: continue
        if k == BAR:
            t0 = max([free.get(q, 0.0) for q in qs] + [0.0])
            for q in qs: free[q] = t0
            continue
        t0 = max([free.get(q, 0.0) for q in list(qs) + list(ws)] + [0.0])
        fin = t0 + w[k]
        for q in qs: free[q] = fin
        D = max(D, fin)
        if any(q in sys_ids for q in qs):
            if t_first is None: t_first = t0
            t_last = max(t_last, fin)
    return D, t_first, t_last

out = open(os.path.join(HERE, "out_appendix.txt"), "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
res = {}
for model, h in (("unit", HW.unit(1.0, c_mag=1.0)), ("LS d=31", HW.sc_lattice_surgery(31, 10.0)), ("PBC d=31", HW.sc_pbc(31, 10.0))):
    w = sched.weights(h)
    if model == "unit": w[sched.MAG] = 1.0
    pr(f"-- latency model {model}: per method and eps: D (one rotation), system window [t_first, t_last], saving fraction of 3-rotation sequential depth")
    for method in ("vas_one", "vas_paper", "four", "gs"):
        for k in (6, 10, 20, 30, 40):
            low, meta, sysids, pers = G.build(method, 10.0 ** (-k))
            D, tf, tl = touch_window(low, w, set(sysids)) if method != "gs" else (None, None, None)
            if method == "gs":
                D = sched.critical_path(low, h)
                pr(f"  {method:9s} 1e-{k:<3d} D={D:9.0f}  (no overlap possible: the whole word acts on the system)  D_U = 3D+2H = {3*D + 2*w[sched.H]:9.0f}")
                res[(model, method, k)] = (D, None)
                continue
            seq = 3 * D + 2 * w[sched.H]
            ovl = seq - 2 * (D - (tl - tf))
            pr(f"  {method:9s} 1e-{k:<3d} D={D:9.0f}  t_first={tf:7.0f} t_last={tl:7.0f}  D_U seq={seq:9.0f}  overlapped={ovl:9.0f}  saving={(seq-ovl)/seq:5.1%}")
            res[(model, method, k)] = (D, (tf, tl))
json.dump({f"{a}|{b}|{c}": v for (a, b, c), v in res.items()}, open(os.path.join(HERE, "appendix.json"), "w"))
out.close()
