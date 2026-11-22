"""E903 precompute: for every (method, eps = 10^-k) and code distance d, the hardware-timed ASAP of the lowered gate list:
critical path in code cycles, and time-weighted patch-cycle exposure split by role.  Hardware models: SC-LS (gate-based lattice
surgery, tau_r = 10) and SC-PBC (Pauli-based, Cliffords free) from ../ftmodel/hw.py -- ASSUMED latencies (E700/E705 caveats apply).
Role exposure (patch-cycles): busy = sum_gates duration * (#qubits, CX/FCZ x ROUTE for the routing patch); idle = sum over
qubit segments (cut at MEAS) of (span - busy time).
usage: python fttable.py -> fttable.json"""
import json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
import gatelists as G
import hw as HW
import sched
from sched import FREE, H, S, CX, T, MAG, MEAS, FCZ, BAR

DS = list(range(7, 123, 2))
ROUTE = 1.5          # ASSUMPTION: a lattice-surgery CX/FCZ occupies 2 data patches + 1 routing patch for its duration => 3/2 per qubit


def wanalyse(low, w, sys_ids, pers_ids):
    free, cur, segs = {}, {}, []
    busy = {"sys": 0.0, "persist": 0.0, "anc": 0.0}
    mk = 0.0
    def role(q): return "sys" if q in sys_ids else ("persist" if q in pers_ids else "anc")
    for k, qs, ws in low:
        if k == FREE:
            continue
        if k == BAR:
            t0 = max([free.get(q, 0.0) for q in qs] + [0.0])
            for q in qs: free[q] = t0
            continue
        t0 = max([free.get(q, 0.0) for q in list(qs) + list(ws)] + [0.0])
        dur = w[k]
        fin = t0 + dur
        for q in qs:
            free[q] = fin
            c = cur.get(q)
            if c is None: cur[q] = [t0, fin, dur]
            else: c[1] = fin; c[2] += dur
            busy[role(q)] += dur * (ROUTE if k in (CX, FCZ) else 1.0)
            if k == MEAS: segs.append(cur.pop(q) + [q])
        mk = max(mk, fin)
    segs += [v + [q] for q, v in cur.items()]
    idle = {"sys": 0.0, "persist": 0.0, "anc": 0.0}
    for f, l, b, q in segs:
        idle[role(q)] += l - f - b
    return mk, busy, idle


def work(args):
    method, k = args
    eps = 10.0 ** (-k)
    low, meta, sysids, pers = G.build(method, eps)
    out = dict(method=method, k=k, logical=meta["logical"], tokens=meta["tokens"], m=meta.get("m"), models={})
    for name, ctor in (("LS", HW.sc_lattice_surgery), ("PBC", HW.sc_pbc)):
        rows = {}
        for d in DS:
            h = ctor(d, 10.0)
            mk, busy, idle = wanalyse(low, sched.weights(h), set(sysids), set(pers))
            rows[d] = dict(cp=mk, busy=busy, idle=idle)
        out["models"][name] = rows
    return out


if __name__ == "__main__":
    from multiprocessing import Pool
    for k in range(2, 61):
        G.C.gs_words(-math.log10(2 * 10.0 ** (-k)))
    jobs = [(m, k) for k in range(2, 61) for m in G.METHODS]
    jobs.sort(key=lambda j: -j[1])
    t = time.time()
    with Pool(8) as p:
        res = p.map(work, jobs, chunksize=1)
    json.dump(res, open(os.path.join(HERE, "fttable.json"), "w"))
    print("done %.0fs" % (time.time() - t))
