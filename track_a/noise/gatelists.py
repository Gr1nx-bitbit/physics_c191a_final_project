"""E900: per-circuit gate-type counts and qubit-layer (idle) exposure for every method, built from the existing gate lists.
Nothing is re-derived: circuits come from ../ftmodel/circuits.py (gridsynth words, Vasconcelos one/paper, phase gradient, KL) and
../redteam3/res3.py (four-type).  Unit-time ASAP schedule (E203 convention: every gate one layer, feed-forward CZ waits for its measurement).

Lowered kinds (sched.py): H S CX T MAG MEAS FCZ  (MAG = T|+> magic state prepared in place for a Gidney AND; FCZ = classically controlled CZ).
Exposure definitions (assumptions, see E900):
  idle_seg : sum over qubit-segments (cut at MEAS, which resets the qubit) of (last-finish - first-start - busy layers)
  idle_UB  : peak_logical_qubits * depth - busy   (every allocated qubit exposed for the whole run)
usage: python gatelists.py  -> gatelists.json
"""
import json, math, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
for sub in ("ftmodel", "redteam", "redteam3", "baselines"):
    sys.path.insert(0, os.path.join(HERE, "..", sub))
import sched
from sched import FREE, H, S, CX, T, MAG, MEAS, FCZ, BAR
import circuits as C
C._WORDS = os.path.join(HERE, 'gs_words.json')   # own copy of the pygridsynth word cache (ftmodel/gs_words.json is another agent's file)

KNAME = {H: "H", S: "S", CX: "CX", T: "T", MAG: "MAG", MEAS: "MEAS", FCZ: "FCZ"}


def analyse(low, sys_ids=(), persist_ids=(), wmeas=1):
    """unit-time ASAP: returns counts, depth, busy qubit-layers, idle exposure, per-class gate counts."""
    free, first, last, busy = {}, {}, {}, {}
    seg_idle = 0
    depth = 0
    cnt = {n: 0 for n in KNAME.values()}
    cls_cnt = {"sys": 0, "persist": 0, "anc": 0}     # gate-qubit locations per qubit class
    segs = []                                        # closed segments (first, last, busy)
    cur = {}                                         # q -> [first, last, busy]
    for k, qs, ws in low:
        if k == FREE:
            continue
        if k == BAR:
            t0 = max([free.get(q, 0) for q in qs] + [0])
            for q in qs: free[q] = t0
            continue
        t0 = max([free.get(q, 0) for q in list(qs) + list(ws)] + [0])
        fin = t0 + (wmeas if k == MEAS else 1)
        for q in qs:
            free[q] = fin
            c = cur.get(q)
            if c is None:
                cur[q] = [t0, fin, 1]
            else:
                c[1] = fin; c[2] += 1
            if q in sys_ids: cls_cnt["sys"] += 1
            elif q in persist_ids: cls_cnt["persist"] += 1
            else: cls_cnt["anc"] += 1
            if k == MEAS:                              # measured qubit is reset: close its segment
                segs.append(cur.pop(q) + [q])
        depth = max(depth, fin)
        cnt[KNAME[k]] += 1
    segs += [v + [q] for q, v in cur.items()]
    span = sum(s[1] - s[0] for s in segs)
    busy = sum(s[2] for s in segs)
    idle_role = {"sys": 0, "persist": 0, "anc": 0}
    for f_, l_, b_, q in segs:
        r = "sys" if q in sys_ids else ("persist" if q in persist_ids else "anc")
        idle_role[r] += l_ - f_ - b_
    return dict(counts=cnt, depth=depth, busy=busy, span=span, idle_seg=span - busy, n_seg=len(segs), cls=cls_cnt, idle_role=idle_role)


def build(method, eps):
    if method == "gs":
        low, meta = C.gs_circuit(eps); sysids = (0,); pers = (0,)
    elif method == "vas_one":
        low, meta = C.vas_circuit("one", eps); m = meta["m"]; sysids = (m + 1,); pers = tuple(range(m + 2))
    elif method == "vas_paper":
        low, meta = C.vas_circuit("paper", eps); m = meta["m"]; sysids = (m,); pers = tuple(range(m + 1))
    elif method == "four":
        import res3
        m = four_m(eps); Q = 1 << m
        B, s, addr = res3.build(m, (0, Q - 1, Q - 1, Q - 1), fan=m, pool="phase")
        low = sched.lower(B.g, "gidney", True)
        meta = dict(method="four", logical=B.peak, m=m, tokens=sched.stats(low)["tokens"]); sysids = (s,); pers = (s,) + tuple(addr)
    elif method == "pg_ripple":
        low, meta = C.pg_circuit(eps, "ripple"); sysids = (); pers = ()
    elif method == "pg_dkrs":
        low, meta = C.pg_circuit(eps, "dkrs"); sysids = (); pers = ()
    elif method == "kl":
        low, meta = C.kl_circuit(eps); sysids = (); pers = ()
    else:
        raise ValueError(method)
    return low, meta, sysids, pers


def four_m(eps, c=8.9):
    """smallest m with c 4^-m <= eps (c = 8.9: observed sup E*4^m <= 8.9 for m <= 19, E251/E253; NOT proved for all m)"""
    return math.ceil(math.log(c / eps, 4))


def record(method, eps, wmeas=1):
    t = time.time()
    low, meta, sysids, pers = build(method, eps)
    a = analyse(low, set(sysids), set(pers), wmeas)
    a.update(method=method, eps=eps, wmeas=wmeas, logical=meta["logical"], tokens=meta["tokens"], m=meta.get("m"), b=meta.get("b"))
    a["idle_UB"] = a["logical"] * a["depth"] - a["busy"]
    a["secs"] = round(time.time() - t, 1)
    return a


EPS = [10.0 ** (-k) for k in range(1, 61)]
METHODS = ["gs", "vas_one", "vas_paper", "four", "pg_ripple", "pg_dkrs", "kl"]


def work(args):
    return record(*args)


if __name__ == "__main__":
    from multiprocessing import Pool
    for e in EPS:                      # fill the gridsynth cache serially (no concurrent writes)
        C.gs_words(-math.log10(e * 2.0))
    jobs = [(m, e, w) for e in EPS for m in METHODS for w in (1, 10)]
    with Pool(14) as p:
        res = p.map(work, jobs)
    json.dump(res, open(os.path.join(HERE, "gatelists.json"), "w"), indent=1)
    for r in res:
        if r["eps"] in (1e-6, 1e-10, 1e-30) and r['wmeas'] == 1:
            c = r["counts"]
            print(f"{r['method']:9s} eps={r['eps']:.0e} qb={r['logical']:5d} D={r['depth']:5d} T={c['T']+c['MAG']:5d} "
                  f"CX={c['CX']:6d} H={c['H']:5d} S={c['S']:5d} MEAS={c['MEAS']:4d} FCZ={c['FCZ']:4d} busy={r['busy']:7d} "
                  f"idle_seg={r['idle_seg']:8d} idle_UB={r['idle_UB']:8d}")
