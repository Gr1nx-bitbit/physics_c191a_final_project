"""E701: time-optimal (unlimited magic-state supply, unlimited qubits) wall-clock of every method vs gridsynth as a
function of eps and of the latency model.  cp = critical path in code cycles (sched.critical_path).
Usage: python run_e701.py   -> e701_cp.json, e701_report.txt"""
import json, math, sys, time
from multiprocessing import Pool
import hw, sched, circuits as C

KS = list(range(2, 101))
METHODS = ["gs", "vas_one", "vas_paper", "pg_ripple", "pg_dkrs", "kl"]


def configs():
    cf = {}
    for w in (1, 3, 10, 30):
        cf[f"unit,meas={w}"] = hw.unit(w)
    for fam, ctor in (("LS", hw.sc_lattice_surgery), ("PBC", hw.sc_pbc)):
        for d in (11, 17, 25):
            for tau in (1, 3, 10, 30, 100):
                cf[f"{fam},d={d},tau={tau}"] = ctor(d, tau)
    for tau in (1, 3, 10, 30, 100):
        cf[f"NA,tau={tau}"] = hw.na_transversal(21, tau)
    # beat counters: only T and measurement links cost 1 (Cliffords free); T-depth only
    cf["beats(T+meas)"] = hw.HW("beats", 1, 1.0, 0, 0, 0, 1, 1)
    cf["T-depth"] = hw.HW("tdepth", 1, 1.0, 0, 0, 0, 1, 0)
    return cf


def build(method, eps):
    if method == "gs": return C.gs_circuit(eps)
    if method == "vas_one": return C.vas_circuit("one", eps)
    if method == "vas_paper": return C.vas_circuit("paper", eps)
    if method == "pg_ripple": return C.pg_circuit(eps, "ripple")
    if method == "pg_dkrs": return C.pg_circuit(eps, "dkrs")
    if method == "kl": return C.kl_circuit(eps)


def work(k):
    eps = 10.0 ** (-k)
    cf = configs()
    out = {}
    for m in METHODS:
        low, meta = build(m, eps)
        out[m] = dict(tokens=meta["tokens"], logical=meta["logical"], cp={c: sched.critical_path(low, h) for c, h in cf.items()})
    return k, out


if __name__ == "__main__":
    t = time.time()
    with Pool(14) as p:
        res = dict(p.map(work, KS))
    json.dump({str(k): v for k, v in res.items()}, open("e701_cp.json", "w"))
    print("done %.0fs" % (time.time() - t))
