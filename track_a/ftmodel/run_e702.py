"""E702: magic-state supply and space-time volume for ONE rotation.  Frontier = (physical qubits, wall-clock) over the
number of factories; hardware families at tau_r = 10; self-consistent code distance.
Usage: python run_e702.py  -> e702.json, e702_report.txt"""
import json, math, sys, time
from multiprocessing import Pool
import hw, sched, circuits as C, model as M
from run_e701 import build

EPS = [1e-3, 1e-6, 1e-10, 1e-20, 1e-40]
METHODS = ["gs", "vas_one", "vas_paper", "pg_ripple", "pg_dkrs", "kl"]
FAM = {"LS": lambda tau: (lambda d: hw.sc_lattice_surgery(d, tau)),
       "PBC": lambda tau: (lambda d: hw.sc_pbc(d, tau)),
       "NA": lambda tau: (lambda d: hw.na_transversal(d, tau))}


def work(args):
    fam, tau, eps = args
    ctor = FAM[fam](tau)
    out = {}
    for m in METHODS:
        low, meta = build(m, eps)
        fr = M.frontier(low, meta, ctor)
        s = M.summarize(fr)
        pts = fr["points"]
        for p in pts:      # factory-free data volume (zero cost for magic states): qubit-cycles of the data region only
            p["data_volume"] = p["data_q"] * p["cycles"]
        out[m] = dict(tokens=meta["tokens"], logical=meta["logical"], d=fr["d"], factory=fr["factory"],
                      cp=fr["cp"], points=pts, opt=s["opt"], vmin=s["vmin"], qmin=s["qmin"])
    return (fam, tau, eps), out


if __name__ == "__main__":
    t = time.time()
    jobs = [(f, 10, e) for f in FAM for e in EPS]
    with Pool(14) as p:
        res = p.map(work, jobs)
    json.dump({f"{k[0]}|{k[1]}|{k[2]}": v for k, v in res}, open("e702.json", "w"))
    print("done %.0fs" % (time.time() - t))
