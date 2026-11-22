"""E703: n parallel rotations (n = 1 .. 1e4): wall-clock / qubits / volume of
  gs_x_n, vas_one_x_n, pg_ripple_x_n, pg_dkrs_x_n (private gradient registers), kl_x_n (one catalyst each, supplied),
  pgshared_dkrs / pgshared_ripple (ONE gradient register, carry-save tree, explicit n<=1000, fit beyond),
  popcount (identical angle layer: popcount + log2 n rotations; explicit all n), popcount_union.
Usage: python run_e703.py -> e703.json"""
import json, math, sys, time
import numpy as np
from multiprocessing import Pool
import hw, sched, circuits as C, model as M
from run_e701 import build

import os
P_BUDGET = float(os.environ.get('P_BUDGET', '1e-2'))
OUT = os.environ.get('OUT', 'e703.json')
EPSL = [float(x) for x in os.environ.get('EPSL', '1e-6,1e-10,1e-20').split(',')]
NS = [1, 3, 10, 30, 100, 300, 1000, 3000, 10000]
NEXPL = 1000
FAM = {"LS": lambda tau: (lambda d: hw.sc_lattice_surgery(d, tau)),
       "PBC": lambda tau: (lambda d: hw.sc_pbc(d, tau)),
       "NA": lambda tau: (lambda d: hw.na_transversal(d, tau))}


def short(fr):
    s = M.summarize(fr)
    f = lambda p: {k: p[k] for k in ("nf", "cycles", "qubits", "volume", "data_q", "fac_q", "stock_q")}
    return dict(opt=f(s["opt"]), vmin=f(s["vmin"]), qmin=f(s["qmin"]), cp=s["cp"], d=s["d"], factory=s["factory"])


def analytic_fr(cp, tokens, logical, h, fac, copies=1):
    from hw import tiles, patch_qubits
    nm, p, F, tf = fac
    pts = []
    for nf in sorted(set(int(math.ceil(1.4 ** k)) for k in range(0, 60))):
        t = max(cp, (math.ceil(tokens / nf - 1e-12) - 1) * tf)
        data = tiles(logical) * patch_qubits(h.d)
        q = data + nf * F
        pts.append(dict(nf=nf, cycles=t, cp=cp, lb=t, qubits=q, data_q=data, fac_q=nf * F, stock_q=0.0, volume=q * t))
        if t <= cp * 1.0001:
            break
    return dict(points=pts, hw=h, factory=fac, cp=cp, d=h.d)


def fit_log(ns, ys):
    A = np.array([[1.0, math.log2(n)] for n in ns])
    c, *_ = np.linalg.lstsq(A, np.array(ys), rcond=None)
    return c


def work(args):
    fam, tau, eps = args
    ctor = FAM[fam](tau)
    out = {}
    cache = {}
    for n in NS:
        row = {}
        for m in ("gs", "vas_one", "pg_ripple", "pg_dkrs", "kl"):
            if m not in cache:
                cache[m] = build(m, eps)
            low, meta = cache[m]
            row[m + "_xn"] = short(M.frontier(low, meta, ctor, copies=n, p_budget=P_BUDGET))
            row[m + "_xn"]["tokens"] = meta["tokens"] * n
            row[m + "_xn"]["logical"] = meta["logical"] * n
        for kind in ("dkrs", "ripple"):
            key = f"pgshared_{kind}"
            if n <= NEXPL:
                low, meta = C.pg_shared_circuit(n, eps, kind)
                fr = M.frontier(low, meta, ctor, p_budget=P_BUDGET)
                row[key] = short(fr)
                row[key]["tokens"] = meta["tokens"]; row[key]["logical"] = meta["logical"]
                cache[(key, n)] = (fr["d"], fr["cp"], meta["tokens"], meta["logical"])
            else:
                # fit on the explicit points (n = 100, 300, 1000), same hardware
                nn = [x for x in NS if 100 <= x <= NEXPL]
                cps = [cache[(key, x)][1] for x in nn]
                a, c = fit_log(nn, cps)
                d = cache[(key, NEXPL)][0]
                h = ctor(d)
                tok = cache[(key, NEXPL)][2] / NEXPL * n
                lg = cache[(key, NEXPL)][3] / NEXPL * n
                fac = hw.pick_factory(tok, P_BUDGET)
                fr = analytic_fr(a + c * math.log2(n), tok, lg, h, fac)
                row[key] = short(fr)
                row[key]["tokens"] = tok; row[key]["logical"] = lg; row[key]["extrapolated"] = True
        for union in (False, True):
            low, meta = C.popcount_rot_circuit(n, eps, union=union)
            fr = M.frontier(low, meta, ctor, p_budget=P_BUDGET)
            key = "popcount" + ("_union" if union else "")
            row[key] = short(fr)
            row[key]["tokens"] = meta["tokens"]; row[key]["logical"] = meta["logical"]
        out[n] = row
    return f"{fam}|{tau}|{eps}", out


if __name__ == "__main__":
    t = time.time()
    jobs = [(f, 10, e) for f in FAM for e in EPSL]
    with Pool(9) as p:
        res = p.map(work, jobs)
    json.dump(dict(res), open(OUT, "w"))
    print("done %.0fs" % (time.time() - t))
