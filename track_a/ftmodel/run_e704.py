"""E704: sensitivity of the single-rotation conclusions to the hardware assumptions.
(a) Clifford-cost scale alpha x reaction time tau: wall-clock ratio to gridsynth and crossover eps
(b) magic-state factory cost scale s: min-volume ratio to gridsynth
(c) p_phys = 1e-4 with the Litinski 1e-4 factory rows
(d) gridsynth baseline with merged Clifford runs; (f) T-error budget
Usage: python run_e704.py > e704_out.txt"""
import json, math, dataclasses
import hw, sched, circuits as C, model as M
from run_e701 import build

METH = ["vas_one", "pg_ripple", "pg_dkrs", "kl"]
KS = [2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100]


def ls_alpha(d, tau, alpha):
    return hw.HW(f"LSa{alpha}", d, 1e-6, alpha * d, alpha * d, alpha * 2 * d, 1.5 * d + tau, 1 + tau)


cache = {}
def circ(m, k):
    if (m, k) not in cache:
        cache[(m, k)] = build(m, 10.0 ** -k) if m != "gs" else C.gs_circuit(10.0 ** -k)
    return cache[(m, k)]


print("(a) wall-clock ratio cp/cp_gs at eps=1e-10 and crossover k (wins for all eps<=10^-k), d=17, LS with Clifford scale alpha")
print("%-6s %-5s" % ("alpha", "tau") + "".join("%-30s" % m for m in METH))
for tau in (1, 10, 100):
    for alpha in (0, 0.1, 0.25, 0.5, 1.0, 2.0):
        h = ls_alpha(17, tau, alpha)
        row = "%-6g %-5g" % (alpha, tau)
        g10 = sched.critical_path(circ("gs", 10)[0], h)
        for m in METH:
            r10 = sched.critical_path(circ(m, 10)[0], h) / g10
            last_bad = None
            for k in KS:
                if sched.critical_path(circ(m, k)[0], h) >= sched.critical_path(circ("gs", k)[0], h):
                    last_bad = k
            if last_bad is None: ck = "<=%d" % KS[0]
            elif last_bad == KS[-1]: ck = "never"
            else: ck = ">=%d" % KS[KS.index(last_bad) + 1]
            row += "%-30s" % ("%.2fx, k%s" % (r10, ck))
        print(row)

print("\n(b) min-volume ratio to gridsynth vs factory cost scale s (qubit footprint x s), eps=1e-10, n=1, tau=10 (from e702.json frontier points)")
R = json.load(open("e702.json"))
for fam in ("LS", "PBC", "NA"):
    for eps in (1e-10, 1e-40):
        r = R[f"{fam}|10|{eps}"]
        print(f"  {fam} eps={eps:g}")
        for s in (1, 0.3, 0.1, 0.03, 0.01, 0.0):
            vol = {}
            for m, x in r.items():
                vol[m] = min((p["data_q"] + s * p["fac_q"] + p["stock_q"]) * p["cycles"] for p in x["points"])
            print("    s=%-5g" % s + " ".join("%s=%.2f" % (m, vol[m] / vol["gs"]) for m in ("vas_one", "pg_ripple", "pg_dkrs", "kl")))

print("\n(c) p_phys=1e-4 (Litinski T1 1e-4 rows: 15to1_7,3,3 4.4e-8 810q 18.1cyc; 9,3,3 9.3e-10 1150q 18.1; 11,5,5 1.9e-11 2070q 30; 2-level 6.3e-25 18600q 67.8), eps=1e-10")
FAC4 = [("15to1_7,3,3", 4.4e-8, 810, 18.1), ("15to1_9,3,3", 9.3e-10, 1150, 18.1), ("15to1_11,5,5", 1.9e-11, 2070, 30.0),
        ("15to1_9,3,3 x 15to1_25,9,9", 6.3e-25, 18600, 67.8)]
orig = hw.FACTORIES[:]
for fam, ctor0 in (("LS", lambda d: hw.sc_lattice_surgery(d, 10)), ("PBC", lambda d: hw.sc_pbc(d, 10))):
    for p, fac in ((1e-3, orig), (1e-4, FAC4)):
        hw.FACTORIES[:] = fac
        ctor = lambda d, c=ctor0, p=p: dataclasses.replace(c(d), p_phys=p)
        res = {}
        for m in ["gs"] + METH:
            low, meta = circ(m, 10)
            fr = M.frontier(low, meta, ctor)
            s = M.summarize(fr)
            res[m] = (s["opt"]["cycles"], s["opt"]["qubits"], s["vmin"]["volume"], fr["d"])
        print(f"  {fam} p={p:g} gs: t={res['gs'][0]:.0f} Q={res['gs'][1]:.3g} V={res['gs'][2]:.3g} d={res['gs'][3]} | ratios t,Q,V: " +
              " ".join("%s=(%.2f,%.1f,%.1f)" % (m, res[m][0] / res['gs'][0], res[m][1] / res['gs'][1], res[m][2] / res['gs'][2]) for m in METH))
hw.FACTORIES[:] = orig

print("\n(d) gridsynth with merged Clifford runs (each maximal Clifford run = one single-qubit gate costing c_h) vs letter-by-letter, LS d=17 tau=10")
for k in (3, 6, 10, 20, 40):
    low, meta = C.gs_circuit(10.0 ** -k)
    w = meta["word"]
    h = hw.sc_lattice_surgery(17, 10)
    letter = sched.critical_path(low, h)
    # merged: runs of non-T letters collapse to one H-cost gate
    merged = []
    run = False
    for ch in w:
        if ch == "T":
            merged.append((sched.T, (0,), ())); run = False
        elif ch in "HSX" and not run:
            merged.append((sched.H, (0,), ())); run = True
    mc = sched.critical_path(merged, h)
    v1, _ = circ("vas_one", k)
    print(f"  k={k}: gs letter-by-letter {letter:.0f}, merged runs {mc:.0f} ({mc/letter:.2f}); vas_one {sched.critical_path(v1,h):.0f} -> ratio vs merged {sched.critical_path(v1,h)/mc:.2f}")

print("\n(f) T-state error budget (p_out * N_T <= budget) effect on min volume ratio, PBC tau=10 eps=1e-10")
for bud in (1e-1, 1e-2, 1e-3, 1e-4):
    ctor = lambda d: hw.sc_pbc(d, 10)
    res = {}
    for m in ["gs"] + METH:
        low, meta = circ(m, 10)
        fr = M.frontier(low, meta, ctor, p_budget=bud)
        s = M.summarize(fr)
        res[m] = (s["vmin"]["volume"], fr["factory"][0])
    print(f"  budget={bud:g}: " + " ".join("%s=%.1f(%s)" % (m, res[m][0] / res['gs'][0], res[m][1][:12]) for m in METH))
