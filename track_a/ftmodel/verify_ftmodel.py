"""Checks backing E700: run  ../../.venv/bin/python verify_ftmodel.py   (a few minutes cold)
1. new circuits are functionally correct (classical sim with AND-fresh / uncompute-equality assertions)
2. scheduler reproduces the E203/E206 unit-latency depths of the red-team cache within a few layers
3. token counts equal the E204 T-counts of the built circuits
4. scheduler invariants: unlimited supply == critical path; time >= lower bound; supply-limited toy case"""
import json, math, os
import hw, sched, circuits as C, model as M

print("1. verify_pg_shared / verify_popcount")
for kind in ("ripple", "dkrs"):
    for (n, b) in ((1, 4), (2, 4), (3, 5), (5, 4), (8, 6), (13, 7)):
        C.verify_pg_shared(n, b, kind, 25)
print("   pg_shared (n<=13, b<=7, both adders, 25 random c/q/G each): OK")
for n in (1, 2, 3, 5, 8, 13, 31, 64, 100):
    C.verify_popcount(n, 40)
print("   popcount (n<=100): OK")

print("2. calibration vs redteam metrics_cache.json (m=35, hoisted, Gidney, feed-forward dependency)")
cache = json.load(open("../redteam/metrics_cache.json"))
for v, var in (("one", "one"), ("paper", "paper")):
    low, meta = C.vas_circuit(var, 1e-10)
    ref = cache[f"{v}|35|0"]["gidney"]
    for w, key in ((1, "D"), (3, "D_meas3"), (10, "D_meas10"), (30, "D_meas30")):
        mine = sched.critical_path(low, hw.unit(w))
        print(f"   {v:5s} meas={w:2d}: mine {mine:6.0f}  redteam {ref[key]:5d}  diff {mine-ref[key]:+.0f} ({(mine-ref[key])/ref[key]*100:+.1f}%)")
    # T-count (tokens) and T-depth (T gates only; MAG hoisted)
    print(f"   {v:5s} tokens {meta['tokens']} vs redteam T {ref['T']}")
    tdep = sched.critical_path(low, hw.HW('td', 1, 1, 0, 0, 0, 1, 0, c_mag=1))
    print(f"   {v:5s} T-depth counting MAG as a layer: {tdep:.0f} vs redteam Td {ref['Td']}")

print("3. toy scheduler checks")
# one qubit, 10 T gates in a row, T=7 cycles; unlimited supply: 70.  Supply 1 factory with t_f=20 warm start: token j at 20 j
low = [(sched.T, (0,), ())] * 10
h = hw.HW("toy", 1, 1, 0, 0, 0, 7, 0)
r = sched.constrained(low, h, 1, 20.0)
assert sched.critical_path(low, h) == 70
assert abs(r["time"] - (9 * 20 + 7)) < 1e-9, r      # last token at 180, +7
r2 = sched.constrained(low, h, 100, 20.0)
assert r2["time"] == 70, r2
# 3 qubits x 4 T each, parallel; 2 factories at t_f=10 -> 12 tokens, warm start: 2 at t=0, 2 at 10, ... 2 at 50
low = [(sched.T, (q,), ()) for _ in range(4) for q in range(3)]
h = hw.HW("toy", 1, 1, 0, 0, 0, 3, 0)
r3 = sched.constrained(low, h, 2, 10.0)
print("   toy 12 tokens, 2 factories: time", r3["time"], "lb", r3["lb"], "cp", r3["cp"])
assert r3["time"] >= r3["lb"] - 1e-9
print("   OK")

print("4. time/lb over a sweep (gs, vas_one, pg_dkrs, kl at 1e-10, LS and PBC)")
worst = 0
for m, build in (("gs", C.gs_circuit(1e-10)), ("vas_one", C.vas_circuit("one", 1e-10)), ("pg_dkrs", C.pg_circuit(1e-10, "dkrs")),
                 ("kl", C.kl_circuit(1e-10))):
    low, meta = build
    for ctor in (lambda d: hw.sc_lattice_surgery(d, 10), lambda d: hw.sc_pbc(d, 10)):
        h = ctor(15)
        for nf in (1, 2, 4, 8, 16, 32, 64, 128, 256):
            r = sched.constrained(low, h, nf, 42.6)
            assert r["time"] >= r["cp"] - 1e-9 and r["time"] >= r["lb"] - 1e-9
            worst = max(worst, r["time"] / r["lb"])
print("   all points: time >= max(cp, token-rate bound); worst time/lb = %.2f" % worst)
