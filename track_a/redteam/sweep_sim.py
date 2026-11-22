"""Sweep correctness: random and edge thresholds. Verifies sim error == closed form for every variant/compile style.
Usage: python sweep_sim.py m ntheta"""
import sys, math, random
import numpy as np
from run_sim import *
m = int(sys.argv[1]); nth = int(sys.argv[2])
Q = 2 ** m
rng = random.Random(7)
cases = []
# edge thetas where thresholds saturate and random ones
for th in [0.0, math.pi, 2 * math.pi, 3 * math.pi, 4 * math.pi, math.pi / 2, 1.0]:
    cases.append(("theta", th))
for _ in range(nth):
    cases.append(("theta", rng.uniform(0, 4 * math.pi)))
for _ in range(nth):
    cases.append(("rand", rng.uniform(0, 4 * math.pi)))
worst = 0; n = 0
for kind, th in cases:
    if kind == "theta":
        e, nn, z = best_paper_thr(th, m)
        thr = (nn[0], nn[0] + nn[1], nn[0] + nn[1] + nn[2])
        eo, A, B, zo = best_one_AB(th, m)
    else:   # arbitrary (not optimal) thresholds: check the circuit against the closed form for ANY z
        nn = [rng.randint(0, Q) for _ in range(3)]
        nn.sort(); thr = tuple(nn)
        n0, n1, n2, n3 = thr[0], thr[1] - thr[0], thr[2] - thr[1], Q - thr[2]
        z = ((n0 - n1) + 1j * (n2 - n3)) / Q
        e = closed_form(z, th / 2)
        A, B = rng.randint(0, Q), rng.randint(0, Q)
        zo = ((1 - 2 * A / Q) + 1j * (1 - 2 * B / Q)) / 2
        eo = closed_form(zo, th / 2)
    for persist in (False, True):
        for sb, sc in (("std", "amm"), ("gidney", "gidney"), ("gidney", None)):
            circ, al = build_amp_paper(m, thr, sb, persist, persist)
            err, _ = run(circ, 1, m, th, sc)
            worst = max(worst, abs(err - e)); n += 1
            if abs(err - e) > 1e-8: print("MISMATCH paper", th, thr, persist, sb, sc, err, e)
    for sb, sc in (("std", "amm"), ("gidney", "gidney"), ("gidney", None)):
        circ, al = build_amp_one(m, A, B, sb, True)
        err, _ = run(circ, 1, m + 1, th, sc)
        worst = max(worst, abs(err - eo)); n += 1
        if abs(err - eo) > 1e-8: print("MISMATCH one", th, A, B, sb, sc, err, eo)
print(f"m={m}: {n} circuit simulations, max |sim - closed form| = {worst:.2e}")
