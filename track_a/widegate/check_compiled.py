"""Correctness of the Clifford+T compilation of the wide-gate circuits.
(a) comparator: abstract flat list (and/andd) classically simulated for all inputs and thresholds (m <= 8)
(b) full Amp(W) circuit compiled to Clifford+T (Gidney AND with random measurement outcomes; AMM Toffoli) and sparse-simulated
    for m <= 6 against the closed-form error.   Usage: python check_compiled.py"""
import sys, random, math
import numpy as np
from wg import *
from wg_sim import classical_all_inputs
from compile_wg import *
import run_sim as rs
from check_full import err_of
import circ as rc

# (a)
tot = 0
for m in range(2, 9):
    Q = 1 << m
    for merge in ("neg", "xor"):
        for k in (1, 2, 3, "bin"):
            bs = [2] * math.ceil(math.log2(m)) if k == "bin" else branching(m, k)
            for M in range(1, Q):
                al = Alloc(m + 1)
                G, root, used = build_cmp(al, list(range(m)), cmp_leaf_const(M, m), bs, merge=merge)
                circ = G + [("cx", root, m)] + inverse(G)
                flat, n = compile_wide(circ, al.n)
                st = classical_all_inputs(flat, n, list(range(m)))
                x = np.arange(Q)
                assert np.array_equal(st[m], x < M), (m, merge, k, M)
                assert all(not st[q].any() for q in range(m + 1, n)), ("dirty", m, merge, k, M)
                tot += 1
print("compiled comparators (and/andd level) correct:", tot)
# (b)
worst = 0.0
n = 0
rng = random.Random(3)
for m in (4, 5, 6):
    for th in (0.7, 2.9):
        e, nn, z = rs.best_paper_thr(th, m)
        thr = (nn[0], nn[0] + nn[1], nn[0] + nn[1] + nn[2])
        eo, A, B, zo = rs.best_one_AB(th, m)
        for merge in ("neg", "xor"):
            for k in (1, 2, 3):
                for name, (circ, al, bs), s_q, ex in (("paper", build_amp_paper(m, thr, k, True, merge=merge), m, e),
                                                       ("one", build_amp_one(m, A, B, k, merge=merge), m + 1, eo)):
                    flat, ntot = compile_wide(circ, al.n)
                    for style in ("gidney", "amm"):
                        comp = rc.compile_circ(flat, style)
                        for seed in range(2 if style == "gidney" else 1):
                            errs = []
                            for kk in (0, 1):
                                st = rc.simulate(comp, {(kk << s_q): 1.0}, rng=random.Random(seed), check=False)
                                ph = -np.exp(-1j * th / 2) if kk == 0 else -np.exp(1j * th / 2)
                                tg = kk << s_q
                                errs.append(math.sqrt(sum(abs(st.get(key, 0) - (ph if key == tg else 0)) ** 2 for key in set(st) | {tg})))
                            worst = max(worst, abs(max(errs) - ex)); n += 1
print(f"compiled Clifford+T circuits simulated: {n}; max |sim - closed form| = {worst:.2e}")
