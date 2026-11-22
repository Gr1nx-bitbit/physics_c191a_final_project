"""Lowering of the wide gates to native gates of limited arity (arity a controls, fan-out arity f): classical exhaustive check
for comparators (m <= 9), and sparse full-circuit check at small m."""
import math, random
import numpy as np
from wg import *
from wg_sim import classical_all_inputs
from compile_wg import *
import run_sim as rs
from check_full import err_of
n = 0
for m in range(3, 10):
    Q = 1 << m
    for merge in ("neg", "xor"):
        for k in (1, 2, 3):
            bs = branching(m, k)
            for a, f in ((2, None), (3, None), (3, 2), (4, 3), (5, 5), (64, 64)):
                for M in range(1, Q, 7 if m > 6 else 1):
                    al = Alloc(m + 1)
                    G, root, used = build_cmp(al, list(range(m)), cmp_leaf_const(M, m), bs, merge=merge)
                    circ = G + [("cx", root, m)] + inverse(G)
                    flat, nn = compile_wide(circ, al.n, arity=a, fan_arity=f)
                    st = classical_all_inputs(flat, nn, list(range(m)))
                    x = np.arange(Q)
                    assert np.array_equal(st[m], x < M), (m, merge, k, a, f, M)
                    assert all(not st[q].any() for q in range(m + 1, nn)), ("dirty", m, merge, k, a, f, M)
                    if f is not None or a > 2:
                        assert all(len(g[1]) <= a for g in flat if g[0] == "mcx"), "arity violated"
                    n += 1
print("native-lowered comparators correct:", n)
worst = 0
for m in (5, 6):
    th = 1.3
    e, nn, z = rs.best_paper_thr(th, m)
    thr = (nn[0], nn[0] + nn[1], nn[0] + nn[1] + nn[2])
    for merge in ("neg", "xor"):
        for k in (1, 2):
            circ, al, bs = build_amp_paper(m, thr, k, True, merge=merge, r0="tree")
            for a, f in ((3, 2), (4, 4), (2, None)):
                flat, nt = compile_wide(circ, al.n, arity=a, fan_arity=f)
                err = err_of(flat, m, th)
                worst = max(worst, abs(err - e))
print("full circuits lowered to native arity, max |sim - closed| =", worst)
