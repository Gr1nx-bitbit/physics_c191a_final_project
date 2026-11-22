"""Exhaustive correctness of the Lemma 4 comparator gate list.
For every m in 1..M_MAX, k in 1..4 (and the binary-like arity-2 hierarchy), every threshold M in 0..2^m, every input x:
  forward gates, CNOT root -> out, inverse gates   =>  out == [x < M], every other qubit returns to its start value.
Usage: python check_cmp.py [M_MAX]"""
import sys
import numpy as np
from wg import *
from wg_sim import classical_all_inputs

M_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 9
total = 0
for m in range(1, M_MAX + 1):
    Q = 1 << m
    for merge, k in [(mg, kk) for mg in ("neg", "xor") for kk in (1, 2, 3, 4, "bin")]:
        bs = [2] * max(1, math.ceil(math.log2(m))) if k == "bin" else branching(m, k)
        if k != "bin" and m == 1 and k > 1:
            continue
        bad = 0
        stats = None
        for M in range(0, Q + 1):
            al = Alloc(m + 1)
            xs = list(range(m)); out = m
            if M in (0, Q):
                continue          # constants handled outside the tree (paper: immediate cases)
            G, root, used = build_cmp(al, xs, cmp_leaf_const(M, m), bs, merge=merge)
            circ = G + ([("cx", root, out)] if root is not None else []) + inverse(G)
            st = classical_all_inputs(circ, al.n, xs)
            x = np.arange(Q)
            want = x < M
            got = st[out] if True else None
            ok = np.array_equal(got, want)
            clean = all(not st[q].any() for q in used)
            xs_ok = all(np.array_equal(st[j], ((x >> j) & 1).astype(bool)) for j in range(m))
            if not (ok and clean and xs_ok):
                bad += 1
                print("FAIL", m, k, M, ok, clean, xs_ok)
            total += 1
            if M == Q - 1:
                stats = wide_metrics(circ, al)
        print(f"m={m:2d} {merge} k={k!s:4s} bs={bs}  all thresholds ok: {bad == 0}   [M=Q-1] layers={stats and stats['depth_all']} "
              f"wide={stats and stats['depth_wide']} maxctrl={stats and stats['max_mcx_controls']} maxfan={stats and stats['max_fan_targets']} qubits={stats and stats['qubits']}")
print("total (m,k,M) combinations checked:", total)
