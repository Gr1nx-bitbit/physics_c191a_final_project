"""Bit-level check of the beta-controlled comparator used by single_comparator.py:
    out ^= [int(x) < (A if beta == 0 else B)]
with the Lemma-3 tree, leaves made beta-dependent (linear for E_j, one Toffoli for L_j where A_j != B_j).
Exhaustive over x, beta, all (A, B) in [0, 2^m) for m <= 5; checks cleanliness of all workspace.
Reports Toffoli layers (tree layers + 1 for the leaf Toffoli) and leaf Toffoli count.
"""
import math
import sys

from verify_comparator import run


def build(m, A, B):
    nq = m + 2                      # x_0..x_{m-1}, beta (idx m), out (idx m+1)
    beta, out = m, m + 1
    gates = []

    def new():
        nonlocal nq
        nq += 1
        return nq - 1

    leaf_tof = 0
    ell = max(1, math.ceil(math.log2(m))) if m > 1 else 0
    level = []
    for j in range(m):
        Aj, Bj = (A >> j) & 1, (B >> j) & 1
        d = Aj ^ Bj
        e, l = new(), new()
        # E_j = not(x_j xor A_j xor beta d_j)
        gates += [("cx", j, e)]
        if not Aj:
            gates.append(("x", e))
        if d:
            gates.append(("cx", beta, e))
        # L_j = M_j and not x_j,  M_j = A_j xor beta d_j
        if not d:
            if Aj:
                gates += [("cx", j, l), ("x", l)]
            else:
                l = None
        else:
            leaf_tof += 1
            pre = [("x", j)] + ([("x", beta)] if Aj else [])
            gates += pre + [("ccx", beta, j, l)] + pre[::-1]
        level.append((e, l))
    width = 2 ** ell if m > 1 else 1
    level += [("one", None)] * (width - m)
    layers = 0
    while len(level) > 1:
        nxt = []
        for k in range(0, len(level), 2):
            (elo, llo), (ehi, lhi) = level[k], level[k + 1]
            if ehi == "one":
                e = elo
            else:
                e = new(); gates.append(("ccx", ehi, elo, e))
            if llo is None:
                l = lhi
            else:
                l = new()
                if lhi is not None:
                    gates.append(("cx", lhi, l))
                gates.append(("cx", llo, l) if ehi == "one" else ("ccx", ehi, llo, l))
            nxt.append((e, l))
        level = nxt
        layers += 2
    root = level[0][1]
    fwd = list(gates)
    gates = fwd + ([("cx", root, out)] if root is not None else []) + fwd[::-1]
    return gates, nq, 2 * (layers + (1 if leaf_tof else 0)), leaf_tof


if __name__ == "__main__":
    mmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    for m in range(2, mmax + 1):
        Q = 2 ** m
        bad = 0
        worst_leaf = 0
        for A in range(Q):
            for B in range(Q):
                gates, nq, depth, lt = build(m, A, B)
                worst_leaf = max(worst_leaf, lt)
                for beta in (0, 1):
                    for x in range(Q):
                        bits = [(x >> j) & 1 for j in range(m)] + [beta, 0] + [0] * (nq - m - 2)
                        init = list(bits)
                        run(gates, bits)
                        init[m + 1] ^= int(x < (B if beta else A))
                        bad += bits != init
        print(f"m={m}: failures={bad}  Toffoli layers (as written, incl. leaf layer)={depth}  max leaf Toffolis={worst_leaf}")
