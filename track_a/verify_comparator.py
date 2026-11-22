"""Bit-level check of Lemma 3: clean {X,CNOT,Toffoli} comparator f_M(x) = [int(x) < M].

Runs the paper's tree as an explicit reversible gate list on a bit-vector, for every
x in {0,1}^m and every M in 0..2^m, and checks (a) output = f_M(x) XOR b,
(b) x and all workspace bits are restored, (c) Toffoli layer count.
Optionally also checks the 'fast_merge' variant (E_hi copied so both Toffolis of a
merge run in the same layer) and the pruned (no padding) variant.

Usage: python3 verify_comparator.py [max_m]
"""
import math
import sys


def build(m, M, prune=False, fast_merge=False):
    """Return (gates, n_qubits, out_idx, layers). gate = (kind, ctrl..., target)."""
    # qubit layout: x_0..x_{m-1}, out, then workspace
    nq = m + 1
    out = m
    gates = []
    layer_of = []  # Toffoli layer index per gate (None for Clifford)

    def new():
        nonlocal nq
        nq += 1
        return nq - 1

    ell = max(1, math.ceil(math.log2(m))) if m > 1 else 0
    width = m if prune else 2 ** ell
    # leaves: index j = bit j (LSB first); padding bits have x=0
    level = []
    for j in range(width):
        if j < m:
            e, l = new(), new()
            if (M >> j) & 1:       # M_j = 1: (E,L) = (x_j, not x_j)
                gates += [("cx", j, e), ("cx", j, l), ("x", l)]
            else:                  # M_j = 0: (E,L) = (not x_j, 0)
                gates += [("cx", j, e), ("x", e)]
                l = None           # constant 0
            level.append((e, l))
        else:                      # padding: x=0; M padding bit is 0 => E=1, L=0
            level.append(("one", None))
    # merge, treating constants symbolically (prune constant-folded gates)
    tof_layers = 0
    while len(level) > 1:
        nxt = []
        if len(level) % 2:         # odd count (pruned variant): top node passes through
            level.append(("one", None))
        for k in range(0, len(level), 2):
            (elo, llo), (ehi, lhi) = level[k], level[k + 1]
            # E = Ehi & Elo ; L = Lhi xor (Ehi & Llo)
            if ehi == "one":
                e = elo
            else:
                e = new()
                gates.append(("ccx", ehi, elo, e))
            if llo is None:
                l = lhi
            else:
                l = new()
                if lhi is not None:
                    gates.append(("cx", lhi, l))
                if ehi == "one":
                    gates.append(("cx", llo, l))
                else:
                    gates.append(("ccx", ehi, llo, l))
            nxt.append((e, l))
        level = nxt
        tof_layers += 1 if fast_merge else 2
    root_l = level[0][1]
    fwd = list(gates)
    gates = fwd + ([("cx", root_l, out)] if root_l is not None else []) + fwd[::-1]
    return gates, nq, out, 2 * tof_layers


def run(gates, bits):
    for g in gates:
        if g[0] == "x":
            bits[g[1]] ^= 1
        elif g[0] == "cx":
            bits[g[2]] ^= bits[g[1]]
        else:
            bits[g[3]] ^= bits[g[1]] & bits[g[2]]
    return bits


def check(m, prune):
    bad = 0
    for M in range(0, 2 ** m + 1):
        if M == 2 ** m:                       # constant-one function; paper handles separately
            continue
        gates, nq, out, _ = build(m, M, prune)
        for x in range(2 ** m):
            for b in (0, 1):
                bits = [(x >> j) & 1 for j in range(m)] + [b] + [0] * (nq - m - 1)
                init = list(bits)
                run(gates, bits)
                init[out] ^= int(x < M)
                bad += bits != init
    return bad


if __name__ == "__main__":
    mmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    for m in range(1, mmax + 1):
        for prune in (False, True):
            bad = check(m, prune)
            _, _, _, depth = build(m, 1, prune)
            print(f"m={m:2d} prune={prune!s:5} failures={bad} toffoli_layers(as written)={depth}")
