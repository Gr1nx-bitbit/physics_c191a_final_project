"""Depth-vs-space tradeoff of the wide-gate comparator (paper Lemma 4) and what it costs once
the wide gates are compiled back to Clifford+T (paper Open Question 3).

Lemma 4: k levels, branching b_i = ceil(m^{2^{i-1}/(2^k-1)}), gates with <= b_k controls/targets.
Per level (one parent merge): Fan-Out copies of the E bits (1 layer), the E and clause Toffolis
(1 layer, disjoint qubits), the L Toffoli (1 layer), undo clauses + Fan-Out (2 layers) = 5 wide layers.
A clean comparator = k levels forward, copy, k levels back.

Compiled: a b-control Toffoli = AND tree of depth ceil(log2 b) two-input ANDs (Gidney AND: T-depth 2
to compute, 0 to uncompute by measurement); Fan-Out is Clifford. Per level the compute-side T-depth is
  E/clause AND (log b stages) then L AND (log b stages)  ->  2 * 2 * ceil(log2 b_i)
versus the binary tree (paper Lemma 3) with f = 2 sequential Toffoli layers per level, T-depth 2 each:
  4 per level, 1 level per factor of 2 in m ->  4 * ceil(log2 m) in total.

Usage: python3 wide_gates.py
"""
import math


def wide(m, k):
    bs = [math.ceil(m ** (2 ** (i - 1) / (2 ** k - 1))) for i in range(1, k + 1)]
    w = [1]
    for b in bs:
        w.append(w[-1] * b)
    mp = w[-1]                                    # padded length >= m
    persistent = 2 * sum(mp / wi for wi in w)
    temp = max((mp / w[i]) * (bs[i - 1] + bs[i - 1] * (bs[i - 1] - 1) / 2) for i in range(1, k + 1))
    wide_layers = 2 * 5 * k + 1                   # clean comparator, wide-gate layers
    t_depth = sum(4 * math.ceil(math.log2(b)) for b in bs) * 2   # compute side, forward + (re-)compute in reverse
    return dict(k=k, b=bs, bmax=max(bs), padded=mp, persistent=round(persistent), temp=round(temp),
                wide_layers=wide_layers, t_depth=t_depth)


def binary(m):
    ell = math.ceil(math.log2(m))
    return dict(layers=4 * ell, t_depth=2 * 4 * ell)   # clean comparator: 2 sweeps x ell levels x 2 Toffoli layers; T-depth 2 each (compute only counted)


if __name__ == "__main__":
    for m in (35, 100, 335):
        bi = binary(m)
        print(f"\nm = {m}  (eps ~ 2^-{m}):  binary tree: {bi['layers']} Toffoli layers per clean comparator, compute-side T-depth ~{bi['t_depth']}")
        print("  k | branching b_i            | max gate width | persistent qubits | peak temp qubits | wide-gate layers | compiled T-depth")
        for k in range(1, 6):
            r = wide(m, k)
            print(f"  {k} | {str(r['b']):24s} | {r['bmax']:14d} | {r['persistent']:17d} | {r['temp']:16d} | {r['wide_layers']:16d} | {r['t_depth']:5d}")
