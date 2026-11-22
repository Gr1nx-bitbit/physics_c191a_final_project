"""Check the derivation of bits_tight by exhaustively counting cone circuits (canonical fresh-wire labels),
distance l from the output: each cone wire gets one option; compare with prod_l (1+g1+n2(W_l+1))^{W_l}, W_l=2^l."""
import math, sys

def count(d, g1, n2):
    # state: (list of layers built so far from the end), count by recursion on cone size
    # enumerate: number of ways to configure a layer given cone size W (canonical labels): returns dict newW -> number of configs
    from functools import lru_cache
    @lru_cache(None)
    def layer_ways(W):
        # process wires 0..W-1 in order; state (idx, unused_later_count_of_cone_partners, fresh_used)
        # ways[(newW)] counts
        res = {}
        def rec(i, used, fresh, ways):
            if i == W:
                res[W + fresh] = res.get(W + fresh, 0) + ways; return
            if i in used:
                rec(i + 1, used, fresh, ways); return
            rec(i + 1, used, fresh, ways)                       # idle
            rec(i + 1, used, fresh, ways * g1)                  # single-qubit gate
            later = [j for j in range(i + 1, W) if j not in used]
            for j in later:                                     # cone partner
                rec(i + 1, used | {i, j}, fresh, ways * n2)
            rec(i + 1, used | {i}, fresh + 1, ways * n2)        # fresh partner
        rec(0, frozenset(), 0, 1)
        return res
    tot = {1: 1}
    for _ in range(d):
        new = {}
        for W, c in tot.items():
            for W2, w in layer_ways(W).items():
                new[W2] = new.get(W2, 0) + c * w
        tot = new
    # data wire: any of the final cone wires or none
    return sum(c * (W + 1) for W, c in tot.items())

def bound(d, g1, n2):
    return 2 ** (sum(2**l * math.log2(1 + g1 + n2 * (2**l + 1)) for l in range(d)) + math.log2(2**d + 1))

for g1, n2, nm in ((2, 2, "HT+CX"), (5, 2, "5 1q + CX"), (8, 3, "8 1q + CX+CZ(n2 counts roles: CX 2, CZ 1)")):
    for d in (1, 2, 3, 4):
        c = count(d, g1, n2)
        print(f"{nm:44s} d={d}: exact # canonical cone circuits x data choices = {c:.4g}   formula 2^B_d = {bound(d,g1,n2):.4g}   ok={c <= bound(d,g1,n2)*(1+1e-9)}")
