"""E603 extras: (1) negative control for the lattice-membership test (random reals, and true entries perturbed by 1e-6) ;
(2) max #H in a depth-d cone by exhaustive DP over cone-size paths for arity r (claim r^(d-1)); (3) minimal arity per depth."""
import math, random
import numpy as np
from sde_bound import in_ring, forced_depth_sde, K_upper
from mpmath import log
random.seed(2)
acc = sum(in_ring(random.uniform(-1, 1), 6) for _ in range(2000))
print(f"negative control: random reals in [-1,1] accepted as Z[sqrt2]/2^7 elements: {acc}/2000 (h=6)")
acc = sum(in_ring((3 + 5 * math.sqrt(2)) / 2**7 + 1e-6, 6) for _ in range(20))
print(f"perturbed (+1e-6) true lattice element accepted: {acc}/20 ; unperturbed accepted: {in_ring((3 + 5 * math.sqrt(2)) / 2**7, 6)}")

def hmax(d, r):
    """max over growth paths of sum_l (#wires doing H) ; per wire: H (stay), or a gate with r-1 fresh partners (wire count x r), or idle"""
    from functools import lru_cache
    @lru_cache(None)
    def g(m):          # max H for one wire over m remaining layers
        if m == 0: return 0
        return max(1 + g(m - 1) if True else 0, r * g(m - 1), g(m - 1))
    return g(d)
for r in (2, 3, 4):
    print(f"arity {r}: max #H in cone, d=1..8:", [hmax(d, r) for d in range(1, 9)], " r^(d-1):", [r ** (d - 1) for d in range(1, 9)])
print("\nminimal arity r (all gates on <= r qubits) forced by the sde bound at depth d, for eps_op:")
for eps in (1e-6, 1e-10, 1e-20, 1e-100):
    D = 2 * eps
    row = []
    for d in range(2, 8):
        r = 2
        while K_upper(r ** (d - 1)) < 1 / D: r += 1
        row.append(f"d={d}: r>={r}")
    print(f"  eps={eps:g}: " + ", ".join(row))
