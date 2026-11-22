"""(b)/(c) Forced depth under other cone-growth models: Toffoli-level gate set (arity 3), and feed-forward gadgets.
Per cone wire at distance l (W_l <= k^l wires), option count upper bound:
   1 (idle) + g1 + n2*(W+1) [2-qubit gates, n2 role types] + (arity-3 gates: 3*C(W+2,2) if k==3)
data-choice term log2(k^d + 1).  Packing with eps_diamond = 2 eps: N >= pi/arcsin(2 eps).
Toffoli-level set G_QNC = {H,X,Z,S,Sdg,CNOT,CZ,Toffoli}: g1=5, n2=3, arity 3, k=3.
Measurement+feed-forward (Gidney AND uncompute: a measured wire's outcome controls CZ on 2 other wires): modelled as an arity-3 gate: k=3.
"""
import math

def bits(d, g1, n2, k):
    s = 0
    for l in range(d):
        W = k**l
        opts = 1 + g1 + n2*(W+1) + (3*math.comb(W+2, 2) if k == 3 else 0)
        s += W*math.log2(opts)
    return s + math.log2(k**d + 1)

def forced(eps, g1, n2, k, dmax=40):
    nb = math.log2(math.pi/math.asin(min(2*eps, 1)))
    for d in range(1, dmax):
        if bits(d, g1, n2, k) >= nb: return d

print("forced min depth (eps_diamond = 2 eps), by model")
print("   eps   | {H,T}+CX (k=2) | {H,S,T,Tdg..8}+CX+CZ (k=2) | Toffoli-level G_QNC (k=3, g1=5) | CliffordT + feed-forward (k=3, g1=8)")
for e in [1e-3, 1e-6, 1e-10, 1e-20, 1e-100, 1e-300]:
    print(f"  {e:6.0e} | {forced(e,2,2,2):6d} | {forced(e,8,3,2):6d} | {forced(e,5,3,3):6d} | {forced(e,8,3,3):6d}")
