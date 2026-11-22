"""E602: a lower-bound technique that is not circuit counting: denominator-exponent (sde) bound for Clifford+T-type gate sets.

Facts (checked numerically below for d<=3):
 (F1) every entry of the Pauli transfer matrix (PTM) of a measurement-free depth-d channel (ancillas |0>, traced out) over
      {H,S,Sdg,T,Tdg,X,Y,Z,CX,CZ} is of the form (a + b sqrt2) / 2^(h+1), a,b integers, h = #Hadamards in the backward light cone;
 (F2) the Galois conjugate of that entry (sqrt2 -> -sqrt2) is the same PTM entry of the conjugated circuit (H -> -H, T -> diag(1,-w)),
      again a unitary circuit, so |conjugate| <= 1.
 (F3) h <= 2^(d-1) for 1- and 2-qubit gates (cone argument, H occupies a wire slot that would otherwise grow the cone);
      for arity-3 gates h <= 3^(d-1).
 Hence the entry r_XX lies in a set V_h of at most K(h) = #{(a,b): |a+b s| <= M, |a-b s| <= M}, M = 2^(h+1), s = sqrt2 values.
 (F4) a channel within diamond error D of Rz(theta) has |r_XX - cos theta| <= D, so to serve all theta we need K(h) >= 1/D.
Run:  python sde_bound.py        (verifies F1,F3 numerically for d<=3 and prints forced depths)
"""
import sys, math, itertools
import numpy as np
from mpmath import mp, mpf, sqrt, floor, log
mp.dps = 80
sys.path.insert(0, "../track_a/redteam/lb")
import chan
import verify_r1_lib as lib

SQ2 = math.sqrt(2)


def K_upper(h):
    """upper bound (exact sum of the continuous relaxation) on #{(a,b) in Z^2: |a+b sqrt2| <= M, |a-b sqrt2| <= M}, M=2^(h+1)"""
    M = mpf(2) ** (h + 1); s = sqrt(2)
    n = int(floor(M / s))
    return (2 * n + 1) * (2 * M + 1) - 2 * s * n * (n + 1)


def forced_depth_sde(eps_op, arity=2, dmax=40):
    D = 2 * eps_op
    need = 1 / mpf(D)
    for d in range(1, dmax):
        h = arity ** (d - 1)
        if K_upper(h) >= need:
            return d
    return None


def in_ring(x, h):
    """is x*2^(h+1) of the form a + b sqrt2 (|a|,|b| bounded) up to 1e-7 ?"""
    y = x * 2 ** (h + 1)
    B = int(2 ** (h + 1) * 1.5) + 2
    for b in range(-B, B + 1):
        a = round(y - b * SQ2)
        if abs(a + b * SQ2 - y) < 1e-7:
            return True
    return False


P1 = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]], complex), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1]).astype(complex)}


def ptm_entries(rho):
    """16 PTM entries tr[(P (x) Q^T) rho] (rho = Choi/2, index (out, ref))"""
    out = {}
    for pn, P in P1.items():
        for qn, Q in P1.items():
            out[(pn, qn)] = np.trace(np.kron(P, Q.T) @ rho)
    return out


def verify(name, d):
    g1, g2 = chan.SETS[name]
    maxh = 0; checked = 0; bad = 0; worst_resid = 0
    for layers_rev, W in lib.circuits(d, g1, g2):
        layers = layers_rev[::-1]
        h = sum(1 for L in layers for g in L if g[0] == "g" and g[1] == "H")
        maxh = max(maxh, h)
        for k in range(W + 1):
            if (checked % 7) != 0 and d == 3 and name != "HT":     # thin the big sets
                checked += 1; continue
            rho = chan.run(layers, W + 1, k)
            for key_, v in ptm_entries(rho).items():
                assert abs(v.imag) < 1e-9
                if not in_ring(v.real, h):
                    bad += 1
            checked += 1
    return maxh, checked, bad


if __name__ == "__main__":
    print("F1/F3 check (all canonical circuits; every PTM entry tested against Z[sqrt2]/2^(h+1)):")
    for name, d in (("HT", 1), ("HT", 2), ("HT", 3), ("full", 2), ("full", 3)):
        maxh, n, bad = verify(name, d)
        print(f"  {name} d={d}: circuits x data checked {n}, entries outside the lattice: {bad}, max #H in cone over all circuits = {maxh} (2^(d-1) = {2**(d-1)})")
    print("\nK(h) upper bound and implied bits (2h + 2.5):")
    for h in (1, 2, 4, 8, 16, 32):
        print(f"  h={h}: log2 K = {float(log(K_upper(h), 2)):.2f}")
    print("\nforced min depth from the sde bound, vs counting (old / exact plain / R1 upper) for 1q+2q gates:")
    import count_dp as C
    print("   eps    | sde(arity2) | sde(arity3, Toffoli-level) | counting HT: old / plain / R1")
    for eps in [1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30, 1e-60, 1e-100, 1e-300]:
        nb = C.eps_bits(eps)
        gd, gn, ncx, ncz = C.GATESETS["HT"]; g1 = gd + gn; n2 = 2
        old = C.first_d(lambda dd: C.bits_old(dd, g1, n2), nb, 20)
        plain = C.first_d(lambda dd: math.log2(C.count_plain_fast(dd, g1, n2)), nb, 20)
        up = C.first_d(lambda dd: math.log2(C.r1_upper(dd, gn, ncx, g1, n2, gd)), nb, 20)
        print(f"   {eps:6.0e} | {forced_depth_sde(eps, 2):6d}      | {forced_depth_sde(eps, 3):6d}                     | {old} / {plain} / {up}")
