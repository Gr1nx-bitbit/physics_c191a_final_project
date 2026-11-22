"""E600: exact counts of canonical cone circuits (a valid upper bound on #channels) via a DP, with and without the
|0>-initial-state reduction rule, and the depth they force.

Model (same as track_a/redteam/lb/count_circuits.py, E242): measurement-free circuits of 1- and 2-qubit gates, all
ancillas |0>, output wire 0, only the backward light cone matters.  Going backwards from the output, layer l (distance
l from the end) acts on the W_l cone wires; each cone wire is idle / gets a 1q gate / is in a 2q gate with another cone
wire (each unordered pair once, all gate variants) / is in a 2q gate with a FRESH wire (which then joins the cone).
A data wire is one of the final cone wires or none (W+1 choices).

Rule R1 (valid reduction, strictly lowers the gate count so every channel still has a representative):
  a wire (other than the data wire) starts in |0>.  If its earliest gate is a diagonal 1q gate (T, S, Sdg, Tdg, Z) or a
  CX with that wire as control or a CZ, the gate acts as the identity (up to global phase) and can be deleted.
  So we only count circuits where every non-data wire's earliest gate is a "live" one.
The DP tracks (W, b) = (#cone wires, #wires whose earliest-so-far gate is 'dead-if-final').
"""
import math, sys
from functools import lru_cache
from math import comb


def dfact(n):  # (n-1)!! for n=2k : (2k-1)!!
    r = 1
    for i in range(1, n, 2):
        r *= i
    return r


def polmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def polpow(a, n):
    r = [1]
    for _ in range(n):
        r = polmul(r, a)
    return r


def gate_polys(g_diag, g_non, n_cx, n_cz):
    """polys in x (x = one 'dead-if-final' wire).  n_cx in {0,1} (CX present: 2 orientations, each 1 dead wire),
    n_cz in {0,1} (CZ: 1 variant, 2 dead wires)."""
    single = [g_non, g_diag]                       # g_non + g_diag x
    two = [0, 2 * n_cx, n_cz]                      # 2 n_cx x + n_cz x^2   (pair of cone wires, or cone+fresh)
    return single, two


def count_reduced(d, g_diag, g_non, n_cx, n_cz, track_dead=True):
    """returns (total count incl. data choice, dict by depth list).  track_dead=False -> no R1 (plain canonical count)."""
    single, two = gate_polys(g_diag, g_non, n_cx, n_cz)
    n2 = 2 * n_cx + n_cz
    g1 = g_diag + g_non
    states = {(1, 0): 1}            # wire 0 has no gate yet: counted live (superset)
    for _ in range(d):
        new = {}
        for (W, b), c in states.items():
            for i in range(W + 1):                    # idle wires
                for j in range(max(0, i - (W - b)), min(b, i) + 1):
                    ways_idle = comb(b, j) * comb(W - b, i - j)
                    A = W - i
                    for k in range(A // 2 + 1):
                        pairs = comb(A, 2 * k) * dfact(2 * k)
                        for f in range(A - 2 * k + 1):
                            s = A - 2 * k - f
                            fr = comb(A - 2 * k, f)
                            if track_dead:
                                pol = polmul(polmul(polpow(two, k), polpow(two, f)), polpow(single, s))
                                for dd, coef in enumerate(pol):
                                    if coef:
                                        key = (W + f, j + dd)
                                        new[key] = new.get(key, 0) + c * ways_idle * pairs * fr * coef
                            else:
                                coef = (n2 ** k) * (n2 ** f) * (g1 ** s)
                                key = (W + f, 0)
                                new[key] = new.get(key, 0) + c * ways_idle * pairs * fr * coef
        states = new
    tot = 0
    for (W, b), c in states.items():
        if not track_dead:
            tot += c * (W + 1)
        elif b == 0:
            tot += c * (W + 1)
        elif b == 1:
            tot += c * 1
    return tot


def count_plain_fast(d, g1, n2):
    """plain canonical count without status tracking, O(W^2) per state: usable for deep d."""
    states = {1: 1}
    for _ in range(d):
        new = {}
        for W, c in states.items():
            for k in range(W // 2 + 1):
                pairs = comb(W, 2 * k) * dfact(2 * k) * n2 ** k
                rest = W - 2 * k
                for f in range(rest + 1):
                    # remaining wires after fresh choice: idle or 1q gate: (1+g1)
                    new[W + f] = new.get(W + f, 0) + c * pairs * comb(rest, f) * n2 ** f * (1 + g1) ** (rest - f)
        states = new
    return sum(c * (W + 1) for W, c in states.items())


GATESETS = {   # name: (g_diag, g_non, n_cx, n_cz, g1, n2)
    "HT": (1, 1, 1, 0),
    "HSTdg": (4, 1, 1, 0),             # H,S,Sdg,T,Tdg + CX: diag S,Sdg,T,Tdg ; non H
    "full": (5, 3, 1, 1),              # H,S,Sdg,T,Tdg,X,Y,Z + CX,CZ : diag S,Sdg,T,Tdg,Z ; non H,X,Y
}


def count_reduced_float(d, g_diag, g_non, n_cx, n_cz):
    """float64 version of count_reduced(track_dead=True) (relative error ~1e-12, we inflate by 1+1e-6 where used as an
    upper bound); fast enough for d<=6."""
    import numpy as np
    single, two = gate_polys(g_diag, g_non, n_cx, n_cz)
    Wmax = 2 ** d
    # G[A][f][dd]: ways that A acted wires split into pairs/fresh/singles, f fresh added, dd dead-if-final wires among them
    G = {}
    for A in range(Wmax + 1):
        arr = np.zeros((A + 1, 2 * A + 1))
        for k in range(A // 2 + 1):
            pairs = float(comb(A, 2 * k) * dfact(2 * k))
            for f in range(A - 2 * k + 1):
                s_ = A - 2 * k - f
                pol = polmul(polmul(polpow(two, k), polpow(two, f)), polpow(single, s_))
                coef = pairs * float(comb(A - 2 * k, f))
                for dd, cf in enumerate(pol):
                    if cf:
                        arr[f, dd] += coef * float(cf)
        G[A] = arr
    S = {(1, 0): 1.0}
    for _ in range(d):
        new = {}
        for (W, b), c in S.items():
            for i in range(W + 1):
                A = W - i
                arr = G[A]
                for j in range(max(0, i - (W - b)), min(b, i) + 1):
                    wi = float(comb(b, j) * comb(W - b, i - j)) * c
                    for f in range(arr.shape[0]):
                        row = arr[f]
                        for dd in np.nonzero(row)[0]:
                            key = (W + f, j + int(dd))
                            new[key] = new.get(key, 0.0) + wi * row[dd]
        S = new
    tot = 0.0
    for (W, b), c in S.items():
        if b == 0:
            tot += c * (W + 1)
        elif b == 1:
            tot += c
    return tot


def eps_bits(eps_op):
    """log2 packing number for operator-norm error eps_op (diamond 2 eps_op, E243): N >= pi/arcsin(2 eps)."""
    return math.log2(math.pi / math.asin(min(2 * eps_op, 1)))


def bits_old(d, g1, n2):
    return sum(2 ** l * math.log2(1 + g1 + n2 * (2 ** l + 1)) for l in range(d)) + math.log2(2 ** d + 1)


def first_d(fn, nb, dmax):
    for dd in range(1, dmax + 1):
        if fn(dd) >= nb:
            return dd
    return None


def main():
    print("exact canonical-circuit counts (x data choices)  [plain | with R1]  log2")
    R1bits = {}
    for name, (gd, gn, ncx, ncz) in GATESETS.items():
        g1 = gd + gn; n2 = 2 * ncx + ncz
        for d in range(1, 7):
            plain = count_plain_fast(d, g1, n2)
            if d <= 5:
                assert plain == count_reduced(d, gd, gn, ncx, ncz, False), (name, d)
                red = count_reduced(d, gd, gn, ncx, ncz, True)
                fl = count_reduced_float(d, gd, gn, ncx, ncz)
                assert abs(fl / red - 1) < 1e-9
            else:
                red = count_reduced_float(d, gd, gn, ncx, ncz)
            R1bits[(name, d)] = math.log2(red)
            print(f"{name:6s} d={d}: plain {plain:.4g} (2^{math.log2(plain):.2f})   R1 {red:.4g} (2^{math.log2(red):.2f})   old formula 2^{bits_old(d, g1, n2):.2f}")
    print("\nforced minimum depth (operator-norm eps; diamond error 2 eps; need log2(#circuits) >= log2 N); cells: old formula / exact plain / exact R1")
    print("  eps   | log2 N | HT | HSTdg | full      (R1 known only for d<=6; '>6' means R1(6) < N)")
    for eps in [1e-2, 1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30, 1e-100, 1e-300]:
        nb = eps_bits(eps)
        cells = []
        for name, (gd, gn, ncx, ncz) in GATESETS.items():
            g1 = gd + gn; n2 = 2 * ncx + ncz
            old = first_d(lambda dd: bits_old(dd, g1, n2), nb, 20)
            plain = first_d(lambda dd: math.log2(count_plain_fast(dd, g1, n2)), nb, 20)
            red = first_d(lambda dd: R1bits[(name, dd)], nb, 6)
            cells.append(f"{old}/{plain}/{red if red else '>6'}")
        print(f"  {eps:6.0e} | {nb:6.1f} | " + " | ".join(cells))


if __name__ == "__main__" and len(sys.argv) == 1:
    main()


# ---------------------------------------------------------------------------------------------------------------
# R1 upper bound usable at any depth: plain DP for the first d-1 reverse layers (superset of R1 prefixes), then the
# earliest layer under R1.  Every 2q gate in the earliest layer has a dead wire (CX control / CZ both), and at most one
# wire (the data wire) may be dead, so the earliest layer is: all wires idle-or-nondiagonal-1q (no data-dead wire), or
# exactly one CX whose control is the data wire.  Prefix wire statuses are ignored (superset).
def plain_states(d, g1, n2):
    states = {1: 1}
    for _ in range(d):
        new = {}
        for W, c in states.items():
            for k in range(W // 2 + 1):
                pairs = comb(W, 2 * k) * dfact(2 * k) * n2 ** k
                rest = W - 2 * k
                for f in range(rest + 1):
                    new[W + f] = new.get(W + f, 0) + c * pairs * comb(rest, f) * n2 ** f * (1 + g1) ** (rest - f)
        states = new
    return states


def r1_upper(d, g_non, n_cx, g1, n2, g_diag):
    """superset count of R1 circuits (x data choices) for depth d (valid upper bound on distinct channels)"""
    st = plain_states(d - 1, g1, n2)
    tot = 0
    for W, c in st.items():
        base = (W + 1) * (1 + g_non) ** W                     # no 2q gate in earliest layer, data wire anywhere / none
        one = W * g_diag * (1 + g_non) ** (W - 1)             # diagonal 1q gate on the data wire
        if n_cx:
            one += (comb(W, 2) * 2 * (1 + g_non) ** (W - 2) if W >= 2 else 0)    # CX between two cone wires, control = data wire (2 orientations)
            one += 2 * W * (1 + g_non) ** (W - 1)             # CX with a fresh partner (either role), dead wire = data wire
        tot += c * (base + one)
    return tot


def main_r1_upper():
    print("R1 upper bound (superset) vs exact R1 DP, log2:")
    for name, (gd, gn, ncx, ncz) in GATESETS.items():
        g1 = gd + gn; n2 = 2 * ncx + ncz
        row = []
        for d in range(1, 7):
            u = r1_upper(d, gn, ncx, g1, n2, gd)
            e = count_reduced(d, gd, gn, ncx, ncz, True) if d <= 5 else count_reduced_float(d, gd, gn, ncx, ncz)
            assert u >= e * (1 - 1e-9), (name, d, u, e)
            row.append(f"d{d}: {math.log2(u):.2f}/{math.log2(e):.2f}")
        print(f"  {name:6s} upper/exact  " + "  ".join(row))
    print("\nforced min depth with the R1 upper bound (valid for any d): old formula / exact plain / R1 upper")
    for eps in [1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30, 1e-60, 1e-100, 1e-300]:
        nb = eps_bits(eps)
        cells = []
        for name, (gd, gn, ncx, ncz) in GATESETS.items():
            g1 = gd + gn; n2 = 2 * ncx + ncz
            old = first_d(lambda dd: bits_old(dd, g1, n2), nb, 20)
            plain = first_d(lambda dd: math.log2(count_plain_fast(dd, g1, n2)), nb, 20)
            up = first_d(lambda dd: math.log2(r1_upper(dd, gn, ncx, g1, n2, gd)), nb, 20)
            cells.append(f"{old}/{plain}/{up}")
        print(f"  {eps:6.0e} | {nb:7.1f} | " + " | ".join(f"{n}: {c}" for n, c in zip(GATESETS, cells)))


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "r1upper":
    main_r1_upper()
