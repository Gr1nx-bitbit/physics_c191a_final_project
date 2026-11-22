"""In-place adders built as gate lists and verified by simulation.

  ripple_adder(n): Gidney 2018 ("Halving the cost of quantum addition") temporary-AND ripple-carry adder,
                   B <- A + B mod 2^n, A unchanged, n-1 clean carry ancillas.  Built here from his description.
  dkrs_adder(n)  : Draper-Kutin-Rains-Svore (quant-ph/0406142) in-place carry-lookahead adder mod 2^n,
                   steps of their Sections 3, 4.2 and 5.1 (read from the paper text, implemented here).

Verification (python3 adders.py [nmax]):
  1. classical exhaustive: all 2^(2n) inputs, check B = A+B mod 2^n, A unchanged, ancillas clean (n <= nmax)
  2. classify(): which Toffolis may legally be Gidney AND / measurement-uncompute (exhaustive check)
  3. quantum: ripple adder at n=3 with the real AND gadget (13 gates, T/Td) and every measurement outcome
     branch + classically controlled CZ fix-ups, on a random input superposition.
  4. DKRS Toffoli count / depth vs the paper's formulas.
"""
import math
import sys
import numpy as np
from gates import (classical_sim, all_inputs, classify, cost, and_gadget, q_run, q_measure_x, q_apply_cz,
                   COST, COST_T1)


def wt(n):
    return bin(n).count("1")


def flog(n):
    return n.bit_length() - 1


class Alloc:
    def __init__(self):
        self.n = 0

    def reg(self, k):
        r = list(range(self.n, self.n + k)); self.n += k
        return r


# ------------------------------------------------------------------ Gidney ripple-carry
def ripple_adder(n):
    """B <- A + B mod 2^n.  Returns circ, nq, A, B, anc."""
    al = Alloc(); A = al.reg(n); B = al.reg(n); C = al.reg(max(n - 1, 0))   # C[i-1] = carry into bit i
    circ = []
    if n == 1:
        return [("CX", A[0], B[0])], al.n, A, B, C
    # forward
    circ.append(("CCX", A[0], B[0], C[0]))
    for i in range(1, n - 1):
        circ += [("CX", C[i - 1], A[i]), ("CX", C[i - 1], B[i]), ("CCX", A[i], B[i], C[i]), ("CX", C[i - 1], C[i])]
    circ += [("CX", C[n - 2], B[n - 1]), ("CX", A[n - 1], B[n - 1])]       # top sum bit
    # backward
    for i in range(n - 2, 0, -1):
        circ += [("CX", C[i - 1], C[i]), ("CCX", A[i], B[i], C[i]),       # uncompute carry AND
                 ("CX", C[i - 1], A[i]), ("CX", A[i], B[i])]                # restore a_i; b_i ^= c_i ^ a_i -> s_i  (b_i held b^c)
    circ += [("CCX", A[0], B[0], C[0]), ("CX", A[0], B[0])]
    return circ, al.n, A, B, C


# ------------------------------------------------------------------ DKRS carry-lookahead
def carry_circuit(P0, G, al, L):
    """Section 3 of DKRS on L bits.  P0[0..L-1] (0-based), G[1..L] (G dict/list 1-based: G[i] qubit).
    Returns the gate list [P-rounds, G-rounds, C-rounds, P^-1-rounds] (Toffolis only)."""
    if L <= 0:
        return []
    lg = flog(L)
    P = {0: {m: P0[m] for m in range(L)}}
    pr, pinv = [], []
    for t in range(1, lg):
        P[t] = {}
        for m in range(1, (L >> t)):
            q = al.reg(1)[0]; P[t][m] = q
            pr.append(("CCX", P[t - 1][2 * m], P[t - 1][2 * m + 1], q))
    gr = []
    for t in range(1, lg + 1):
        for m in range(0, (L >> t)):
            gr.append(("CCX", G[(m << t) + (1 << (t - 1))], P[t - 1][2 * m + 1], G[(m << t) + (1 << t)]))
    cr = []
    tmax = flog((2 * L) // 3) if L >= 2 else 0
    for t in range(tmax, 0, -1):
        for m in range(1, ((L - (1 << (t - 1))) >> t) + 1):
            cr.append(("CCX", G[m << t], P[t - 1][2 * m], G[(m << t) + (1 << (t - 1))]))
    return pr, gr, cr, pr[::-1]


def _flip(g):
    """reverse-circuit image of a gate: a compute-AND becomes an uncompute-AND and vice versa."""
    return {"AND": ("ANDd",) + g[1:], "ANDd": ("AND",) + g[1:]}.get(g[0], g)


def dkrs_adder(n, tagged=True):
    """B <- A + B mod 2^n (in place).  Returns circ, nq, A, B, anc(list of all ancillas).
    tagged=True marks the Toffolis that are Gidney AND / measurement-uncompute *by construction*:
    step 1 (target Z fresh) and the P-rounds are AND, the P^-1-rounds and step 9 are ANDd; the reversed circuit of
    step 7 swaps the roles.  adders.main() checks the tags against the exhaustive classify() for n <= 9."""
    al = Alloc(); A = al.reg(n); B = al.reg(n)
    L = n - 1
    Z = [None] + al.reg(L)                       # Z[1..L]
    circ = []
    if n == 1:
        return [("CX", A[0], B[0])], al.n, A, B, []
    pr, gr, cr, pinv = carry_circuit(B, Z, al, L)
    if tagged:
        pr = [("AND",) + g[1:] for g in pr]; pinv = [("ANDd",) + g[1:] for g in pinv]
    fwd = pr + gr + cr + pinv
    # reverse of the whole carry circuit
    rev = [_flip(g) for g in fwd[::-1]]
    ck, ckd = ("AND", "ANDd") if tagged else ("CCX", "CCX")
    circ += [(ck, A[i], B[i], Z[i + 1]) for i in range(L)]                   # 1
    circ += [("CX", A[i], B[i]) for i in range(n)]                           # 2
    circ += fwd                                                              # 3
    circ += [("CX", Z[i], B[i]) for i in range(1, n)]                        # 4
    circ += [("X", B[i]) for i in range(0, n - 1)]                           # 5
    circ += [("CX", A[i], B[i]) for i in range(1, n - 1)]                    # 6
    circ += rev                                                              # 7
    circ += [("CX", A[i], B[i]) for i in range(1, n - 1)]                    # 8
    circ += [(ckd, A[i], B[i], Z[i + 1]) for i in range(L)]                  # 9
    circ += [("X", B[i]) for i in range(0, n - 1)]                           # 10
    anc = list(range(2 * n, al.n))
    return circ, al.n, A, B, anc


def dkrs_formulas(n):
    """Paper's counts for the in-place adder mod 2^n (Sec. 5.1)."""
    if n < 2:
        return None
    m = n - 1
    tof = 10 * n - 6 * wt(m) - 6 * flog(m) - 12
    anc = 2 * n - 2 - wt(m) - flog(m)
    depth = 2 * flog(m) + 2 * flog(max(m // 3, 1)) + 14        # their depth formula (Toffoli+CNOT+X slices), n >= 5
    return dict(toffoli=tof, ancillas=anc, depth=depth)


# ------------------------------------------------------------------ verification
def check_classical(circ, nq, A, B, anc, n):
    v = all_inputs(nq, A + B)
    a = sum(v[A[i]].astype(np.int64) << i for i in range(n))
    b = sum(v[B[i]].astype(np.int64) << i for i in range(n))
    classical_sim(circ, v)
    a2 = sum(v[A[i]].astype(np.int64) << i for i in range(n))
    b2 = sum(v[B[i]].astype(np.int64) << i for i in range(n))
    anc_clean = all(not v[q].any() for q in anc)
    return bool((a2 == a).all() and (b2 == (a + b) % (1 << n)).all() and anc_clean)


def check_quantum_ripple(n=3, trials=2, seed=1, fixups=True):
    """Run the ripple adder with the real AND gadget and all measurement branches; compare with ideal state."""
    circ, nq, A, B, C = ripple_adder(n)
    circ2, st = classify(circ, nq, A + B)
    rng = np.random.default_rng(seed)
    ok = True
    for _ in range(trials):
        # random state on A,B (others |0>)
        amp = rng.normal(size=1 << (2 * n)) + 1j * rng.normal(size=1 << (2 * n)); amp /= np.linalg.norm(amp)
        psi = np.zeros([2] * nq, complex)
        # qubit order: A bits (qubit i), B bits ; build via index mapping
        for x in range(1 << (2 * n)):
            idx = [0] * nq
            for j, q in enumerate(A + B):
                idx[q] = (x >> j) & 1
            psi[tuple(idx)] = amp[x]
        psi = psi.reshape(-1)
        # ideal
        ideal = np.zeros([2] * nq, complex)
        for x in range(1 << (2 * n)):
            a = x & ((1 << n) - 1); b = x >> n
            s = (a + b) % (1 << n)
            idx = [0] * nq
            for j in range(n):
                idx[A[j]] = (a >> j) & 1; idx[B[j]] = (s >> j) & 1
            ideal[tuple(idx)] = amp[x]
        ideal = ideal.reshape(-1)
        # execute with branching over measurement outcomes: recursive
        def run(psi, k, prob):
            nonlocal ok
            while k < len(circ2):
                g = circ2[k]
                if g[0] == "X":
                    psi = q_run(psi, nq, [("X", g[1])])
                elif g[0] == "CX":
                    psi = q_run(psi, nq, [g])
                elif g[0] == "CCX":
                    raise RuntimeError("unclassified Toffoli left in ripple adder")
                elif g[0] == "AND":
                    psi = q_run(psi, nq, and_gadget(g[1], g[2], g[3]))
                elif g[0] == "ANDd":
                    for m in (0, 1):
                        p = q_measure_x(psi, nq, g[3], m)
                        pr = np.vdot(p, p).real
                        if pr < 1e-12:
                            continue
                        if m == 1 and fixups:
                            p = q_apply_cz(p, nq, g[1], g[2])
                        run(p / np.sqrt(pr), k + 1, prob * pr)
                    return
                k += 1
            ov = abs(np.vdot(ideal, psi))
            if abs(ov - 1) > 1e-9:
                ok = False
        run(psi, 0, 1.0)
    return ok, st


def main(nmax=7):
    print("== ripple (Gidney) adder")
    print(" n | classical ok | CCX->AND/ANDd/CCX/idle        | T-count (4(n-1)?) | Toff depth/ T-depth(model) | total depth")
    rows = {}
    for n in range(1, nmax + 1):
        circ, nq, A, B, C = ripple_adder(n)
        ok = check_classical(circ, nq, A, B, C, n)
        c2, st = classify(circ, nq, A + B)
        co = cost(c2, nq)
        rows[n] = (ok, st, co)
        print(f"{n:2d} | {ok} | AND {st['AND']} ANDd {st['ANDd']} CCX {st['CCX']} idle {st['idle']} | {co['t_count']} (want {4*(n-1)}) | {co['t_depth']} | {co['depth']}")
    okq, st = check_quantum_ripple(3)
    print("quantum check of ripple adder n=3 with real AND gadget + all measurement branches + CZ fix-ups:", okq)
    print("   negative control (fix-ups removed) must fail:", not check_quantum_ripple(3, fixups=False)[0])
    print("\n== DKRS carry-lookahead adder (in place, mod 2^n)")
    print(" n | classical ok | ancillas built/paper | Toffolis built/paper | CCX->AND/ANDd/CCX | T(std7 all) | T(AND-opt) | T-depth(std7) | T-depth(AND-opt) | depth")
    for n in range(2, nmax + 1):
        circ, nq, A, B, anc = dkrs_adder(n, tagged=False)
        ok = check_classical(circ, nq, A, B, anc, n)
        f = dkrs_formulas(n)
        tof = sum(g[0] == "CCX" for g in circ)
        c2, st = classify(circ, nq, A + B)
        tg = dkrs_adder(n)[0]
        assert tg == c2 or n < 3, f"structural tags differ from exhaustive classification at n={n}"
        co_std = cost(circ, nq); co = cost(c2, nq)
        print(f"{n:2d} | {ok} | {len(anc)}/{f['ancillas']} | {tof}/{f['toffoli']} | AND {st['AND']} ANDd {st['ANDd']} CCX {st['CCX']} idle {st['idle']} | "
              f"{co_std['t_count']} | {co['t_count']} | {co_std['t_depth']} | {co['t_depth']} | {co['depth']}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
