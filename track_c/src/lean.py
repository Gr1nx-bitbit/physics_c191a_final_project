"""Lower-overhead version of the R_z circuit ("lean").

Changes vs the "lazy" variant of synth.py (same block encoding, same OAA):
 1. One Toffoli layer per comparator level. Each tree node keeps as many
    copies of its equality bit E as its ancestors will read, so the parent's
    E-copies and its less-than update all run in the same layer. The
    less-than bit is updated in place:  L_hi ^= E_hi & L_lo.
 2. No contention on address bits. Every leaf literal (x_j or not x_j) any of
    the three comparators needs is made by a doubling CNOT tree from x_j.
    Negated copies are pre-flipped with X in the first layer.
 3. Constant folding: padding leaves and L = 0 leaves create no gates.
"""
import math, json
import mpmath
from synth import (Circuit, Workspace, inverse, dyadic_weights, build_R0,
                   depth, to_clifford_t, simulate, amplified_error,
                   amplified_error_stable)
from verify import circuit_error
from analyze import m_needed_paper

C0, C1 = ("c", 0), ("c", 1)


class Lean:
    def __init__(self, C, andname="CCX", inplace=True):
        self.C = C
        self.andname = andname   # "AND": inverse becomes measured uncompute
        self.inplace = inplace   # False: L update = fresh AND + CX
        self.reads = {}          # j -> list of (ancilla, polarity) wanted
        self.prex = []           # X gates on fresh ancillas (layer 1)
        self.gates = []          # tree gates (after the copy trees)

    def new(self):
        return self.C.new()[0]

    def leaf_literal(self, j, pol):
        """Fresh ancilla that will hold x_j (pol=1) or not x_j (pol=0)."""
        a = self.new()
        self.reads.setdefault(j, []).append((a, pol))
        return ("q", a)

    def AND(self, u, v):
        """New literal = u & v (u, v literals each read once)."""
        if u == C0 or v == C0:
            return C0
        if u == C1:
            u, v = v, u
        if v == C1:
            if u == C1:
                return C1
            a = self.new()
            self.gates.append(("CX", [u[1], a]))
            return ("q", a)
        a = self.new()
        self.gates.append((self.andname, [u[1], v[1], a]))
        return ("q", a)

    def comparator(self, m, M):
        """Root literal of [int(x) < M] over address bits 0..m-1."""
        if M <= 0:
            return C0
        if M >= 2**m:
            return C1
        levels = math.ceil(math.log2(m)) if m > 1 else 0

        # need[r][i] = copies of E that node i at level r must provide
        need = [None] * (levels + 1)
        need[levels] = [0]
        for r in range(levels, 0, -1):
            nxt = []
            for n in need[r]:
                nxt += [n, n + 1]          # lo child: n, hi child: n + 1
            need[r - 1] = nxt

        # leaves: (E copies, L literal)
        nodes = []
        for j in range(2**levels):
            k = need[0][j]
            if j >= m:                     # padding: x_j = M_j = 0
                nodes.append(([C1] * k, C0))
                continue
            if (M >> j) & 1 == 0:          # E = not x_j, L = 0
                nodes.append(([self.leaf_literal(j, 0) for _ in range(k)], C0))
            else:                          # E = x_j, L = not x_j
                nodes.append(([self.leaf_literal(j, 1) for _ in range(k)],
                              self.leaf_literal(j, 0)))

        # merge levels: all gates of one level touch disjoint qubits
        for r in range(1, levels + 1):
            out = []
            for i, n in enumerate(need[r]):
                (Elo, Llo), (Ehi, Lhi) = nodes[2 * i], nodes[2 * i + 1]
                Ep = [self.AND(Ehi[c], Elo[c]) for c in range(n)]
                e = Ehi[n]                 # the extra copy, for the L update
                Lp = self.update_L(Lhi, e, Llo)
                out.append((Ep, Lp))
            nodes = out
        return nodes[0][1]

    def comparator_frugal(self, m, M):
        """Same comparator, but each node computes its E at most once (one
        AND) and makes a second copy with a CNOT when needed. Uses ~2 ANDs
        per node instead of ~(levels-r)/2. Still one Toffoli layer per level;
        the CNOT copy adds a Clifford layer between levels."""
        if M <= 0:
            return C0
        if M >= 2**m:
            return C1
        levels = math.ceil(math.log2(m)) if m > 1 else 0
        # needE[r][i] = how many times node i at level r has its E read
        needE = [None] * (levels + 1)
        needE[levels] = [0]
        for r in range(levels, 0, -1):
            nxt = []
            for n in needE[r]:
                up = 1 if n >= 1 else 0          # parent computes its own E
                nxt += [up, up + 1]              # lo child, hi child (+L update)
            needE[r - 1] = nxt

        nodes = []
        for j in range(2**levels):
            k = needE[0][j]
            if j >= m:
                nodes.append(([C1] * k, C0))
            elif (M >> j) & 1 == 0:
                nodes.append(([self.leaf_literal(j, 0) for _ in range(k)], C0))
            else:
                nodes.append(([self.leaf_literal(j, 1) for _ in range(k)],
                              self.leaf_literal(j, 0)))

        for r in range(1, levels + 1):
            out = []
            for i, n in enumerate(needE[r]):
                (Elo, Llo), (Ehi, Lhi) = nodes[2 * i], nodes[2 * i + 1]
                Ep = []
                if n >= 1:
                    e = self.AND(Ehi[0], Elo[0])
                    Ep = [e]
                    if n == 2:                   # second copy by CNOT (no T)
                        if e[0] == "c":
                            Ep.append(e)
                        else:
                            c = self.new()
                            self.gates.append(("CX", [e[1], c]))
                            Ep.append(("q", c))
                Lp = self.update_L(Lhi, Ehi[-1], Llo)
                out.append((Ep, Lp))
            nodes = out
        return nodes[0][1]

    def update_L(self, Lhi, e, Llo):
        """L_p = L_hi XOR (e AND L_lo)."""
        prod = (C0 if (e == C0 or Llo == C0) else
                Llo if e == C1 else e if Llo == C1 else None)
        if prod == C0:
            return Lhi
        if Lhi == C0:
            if prod is not None:
                return prod                # alias, nothing to compute
            return self.AND(e, Llo)
        if Lhi == C1:
            raise AssertionError("L is never constant 1")
        if prod is None and not self.inplace:
            p = self.AND(e, Llo)               # fresh target, then Clifford XOR
            self.gates.append(("CX", [p[1], Lhi[1]]))
        elif prod is None:
            self.gates.append(("CCX", [e[1], Llo[1], Lhi[1]]))
        else:
            self.gates.append(("CX", [prod[1], Lhi[1]]))
        return Lhi

    def copy_trees(self, addr):
        """Doubling CNOT trees from each x_j to all its requested literals."""
        g = []
        for j, wants in self.reads.items():
            have = [(addr[j], 1)]
            todo = list(wants)
            while todo:
                new = []
                for q, pol in have:
                    if not todo:
                        break
                    a, want = todo.pop(0)
                    if want != pol:
                        self.prex.append(("X", [a]))
                    g.append(("CX", [q, a]))
                    new.append((a, want))
                have += new
        return g


def two_weights(theta, m, optimize=False):
    """Thresholds (a, b) on the low m-1 bits for the two-comparator encoding:
    z = ((2a - Q/2) + i(2b - Q/2)) / Q  ~  1/2 e^{i theta/2},  Q = 2^m.
    Nearest-integer rounding gives |z - target| <= sqrt(2)/Q."""
    Q, Qh = 2**m, 2**(m - 1)
    t = theta / 2
    if m > 40:
        return _two_weights_mp(theta, m, optimize)
    a0, b0 = Q / 4 * (1 + math.cos(t)), Q / 4 * (1 + math.sin(t))
    if not optimize:
        return min(Qh, max(0, round(a0))), min(Qh, max(0, round(b0)))
    best = None
    for a in range(max(0, math.floor(a0) - 2), min(Qh, math.ceil(a0) + 2) + 1):
        for b in range(max(0, math.floor(b0) - 2), min(Qh, math.ceil(b0) + 2) + 1):
            e = amplified_error_stable(complex(2 * a - Qh, 2 * b - Qh) / Q, t)
            if best is None or e < best[0]:
                best = (e, a, b)
    return best[1], best[2]


def _two_weights_mp(theta, m, optimize):
    """two_weights for m > 40, in mpmath. Doubles hold only 53 bits, so the
    float version gives thresholds whose low bits are all zero, and constant
    folding then undercounts the circuit."""
    mpmath.mp.dps = int(0.31 * m) + 30
    Q, Qh = 2**m, 2**(m - 1)
    t = mpmath.mpf(theta) / 2
    a0, b0 = Q / 4 * (1 + mpmath.cos(t)), Q / 4 * (1 + mpmath.sin(t))
    clamp = lambda v: min(Qh, max(0, v))
    if not optimize:
        return clamp(int(mpmath.nint(a0))), clamp(int(mpmath.nint(b0)))
    best = None
    fa, fb = int(mpmath.floor(a0)), int(mpmath.floor(b0))
    for a in range(max(0, fa - 2), min(Qh, fa + 3) + 1):
        for b in range(max(0, fb - 2), min(Qh, fb + 3) + 1):
            z = mpmath.mpc(2 * a - Qh, 2 * b - Qh) / Q
            d = z * mpmath.exp(-1j * t) - mpmath.mpf(1) / 2
            Y, X = d.real, d.imag
            e2 = 4 * X**2 + 12 * Y**2 + 8 * Y * (X**2 + Y**2)
            if best is None or e2 < best[0]:
                best = (e2, a, b)
    return best[1], best[2]


def build_rz_two(theta, m, optimize=False, meas=True, frugal=True):
    """Two-comparator encoding. The address's top bit picks the branch:
      top = 0:  +I if low < a else -I        (real part)
      top = 1:  -iZ if low < b else +iZ      (imaginary part)
    Returns the same tuple as build_rz_lean; `ns` = [a, Q/2-a, b, Q/2-b] so
    z = ((n0-n1) + i(n2-n3)) / 2^m as before."""
    assert m >= 2
    C = Circuit()
    addr = C.new(m)
    s = C.new()[0]
    top, Qh = addr[-1], 2**(m - 1)
    a, b = two_weights(theta, m, optimize)
    lean = Lean(C, "AND", False) if meas else Lean(C)
    comp = lean.comparator_frugal if frugal else lean.comparator
    roots = [comp(m - 1, a), comp(m - 1, b)]        # low bits addr[0..m-2]
    copy = lean.copy_trees(addr)
    t, fix = [], []
    for lit in roots:
        if lit[0] == "c":
            q = C.new()[0]
            if lit[1]:
                fix.append(("X", [q]))
            t.append(q)
        else:
            t.append(lit[1])
    tR, tI = t
    Lg = lean.prex + fix + copy + lean.gates
    sel = [("X", [tR]), ("X", [tI]),
           ("X", [top]), ("CZ", [top, tR]), ("X", [top]),   # -1 if top=0, tR=0
           ("CZ", [top, tI]),                               # -1 if top=1, tI=0
           ("Sdg", [top]), ("CZ", [top, s]),                # -iZ if top=1
           ("X", [tR]), ("X", [tI])]
    Hs = [("H", [q]) for q in addr]
    W = Hs + Lg + sel + inverse(Lg) + Hs
    R0 = build_R0(C, addr, "AND" if meas else "CCX")
    ns = [a, Qh - a, b, Qh - b]
    return W + R0 + inverse(W) + R0 + W, C.n, addr, s, ns


def build_rz_lean(theta, m, optimize=False, meas=False, frugal=False):
    """meas=True: every Toffoli is an AND onto a fresh ancilla, and every
    uncompute of one is measurement-based (H, measure, classically
    controlled CZ): no T gates on any uncompute pass."""
    C = Circuit()
    addr = C.new(m)
    s = C.new()[0]
    ns = dyadic_weights(theta, m, optimize)
    M = [ns[0], ns[0] + ns[1], ns[0] + ns[1] + ns[2]]
    lean = Lean(C, "AND", False) if meas else Lean(C)
    comp = lean.comparator_frugal if frugal else lean.comparator
    roots = [comp(m, Mj) for Mj in M]
    copy = lean.copy_trees(addr)
    t, fix = [], []
    for lit in roots:
        if lit[0] == "c":
            q = C.new()[0]
            if lit[1]:
                fix.append(("X", [q]))
            t.append(q)
        else:
            t.append(lit[1])
    e = C.new(4)
    ind = [("CX", [t[0], e[0]]), ("CX", [t[1], e[1]]), ("CX", [t[0], e[1]]),
           ("CX", [t[2], e[2]]), ("CX", [t[1], e[2]]),
           ("X", [e[3]]), ("CX", [t[2], e[3]])]
    Lg = lean.prex + fix + copy + lean.gates + ind
    sel = [("Z", [e[1]]), ("Sdg", [e[2]]), ("CZ", [e[2], s]),
           ("S", [e[3]]), ("CZ", [e[3], s])]
    Hs = [("H", [a]) for a in addr]
    W = Hs + Lg + sel + inverse(Lg) + Hs
    R0 = build_R0(C, addr, "AND" if meas else "CCX")
    return W + R0 + inverse(W) + R0 + W, C.n, addr, s, ns


def check():
    n = 0
    for m in range(2, 8):
        for th in (math.pi / 3, 1.0, 2.5, 4.0, 5.0, 5.9):
            g, nq, addr, s, ns = build_rz_lean(th, m)
            z = complex(ns[0] - ns[1], ns[2] - ns[3]) / 2**m
            err = circuit_error(g, s, th)
            assert abs(err - amplified_error(z, th / 2)) < 1e-9, (m, th, err)
            if m <= 4:
                e1 = circuit_error(to_clifford_t(g, True, nq), s, th)
                assert abs(e1 - err) < 1e-9
            n += 1
    print(f"{n} lean circuits simulated (m=2..7): all correct")


def measure():
    thetas = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]
    by = {}
    for ell in range(2, 10):
        for m in sorted({2**(ell - 1) + 1, 2**ell}):
            for th in thetas:
                g, nq, *_ = build_rz_lean(th, m)
                ct3 = to_clifford_t(g)
                ct1 = to_clifford_t(g, True, nq)
                rec = {"depth": depth(g),
                       "toffoli_depth": depth(g, lambda n: n == "CCX"),
                       "t_depth3": depth(ct3, lambda n: n in ("T", "Tdg")),
                       "depth_ct3": depth(ct3),
                       "t_depth1": depth(ct1, lambda n: n in ("T", "Tdg")),
                       "depth_ct1": depth(ct1),
                       "qubits": nq,
                       "toffolis": sum(n == "CCX" for n, _ in g)}
                cur = by.get(ell)
                if cur is None:
                    by[ell] = rec
                else:
                    for k2 in rec:
                        cur[k2] = max(cur[k2], rec[k2])
    return by


def main():
    check()
    by = measure()
    old = json.load(open("results.json"))["by_ell"]["lazy"]
    old1 = json.load(open("results_tdepth1.json"))["by_ell"]["lazy"]
    print("\nell | depth old->lean | Toffoli-depth | T-depth(3) | Clifford+T depth(T1) | T-depth(1) | qubits | Toffolis")
    for ell in range(2, 10):
        r = by[ell]
        print(f"{ell} | {old['depth_cliff_toffoli'][str(ell)]}->{r['depth']} | "
              f"{old['toffoli_depth'][str(ell)]}->{r['toffoli_depth']} | "
              f"{old['t_depth'][str(ell)]}->{r['t_depth3']} | "
              f"{old1[str(ell)]['depth']}->{r['depth_ct1']} | "
              f"{old1[str(ell)]['t_depth']}->{r['t_depth1']} | {r['qubits']} | {r['toffolis']}")
    fits = {}
    for key in ("depth", "toffoli_depth", "t_depth3", "depth_ct3", "t_depth1", "depth_ct1"):
        ys = [by[e][key] for e in range(3, 10)]
        a = (ys[-1] - ys[0]) / 6
        b = ys[0] - 3 * a
        res = max(abs(a * e + b - by[e][key]) for e in range(3, 10))
        fits[key] = (a, b, res)
        print(f"{key:14s} = {a:6.1f} ell + {b:6.1f}   (max residual {res:.1f})")

    cross = None
    for i in range(10, 2000):
        eps = 10 ** (-i / 10)
        ell = math.ceil(math.log2(m_needed_paper(eps)))
        if ell >= 2 and by[ell]["t_depth1"] < 3 * math.log2(1 / eps):
            cross = i / 10
            break
    print(f"\nT-depth (T-depth-1 Toffoli) beats gridsynth below eps = 10^-{cross}")
    json.dump({"by_ell": by, "fits": fits, "crossover_log10": cross},
              open("results_lean.json", "w"), indent=1)
    print("wrote results_lean.json")


if __name__ == "__main__":
    main()
