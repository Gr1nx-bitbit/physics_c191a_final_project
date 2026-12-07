"""
Exact circuit builder for the R_z(theta) synthesis circuit of Vasconcelos,
"Depth-Optimal Quantum Compilation" (arXiv:2609.34659), Theorem 8.

Builds the real gate list (no big-O), so depth can be counted exactly.

Gate set (paper's G_QNC): H, X, Z, S, Sdg, CX, CZ, CCX.
Optionally each CCX is expanded into Clifford+T (T-depth 3, verified below).

Variants of the comparator stage L:
  "paper"    - three thresholds one after another, each computed cleanly
               (compute tree, copy root, uncompute tree), shared workspace.
               This is the construction exactly as written in the proof.
  "parallel" - same, but the three thresholds run side by side
               (separate workspace).
  "lazy"     - thresholds run side by side and the trees are NOT uncomputed
               inside L; the tree roots are used directly as t0,t1,t2 and
               everything is uncomputed once by L^dagger.
"""
import math
import cmath
from collections import defaultdict
import mpmath

DAG = {"S": "Sdg", "Sdg": "S", "T": "Tdg", "Tdg": "T",
       # AND onto a fresh |0> target; its inverse is the measured uncompute
       "AND": "UNAND", "UNAND": "AND"}
INV_SQRT2 = 1 / math.sqrt(2)


def inverse(gates):
    return [(DAG.get(n, n), qs) for n, qs in reversed(gates)]


class Circuit:
    def __init__(self):
        self.n = 0

    def new(self, k=1):
        qs = list(range(self.n, self.n + k))
        self.n += k
        return qs


class Workspace:
    """Pool of ancillas that can be handed out again after reset()."""

    def __init__(self, C):
        self.C, self.pool, self.i = C, [], 0

    def alloc(self):
        if self.i == len(self.pool):
            self.pool.append(self.C.new()[0])
        q = self.pool[self.i]
        self.i += 1
        return q

    def reset(self):
        self.i = 0


# ---------------------------------------------------------------- Lemma 2
def dyadic_weights(theta, m, optimize=False):
    """Integers n0..n3 >= 0 summing to 2^m with
    ((n0-n1) + i(n2-n3)) / 2^m ~ 1/2 e^{i theta/2}.

    optimize=False: largest-remainder rounding (the paper's Lemma 2).
    optimize=True : search nearby integer points for the one whose
                    error AFTER amplification is smallest (our improvement;
                    the circuit is identical, only the classical
                    precomputation changes).
    """
    Q = 2**m
    t = theta / 2
    if not optimize:
        if m > 40:
            # doubles carry 53 bits: Q*p would come out with ~m-53 zero low
            # bits, and constant folding would then undercount the circuit
            mpmath.mp.dps = int(0.31 * m) + 30
            tm = mpmath.mpf(theta) / 2
            p = [(1 + mpmath.cos(tm)) / 4, (1 - mpmath.cos(tm)) / 4,
                 (1 + mpmath.sin(tm)) / 4, (1 - mpmath.sin(tm)) / 4]
            a = [int(mpmath.floor(Q * pj)) for pj in p]
            r = Q - sum(a)
            order = sorted(range(4), key=lambda j: Q * p[j] - a[j], reverse=True)
            for j in order[:r]:
                a[j] += 1
            return a
        p = [(1 + math.cos(t)) / 4, (1 - math.cos(t)) / 4,
             (1 + math.sin(t)) / 4, (1 - math.sin(t)) / 4]
        a = [math.floor(Q * pj) for pj in p]
        r = Q - sum(a)
        order = sorted(range(4), key=lambda j: Q * p[j] - a[j], reverse=True)
        for j in order[:r]:
            a[j] += 1
        return a
    A0, B0 = Q / 2 * math.cos(t), Q / 2 * math.sin(t)
    best = None
    for A in range(math.floor(A0) - 3, math.ceil(A0) + 4):
        for B in range(math.floor(B0) - 3, math.ceil(B0) + 4):
            if (A + B) % 2 or abs(A) + abs(B) > Q:
                continue
            e = amplified_error(complex(A, B) / Q, t)
            if best is None or e < best[0]:
                best = (e, A, B)
    _, A, B = best
    s = abs(A)                                   # n0 + n1 (parity-safe choice)
    n0, n1 = (s + A) // 2, (s - A) // 2
    n2, n3 = (Q - s + B) // 2, (Q - s - B) // 2
    return [n0, n1, n2, n3]


def amplified_error(z, t):
    """Exact operator-norm error of one OAA round, incl. leakage (paper eq. 72):
    || -Amp(W)V0 - V0 Rz(theta) || = sqrt(2 - 2 alpha cos(phi - t))."""
    r, phi = abs(z), cmath.phase(z)
    alpha = 3 * r - 4 * r**3
    return math.sqrt(max(0.0, 2 - 2 * alpha * math.cos(phi - t)))


def amplified_error_stable(z, t):
    """Same quantity via the exact cubic identity
    E^2 = 4X^2 + 12Y^2 + 8Y(X^2 + Y^2),  z = e^{it}(1/2 + Y + iX),
    which avoids the cancellation in 2 - 2(...) at large m."""
    d = z * cmath.exp(-1j * t) - 0.5
    Y, X = d.real, d.imag
    return math.sqrt(max(0.0, 4 * X * X + 12 * Y * Y + 8 * Y * (X * X + Y * Y)))


# ---------------------------------------------------------------- Lemma 3
def comparator(ws, x, M):
    """Toffoli-tree comparator for [int(x) < M], x given LSB first.
    Returns (compute_gates, root_qubit, const). If the answer is a
    constant, root_qubit is None and const is 0/1."""
    m = len(x)
    if M <= 0:
        return [], None, 0
    if M >= 2**m:
        return [], None, 1
    levels = math.ceil(math.log2(m)) if m > 1 else 0
    mp = 2**levels
    g, nodes = [], []
    for j in range(mp):
        E, L = ws.alloc(), ws.alloc()
        Mj = (M >> j) & 1
        if j < m:
            if Mj == 0:                       # (E, L) = (not x_j, 0)
                g += [("CX", [x[j], E]), ("X", [E])]
            else:                             # (E, L) = (x_j, not x_j)
                g += [("CX", [x[j], E]), ("CX", [x[j], L]), ("X", [L])]
        else:                                 # padding: x_j = M_j = 0
            g.append(("X", [E]))
        nodes.append((E, L))
    while len(nodes) > 1:
        nxt = []
        for i in range(0, len(nodes), 2):
            lo, hi = nodes[i], nodes[i + 1]
            E, L = ws.alloc(), ws.alloc()
            g += [("CCX", [hi[0], lo[0], E]),      # E = E_hi & E_lo
                  ("CX", [hi[1], L]),              # L = L_hi
                  ("CCX", [hi[0], lo[1], L])]      #   ^ (E_hi & L_lo)
            nxt.append((E, L))
        nodes = nxt
    return g, nodes[0][1], None


# ---------------------------------------------------------------- Theorem 8
def build_W(C, addr, s, ns, variant):
    M = [ns[0], ns[0] + ns[1], ns[0] + ns[1] + ns[2]]
    Lg = []
    t = []
    if variant == "paper":
        ws = Workspace(C)
        t = C.new(3)
        for j in range(3):
            ws.reset()
            comp, root, const = comparator(ws, addr, M[j])
            if root is None:
                if const:
                    Lg.append(("X", [t[j]]))
            else:
                Lg += comp + [("CX", [root, t[j]])] + inverse(comp)
    elif variant in ("parallel", "lazy"):
        comps = []
        for j in range(3):
            ws = Workspace(C)
            comp, root, const = comparator(ws, addr, M[j])
            comps.append((comp, root, const))
        # interleave so ASAP scheduling sees them as parallel blocks
        if variant == "parallel":
            # compute all three trees, copy the roots, then uncompute all
            t = C.new(3)
            fwd, copy, back = [], [], []
            for j, (comp, root, const) in enumerate(comps):
                if root is None:
                    if const:
                        copy.append(("X", [t[j]]))
                else:
                    fwd += comp
                    copy.append(("CX", [root, t[j]]))
                    back = inverse(comp) + back
            Lg += fwd + copy + back
        else:
            for comp, root, const in comps:
                if root is None:
                    q = C.new()[0]
                    if const:
                        Lg.append(("X", [q]))
                    t.append(q)
                else:
                    Lg += comp
                    t.append(root)
    else:
        raise ValueError(variant)
    e = C.new(4)
    Lg += [("CX", [t[0], e[0]]),
           ("CX", [t[1], e[1]]), ("CX", [t[0], e[1]]),
           ("CX", [t[2], e[2]]), ("CX", [t[1], e[2]]),
           ("X", [e[3]]), ("CX", [t[2], e[3]])]
    sel = [("Z", [e[1]]), ("Sdg", [e[2]]), ("CZ", [e[2], s]),
           ("S", [e[3]]), ("CZ", [e[3], s])]
    Hs = [("H", [a]) for a in addr]
    return Hs + Lg + sel + inverse(Lg) + Hs


def build_R0(C, addr, name="CCX"):
    """I - 2|0^m><0^m| via X layer + balanced Toffoli AND-tree + Z.
    name="AND" marks the tree gates so their inverses are measured uncomputes."""
    Xs = [("X", [a]) for a in addr]
    nodes, tree = list(addr), []
    while len(nodes) > 1:
        nxt = []
        for i in range(0, len(nodes) - 1, 2):
            a = C.new()[0]
            tree.append((name, [nodes[i], nodes[i + 1], a]))
            nxt.append(a)
        if len(nodes) % 2:
            nxt.append(nodes[-1])
        nodes = nxt
    return Xs + tree + [("Z", [nodes[0]])] + inverse(tree) + Xs


def build_rz(theta, m, variant="paper", optimize=False):
    """Returns (gates, n_qubits, addr, sys_qubit, ns)."""
    C = Circuit()
    addr = C.new(m)
    s = C.new()[0]
    ns = dyadic_weights(theta, m, optimize)
    W = build_W(C, addr, s, ns, variant)
    R0 = build_R0(C, addr)
    gates = W + R0 + inverse(W) + R0 + W
    return gates, C.n, addr, s, ns


# ---------------------------------------------------------------- Clifford+T
def ccz_clifford_t(a, b, c):
    """CCZ with T-depth 3, ancilla-free (phase polynomial
    4abc = a+b+c-(a^b)-(a^c)-(b^c)+(a^b^c))."""
    net = [("CX", [b, a]), ("CX", [c, a]), ("CX", [a, b]), ("CX", [a, c])]
    # after net: a -> a^b^c, b -> a^c, c -> a^b
    return ([("T", [a]), ("T", [b]), ("T", [c])] + net +
            [("T", [a]), ("Tdg", [b]), ("Tdg", [c]),
             ("CX", [b, c]), ("Tdg", [c]), ("CX", [b, c])] +
            inverse(net))


def ccz_tdepth1(a, b, c, anc):
    """CCZ with T-depth 1 using 4 clean ancillas (Selinger 2013 style):
    write all 7 parities onto 7 qubits, apply all T/Tdg in one layer,
    then uncompute. CNOT network has depth 3 each way."""
    p, q, r, s = anc                  # will hold a^b, a^c, b^c, a^b^c
    net = [("CX", [a, p]), ("CX", [b, r]), ("CX", [c, s]),     # layer 1
           ("CX", [b, p]), ("CX", [c, r]), ("CX", [a, q]),     # layer 2
           ("CX", [c, q]), ("CX", [p, s])]                     # layer 3
    phases = [("T", [a]), ("T", [b]), ("T", [c]), ("T", [s]),
              ("Tdg", [p]), ("Tdg", [q]), ("Tdg", [r])]
    return net + phases + inverse(net)


def and_gidney(a, b, t, u):
    """Gidney's temporary logical-AND: |a,b,0> -> |a,b,a&b>, 4 T gates.
    With one extra ancilla u (returned to 0) all 4 T gates sit in one layer.
    Uses CCZ = CS(a,b) * [T on t, a^t, b^t, a^b^t with signs +,-,-,+]:
    the 4 terms on |+>_t, then H, then S on t undoes the CS(a,b)^dagger."""
    net = [("CX", [t, a]), ("CX", [b, u]),      # a -> a^t,  u -> b
           ("CX", [t, b]), ("CX", [a, u])]      # b -> b^t,  u -> a^b^t
    return ([("H", [t])] + net +
            [("T", [t]), ("Tdg", [a]), ("Tdg", [b]), ("T", [u])] +
            inverse(net) + [("H", [t]), ("S", [t])])


def to_clifford_t(gates, tdepth1=False, n_qubits=None, gidney=False):
    """gidney=True: AND gates (fresh |0> target) use Gidney's 4-T AND
    (T-depth 1, 1 extra ancilla); other Toffolis follow `tdepth1`."""
    if gidney:
        final, nxt = [], n_qubits
        for n, qs in gates:
            if n == "AND":
                final += and_gidney(*qs, nxt)      # one fresh ancilla each
                nxt += 1
            else:
                final += to_clifford_t([(n, qs)], tdepth1, nxt)
                if n == "CCX" and tdepth1:
                    nxt += 4
        return final
    """Expand every CCX into Clifford+T.
    tdepth1=False: ancilla-free, T-depth 3.
    tdepth1=True : T-depth 1, 4 fresh ancillas per Toffoli (numbered from
                   n_qubits upward). Fresh ancillas give the best-case depth;
                   the real ancilla need is 4 x (peak Toffolis in one layer),
                   see peak_parallel()."""
    out = []
    nxt = n_qubits
    for n, qs in gates:
        if n == "UNAND":                      # measurement-based uncompute
            a, b, c = qs
            out += [("H", [c]), ("MFIX", [a, b, c])]
            continue
        if n in ("CCX", "AND"):
            a, b, c = qs
            if tdepth1:
                anc = list(range(nxt, nxt + 4))
                nxt += 4
                body = ccz_tdepth1(a, b, c, anc)
            else:
                body = ccz_clifford_t(a, b, c)
            out += [("H", [c])] + body + [("H", [c])]
        else:
            out.append((n, qs))
    return out


def peak_parallel(gates, name="CCX"):
    """Largest number of `name` gates sharing one ASAP layer."""
    last = defaultdict(int)
    per_layer = defaultdict(int)
    for n, qs in gates:
        t = max(last[q] for q in qs) + 1
        for q in qs:
            last[q] = t
        if n == name:
            per_layer[t] += 1
    return max(per_layer.values(), default=0)


# ---------------------------------------------------------------- metrics
def depth(gates, weight=None):
    """ASAP depth. With weight(name) -> int, gives weighted depth
    (e.g. T-depth or Toffoli-depth)."""
    last = defaultdict(int)
    D = 0
    for n, qs in gates:
        if weight is None:
            w = 2 if n == "MFIX" else 1      # measure, then feed-forward CZ
        else:
            w = weight(n)
        t = max(last[q] for q in qs) + w
        for q in qs:
            last[q] = t
        D = max(D, t)
    return D


def metrics(gates, nq):
    ct = to_clifford_t(gates)
    return {
        "depth_cliff_toffoli": depth(gates),
        "toffoli_depth": depth(gates, lambda n: n == "CCX"),
        "toffoli_count": sum(n == "CCX" for n, _ in gates),
        "gate_count": len(gates),
        "qubits": nq,
        "depth_clifford_t": depth(ct),
        "t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
        "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
    }


# ---------------------------------------------------------------- simulator
_PH = {"Z": -1, "S": 1j, "Sdg": -1j,
       "T": cmath.exp(1j * math.pi / 4), "Tdg": cmath.exp(-1j * math.pi / 4)}


def simulate(gates, init, state=None, prefer=1):
    """Sparse state-vector simulation; state = {basis int: amplitude}.
    MFIX (measurement-based AND uncompute) takes outcome `prefer` whenever
    it has nonzero probability, so both branches can be tested."""
    st = dict(state) if state is not None else {init: 1 + 0j}
    for n, qs in gates:
        if n == "AND":
            n = "CCX"
        if n == "MFIX":                       # target already Hadamard-ed
            a_, b_, t_ = (1 << q for q in qs)
            p1 = sum(abs(v) ** 2 for k, v in st.items() if k & t_)
            out = prefer if (p1 > 1e-12 if prefer else p1 < 1 - 1e-12) else 1 - prefer
            keep = {k: v for k, v in st.items() if bool(k & t_) == bool(out)}
            nrm = math.sqrt(sum(abs(v) ** 2 for v in keep.values()))
            st = {}
            for k, v in keep.items():
                v /= nrm
                if out:
                    if k & a_ and k & b_:
                        v = -v                # classically controlled CZ
                    k ^= t_                   # reset target to |0>
                st[k] = v
            continue
        if n == "H":
            b = 1 << qs[0]
            new = defaultdict(complex)
            for k, a in st.items():
                a *= INV_SQRT2
                new[k & ~b] += a
                new[k | b] += -a if k & b else a
            st = {k: a for k, a in new.items() if abs(a) > 1e-13}
        elif n == "X":
            b = 1 << qs[0]
            st = {k ^ b: a for k, a in st.items()}
        elif n == "CX":
            c, b = 1 << qs[0], 1 << qs[1]
            st = {(k ^ b if k & c else k): a for k, a in st.items()}
        elif n == "CCX":
            c1, c2, b = 1 << qs[0], 1 << qs[1], 1 << qs[2]
            st = {(k ^ b if (k & c1 and k & c2) else k): a for k, a in st.items()}
        elif n == "MCX":                      # controls..., target
            cs = [1 << q for q in qs[:-1]]
            b = 1 << qs[-1]
            st = {(k ^ b if all(k & c for c in cs) else k): a for k, a in st.items()}
        elif n == "FO":                       # control, targets...
            c = 1 << qs[0]
            mask = sum(1 << q for q in qs[1:])
            st = {(k ^ mask if k & c else k): a for k, a in st.items()}
        elif n == "CZ":
            c, b = 1 << qs[0], 1 << qs[1]
            st = {k: (-a if (k & c and k & b) else a) for k, a in st.items()}
        elif n in _PH:
            b, p = 1 << qs[0], _PH[n]
            st = {k: (a * p if k & b else a) for k, a in st.items()}
        else:
            raise ValueError(n)
    return st
