"""Wide-gate model gate lists for the paper's Lemma 4 comparator and the Corollary 1 circuit.

Abstract gate kinds (tuples; all self-inverse unless in circ.INV):
  x z s sdg h cx cz             as in redteam/circ.py
  mcx (c0,...,cn-1) t           generalized Toffoli, n >= 2 controls (n = 1 is emitted as cx)
  fan s (t0,...,tn-1)           Fan-Out: CNOT from s onto every target (n = 1 is emitted as cx)
  and/andd/ccx c0 c1 t          ordinary Toffoli (used only in the one-comparator leaf stage)
No quantum or classical simulation shortcuts: everything below is an explicit list that wg_sim.py executes.
"""
import math
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "redteam"))
from circ import inverse as _inv_base  # noqa: E402  (read-only reuse of the red team's gate inverse)


def inverse(circ):
    """Gate-list inverse; mcx compute/uncompute mode tags ('c' target fresh |0>, 'u' target == AND) are swapped."""
    out = []
    for g in _inv_base(circ):
        if g[0] == "mcx" and len(g) == 4:
            g = ("mcx", g[1], g[2], {"c": "u", "u": "c"}.get(g[3], g[3]))
        out.append(g)
    return out


class Alloc:
    """Qubit allocator; reuse=False gives every ancilla a unique index (no false dependencies for the scheduler)."""

    def __init__(self, n0=0, reuse=False):
        self.n = n0
        self.live = n0
        self.peak = n0
        self.free = []
        self.reuse = reuse

    def new(self):
        if self.reuse and self.free:
            q = self.free.pop(0)
        else:
            q = self.n
            self.n += 1
        self.live += 1
        self.peak = max(self.peak, self.live)
        return q

    def release(self, qs):
        for q in qs:
            self.live -= 1
            self.free.append(q)


def MCX(ctrls, t, mode=None):
    """mode 'c': target is a fresh |0> qubit (compute); 'u': target currently equals AND(ctrls) (uncompute);
    None: target arbitrary (xor in)."""
    ctrls = tuple(ctrls)
    if len(ctrls) == 1:
        return ("cx", ctrls[0], t)
    return ("mcx", ctrls, t) if mode is None else ("mcx", ctrls, t, mode)


def PAR(srcs, t):
    """Fan-in parity gate: t ^= xor(srcs)  (= H Fan-Out H, a Clifford wide gate)."""
    srcs = tuple(srcs)
    if len(srcs) == 1:
        return ("cx", srcs[0], t)
    return ("par", srcs, t)


def FAN(s, tgts):
    tgts = tuple(tgts)
    if len(tgts) == 1:
        return ("cx", s, tgts[0])
    return ("fan", s, tgts)


def qubits_of(g):
    k = g[0]
    if k in ("mcx", "par"):
        return tuple(g[1]) + (g[2],)
    if k == "fan":
        return (g[1],) + tuple(g[2])
    return tuple(g[1:])


def branching(m, k):
    """Paper eq (45): b_i = ceil(m^{2^{i-1}/(2^k-1)}), i = 1..k."""
    return [max(1, math.ceil(m ** (2 ** (i - 1) / (2 ** k - 1)) - 1e-12)) for i in range(1, k + 1)]


# ----------------------------------------------------------------------------------------------
# Lemma 4 comparator tree
# ----------------------------------------------------------------------------------------------
def build_cmp(al, xs, leaf, bs, beta_copies=None, merge="neg"):
    """Forward Lemma 4 hierarchy for f = [int(x) < M]; xs[0] is the least significant bit.
    leaf[j] = ('const', M_j) or ('beta', A_j, B_j) (threshold bit is beta-dependent, see build_W_one).
    bs = branching factors per level (product >= m is not required: missing blocks are padding and folded).
    Returns (gates, root_L qubit or None (f == 0), allocated qubits).  The clean uncompute is inverse(gates).
    The merge at each level is exactly the paper's: Fan-Out copies of E, one b-control Toffoli for E_parent,
    <= b clause Toffolis, one b-control Toffoli on the negated clauses for L_parent, then undo clauses and Fan-Out.
    merge="neg": paper's L-merge (negated clauses, preset X, one b-control Toffoli); merge="xor": variant that uses the
    mutual exclusivity of the clauses, L_parent = xor of the clause bits via one fan-in parity gate (no Toffoli on L).
    Padding blocks (E=1, L=0) and merges with a single real child are constant-folded (no gates)."""
    m = len(xs)
    bc = list(beta_copies or [])
    G, used = [], []

    def new():
        q = al.new()
        used.append(q)
        return q

    nodes = []                      # (E, L) per block; L is None for constant 0
    for j in range(m):
        x = xs[j]
        k = leaf[j]
        A, B = (k[1], k[1]) if k[0] == "const" else (k[1], k[2])
        if A == B:
            e = new()
            G.append(("cx", x, e))
            if not A:
                G.append(("x", e))
            l = None
            if A:
                l = new()
                G.extend([("cx", x, l), ("x", l)])
        else:
            b = bc.pop(0)
            e = new()
            l = new()
            if A == 0 and B == 1:
                G.extend([("cx", x, e), ("cx", b, e), ("x", e), ("x", x), ("and", b, x, l), ("x", x)])
            else:
                G.extend([("cx", x, e), ("cx", b, e), ("x", x), ("x", b), ("and", b, x, l), ("x", b), ("x", x)])
        nodes.append((e, l))
    if not any(l is not None for _, l in nodes):
        return [], None, used

    for b in bs:
        if len(nodes) == 1:
            break
        new_nodes = []
        for p in range(0, len(nodes), b):
            ch = nodes[p:p + b]               # ch[-1] most significant
            if len(ch) == 1:
                new_nodes.append(ch[0])
                continue
            r = len(ch)
            Es = [c[0] for c in ch]
            Ls = [c[1] for c in ch]
            clause_idx = [s for s in range(r) if Ls[s] is not None]
            # copies of E_t needed by clauses s < t
            n_copies = {t: sum(1 for s in clause_idx if s < t) for t in range(r)}
            pre, lay1, lay2, post_undo = [], [], [], []
            copies = {}
            fan_gates = []
            for t in range(1, r):
                if n_copies[t]:
                    cs = [new() for _ in range(n_copies[t])]
                    copies[t] = list(cs)
                    fan_gates.append(FAN(Es[t], cs))
            e_par = new()
            lay1.append(MCX(Es, e_par, 'c'))
            if not clause_idx:
                new_nodes.append((e_par, None))
                G.extend(fan_gates + lay1 + inverse(fan_gates))   # (no clauses -> no fan-out in practice)
                continue
            if len(clause_idx) == 1:
                s = clause_idx[0]
                if s == r - 1:
                    # L_parent = L_top: no clause, no gate
                    G.extend(fan_gates + lay1 + inverse(fan_gates))
                    new_nodes.append((e_par, Ls[s]))
                    continue
                l_par = new()
                ctrls = [Ls[s]] + [copies[t].pop() for t in range(s + 1, r)]
                lay1.append(MCX(ctrls, l_par, 'c'))
                G.extend(fan_gates + lay1 + inverse(fan_gates))
                new_nodes.append((e_par, l_par))
                continue
            xor = merge == "xor"
            presets, clause_q, clause_gates = [], [], []
            for s in clause_idx:
                cq = new()
                clause_q.append(cq)
                if not xor:
                    presets.append(("x", cq))                      # clause qubit holds NOT C
                if s == r - 1:
                    clause_gates.append(("cx", Ls[s], cq))
                else:
                    ctrls = [Ls[s]] + [copies[t].pop() for t in range(s + 1, r)]
                    clause_gates.append(MCX(ctrls, cq, "c" if xor else None))
            l_par = new()
            if xor:
                G.extend(fan_gates)                                        # layer 0
                G.extend(lay1 + clause_gates)                              # layer 1: E_parent + all clauses (fresh targets)
                G.append(PAR(clause_q, l_par))                             # layer 2: L_parent = xor of the (mutually exclusive) clauses
                G.extend(inverse(clause_gates))                            # layer 3: undo clauses
                G.extend(inverse(fan_gates))                               # layer 4: undo fan-out
            else:
                presets.append(("x", l_par))
                G.extend(fan_gates + presets)                              # layer 0
                G.extend(lay1 + clause_gates)                              # layer 1: E_parent + all clauses
                G.append(MCX(clause_q, l_par))                             # layer 2: L_parent = NOT AND NOT C = OR C
                G.extend(inverse(clause_gates))                            # layer 3: undo clauses
                G.extend(inverse(fan_gates) + [("x", q) for q in clause_q])  # layer 4: undo fan-out, un-preset
            new_nodes.append((e_par, l_par))
        nodes = new_nodes
    assert len(nodes) == 1, (m, bs, len(nodes))
    return G, nodes[0][1], used


def cmp_leaf_const(M, m):
    return [("const", (M >> j) & 1) for j in range(m)]


# ----------------------------------------------------------------------------------------------
# Reflection about |0^m> with a single wide Toffoli:  R0 = X^m (H_t C^{m-1}X H_t) X^m  (paper, proof of Cor. 1)
# ----------------------------------------------------------------------------------------------
def build_R0_wide(bits):
    bits = list(bits)
    t = bits[-1]
    return ([("x", q) for q in bits] + [("h", t), MCX(bits[:-1], t), ("h", t)] + [("x", q) for q in bits])


def build_R0_tree(al, bits, arity):
    """R0 with Toffolis of at most `arity` controls: AND of the (flipped) bits by an arity-ary tree (depth ceil(log_arity m)),
    Z on the root, tree undone.  Uses fresh ancillas (released)."""
    bits = list(bits)
    G = [("x", q) for q in bits]
    lvl, T, used = list(bits), [], []
    while len(lvl) > 1:
        nxt = []
        for i in range(0, len(lvl), arity):
            grp = lvl[i:i + arity]
            if len(grp) == 1:
                nxt.append(grp[0])
                continue
            q = al.new(); used.append(q)
            T.append(MCX(grp, q, "c"))
            nxt.append(q)
        lvl = nxt
    G += T + [("z", lvl[0])] + inverse(T) + [("x", q) for q in bits]
    al.release(used)
    return G


def _select(t, e, s):
    comp = [("cx", t[0], e[0]), ("cx", t[0], e[1]), ("cx", t[1], e[1]), ("cx", t[1], e[2]), ("cx", t[2], e[2]),
            ("x", e[3]), ("cx", t[2], e[3])]
    sel = [("z", e[1]), ("sdg", e[2]), ("cz", e[2], s), ("s", e[3]), ("cz", e[3], s)]
    return comp + sel + inverse(comp)


def build_W_paper(al, xs, s, thr, bs, persist=True, merge="neg"):
    """W = H_A L^dag SELECT L H_A (paper Thm 8 / Cor 1) with the Lemma 4 comparators for thresholds thr=(M0,M1,M2).
    persist=True: three comparator hierarchies side by side, kept alive across SELECT (E201 layout).
    persist=False: as written in the paper: sequential clean comparators on a common workspace, outputs into t_j."""
    m = len(xs)
    Q = 1 << m
    G = [("h", x) for x in xs]
    t = [al.new() for _ in range(3)]
    e = [al.new() for _ in range(4)]
    top = t + e
    flips = [("x", t[j]) for j in range(3) if thr[j] == Q]
    built = []
    for j in range(3):
        if thr[j] in (0, Q):
            built.append(([], None, []))
        else:
            built.append(build_cmp(al, xs, cmp_leaf_const(thr[j], m), bs, merge=merge))
    if persist:
        for Gt, _, _ in built:
            G += Gt
        for j, (_, root, _) in enumerate(built):
            if root is not None:
                G.append(("cx", root, t[j]))
        G += flips + _select(t, e, s) + flips
        for j, (_, root, _) in reversed(list(enumerate(built))):
            if root is not None:
                G.append(("cx", root, t[j]))
        for Gt, _, _ in reversed(built):
            G += inverse(Gt)
    else:
        Lg = []
        prev_q = None
        for j, (Gt, root, used) in enumerate(built):
            if root is None:
                continue
            Lg += Gt + [("cx", root, t[j])] + inverse(Gt)
            qs = tuple(sorted(set(used) | set(xs) | {t[j]}))
            Lg.append(("bar",) + qs)
        G += Lg + flips + _select(t, e, s) + flips + inverse(Lg)
    for _, _, used in built:
        al.release(used)
    al.release(top)
    G += [("h", x) for x in xs]
    return G


def build_amp_paper(m, thr, k, persist=True, reuse=False, bs=None, merge="neg", r0="single"):
    bs = bs or branching(m, k)
    al = Alloc(m + 1, reuse)
    xs, s = list(range(m)), m
    W = build_W_paper(al, xs, s, thr, bs, persist, merge)
    R = build_R0_wide(xs) if r0 == "single" else build_R0_tree(al, xs, max(bs))
    return W + R + inverse(W) + R + W, al, bs


def build_W_one(al, beta, xs, s, A, B, bs, merge="neg"):
    """One-comparator variant (single_comparator / E006): threshold M(beta) in {A, B}, f = [x < M(beta)];
    SELECT = Z_f Sdg_beta CZ(beta, s).  Beta is fanned out (Fan-Out gate) to the leaves that depend on it."""
    m = len(xs)
    Q = 1 << m
    G = [("h", beta)] + [("h", x) for x in xs]
    leaf = [("beta", (A >> b) & 1, (B >> b) & 1) for b in range(m)]
    nb = sum(1 for b in range(m) if leaf[b][1] != leaf[b][2])
    copies, newq, fg = [beta], [], []
    if nb > 1:
        newq = [al.new() for _ in range(nb - 1)]
        copies = [beta] + newq
        fg = [FAN(beta, newq)]
    Gt, root, used = build_cmp(al, xs, leaf, bs, beta_copies=copies, merge=merge)
    G += fg + Gt
    if root is not None:
        G.append(("z", root))
    if A == Q:
        G += [("x", beta), ("z", beta), ("x", beta)]
    if B == Q:
        G += [("z", beta)]
    G += [("sdg", beta), ("cz", beta, s)]
    G += inverse(Gt) + inverse(fg)
    al.release(used + newq)
    G += [("h", beta)] + [("h", x) for x in xs]
    return G


def build_amp_one(m, A, B, k, reuse=False, bs=None, merge="neg", r0="single"):
    bs = bs or branching(m, k)
    al = Alloc(m + 2, reuse)
    xs, beta, s = list(range(m)), m, m + 1
    W = build_W_one(al, beta, xs, s, A, B, bs, merge)
    R = build_R0_wide(xs + [beta]) if r0 == "single" else build_R0_tree(al, xs + [beta], max(bs))
    return W + R + inverse(W) + R + W, al, bs


# ----------------------------------------------------------------------------------------------
# metrics in the wide-gate model
# ----------------------------------------------------------------------------------------------
def sched(circ, weight):
    """ASAP longest path; weight(g) >= 0.  Handles tuple-valued qubit fields of mcx/fan; 'bar' is a free barrier."""
    free = {}
    depth = 0
    for g in circ:
        if g[0] == "bar":
            t0 = max([free.get(q, 0) for q in g[1:]] + [0])
            for q in g[1:]:
                free[q] = t0
            continue
        qs = qubits_of(g)
        t0 = max([free.get(q, 0) for q in qs] + [0]) + weight(g)
        for q in qs:
            free[q] = t0
        depth = max(depth, t0)
    return depth


def wide_metrics(circ, al):
    gates = [g for g in circ if g[0] != "bar"]
    cnt = {}
    for g in gates:
        cnt[g[0]] = cnt.get(g[0], 0) + 1
    widths = [len(g[1]) for g in gates if g[0] == "mcx"]
    fw = [len(g[2]) for g in gates if g[0] == "fan"] + [len(g[1]) for g in gates if g[0] == "par"]
    return dict(
        depth_all=sched(circ, lambda g: 1),
        depth_wide=sched(circ, lambda g: 1 if g[0] in ("mcx", "fan", "par", "ccx", "and", "andd") else 0),   # non-Clifford-type layers
        depth_mcx=sched(circ, lambda g: 1 if g[0] in ("mcx", "ccx", "and", "andd") else 0),
        max_mcx_controls=max(widths) if widths else 0,
        max_fan_targets=max(fw) if fw else 0,
        n_mcx=cnt.get("mcx", 0) + cnt.get("ccx", 0) + cnt.get("and", 0) + cnt.get("andd", 0),
        n_fan=cnt.get("fan", 0),
        gates=len(gates),
        qubits=al.n,           # distinct indices (reuse=False => all ancillas distinct)
        qubits_peak=al.peak,   # peak live in program order
    )
