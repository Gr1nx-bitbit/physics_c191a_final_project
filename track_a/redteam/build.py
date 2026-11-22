"""Gate-list builders for Amp(W) = W R0 W^dag R0 W of (a) the paper's circuit (3 comparators, one-hot
interval bits) and (b) the one-comparator sign-kickback variant of single_comparator.py.

Options (all explicit, nothing taken from resource_model.py):
  persist   : the three comparison trees stay alive across SELECT (compute, CNOT root, SELECT, CNOT root, uncompute)
              False = 'as written': L computes t_j with a full clean comparator each, SELECT, L^dag likewise
  parallel  : the three trees are built side by side (needs persist to be meaningful)
  fast      : CNOT-copy of E_hi so the E and L ANDs of a merge are simultaneous
  merge     : 'gidney' (AND into fresh target, then CNOT L_hi) or 'std' (CNOT L_hi into the target, then Toffoli)
"""
import math

from circ import inverse

skip_E = True   # drop equality ANDs whose result is never consumed (module-level switch)


class Alloc:
    def __init__(self, n0=0):
        self.n = n0
        self.live = n0
        self.peak = n0
        self.free = []
        self.reuse = True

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


def fanout(al, src, k):
    """CNOT-doubling fan-out of src to k qubits (src is copy 0). Returns (gates, copies, newly allocated)."""
    copies = [src]
    g, new = [], []
    while len(copies) < k:
        for c in list(copies):
            if len(copies) >= k:
                break
            q = al.new()
            new.append(q)
            g.append(("cx", c, q))
            copies.append(q)
    return g, copies, new


def build_tree(al, xs, leaf, style, fast, skip_unused_E=True, beta_copies=None):
    """Forward comparison tree (recursive, balanced, padded virtually to 2^ceil(log2 m) with constant leaves
    that are never realised as gates).  leaf[j] = ('const', M_j) or ('beta', A_j, B_j).
    Returns (gates, root_L (qubit or None), allocated qubits).  The uncompute is inverse(gates)."""
    m = len(xs)
    ell = max(1, math.ceil(math.log2(m))) if m > 1 else 0
    G, used = [], []
    bc = list(beta_copies or [])

    def has_L(j):
        k = leaf[j]
        if k[0] == "const":
            return bool(k[1])
        return (k[1] == k[2] == 1) or (k[1] != k[2])

    if not any(has_L(j) for j in range(m)):
        return [], None, []

    def mk_leaf(j, need_e):
        x = xs[j]
        k = leaf[j]
        A, B = (k[1], k[1]) if k[0] == "const" else (k[1], k[2])
        e = l = None
        if A == B:
            if need_e:
                e = al.new(); used.append(e)
                G.append(("cx", x, e))
                if not A:
                    G.append(("x", e))
            if A:
                l = al.new(); used.append(l)
                G.extend([("cx", x, l), ("x", l)])
            return e, l
        b = bc.pop(0)
        e = al.new(); used.append(e)           # E needed for every non-const leaf in practice (cheap Clifford)
        l = al.new(); used.append(l)
        if A == 0 and B == 1:        # M_j = beta : E = not(x xor beta), L = beta and not x
            G.extend([("cx", x, e), ("cx", b, e), ("x", e), ("x", x), ("and", b, x, l), ("x", x)])
        else:                        # M_j = not beta : E = x xor beta, L = not beta and not x
            G.extend([("cx", x, e), ("cx", b, e), ("x", x), ("x", b), ("and", b, x, l), ("x", b), ("x", x)])
        return e, l

    def node(r, k, need_e):
        """-> (e, l); e is 'one' for a constant-1 equality bit, None if not computed."""
        lo_start = k << r
        if lo_start >= m:                      # entire block is padding: E = 1, L = 0
            return "one", None
        if r == 0:
            return mk_leaf(k, need_e or not skip_unused_E)
        need_e = need_e or not skip_unused_E
        elo, llo = node(r - 1, 2 * k, need_e)
        need_hi = need_e or llo is not None
        ehi, lhi = node(r - 1, 2 * k + 1, need_hi)
        if ehi == "one":
            e = elo
            if llo is None:
                l = lhi
            elif lhi is None:
                l = llo
            else:
                l = al.new(); used.append(l)
                G.extend([("cx", lhi, l), ("cx", llo, l)])
            return e, l
        e = None
        eh2 = ehi
        if llo is not None and fast and need_e:
            eh2 = al.new(); used.append(eh2)
            G.append(("cx", ehi, eh2))          # copy first so the two ANDs below share no qubit
        if need_e:
            e = al.new(); used.append(e)
            G.append(("and", ehi, elo, e))
        if llo is None:
            return e, lhi
        l = al.new(); used.append(l)
        if style == "gidney" or lhi is None:
            G.append(("and", eh2, llo, l))
            if lhi is not None:
                G.append(("cx", lhi, l))
        else:
            G.extend([("cx", lhi, l), ("ccx", eh2, llo, l)])
        return e, l

    e, l = node(ell, 0, False)
    return G, l, used


def build_reflection(al, bits, style):
    """R0 = X^m (AND tree, Z root, un-AND) X^m  on the given qubits (a minus-sign reflection about |0..0>)."""
    G = [("x", q) for q in bits]
    lvl = list(bits)
    T = []
    used = []
    while len(lvl) > 1:
        nxt = []
        for k in range(0, len(lvl) - 1, 2):
            q = al.new(); used.append(q)
            T.append(("and", lvl[k], lvl[k + 1], q))
            nxt.append(q)
        if len(lvl) % 2:
            nxt.append(lvl[-1])
        lvl = nxt
    G += T + [("z", lvl[0])] + inverse(T) + [("x", q) for q in bits]
    al.release(used)
    return G


def build_W_paper(al, xs, s, thr, style, persist, fast):
    """W = H_A L^dag SELECT L H_A for thresholds thr = (M0, M1, M2).  Returns gate list (clean workspace)."""
    m = len(xs)
    G = [("h", x) for x in xs]
    t = [al.new() for _ in range(3)]
    e = [al.new() for _ in range(4)]
    used_top = t + e
    trees = []
    sel_open = []
    tree_gates = []
    Q = 1 << m
    flips = [("x", t[j]) for j in range(3) if thr[j] == Q]      # constant-one threshold bit
    if persist:
        built = []
        for j in range(3):
            if thr[j] in (0, Q):
                built.append(([], None, []))
                continue
            leaf = [("const", (thr[j] >> b) & 1) for b in range(m)]
            built.append(build_tree(al, xs, leaf, style, fast, skip_E))
        for Gt, _, _ in built:
            G += Gt
        for j, (_, root, _) in enumerate(built):
            if root is not None:
                G.append(("cx", root, t[j]))
        G += flips + _select(t, e, s) + flips
        for j, (_, root, _) in reversed(list(enumerate(built))):
            if root is not None:
                G.append(("cx", root, t[j]))
        for Gt, _, used in reversed(built):
            G += inverse(Gt)
        for _, _, used in built:
            al.release(used)
    else:
        # as written: L = three comparators run one after another on a common workspace, then SELECT, then L^dag
        comps = []
        for j in range(3):
            if thr[j] in (0, Q):
                continue
            leaf = [("const", (thr[j] >> b) & 1) for b in range(m)]
            Gt, root, used = build_tree(al, xs, leaf, style, fast, skip_E)
            comps.append((Gt + ([("cx", root, t[j])] if root is not None else []) + inverse(Gt), used))
            al.release(used)
        Lg = []
        for i, (c, used) in enumerate(comps):
            Lg += c
            if i + 1 < len(comps):
                qs = set(used) | set(comps[i + 1][1]) | set(xs) | set(t)
                Lg.append(("bar",) + tuple(sorted(qs)))
        G += Lg + flips + _select(t, e, s) + flips + inverse(Lg)
    al.release(used_top)
    G += [("h", x) for x in xs]
    return G


def _select(t, e, s):
    """one-hot interval bits e0..e3 from t0<=t1<=t2, then SELECT = Z_e1 Sdg_e2 CZ(e2,s) S_e3 CZ(e3,s), then undo."""
    comp = [("cx", t[0], e[0]), ("cx", t[0], e[1]), ("cx", t[1], e[1]), ("cx", t[1], e[2]), ("cx", t[2], e[2]),
            ("x", e[3]), ("cx", t[2], e[3])]
    sel = [("z", e[1]), ("sdg", e[2]), ("cz", e[2], s), ("s", e[3]), ("cz", e[3], s)]
    return comp + sel + inverse(comp)


def build_W_one(al, beta, xs, s, A, B, style, fast, bfan=True):
    """One-comparator variant: W = H_all L^dag (Z_f Sdg_beta CZ(beta,s)) L H_all on (beta, x), f = [x < M(beta)]."""
    m = len(xs)
    G = [("h", beta)] + [("h", x) for x in xs]
    Q = 1 << m
    leaf = [("beta", (A >> b) & 1, (B >> b) & 1) for b in range(m)]   # threshold Q has all-zero low bits
    nb = sum(1 for b in range(m) if leaf[b][1] != leaf[b][2])
    fg, copies, newq = fanout(al, beta, max(nb, 1)) if nb else ([], [beta], [])
    Gt, root, used = build_tree(al, xs, leaf, style, fast, skip_E, beta_copies=copies)
    G += fg + Gt
    if root is not None:
        G.append(("z", root))
    # f = f' xor [M(beta) = Q]  (a threshold equal to Q is read as 0 by the tree): fix with a Clifford sign
    if A == Q:
        G += [("x", beta), ("z", beta), ("x", beta)]
    if B == Q:
        G += [("z", beta)]
    G += [("sdg", beta), ("cz", beta, s)]
    G += inverse(Gt) + inverse(fg)
    al.release(used + newq)
    G += [("h", beta)] + [("h", x) for x in xs]
    return G


def build_amp_paper(m, thr, style="gidney", persist=True, fast=True, reuse=True):
    al = Alloc(m + 1)
    al.reuse = reuse
    xs, s = list(range(m)), m
    W = build_W_paper(al, xs, s, thr, style, persist, fast)
    R = build_reflection(al, xs, style)
    circ = W + R + inverse(W) + R + W
    return circ, al


def build_amp_one(m, A, B, style="gidney", fast=True, reuse=True):
    al = Alloc(m + 2)
    al.reuse = reuse
    xs, beta, s = list(range(m)), m, m + 1
    W = build_W_one(al, beta, xs, s, A, B, style, fast)
    R = build_reflection(al, xs + [beta], style)
    circ = W + R + inverse(W) + R + W
    return circ, al
