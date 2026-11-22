"""Second independent builder (E252+): four-type OAA circuit with EXPLICIT thresholds M_0..M_3 in [0, Q] (M_j = Q handled by an extra
constant top leaf x_m = 0), Lemma-3 style balanced tree comparator whose leaf threshold bits are Boolean functions of the branch qubits,
Gidney AND (4 T) with measurement-based uncompute (H, measure, classically controlled CZ), pooled or unpooled workspace.

Gate kinds (abstract): x z s sdg h t tdg cx cz and andd (see ../redteam/circ.py).  Compiled with circ.compile_circ(...,'gidney')
and simulated with circ.simulate (sparse, with random measurement outcomes) for small m.
"""
import os
import sys, math, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "redteam"))
from circ import compile_circ, simulate, tcount, total_depth, t_depth, inverse, counts


class Builder:
    def __init__(self, pool=True):
        self.g = []; self.pool = pool; self.free = []; self.next = 0; self.live = 0; self.peak = 0
    def persistent(self, k):
        ids = list(range(self.next, self.next + k)); self.next += k
        self.live += k; self.peak = max(self.peak, self.live); return ids
    def alloc(self):
        if self.pool and self.free: q = self.free.pop(0) if self.pool in ('fifo', 'phase') else self.free.pop()
        else: q = self.next; self.next += 1
        self.live += 1; self.peak = max(self.peak, self.live); return q
    def release(self, q):
        self.live -= 1
        if self.pool: self.free.append(q)
    def add(self, *g): self.g.append(g)


def anf_bit(M, k):
    """truth table of bit k of M_j over j = 2*b1 + b0 -> (c, cb0, cb1, cg) with value c ^ cb0 b0 ^ cb1 b1 ^ cg b0 b1."""
    t = [(M[j] >> k) & 1 for j in range(4)]
    return (t[0], t[0] ^ t[1], t[0] ^ t[2], t[0] ^ t[1] ^ t[2] ^ t[3])


def build_W(B, addr, sys, m, M, fan, dagger=False):
    b0, b1 = addr[0], addr[1]
    xs = addr[2:]                                   # MSB first
    Q = 1 << m
    for q in addr: B.add("h", q)
    start = len(B.g); allocated = []
    def A():
        q = B.alloc(); allocated.append(q); return q
    g = A(); B.add("and", b1, b0, g)
    srcs = {"b0": b0, "b1": b1, "g": g}
    copies = {s: [q] for s, q in srcs.items()}
    for s in srcs:
        while len(copies[s]) < fan:
            new = []
            for c in list(copies[s]):
                if len(copies[s]) + len(new) >= fan: break
                q = A(); B.add("cx", c, q); new.append(q)
            copies[s] += new
    leaves = []
    top_needed = any(v == Q for v in M)
    assert not (top_needed and all(v == Q for v in M))
    def mark(idx, bit):
        c, a0, a1, ag = anf_bit(M, bit)
        used = [("b0", a0), ("b1", a1), ("g", ag)]
        ctrl = [copies[s][idx % fan] for s, u in used if u]
        mk = A()
        for cq in ctrl: B.add("cx", cq, mk)
        if c: B.add("x", mk)
        return mk, ctrl, c
    if top_needed:
        # constant leaf x_m = 0: L = Mbit (x<M at that bit : 0 < Mbit), E = not Mbit
        mk, ctrl, c = mark(0, m)
        L = A(); B.add("cx", mk, L)
        E = mk                                       # E = not Mbit: flip in place
        B.add("x", E)
        leaves.append((E, L))
    for idx, x in enumerate(xs):
        bit = m - 1 - idx
        c, a0, a1, ag = anf_bit(M, bit)
        nonconst = bool(a0 or a1 or ag)
        if not nonconst:
            if c == 0:
                B.add("x", x); leaves.append((x, None))
            else:
                l = A(); B.add("cx", x, l); B.add("x", l); leaves.append((x, l))
        else:
            mk, ctrl, c = mark(idx + 1, bit)
            l = A()
            B.add("x", x); B.add("and", mk, x, l); B.add("x", x)
            B.add("cx", mk, x); B.add("x", x)
            if c: B.add("x", mk)
            for cq in ctrl[::-1]: B.add("cx", cq, mk)
            if B.pool != 'phase': B.release(mk); allocated.remove(mk)
            leaves.append((x, l))
    def split(items):
        n = len(items)
        if n == 1: return items[0]
        k = 1 << (math.ceil(math.log2(n)) - 1)
        return ("node", split(items[:k]), split(items[k:]))
    def comb(t, need_E):
        if t[0] != "node": return t
        hi = comb(t[1], True); lo = comb(t[2], need_E)
        (Eh, Lh), (El, Ll) = hi, lo
        E = None
        if need_E:
            E = A(); B.add("and", Eh, El, E)
        if Ll is None: L = Lh
        else:
            L = A(); B.add("and", Eh, Ll, L)
            if Lh is not None: B.add("cx", Lh, L)
        return (E, L)
    E, L = comb(split(leaves), False)
    fwd = B.g[start:]
    B.add("z", L)
    inv = {"and": "andd"}
    for gt in reversed(fwd):
        B.add(*((inv.get(gt[0], gt[0]),) + gt[1:]))
    for q in allocated: B.release(q)
    s = sys
    B.add("cx", b0, s); B.add("tdg" if not dagger else "t", s); B.add("cx", b0, s)
    B.add("t" if not dagger else "tdg", s)
    B.add("sdg" if not dagger else "s", b1); B.add("cz", b1, s)
    for q in addr: B.add("h", q)


def build_R0(B, addr):
    for q in addr: B.add("x", q)
    alloc = []; level = list(addr); start = len(B.g)
    while len(level) > 2:
        nxt = []
        for i in range(0, len(level) - 1, 2):
            q = B.alloc(); alloc.append(q); B.add("and", level[i], level[i + 1], q); nxt.append(q)
        if len(level) % 2: nxt.append(level[-1])
        level = nxt
    B.add("cz", level[0], level[1])
    for gt in reversed(B.g[start:-1]):
        if gt[0] == "and": B.add("andd", *gt[1:])
    for q in alloc: B.release(q)
    for q in addr: B.add("x", q)


def build(m, M, fan=1, pool=True, parts=3):
    B = Builder(pool)
    sys = B.persistent(1)[0]
    addr = B.persistent(m + 2)
    for i in range(parts):
        build_W(B, addr, sys, m, M, fan, dagger=(i == 1))
        if i < 2: build_R0(B, addr)
    return B, sys, addr


def metrics(m, M, fan, pool):
    B, _, _ = build(m, M, fan, pool)
    comp = compile_circ(B.g, "gidney")
    return dict(T=tcount(comp), Td=t_depth(comp), D=total_depth(comp), q=B.peak, qalloc=B.next, counts=counts(B.g))
