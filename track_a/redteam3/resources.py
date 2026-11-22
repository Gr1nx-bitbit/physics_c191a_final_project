"""Independent gate-level resource count (T-count, T-depth, total depth with the measurement feed-forward dependency of E203,
qubits with a pool allocator) of the OAA circuit  W R0 W^dag R0 W  for
   * the FOUR-TYPE block (branch qubits b0,b1; one comparator; threshold bits = Boolean functions of (b0,b1))
   * the TWO-TYPE single comparator (E006) for comparison.
Built from scratch here; only the Gidney-AND gadget / ASAP scheduler of redteam/circ.py (my wave-1 tooling, unrelated to the prover's
compile/ package) are imported.

Conventions: AND = Gidney temporary AND (4 T, fresh |0> target; 'andd' = H, measure, classically controlled CZ (0 T)).
Every Clifford / T / measurement / feed-forward CZ = 1 layer.  fcz waits for the measurement of its qubit (E203).
"""
import sys, math, random
sys.path.insert(0, "../redteam")
from circ import compile_circ, schedule, expand_mu, tcount, counts, total_depth, t_depth

class Builder:
    def __init__(self, pool=True):
        self.g = []
        self.pool = pool
        self.free = []
        self.next = 0
        self.live = 0
        self.peak = 0
    def persistent(self, k):
        ids = list(range(self.next, self.next + k)); self.next += k
        self.live += k; self.peak = max(self.peak, self.live)
        return ids
    def alloc(self):
        if self.pool and self.free:
            q = self.free.pop()
        else:
            q = self.next; self.next += 1
        self.live += 1; self.peak = max(self.peak, self.live)
        return q
    def release(self, q):
        self.live -= 1
        if self.pool:
            self.free.append(q)
    def add(self, *g):
        self.g.append(g)

def anf(rng, mode):
    """Boolean function of (b1,b0): coefficients (c, a, b, d): M = c ^ a b1 ^ b b0 ^ d b1 b0."""
    if mode == "worst":
        return (rng.randint(0, 1), 1, 1, 1)         # needs b0, b1 and g (and a nonconstant leaf)
    return tuple(rng.randint(0, 1) for _ in range(4))

def build_W(B, addr, sys, nm, kinds, fan, dagger=False, rng=None, mode="random"):
    """One W = H SELECT H.   kinds = 4 or 2.  addr = [b0,(b1),x_{m-1}..x_0] persistent ids."""
    m = nm
    betas = addr[:(2 if kinds == 4 else 1)]
    xs = addr[len(betas):]                           # xs[0] = MSB ... xs[-1] = LSB
    for q in addr:
        B.add("h", q)
    # ---- compute stage ---------------------------------------------------------------------------------------------------------
    forward = []            # we collect ('alloc'/gates) by emitting into B and remembering the slice
    start = len(B.g)
    allocated = []
    def A():
        q = B.alloc(); allocated.append(q); return q
    # g = b1 AND b0
    srcs = list(betas)
    if kinds == 4:
        gq = A(); B.add("and", betas[1], betas[0], gq); srcs = srcs + [gq]
    # fan-out copies of every source: copies[s][i]
    copies = {s: [s] for s in srcs}
    for s in srcs:
        while len(copies[s]) < fan:
            new = []
            for c in list(copies[s]):
                if len(copies[s]) + len(new) >= fan: break
                q = A(); B.add("cx", c, q); new.append(q)
            copies[s] += new
    # leaves
    leaves = []                                      # (E qubit or None, L qubit or None) from MSB to LSB
    for idx, x in enumerate(xs):
        coef = anf(rng, mode) if kinds == 4 else (rng.randint(0, 1), 1 if mode == "worst" else rng.randint(0, 1))
        if kinds == 4:
            c, a, b, d = coef; used = [(a, srcs[1]), (b, srcs[0]), (d, srcs[2])]
        else:
            c, a = coef; used = [(a, srcs[0])]
        nonconst = any(u for u, _ in used)
        cp = idx % fan
        if not nonconst:
            if c == 0:
                B.add("x", x); leaves.append((x, None))          # E = not x ; L = 0
            else:
                l = A(); B.add("cx", x, l); B.add("x", l); leaves.append((x, l))   # E = x ; L = not x
        else:
            mk = A()
            ctrl = [copies[s][cp] for u, s in used if u]
            for cq in ctrl: B.add("cx", cq, mk)
            if c: B.add("x", mk)
            l = A()
            B.add("x", x); B.add("and", mk, x, l); B.add("x", x)        # L = M and not x
            B.add("cx", mk, x); B.add("x", x)                            # x <- E = not (x xor M)
            if c: B.add("x", mk)
            for cq in ctrl[::-1]: B.add("cx", cq, mk)
            B.release(mk); allocated.remove(mk)
            leaves.append((x, l))
    # tree
    def split(items):
        n = len(items)
        if n == 1: return items[0]
        k = 1 << (math.ceil(math.log2(n)) - 1)
        return ("node", split(items[:k]), split(items[k:]))
    root = split(leaves)
    # NOTE: comb handles need_E for lo child recursively (hi children always need E)
    def comb2(t, need_E):
        if t[0] != "node":
            return t
        hi = comb2(t[1], True)
        lo = comb2(t[2], need_E)
        (Eh, Lh), (El, Ll) = hi, lo
        E = None
        if need_E:
            E = A(); B.add("and", Eh, El, E)
        if Ll is None:
            L = Lh
        else:
            L = A(); B.add("and", Eh, Ll, L)
            if Lh is not None: B.add("cx", Lh, L)
        return (E, L)
    E, L = comb2(root, False)
    fwd = B.g[start:]
    B.add("z", L)
    # ---- uncompute (reverse; 'and' -> 'andd' ; cx onto fresh -> same) -------------------------------------------------------------
    inv = {"and": "andd"}
    for g in reversed(fwd):
        B.add(*((inv.get(g[0], g[0]),) + g[1:]))
    for q in allocated:
        B.release(q)
    # ---- controlled phases (can overlap the comparator) ------------------------------------------------------------------------------
    s = sys
    ph_t, ph_s = ("tdg", "t") if not dagger else ("t", "tdg")
    # SELECT phase = U_beta:  b0: T^dag(b0) CS(b0,sys) = T(sys) T^dag(b0^sys)  (up to the ordering);  b1: S^dag(b1) CZ(b1,sys)
    if kinds == 4:
        b0, b1 = betas
        B.add("cx", b0, s)
        B.add(ph_t, s)                  # T^{-+}(b0 xor sys)
        B.add("cx", b0, s)
        B.add("t" if ph_t == "tdg" else "tdg", s)       # T(sys) (inverse for dagger)
        B.add("sdg" if not dagger else "s", b1)
        B.add("cz", b1, s)
    else:
        b = betas[0]
        B.add("sdg" if not dagger else "s", b)
        B.add("cz", b, s)
    for q in addr:
        B.add("h", q)

def build_R0(B, addr):
    for q in addr: B.add("x", q)
    alloc = []
    level = list(addr)
    start = len(B.g)
    while len(level) > 2:
        nxt = []
        for i in range(0, len(level) - 1, 2):
            q = B.alloc(); alloc.append(q); B.add("and", level[i], level[i + 1], q); nxt.append(q)
        if len(level) % 2: nxt.append(level[-1])
        level = nxt
    B.add("cz", level[0], level[1])
    for g in reversed(B.g[start:-1]):
        if g[0] == "and": B.add("andd", *g[1:])
    for q in alloc: B.release(q)
    for q in addr: B.add("x", q)

def build(m, kinds, fan=1, pool=True, seed=0, mode="random"):
    rng = random.Random(seed)
    B = Builder(pool)
    sys = B.persistent(1)[0]
    addr = B.persistent(m + (2 if kinds == 4 else 1))
    for i in range(3):
        build_W(B, addr, sys, m, kinds, fan, dagger=(i == 1), rng=rng, mode=mode)
        if i < 2:
            build_R0(B, addr)
    return B

def report(m, kinds, fan, pool, mode, seed=0):
    B = build(m, kinds, fan, pool, seed, mode)
    comp = compile_circ(B.g, "gidney")
    T = tcount(comp)
    td = t_depth(comp)
    D = total_depth(comp)
    # no-feed-forward depth for reference: schedule where fcz does not wait for measurement
    return dict(T=T, qubits=B.peak, tdepth=td, depth=D)

if __name__ == "__main__":
    for (m, kinds) in ((19, 4), (35, 2), (35, 4), (19, 2)):
        for mode in ("worst", "random"):
            for fan in (1, 4, m):
                for pool in (True, False):
                    r = report(m, kinds, fan, pool, mode)
                    print(f"m={m:2d} kinds={kinds} thresholds={mode:6s} fanout copies={fan:2d} pool={pool!s:5s}: T={r['T']:5d}  T-depth={r['tdepth']:3d}  depth(FF)={r['depth']:4d}  peak qubits={r['qubits']}")
