"""Compiler core: qubit pool, inversion of IR lists, comparator trees (Lemma 3 / single-comparator leaf),
multi-controlled-Z reflection.  All gate lists are in the high-level IR of gates.py.
"""
import math

_INV = {"h": "h", "x": "x", "z": "z", "s": "sdg", "sdg": "s", "t": "tdg", "tdg": "t", "cx": "cx", "cz": "cz",
        "ccx": "ccx", "and": "andm", "andm": "and", "andu": "and"}


def inv(circ):
    return [(_INV[g[0]],) + g[1:] for g in reversed(circ)]


class Pool:
    """Qubit allocator.  Freed qubits must be back in |0>.  `n` is the number of distinct qubits ever used."""

    def __init__(self, first_free):
        self.n = first_free
        self.free = []

    def alloc(self):
        if self.free:
            return self.free.pop(0)
        self.n += 1
        return self.n - 1

    def release(self, qs):
        self.free.extend(qs)


class Cfg:
    """Compiler options.  toff: 'std7' (every Toffoli = NC 7T) or 'gidney' (AND gadget + measurement uncompute)."""

    def __init__(self, toff="gidney", fast_merge=True, prune_spine=True, fanout="tree", cz_last=False,
                 drop_e0=True, reuse=True):
        self.toff, self.fast_merge, self.prune_spine = toff, fast_merge, prune_spine
        self.fanout, self.cz_last, self.drop_e0, self.reuse = fanout, cz_last, drop_e0, reuse

    def AND(self, a, b, t):
        return ("ccx", a, b, t) if self.toff == "std7" else ("and", a, b, t)


def fanout_copies(P, src, k):
    """CNOT doubling tree producing k copies of qubit src.  Returns (gates, copies)."""
    holders, copies, gates = [src], [], []
    while len(copies) < k:
        new = []
        for h in list(holders):
            if len(copies) + len(new) >= k:
                break
            c = P.alloc()
            gates.append(("cx", h, c))
            new.append(c)
        holders += new
        copies += new
    return gates, copies


def comparator_tree(P, cfg, xs, A, B=None, beta=None):
    """Forward (compute) gates of the clean-comparator tree for f = [int(x) < M] with M = A, or with
    M = A (beta=0) / B (beta=1) when B is given (beta-controlled leaves).  Requires 0 <= A, B < 2^m.
    Returns (fwd, root, ws) where root is the qubit holding f (None if f is the constant 0) and ws all
    workspace qubits to release after the inverse has been applied."""
    m = len(xs)
    fwd, ws = [], []

    def new():
        q = P.alloc()
        ws.append(q)
        return q

    leaf_d = []
    if B is not None:
        leaf_d = [j for j in range(m) if ((A >> j) & 1) != ((B >> j) & 1)]
    bc = {}
    if leaf_d:
        if cfg.fanout == "tree":
            g, cs = fanout_copies_ws(P, beta, len(leaf_d), ws)
            fwd += g
            bc = dict(zip(leaf_d, cs))
        else:
            bc = {j: beta for j in leaf_d}
    ell = max(1, math.ceil(math.log2(m))) if m > 1 else 0
    width = 2 ** ell if m > 1 else 1
    level = []
    for j in range(width):
        if j >= m:
            level.append(("one", None))
            continue
        Aj = (A >> j) & 1
        Bj = ((B >> j) & 1) if B is not None else Aj
        d = Aj ^ Bj
        need_e = (not cfg.prune_spine) or j != 0
        e = None
        if need_e:
            e = new()
            fwd.append(("cx", xs[j], e))
            if not Aj:
                fwd.append(("x", e))
            if d:
                fwd.append(("cx", bc[j], e))
        if not d:
            if Aj:
                l = new()
                fwd += [("cx", xs[j], l), ("x", l)]
            else:
                l = None
        else:
            l = new()
            b = bc[j]
            pre = [("x", xs[j])] + ([("x", b)] if Aj else [])
            fwd += pre + [cfg.AND(b, xs[j], l)] + pre[::-1]
        level.append((e, l))
    lvl = 0
    while len(level) > 1:
        lvl += 1
        nxt = []
        for k in range(0, len(level), 2):
            (elo, llo), (ehi, lhi) = level[k], level[k + 1]
            jp = k // 2
            need_e = (not cfg.prune_spine) or jp != 0
            # parent E
            e = None
            if need_e:
                if ehi == "one":
                    e = elo
                else:
                    e = new()
            # parent L
            l = None
            if llo is None:
                l = lhi
            elif ehi == "one":
                l = llo
            else:
                l = new()
            # emit with optional copy of ehi so the two ANDs share a layer
            ehi_for_l = ehi
            if (cfg.fast_merge and need_e and ehi != "one" and llo is not None):
                c = new()
                fwd.append(("cx", ehi, c))
                ehi_for_l = c
            if need_e and ehi != "one":
                fwd.append(cfg.AND(ehi, elo, e))
            if llo is not None:
                if ehi != "one":
                    fwd.append(cfg.AND(ehi_for_l, llo, l))
                    if lhi is not None:
                        fwd.append(("cx", lhi, l))
            nxt.append((e, l))
        level = nxt
    root = level[0][1]
    return fwd, root, ws


def fanout_copies_ws(P, src, k, ws):
    g, cs = fanout_copies(P, src, k)
    ws.extend(cs)
    return g, cs


def multi_cz(P, cfg, qs):
    """Phase -1 on |1...1> of qs via a balanced AND tree (root Z, or final CZ if cfg.cz_last)."""
    qs = list(qs)
    if len(qs) == 1:
        return [("z", qs[0])]
    fwd, ws, level = [], [], list(qs)
    while len(level) > (2 if cfg.cz_last else 1):
        nxt = []
        for k in range(0, len(level) - 1, 2):
            t = P.alloc(); ws.append(t)
            fwd.append(cfg.AND(level[k], level[k + 1], t))
            nxt.append(t)
        if len(level) % 2:
            nxt.append(level[-1])
        level = nxt
    mid = [("z", level[0])] if len(level) == 1 else [("cz", level[0], level[1])]
    P.release(ws)
    return fwd + mid + inv(fwd)


def reflect0(P, cfg, qs):
    """I - 2|0..0><0..0| on qs."""
    xs = [("x", q) for q in qs]
    return xs + multi_cz(P, cfg, qs) + xs
