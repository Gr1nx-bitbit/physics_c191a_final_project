"""Compile the paper's Thm 8 circuit (3 comparators, one-hot interval bits, SELECT = Z_e1 Sdg_e2 CZ_e2s S_e3 CZ_e3s).
Variants (how the three threshold comparators are scheduled):
  seq      three clean comparators one after the other on a shared workspace (the paper's text)
  par      three comparators on three disjoint workspaces (run in parallel), roots copied to t_j, trees uncomputed
  persist  three trees stay alive across SELECT, interval bits are built from the tree roots (no copies)
Layout: sys = 0, x_j = 1 + j, workspace/ancillae from 1 + m on.  Constant thresholds (M = 0 or Q) are folded.
"""
from core import Pool, Cfg, comparator_tree, inv, reflect0


def build_paper(m, ns, cfg=None, variant="seq"):
    cfg = cfg or Cfg()
    Q = 2 ** m
    assert sum(ns) == Q
    Ms = [ns[0], ns[0] + ns[1], ns[0] + ns[1] + ns[2]]
    sys_ = 0
    xs = [1 + j for j in range(m)]
    P = Pool(1 + m)
    src = []          # per threshold: ('q', qubit) | ('c', 0/1)
    L, held = [], []
    ts = []
    for M in Ms:
        if 0 < M < Q and variant in ("seq", "par"):
            ts.append(P.alloc())
        else:
            ts.append(None)
    trees = []
    for j, M in enumerate(Ms):
        if M == 0:
            src.append(("c", 0)); continue
        if M == Q:
            src.append(("c", 1)); continue
        fwd, root, ws = comparator_tree(P, cfg, xs, M)
        if variant == "seq":
            L += fwd + [("cx", root, ts[j])] + inv(fwd)
            P.release(ws)
            src.append(("q", ts[j]))
        elif variant == "par":
            trees.append((fwd, root, ws, j))
            src.append(("q", ts[j]))
        else:
            L += fwd
            held += ws
            src.append(("q", root) if root is not None else ("c", 0))
    if variant == "par":
        L += [g for fwd, root, ws, j in trees for g in fwd]
        L += [("cx", root, ts[j]) for fwd, root, ws, j in trees]
        L += [g for fwd, root, ws, j in trees for g in inv(fwd)]
        P.release([q for fwd, root, ws, j in trees for q in ws])
    # interval bits e0 = t0, e1 = t1^t0, e2 = t2^t1, e3 = 1^t2
    comps = [[(0, src[0])], [(1, src[1]), (1, src[0])], [(2, src[2]), (2, src[1])], [(3, src[2])]]
    e = {}
    for k, parts in enumerate(comps):
        if k == 0 and cfg.drop_e0:
            continue
        q = P.alloc(); e[k] = q
        for _, s in parts:
            if s[0] == "q":
                L.append(("cx", s[1], q))
            elif s[1] == 1:
                L.append(("x", q))
        if k == 3:
            L.append(("x", q))
    sel = [("z", e[1]), ("sdg", e[2]), ("cz", e[2], sys_), ("s", e[3]), ("cz", e[3], sys_)]
    hs = [("h", q) for q in xs]
    W = hs + L + sel + inv(L) + hs
    P.release(held)
    Wd = inv(W)
    R0 = reflect0(P, cfg, xs)
    circ = W + R0 + Wd + R0 + W
    return dict(circ=circ, W=W, R0=R0, nq=P.n, data=[sys_] + xs, sys=sys_, addr=xs, m=m, ns=ns)
