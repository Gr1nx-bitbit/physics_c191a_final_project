"""Compile the one-comparator circuit of track_a/single_comparator.py:
   Amp(W) = W R0 W^dag R0 W,   W = H_A  Tree^dag SELECT Tree  H_A,   SELECT = Z_f Sdg_beta CZ_{beta,sys}
(f is read off the tree root by a Z: phase kickback, no output qubit, tree stays alive across SELECT).
Qubit layout: sys = 0, beta = 1, x_j = 2 + j (j = 0 is the LSB), workspace from 2 + m on.
"""
from core import Pool, Cfg, comparator_tree, inv, reflect0


def build_one(m, A, B, cfg=None):
    cfg = cfg or Cfg()
    Q = 2 ** m
    assert 0 <= A <= Q and 0 <= B <= Q
    sys_, beta = 0, 1
    xs = [2 + j for j in range(m)]
    P = Pool(2 + m)
    addr = [beta] + xs
    # thresholds equal to Q: f is constant 1 on that branch -> Clifford sign flip, tree uses threshold 0
    A_t, B_t = (0 if A == Q else A), (0 if B == Q else B)
    fwd, root, ws = comparator_tree(P, cfg, xs, A_t, B_t, beta)
    sel = []
    if root is not None:
        sel.append(("z", root))
    sel += [("sdg", beta), ("cz", beta, sys_)]
    if A == Q:
        sel += [("x", beta), ("z", beta), ("x", beta)]
    if B == Q:
        sel += [("z", beta)]
    hs = [("h", q) for q in addr]
    W = hs + fwd + sel + inv(fwd) + hs
    P.release(ws)
    Wd = inv(W)
    R0 = reflect0(P, cfg, addr)
    circ = W + R0 + Wd + R0 + W
    return dict(circ=circ, W=W, R0=R0, nq=P.n, data=[sys_, beta] + xs, sys=sys_, addr=addr, m=m, A=A, B=B)
