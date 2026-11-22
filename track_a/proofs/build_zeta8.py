"""Compile the FOUR-TYPE (Z[omega]) single-comparator Rz circuit to Clifford+T (imports compile/ read-only).

  address = (beta1, beta0, x_{m-1..0}),  j = 2 beta1 + beta0,  threshold M_j in [0, Q],
  f(beta, x) = [int(x) < M_j],   SELECT = Z_f * Sdg_{beta1} * Tdg_{beta0} * CZ(beta1, sys) * CS(beta0, sys)
  (CS = controlled-S built from 3 T gates) so that SELECT|j,x,.> = (-1)^f * diag(omega^-j, omega^j) on sys, omega = e^{i pi/4}.
  W = H_A Tree^dag SELECT Tree H_A,  Amp(W) = W R0 W^dag R0 W   (same OAA step as the paper).
Leaf of bit i: the four threshold bits (M_0..M_3)_i form a truth table in (beta1, beta0); M_i(beta) = c0 + c1 b1 + c2 b0 + c3 b1 b0 (GF(2) ANF).
  m_i := M_i(beta)  (CNOTs from beta copies, plus one shared AND w = b1 b0),  l_i = AND(m_i, not x_i),  e_i = not (x_i xor m_i) (in place on m_i).
Qubit layout: sys = 0, beta1 = 1, beta0 = 2, x_i = 3 + i.
"""
import os
import sys
import math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "compile"))
from core import Pool, Cfg, inv, reflect0, fanout_copies_ws


def anf(table):
    t00, t01, t10, t11 = table      # index = 2*b1 + b0 ; table[j] = bit of M_j
    return t00, t00 ^ t10, t00 ^ t01, t00 ^ t01 ^ t10 ^ t11     # c0, c1 (b1), c2 (b0), c3 (b1 b0)


def comparator_tree4(P, cfg, xs, Ms, b1, b0):
    m = len(xs)
    fwd, ws = [], []

    def new():
        q = P.alloc()
        ws.append(q)
        return q

    tabs = [tuple((Ms[j] >> i) & 1 for j in range(4)) for i in range(m)]
    cs = [anf(t) for t in tabs]
    # fan-out copies of b1, b0, w
    n1 = sum(1 for c in cs if c[1]); n0 = sum(1 for c in cs if c[2]); nw = sum(1 for c in cs if c[3])
    src = {}
    if nw:
        w = new()
        fwd.append(cfg.AND(b1, b0, w))
        src['w'] = w
    src['b1'], src['b0'] = b1, b0
    pools = {}
    for key, k in (("b1", n1), ("b0", n0), ("w", nw)):
        if k == 0:
            pools[key] = []
        elif cfg.fanout == "tree":
            g, cp = fanout_copies_ws(P, src[key], k, ws)
            fwd += g
            pools[key] = cp
        else:
            pools[key] = [src[key]] * k
    ell = max(1, math.ceil(math.log2(m))) if m > 1 else 0
    width = 2 ** ell if m > 1 else 1
    level = []
    for i in range(width):
        if i >= m:
            level.append(("one", None))
            continue
        c0, c1, c2, c3 = cs[i]
        variable = bool(c1 or c2 or c3)
        need_e = (not cfg.prune_spine) or i != 0
        if not variable:
            # constant threshold bit c0, as in the plain comparator
            e = None
            if need_e:
                e = new()
                fwd.append(("cx", xs[i], e))
                if not c0:
                    fwd.append(("x", e))
            if c0:
                l = new()
                fwd += [("cx", xs[i], l), ("x", l)]
            else:
                l = None
            level.append((e, l))
            continue
        mq = new()
        if c0:
            fwd.append(("x", mq))
        if c1:
            fwd.append(("cx", pools["b1"].pop(), mq))
        if c2:
            fwd.append(("cx", pools["b0"].pop(), mq))
        if c3:
            fwd.append(("cx", pools["w"].pop(), mq))
        l = new()
        fwd += [("x", xs[i]), cfg.AND(mq, xs[i], l), ("x", xs[i])]
        e = None
        if need_e:
            fwd += [("cx", xs[i], mq), ("x", mq)]
            e = mq                       # e_i = not (x_i xor m_i)
        else:
            # spine pruned: m_i must still be uncomputed by the inverse; keep it as workspace, it is inverted automatically
            pass
        level.append((e, l))
    while len(level) > 1:
        nxt = []
        for k in range(0, len(level), 2):
            (elo, llo), (ehi, lhi) = level[k], level[k + 1]
            jp = k // 2
            need_e = (not cfg.prune_spine) or jp != 0
            e = None
            if need_e:
                e = elo if ehi == "one" else new()
            l = None
            if llo is None:
                l = lhi
            elif ehi == "one":
                l = llo
            else:
                l = new()
            ehi_for_l = ehi
            if cfg.fast_merge and need_e and ehi != "one" and llo is not None:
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
    return fwd, level[0][1], ws


def build_zeta8(m, Ms, cfg=None):
    """Ms = [M_0, M_1, M_2, M_3] integer thresholds in [0, Q]."""
    cfg = cfg or Cfg()
    Q = 2 ** m
    assert len(Ms) == 4 and all(0 <= v <= Q for v in Ms)
    sys_, b1, b0 = 0, 1, 2
    xs = [3 + i for i in range(m)]
    P = Pool(3 + m)
    addr = [b1, b0] + xs
    Mt = [0 if v == Q else v for v in Ms]
    fwd, root, ws = comparator_tree4(P, cfg, xs, Mt, b1, b0)
    sel = []
    if root is not None:
        sel.append(("z", root))
    # beta-controlled Rz(j pi/2) = diag(omega^-j, omega^j)
    sel += [("sdg", b1), ("tdg", b0), ("cz", b1, sys_)]
    sel += [("t", b0), ("t", sys_), ("cx", b0, sys_), ("tdg", sys_), ("cx", b0, sys_)]     # controlled-S(b0 -> sys)
    for j, v in enumerate(Ms):
        if v == Q:      # f == 1 on branch j: sign flip on beta == j
            bits = [(b1, (j >> 1) & 1), (b0, j & 1)]
            xs_ = [("x", q) for q, bit in bits if not bit]
            sel += xs_ + [("cz", b1, b0)] + xs_
    hs = [("h", q) for q in addr]
    W = hs + fwd + sel + inv(fwd) + hs
    P.release(ws)
    Wd = inv(W)
    R0 = reflect0(P, cfg, addr)
    circ = W + R0 + Wd + R0 + W
    return dict(circ=circ, W=W, R0=R0, nq=P.n, data=[sys_, b1, b0] + xs, sys=sys_, addr=addr, m=m, Ms=list(Ms))
