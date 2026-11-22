"""Independent gate-level builder, compiler, simulator and ASAP scheduler for the Vasconcelos Rz circuit.

Written by the red-team verifier WITHOUT using resource_model.py. Everything is an explicit gate list on
numbered qubits.  Abstract gate kinds:
  x z s sdg h t tdg          one qubit
  cx cz                      two qubit
  ccx c0 c1 t                Toffoli onto any target
  and c0 c1 t                Toffoli onto a FRESH |0> target (the simulator asserts t == 0 on every branch)
  andd c0 c1 t               inverse of 'and' (target must equal c0&c1; the simulator asserts it)
Compile styles for ccx/and/andd:  'nc' (Nielsen-Chuang, 7T), 'amm' (7T, T-depth 3, derived here),
  'gidney' (and = Gidney temporary-AND gadget, 4T; andd = H, measure, classically controlled CZ).
"""
import itertools
import math
import random
from collections import deque

import numpy as np

INV = {"s": "sdg", "sdg": "s", "t": "tdg", "tdg": "t", "and": "andd", "andd": "and", "mu": "and"}


def inverse(circ):
    return [(INV.get(g[0], g[0]),) + tuple(g[1:]) for g in reversed(circ)]


# ----------------------------------------------------------------------------------------------
# Toffoli compilations
# ----------------------------------------------------------------------------------------------
def nc_toffoli(a, b, t):
    return [("h", t), ("cx", b, t), ("tdg", t), ("cx", a, t), ("t", t), ("cx", b, t), ("tdg", t), ("cx", a, t),
            ("t", b), ("t", t), ("h", t), ("cx", a, b), ("t", a), ("tdg", b), ("cx", a, b)]


def gidney_and(a, b, t):
    return [("h", t), ("t", t), ("cx", a, t), ("cx", b, t), ("cx", t, a), ("cx", t, b), ("tdg", a), ("tdg", b),
            ("t", t), ("cx", t, a), ("cx", t, b), ("h", t), ("s", t)]


def _bfs_cnot_paths():
    """Shortest CNOT sequences between any two invertible 3x3 GF(2) matrices (rows = wire contents)."""
    start = (1, 2, 4)  # wire i holds parity bitmask: a=1, b=2, t=4
    dist, prev = {start: 0}, {}
    dq = deque([start])
    while dq:
        s = dq.popleft()
        for c in range(3):
            for tg in range(3):
                if c != tg:
                    n = list(s)
                    n[tg] ^= n[c]
                    n = tuple(n)
                    if n not in dist:
                        dist[n] = dist[s] + 1
                        prev[n] = (s, (c, tg))
                        dq.append(n)
    return dist, prev


def _path(prev, s):
    out = []
    while s in prev:
        s, mv = prev[s]
        out.append(mv)
    return out[::-1]


def amm_toffoli(a, b, t):
    tpl = _amm_template()
    mp = {0: a, 1: b, 2: t}
    return [(g[0],) + tuple(mp[q] for q in g[1:]) for g in tpl]


_AMM = None


def _amm_template():
    global _AMM
    if _AMM is None:
        _AMM = _amm_build(0, 1, 2)
    return _AMM


def _amm_build(a, b, t):
    """Toffoli = H_t CCZ H_t with CCZ phase polynomial a+b+t-(a^b)-(a^t)-(b^t)+(a^b^t) (units of pi/4),
    scheduled in three T layers {a,b,t},{a^b,b^t,a^b^t},{a^t}; CNOT networks found by BFS."""
    dist, prev = _bfs_cnot_paths()
    wires = [a, b, t]
    layers = [[(1, +1), (2, +1), (4, +1)],
              [(3, -1), (6, -1), (7, +1)],
              [(5, -1)]]
    # Current matrix state, start identity.
    cur = (1, 2, 4)
    circ = [("h", t)]

    def goto(cur, goal):
        # BFS from cur to goal (matrix space): recompute by walking via composition of moves
        dq = deque([cur]); seen = {cur: None}
        while dq:
            s = dq.popleft()
            if s == goal:
                break
            for c in range(3):
                for tg in range(3):
                    if c != tg:
                        n = list(s); n[tg] ^= n[c]; n = tuple(n)
                        if n not in seen:
                            seen[n] = (s, (c, tg)); dq.append(n)
        mv = []
        s = goal
        while seen[s] is not None:
            s, m_ = seen[s]; mv.append(m_)
        return mv[::-1]

    for layer in layers:
        parities = [p for p, _ in layer]
        best = None
        for perm in itertools.permutations(range(3), len(parities)):
            # place the parities on distinct wires `perm`; remaining wires: choose to keep any valid completion
            for rest in itertools.product(range(1, 8), repeat=3 - len(parities)):
                goal = [None] * 3
                for p, w in zip(parities, perm):
                    goal[w] = p
                free_w = [w for w in range(3) if goal[w] is None]
                for w, r in zip(free_w, rest):
                    goal[w] = r
                goal = tuple(goal)
                if goal not in dist:
                    continue
                mv = goto(cur, goal)
                if best is None or len(mv) < len(best[0]):
                    best = (mv, goal, perm)
        mv, goal, perm = best
        for c, tg in mv:
            circ.append(("cx", wires[c], wires[tg]))
        cur = goal
        for (p, sign), w in zip(layer, perm):
            circ.append(("t" if sign > 0 else "tdg", wires[w]))
    for c, tg in goto(cur, (1, 2, 4)):
        circ.append(("cx", wires[c], wires[tg]))
    circ.append(("h", t))
    return circ


def compile_circ(circ, style):
    """Abstract -> Clifford+T (plus 'mu' = measurement-based uncompute for style gidney)."""
    out = []
    for g in circ:
        k = g[0]
        if k in ("ccx", "and", "andd"):
            if style == "gidney" and k == "and":
                out += gidney_and(*g[1:])
            elif style == "gidney" and k == "andd":
                out.append(("mu",) + tuple(g[1:]))
            elif style == "nc":
                out += nc_toffoli(*g[1:])
            elif style == "amm":
                out += amm_toffoli(*g[1:])
            elif style == "gidney":   # ccx with non-fresh target under gidney style -> use amm Toffoli
                out += amm_toffoli(*g[1:])
            else:
                raise ValueError(style)
        else:
            out.append(g)
    return out


# ----------------------------------------------------------------------------------------------
# Sparse simulator
# ----------------------------------------------------------------------------------------------
SQ = 1 / math.sqrt(2)
PH = {"z": {1: -1}, "s": {1: 1j}, "sdg": {1: -1j}, "t": {1: np.exp(1j * np.pi / 4)}, "tdg": {1: np.exp(-1j * np.pi / 4)}}


def simulate(circ, init, rng=None, check=True, eps=1e-13):
    """Sparse state-vector simulation. init: dict{bitmask: amp}. Returns final dict.
    'and'/'andd' are executed classically with assertions (fresh target / correct value)."""
    rng = rng or random.Random(0)
    st = dict(init)
    for g in circ:
        k = g[0]
        if k == "x":
            b = 1 << g[1]
            st = {key ^ b: a for key, a in st.items()}
        elif k == "cx":
            cb, tb = 1 << g[1], 1 << g[2]
            st = {(key ^ tb if key & cb else key): a for key, a in st.items()}
        elif k == "cz":
            m = (1 << g[1]) | (1 << g[2])
            st = {key: (-a if key & m == m else a) for key, a in st.items()}
        elif k in PH:
            b = 1 << g[1]
            f = PH[k][1]
            st = {key: (a * f if key & b else a) for key, a in st.items()}
        elif k == "h":
            b = 1 << g[1]
            new = {}
            for key, a in st.items():
                k0 = key & ~b
                if key & b:
                    new[k0] = new.get(k0, 0) + a * SQ
                    new[k0 | b] = new.get(k0 | b, 0) - a * SQ
                else:
                    new[k0] = new.get(k0, 0) + a * SQ
                    new[k0 | b] = new.get(k0 | b, 0) + a * SQ
            st = {key: a for key, a in new.items() if abs(a) > eps}
        elif k in ("ccx", "and", "andd"):
            c0, c1, t = (1 << q for q in g[1:])
            new = {}
            for key, a in st.items():
                v = bool(key & c0) and bool(key & c1)
                if check and k == "and":
                    assert not key & t, f"'and' target not fresh: {g}"
                if check and k == "andd":
                    assert bool(key & t) == v, f"'andd' target != AND of controls: {g}"
                new[key ^ t if v else key] = a
            st = new
        elif k == "bar":
            pass
        elif k == "mu":
            c0, c1, t = g[1:]
            tb = 1 << t
            res = []
            for r in (0, 1):
                d = {}
                for key, a in st.items():
                    k0 = key & ~tb
                    val = a * SQ * (-1 if (r and key & tb) else 1)
                    d[k0] = d.get(k0, 0) + val
                res.append(d)
            p = [sum(abs(a) ** 2 for a in d.values()) for d in res]
            r = 0 if rng.random() < p[0] / (p[0] + p[1]) else 1
            d = res[r]
            nrm = math.sqrt(p[r])
            m = (1 << c0) | (1 << c1)
            st = {}
            for key, a in d.items():
                a = a / nrm
                if r and key & m == m:
                    a = -a
                if abs(a) > eps:
                    st[key] = a
        else:
            raise ValueError(g)
    return st


# ----------------------------------------------------------------------------------------------
# ASAP scheduling
# ----------------------------------------------------------------------------------------------
def expand_mu(circ):
    out = []
    for g in circ:
        if g[0] == "mu":
            out += [("h", g[3]), ("meas", g[3]), ("fcz", g[1], g[2], g[3])]
        else:
            out.append(g)
    return out


def schedule(circ, weight):
    """ASAP; weight(g) in {0,1} is the time the gate occupies. Returns longest path length.
    'fcz' (feed-forward CZ) waits on its measured qubit but does not occupy it."""
    free = {}
    depth = 0
    for g in expand_mu(circ):
        k = g[0]
        w = weight(g)
        if k == "bar":      # synchronisation barrier on the listed qubits (no cost)
            t0 = max([free.get(q, 0) for q in g[1:]] + [0])
            for q in g[1:]:
                free[q] = t0
            continue
        if k == "fcz":
            qs, wait = g[1:3], g[3:4]
        else:
            qs, wait = g[1:], ()
        t0 = max([free.get(q, 0) for q in list(qs) + list(wait)] + [0]) + w
        for q in qs:
            free[q] = t0
        depth = max(depth, t0)
    return depth


def total_depth(circ, w_meas=1):
    """Every gate = 1 layer; the mid-circuit measurement costs w_meas layers (feed-forward latency)."""
    return schedule(circ, lambda g: w_meas if g[0] == "meas" else 1)


def compile_nohoist(circ):
    """Gidney compile, but the fresh-target T|+> preparation is NOT allowed to run ahead of the controls."""
    out = []
    for g in circ:
        if g[0] == "and":
            out.append(("bar", g[1], g[2], g[3]))
        out += compile_circ([g], "gidney")
    return out


def t_depth(circ):
    return schedule(circ, lambda g: 1 if g[0] in ("t", "tdg") else 0)


def toffoli_depth(circ):
    """Depth counting only abstract Toffoli-type gates (and, andd, ccx)."""
    return schedule(circ, lambda g: 1 if g[0] in ("and", "andd", "ccx") else 0)


def counts(circ):
    c = {}
    for g in circ:
        c[g[0]] = c.get(g[0], 0) + 1
    return c


def tcount(circ):
    return sum(1 for g in circ if g[0] in ("t", "tdg"))
