"""Simulators for wide-gate gate lists.
classical_all_inputs: bit-parallel (numpy bool arrays over all 2^m inputs) for X/CNOT/Toffoli/Fan-Out circuits.
sparse: sparse state-vector simulation with the wide gates added to redteam/circ.simulate (H, S, CZ, T ... delegated)."""
import math
import os
import random
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "redteam"))
import circ as rc  # noqa: E402


def classical_all_inputs(circ, nq, xs):
    """Run a reversible classical circuit on every assignment of the qubits xs (ancillas start 0).
    Returns a list of boolean arrays, one per qubit (length 2^len(xs))."""
    m = len(xs)
    N = 1 << m
    idx = np.arange(N)
    st = [np.zeros(N, dtype=bool) for _ in range(nq)]
    for j, q in enumerate(xs):
        st[q] = ((idx >> j) & 1).astype(bool)
    for g in circ:
        k = g[0]
        if k == "x":
            st[g[1]] = ~st[g[1]]
        elif k == "cx":
            st[g[2]] = st[g[2]] ^ st[g[1]]
        elif k in ("and", "andd", "ccx"):
            st[g[3]] = st[g[3]] ^ (st[g[1]] & st[g[2]])
        elif k == "mcx":
            v = np.ones(N, dtype=bool)
            for c in g[1]:
                v &= st[c]
            st[g[2]] = st[g[2]] ^ v
        elif k == "fan":
            for t in g[2]:
                st[t] = st[t] ^ st[g[1]]
        elif k == "par":
            for c in g[1]:
                st[g[2]] = st[g[2]] ^ st[c]
        elif k == "bar":
            pass
        else:
            raise ValueError(g)
    return st


def sparse(circ, init, rng=None, check=False):
    """Sparse simulation of a gate list containing mcx/fan plus anything rc.simulate understands."""
    st = dict(init)
    rng = rng or random.Random(0)
    chunk = []

    def flush(st):
        if chunk:
            st = rc.simulate(chunk, st, rng=rng, check=check)
            chunk.clear()
        return st

    for g in circ:
        if g[0] == "mcx":
            st = flush(st)
            mask = 0
            for c in g[1]:
                mask |= 1 << c
            tb = 1 << g[2]
            st = {(key ^ tb if key & mask == mask else key): a for key, a in st.items()}
        elif g[0] == "par":
            st = flush(st)
            sm = 0
            for c in g[1]:
                sm |= 1 << c
            tb = 1 << g[2]
            st = {(key ^ tb if bin(key & sm).count("1") & 1 else key): a for key, a in st.items()}
        elif g[0] == "fan":
            st = flush(st)
            sb = 1 << g[1]
            tm = 0
            for t in g[2]:
                tm |= 1 << t
            st = {(key ^ tm if key & sb else key): a for key, a in st.items()}
        else:
            chunk.append(g)
    return flush(st)
