"""Measure total (all-gate) depth of Toffoli / logical-AND gadgets by ASAP scheduling, after
checking each circuit numerically. Gate set H, S, T, Tdg, CNOT; every gate costs one layer.
"""
import numpy as np

I2 = np.eye(2); H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
T = np.diag([1, np.exp(1j*np.pi/4)]); Td = T.conj(); S = np.diag([1, 1j])

def apply(psi, n, g):
    kind, *w = g
    psi = psi.reshape([2]*n)
    if kind == "cx":
        c, t = w
        idx = [slice(None)]*n; idx[c] = 1
        sub = psi[tuple(idx)]
        ax = t if t < c else t-1
        psi[tuple(idx)] = np.flip(sub, axis=ax)
    else:
        M = {"H": H, "T": T, "Td": Td, "S": S}[kind]
        psi = np.moveaxis(np.tensordot(M, psi, axes=([1], [w[0]])), 0, w[0])
    return psi.reshape(-1)

def depth(circ, n):
    free = [0]*n; d = 0
    for g in circ:
        qs = g[1:]
        t = max(free[q] for q in qs) + 1
        for q in qs: free[q] = t
        d = max(d, t)
    return d

def tcount(circ): return sum(g[0] in ("T", "Td") for g in circ)

# Nielsen & Chuang Toffoli: controls 0,1; target 2
NC = [("H",2),("cx",1,2),("Td",2),("cx",0,2),("T",2),("cx",1,2),("Td",2),("cx",0,2),
      ("T",1),("T",2),("H",2),("cx",0,1),("T",0),("Td",1),("cx",0,1)]
# Gidney temporary AND: target starts |0>, becomes c0 AND c1
AND = [("H",2),("T",2),("cx",0,2),("cx",1,2),("cx",2,0),("cx",2,1),("Td",0),("Td",1),("T",2),
       ("cx",2,0),("cx",2,1),("H",2),("S",2)]

def check_toffoli(circ):
    for x in range(8):
        psi = np.zeros(8, complex); psi[x] = 1
        for g in circ: psi = apply(psi, 3, g)
        c0, c1, t = (x>>2)&1, (x>>1)&1, x&1
        y = (c0<<2)|(c1<<1)|(t ^ (c0&c1))
        if abs(abs(psi[y]) - 1) > 1e-9: return False
    return True

def check_and(circ):
    res = []
    for x in range(4):
        psi = np.zeros(8, complex); psi[x<<1] = 1       # controls = bits 2,1 ; target (wire 2, LSB) = 0
        for g in circ: psi = apply(psi, 3, g)
        c0, c1 = (x>>1)&1, x&1
        y = (c0<<2)|(c1<<1)|(c0&c1)
        res.append(psi[y])
    return np.round(res, 6)

print("NC Toffoli correct:", check_toffoli(NC), " depth", depth(NC,3), " T-count", tcount(NC))
print("AND amplitudes on correct output (want all of modulus 1; compare phases):", check_and(AND), " depth", depth(AND,3), " T-count", tcount(AND))
