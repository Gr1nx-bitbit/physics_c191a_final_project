"""Depth-3 exhaustive-ish count over {H,T,CNOT} (also other sets via argv) using sigma-dedupe.
Wires 0..3 = cone region of the last two layers, wires 4..7 only enter in the first layer (as CNOT partners) and are
traced out at the end. After the first layer F the relevant object is
    sigma = Tr_{4..7} |Phi'><Phi'|  on (wires 0..3, ref)
so (F, data wire k) are deduped by sigma. A = (layer at distance 1)(layer at distance 0) acts on wires 0..3."""
import sys, math, itertools
import numpy as np
import chan

name = sys.argv[1] if len(sys.argv) > 1 else "HT"
g1, g2 = chan.SETS[name]
n = 8


def tensor_state(layers, k, nw):
    psi = np.zeros([2] * (nw + 1), complex)
    for b in (0, 1):
        idx = [0] * nw + [b]; idx[k] = b
        psi[tuple(idx)] = chan.s2
    for layer in layers:
        for g in layer:
            if g[0] == "g":
                psi[...] = chan.apply1(psi, chan.G1[g[1]], g[2])
            else:
                psi = chan.apply2(psi, g[1], g[2], g[3])
    return psi


def canon(M):
    M = np.round(M, 6)
    return (M.real + 0.0).tobytes() + (M.imag + 0.0).tobytes()


# first-layer configs: every gate must touch wires 0..3 (cone); partners may be 4..7. Canonical fresh partner for wire i is 4+i
# (any injective assignment is equivalent up to relabelling of the traced-out wires, and data wire is scanned over all 8).
def first_layer_configs():
    out = []
    def rec(w, used, cur):
        if w == 4:
            out.append(list(cur)); return
        if w in used:
            rec(w + 1, used, cur); return
        rec(w + 1, used, cur)
        for g in g1:
            cur.append(("g", g, w)); rec(w + 1, used, cur); cur.pop()
        partners = [p for p in range(w + 1, 4) if p not in used] + ["fresh"]
        for p in partners:
            q = w + 4 if p == "fresh" else p
            for kind in g2:
                orient = [(w, q), (q, w)] if kind == "CX" else [(w, q)]
                for (a, b) in orient:
                    cur.append(("2", kind, a, b)); rec(w + 1, used | {w, q}, cur); cur.pop()
    rec(0, frozenset(), [])
    return out

F = first_layer_configs()
print("first-layer configs:", len(F))
sig = {}
for cfg in F:
    for k in range(n):
        psi = tensor_state([cfg], k, n)
        # axes: wires0..7, ref. sigma on (wires0..3, ref)
        P = psi.reshape(16, 16, 2)  # w0-3, w4-7, ref
        # keep ref with w0-3: sigma[(x,r),(y,s)] = sum_z P[x,z,r] conj P[y,z,s]
        s = np.einsum("xzr,yzs->xrys", P, P.conj()).reshape(32, 32)
        sig.setdefault(canon(s), s)
S = np.array(list(sig.values()))
print("distinct sigma:", len(S))

cfg4 = chan.layer_configs(4, g1, g2)
L0 = [c for c in cfg4 if all(max(g[2:]) < 2 for g in c)]
L1 = cfg4
def unit(layer):
    U = np.eye(16, dtype=complex)
    for g in layer:
        cols = []
        T = np.eye(16, dtype=complex).reshape([2] * 4 + [16])
        for gg in [g]:
            if gg[0] == "g":
                T = np.moveaxis(np.tensordot(chan.G1[gg[1]], T, axes=([1], [gg[2]])), 0, gg[2])
            else:
                T = chan.apply2(T, gg[1], gg[2], gg[3])
        U = T.reshape(16, 16) @ U
    return U
U0 = {}
for c in L0:
    U = unit(c); U0.setdefault(canon(U), U)
A = {}
for u0 in U0.values():
    for c in L1:
        U = u0 @ unit(c)      # time order: distance-1 layer first, distance-0 layer last
        # remove global phase for dedupe
        i = np.argmax(np.abs(U.ravel()) > 1e-6); ph = U.ravel()[i] / abs(U.ravel()[i])
        A.setdefault(canon(U / ph), U)
A = np.array(list(A.values()))
print("distinct A:", len(A), " pairs:", len(A) * len(S))

seen = set(); rows_all = {}
Pm = np.zeros((32, 16, 2), complex)
for a in A:
    Ak = np.kron(a, np.eye(2))                       # acts on (wires0..3) x ref
    R = np.einsum("ij,sjk,lk->sil", Ak, S, Ak.conj())  # batched A sigma A^dag, shape (nS,32,32)
    R = R.reshape(len(S), 2, 8, 2, 2, 8, 2)            # out(w0), w1..3, ref ; out', w1..3', ref'
    rho = np.einsum("sapbcxqd->sapqcd", R.reshape(len(S), 2, 8, 2, 2, 8, 2)[:, :, :, :, :, :, :]) if False else None
    # explicit: R[s,(o,x,r),(o',x',r')] with index layout (w0, w1w2w3, ref); trace x=x'
    R6 = (R if False else (np.einsum("ij,sjk,lk->sil", Ak, S, Ak.conj()))).reshape(len(S), 2, 8, 2, 2, 8, 2)
    rho = np.einsum("soxrpxt->sortp".replace("sortp", "sortp"), R6) if False else np.einsum("soxrpxt->sorpt", R6)
    rho = np.round(rho.reshape(len(S), 16), 6)
    for row in rho:
        seen.add((row.real + 0.0).tobytes() + (row.imag + 0.0).tobytes()); rows_all[(row.real + 0.0).tobytes() + (row.imag + 0.0).tobytes()] = row
print(f"depth=3 set={name}: distinct channels = {len(seen)} (log2 = {math.log2(len(seen)):.3f})")

np.save('d3_%s_rows.npy' % name, np.array(list(rows_all.values())))
