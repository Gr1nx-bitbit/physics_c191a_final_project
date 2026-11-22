"""E604: BFS over layered circuits on W wires (W-1 clean ancillas), gate set 'full' (H,S,Sdg,T,Tdg,X,Y,Z,CX,CZ), each layer = disjoint gates.
Unitaries (up to global phase) are deduplicated; for every reachable unitary the data->out0 channel is extracted for data on each wire
(ancillas |0>, all other wires traced out) and compared with Rz(theta) on a 360-point grid via the Choi trace distance
(<= diamond; equal at the optimum in all exhaustive cases of E602).  Output: worst-angle error floor f_d(W) (an UPPER bound on the best
achievable error with <= W wires; exact for that width).  usage: anc_bfs.py W DMAX
"""
import sys, math, itertools, time
import numpy as np
sys.path.insert(0, "../track_a/redteam/lb")
import chan

W = int(sys.argv[1]); DMAX = int(sys.argv[2])
g1, g2 = chan.SETS["full"]
n = 2 ** W
def gate_matrix(g):
    if g[0] == "g":
        M = np.eye(1, dtype=complex)
        for w in range(W):
            M = np.kron(M, chan.G1[g[1]] if w == g[2] else np.eye(2))
        return M
    kind, a, b = g[1], g[2], g[3]
    M = np.zeros((n, n), complex)
    for x in range(n):
        bits = [(x >> (W - 1 - w)) & 1 for w in range(W)]
        if kind == "CX":
            y = bits[:]; y[b] ^= bits[a]
            M[sum(v << (W - 1 - w) for w, v in enumerate(y)), x] = 1
        else:
            M[x, x] = -1 if (bits[a] and bits[b]) else 1
    return M
layers = [chan.layer_configs(W, g1, g2)]
cfgs = layers[0]
def layer_unitary(cfg):
    U = np.eye(n, dtype=complex)
    for g in cfg:
        U = gate_matrix(g) @ U
    return U
LU = []
seenL = set()
for c in cfgs:
    U = layer_unitary(c)
    k = np.round(U, 6).tobytes()
    if k not in seenL:
        seenL.add(k); LU.append(U)
LU = np.array(LU)
print(f"W={W}: {len(cfgs)} layer configs, {len(LU)} distinct layer unitaries", flush=True)

def norm_phase(U):
    f = U.reshape(U.shape[0], -1)
    idx = np.argmax(np.abs(f) > 1e-6, axis=1)
    ph = f[np.arange(len(f)), idx]
    return U * (np.abs(ph) / ph)[:, None, None]

ngrid = 360
th = np.linspace(0, 2 * np.pi, ngrid, endpoint=False)
# target Choi states phi_th (index (out,ref)), vectors of length 4
phis = np.zeros((ngrid, 4), complex)
for r in (0, 1):
    for o in (0, 1):
        phis[:, 2 * o + r] = (np.exp(-1j * th / 2) if o == r == 0 else np.exp(1j * th / 2) if o == r == 1 else 0) / math.sqrt(2)

def channels(Us):
    """Us: (N,n,n). return (N*W, 4,4) Choi/2 matrices for data on each wire, out wire 0."""
    N = len(Us)
    out = []
    for k in range(W):
        # input state: data on wire k (ref-entangled), others |0>. psi[N, n(out), r]
        psi = np.zeros((N, n, 2), complex)
        for r in (0, 1):
            idx = 0
            bits = [0] * W; bits[k] = r
            x = sum(v << (W - 1 - w) for w, v in enumerate(bits))
            psi[:, :, r] = Us[:, :, x] / math.sqrt(2)
        A = psi.reshape(N, 2, n // 2, 2)      # out(wire0), rest, ref
        rho = np.einsum("norz,npsz->norps", A.transpose(0, 1, 2, 3), A.conj()) if False else np.einsum("nxar,nyas->nxryas".replace("y", "x2"), A, A.conj()) if False else None
        rho = np.einsum("noxr,npxs->norps", A, A.conj()).reshape(N, 4, 4)
        out.append(rho)
    return np.concatenate(out)

best = np.full(ngrid, 9.0)
def update(Us_all):
    for i in range(0, len(Us_all), 20000):
        update_blk(Us_all[i:i + 20000])

def update_blk(Us):
    global best
    R = channels(Us)                          # (M,4,4)
    # proxy lower bound 2(1-F): F = <phi|rho|phi>
    F = np.einsum("tx,mxy,ty->mt", phis.conj(), R, phis, optimize=True).real
    prox = 2 * (1 - F)                        # (M, ngrid)
    cur = prox.min(axis=0)
    # exact trace distance only for (theta, argmin-ish candidates)
    for t in range(ngrid):
        cand = np.nonzero(prox[:, t] < min(best[t], 2.0) + 1e-9)[0]
        if len(cand) == 0: continue
        cand = cand[np.argsort(prox[cand, t])][:40]
        P = np.outer(phis[t], phis[t].conj())
        for m in cand:
            e = np.abs(np.linalg.eigvalsh(R[m] - P)).sum()
            if e < best[t]: best[t] = e

frontier = np.eye(n, dtype=complex)[None]
seen = {np.round(norm_phase(frontier)[0], 5).tobytes()}
update(frontier)
t0 = time.time()
print("d | #new unitaries | worst-angle Choi error floor (grid max)  [T-grid floor 0.39018]")
print(f"0 | 1 | {best.max():.5f}")
for d in range(1, DMAX + 1):
    new = []
    for i in range(0, len(frontier), 2000):
        blk = frontier[i:i + 2000]
        prod = np.einsum("lij,njk->nlik", LU, blk).reshape(-1, n, n)
        prod = norm_phase(prod)
        keys = np.round(prod, 5)
        for u, kk in zip(prod, keys):
            b = kk.tobytes()
            if b not in seen:
                seen.add(b); new.append(u)
    if not new: break
    frontier = np.array(new); del new
    update(frontier)
    print(f"{d} | {len(frontier)} | {best.max():.5f}   (argmax theta/pi {th[int(np.argmax(best))]/math.pi:.4f}) t={time.time()-t0:.0f}s", flush=True)
