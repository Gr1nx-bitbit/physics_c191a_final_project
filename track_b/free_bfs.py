"""E604: exact ANCILLA-FREE optimum: BFS over single-qubit words in {H,S,Sdg,T,Tdg,X,Y,Z} (each gate = 1 layer).
f_L = sup_theta min_{words of length <= L} diamond distance to Rz(theta) (for unitary channels diamond = Choi = 2 sqrt(1-|tr V^dag U|^2/4)).
Rigorous sup over a theta-grid via the 1-Lipschitz argument (E601)."""
import math, sys, numpy as np
s2 = 1/math.sqrt(2)
G = {"H": np.array([[1,1],[1,-1]])*s2, "T": np.diag([1,np.exp(1j*np.pi/4)]), "Tdg": np.diag([1,np.exp(-1j*np.pi/4)]),
     "S": np.diag([1,1j]), "Sdg": np.diag([1,-1j]), "X": np.array([[0,1],[1,0]],complex), "Y": np.array([[0,-1j],[1j,0]]), "Z": np.diag([1,-1]).astype(complex)}
Gm = [G[k] for k in G]
def key(U):
    # normalise global phase: make first nonzero entry (by magnitude>1e-6) real positive
    f = U.reshape(-1)
    i = int(np.argmax(np.abs(f) > 1e-6))
    V = U * (abs(f[i]) / f[i])
    return tuple(np.round(V.reshape(-1).real, 5) + 0.0) + tuple(np.round(V.reshape(-1).imag, 5) + 0.0), V
ngrid = 720
th = np.linspace(0, 2*np.pi, ngrid, endpoint=False)
Rz = np.stack([np.exp(-1j*th/2), np.exp(1j*th/2)], axis=1)   # diag entries
best = np.full(ngrid, 9.0)
def update(Us):
    global best
    # |tr V^dag Rz|/2 = |conj(V00) e^{-i th/2} + conj(V11) e^{i th/2}|/2
    a = np.abs(np.conj(Us[:,0,0])[:,None]*Rz[None,:,0] + np.conj(Us[:,1,1])[:,None]*Rz[None,:,1]) / 2
    d = 2*np.sqrt(np.clip(1 - a**2, 0, 1))
    best = np.minimum(best, d.min(axis=0))
frontier = {}
k, V = key(np.eye(2, dtype=complex)); frontier[k] = V
seen = set(frontier)
update(np.array(list(frontier.values())))
Lmax = int(sys.argv[1]) if len(sys.argv) > 1 else 18
h = 2*math.pi/ngrid
print("L | #new unitaries | #total | worst-angle diamond error floor (grid max; rigorous sup <= + h/2)")
print(f"0 | 1 | 1 | {best.max():.5f}")
tot = 1
for L in range(1, Lmax+1):
    new = {}
    Vs = np.array(list(frontier.values()))
    for g in Gm:
        W = np.einsum("ij,njk->nik", g, Vs)
        for u in W:
            kk, vv = key(u)
            if kk not in seen and kk not in new:
                new[kk] = vv
    seen |= set(new)
    frontier = new
    tot += len(new)
    update(np.array(list(new.values())))
    print(f"{L} | {len(new)} | {tot} | {best.max():.5f}  (argmax theta/pi = {th[int(np.argmax(best))]/math.pi:.4f}; +h/2 = {best.max()+h/2:.5f})", flush=True)
    if len(new) == 0: break
