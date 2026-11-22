"""Cross-check of chan.py: re-count d=1,2 over {H,T,CNOT} using a *different* code path (dense layer unitaries,
columns of the full unitary) with only valid layers (each wire at most one gate). Also reproduces E009's 10/316
with its invalid layers to show where the discrepancy comes from."""
import sys, itertools, math
sys.path.insert(0, "../../../track_b")
import numpy as np
import exact_channels as ec

H, T = ec.H, ec.T

def valid_layers(n):
    out = []
    def rec(w, used, acc):
        if w == n: out.append(acc); return
        if w in used: rec(w+1, used, acc); return
        rec(w+1, used, acc)
        rec(w+1, used, acc+[("1", w, H)]); rec(w+1, used, acc+[("1", w, T)])
        for v in range(w+1, n):          # partner must be a LATER wire (earlier wires are already settled)
            if v not in used:
                rec(w+1, used | {w, v}, acc+[("c", w, v)])
                rec(w+1, used | {w, v}, acc+[("c", v, w)])
    rec(0, frozenset(), [])
    mats = []
    for acc in out:
        U = np.eye(2**n, dtype=complex)
        for g in acc:   # disjoint gates commute
            U = (ec.op_on(n, {g[1]: g[2]}) if g[0] == "1" else ec.cnot(n, g[1], g[2])) @ U
        mats.append(U)
    return mats

def count(d, L):
    n = 2**d
    seen = set()
    for combo in itertools.product(range(len(L)), repeat=d):
        U = np.eye(2**n, dtype=complex)
        for i in combo: U = L[i] @ U
        for k in range(n): seen.add(("d", ec.choi_key(U, n, k)))
        v = U[:, 0].reshape(2, -1)
        seen.add(("c", np.round(v @ v.conj().T, 6).tobytes()))
    return len(seen)

for d in (1, 2):
    n = 2**d
    print(f"d={d}: valid layers ({len(valid_layers(n))} configs): {count(d, valid_layers(n))} channels;  E009 layers: {count(d, ec.layers(n))} channels")

# ---- second finding: E009 keys are np.round(...).tobytes(), which distinguishes -0.0 from +0.0 and
# keeps a separate ('c', const) key for constant channels that are also generated as ('d', ...) keys.
def choi_key_norm(U, n, k):
    cols = [U[:, b << (n - 1 - k)].reshape(2, -1) for b in (0, 1)]
    J = np.array([[cols[a] @ cols[b].conj().T for b in (0, 1)] for a in (0, 1)]).reshape(-1)
    J = np.round(J, 6)
    return (J.real + 0.0).tobytes() + (J.imag + 0.0).tobytes()

def count_norm(d, L):
    n = 2**d
    seen = set()
    for combo in itertools.product(range(len(L)), repeat=d):
        U = np.eye(2**n, dtype=complex)
        for i in combo: U = L[i] @ U
        for k in range(n): seen.add(choi_key_norm(U, n, k))
        # data-absent constants: same Choi form (data wire = a wire outside the cone gives the same thing),
        # but make it explicit with a fresh dummy: tensor channel = rho_out (x) I/2 in the same J layout
        v = U[:, 0].reshape(2, -1); rho = v @ v.conj().T
        J = np.zeros((2, 2, 2, 2), complex)
        for a in (0, 1): J[a, a] = rho          # J[a][b] = delta_ab rho
        J = np.round(J.reshape(-1), 6)
        seen.add((J.real + 0.0).tobytes() + (J.imag + 0.0).tobytes())
    return len(seen)

print("\nwith -0.0 normalised and constants stored in the same format as data channels:")
for d in (1, 2):
    n = 2**d
    print(f"d={d}: valid layers -> {count_norm(d, valid_layers(n))} channels;  E009 (invalid) layers -> {count_norm(d, ec.layers(n))} channels")
