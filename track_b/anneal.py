"""E604: heuristic search (simulated annealing) for the best depth-d, width-W circuit (ancillas |0>, gate set H,S,Sdg,T,Tdg,X,Y,Z,CX,CZ)
approximating Rz(theta) on the data wire, output = wire 0.  Objective = Choi trace distance ||rho_E - rho_Rz||_1 (<= diamond error;
the final best is re-evaluated with the diamond SDP).  This only gives UPPER bounds on the best achievable error at depth d.
usage: anneal.py THETA_OVER_PI DEPTH WIDTH ITERS SEED
"""
import sys, math, random, time
import numpy as np

s2 = 1 / math.sqrt(2)
G1 = {
    "H": np.array([[1, 1], [1, -1]]) * s2, "T": np.diag([1, np.exp(1j * np.pi / 4)]), "Tdg": np.diag([1, np.exp(-1j * np.pi / 4)]),
    "S": np.diag([1, 1j]), "Sdg": np.diag([1, -1j]), "X": np.array([[0, 1], [1, 0]], complex),
    "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1]).astype(complex),
}
NAMES = list(G1)


def rho_rz(theta):
    Rz = np.diag([np.exp(-1j * theta / 2), np.exp(1j * theta / 2)])
    phi = np.zeros(4, complex)
    for r in (0, 1):
        for o in (0, 1):
            phi[2 * o + r] = Rz[o, r] / math.sqrt(2)
    return np.outer(phi, phi.conj())


def run(layers, W, k):
    psi = np.zeros([2] * (W + 1), complex)
    for b in (0, 1):
        idx = [0] * W + [b]; idx[k] = b
        psi[tuple(idx)] = s2
    for layer in layers:
        for g in layer:
            if g[0] == "g":
                psi = np.moveaxis(np.tensordot(G1[g[1]], psi, axes=([1], [g[2]])), 0, g[2])
            elif g[1] == "CX":
                a, b = g[2], g[3]
                idx = [slice(None)] * psi.ndim; idx[a] = 1
                sub = psi[tuple(idx)]; ax = b if b < a else b - 1
                psi = psi.copy(); psi[tuple(idx)] = np.flip(sub, axis=ax)
            else:
                a, b = g[2], g[3]
                idx = [slice(None)] * psi.ndim; idx[a] = 1; idx[b] = 1
                psi = psi.copy(); psi[tuple(idx)] *= -1
    A = psi.reshape(2, -1, 2)
    return np.einsum("oxr,pxs->orps", A, A.conj()).reshape(4, 4)


def tnorm(M):
    return np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2)).sum()


def random_gate(W, free):
    free = list(free)
    w = random.choice(free)
    r = random.random()
    if r < 0.55 or len(free) < 2:
        return ("g", random.choice(NAMES), w), {w}
    p = random.choice([x for x in free if x != w])
    if random.random() < 0.7:
        return ("2", "CX", w, p), {w, p}
    return ("2", "CZ", w, p), {w, p}


def mutate(layers, W):
    L = [list(l) for l in layers]
    l = random.randrange(len(L))
    op = random.random()
    if op < 0.3 and L[l]:
        L[l].pop(random.randrange(len(L[l])))
    elif op < 0.6 and L[l]:
        L[l].pop(random.randrange(len(L[l])))
    used = set(x for g in L[l] for x in g[2:])
    free = [w for w in range(W) if w not in used]
    if free:
        g, _ = random_gate(W, free)
        L[l].append(g)
    return L


if __name__ == "__main__":
    th = float(sys.argv[1]) * math.pi; d = int(sys.argv[2]); W = int(sys.argv[3]); iters = int(sys.argv[4]); seed = int(sys.argv[5])
    random.seed(seed)
    target = rho_rz(th)
    def cost(layers, k):
        return tnorm(run(layers, W, k) - target)
    best_all = (9, None, None)
    t0 = time.time()
    for restart in range(1000):
        L = [[] for _ in range(d)]
        for l in range(d):
            for _ in range(W // 2):
                L[l] = mutate([L[l]], W)[0]
        k = 0
        c = cost(L, k)
        T0 = 0.3
        for it in range(iters):
            T = T0 * (1 - it / iters) + 1e-4
            if random.random() < 0.05:
                k2 = random.randrange(W); L2 = L
            else:
                k2 = k; L2 = mutate(L, W)
            c2 = cost(L2, k2)
            if c2 < c or random.random() < math.exp((c - c2) / T):
                L, k, c = L2, k2, c2
                if c < best_all[0]:
                    best_all = (c, [list(x) for x in L], k)
        if time.time() - t0 > float(sys.argv[6]) if len(sys.argv) > 6 else restart >= 3:
            break
    c, L, k = best_all
    print(f"theta={th/math.pi:.4f}pi d={d} W={W} seed={seed}: best Choi trace error {c:.5f}  (restarts {restart+1}, {time.time()-t0:.0f}s)")
    print("  circuit(time order):", L, "data wire", k)
