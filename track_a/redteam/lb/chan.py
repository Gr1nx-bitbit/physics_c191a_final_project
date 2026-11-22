"""Independent channel counter (red-team, E24x). Does not use track_b/exact_channels.py.
Channel = data wire k (maximally entangled with a reference) -> output wire 0, all other wires |0>, all else traced out.
"""
import itertools, math, sys
import numpy as np

s2 = 1 / math.sqrt(2)
G1 = {
    "H": np.array([[1, 1], [1, -1]]) * s2,
    "T": np.diag([1, np.exp(1j * np.pi / 4)]),
    "Tdg": np.diag([1, np.exp(-1j * np.pi / 4)]),
    "S": np.diag([1, 1j]), "Sdg": np.diag([1, -1j]),
    "X": np.array([[0, 1], [1, 0]], complex), "Y": np.array([[0, -1j], [1j, 0]]),
    "Z": np.diag([1, -1]).astype(complex),
}
SETS = {
    "HT": (["H", "T"], ["CX"]),
    "HSTdg": (["H", "S", "Sdg", "T", "Tdg"], ["CX"]),
    "full": (["H", "S", "Sdg", "T", "Tdg", "X", "Y", "Z"], ["CX", "CZ"]),
}


def apply1(psi, M, w):
    return np.moveaxis(np.tensordot(M, psi, axes=([1], [w])), 0, w)


def apply2(psi, kind, a, b):
    psi = psi.copy()
    idx = [slice(None)] * psi.ndim
    if kind == "CX":          # control a, target b
        idx[a] = 1
        sub = psi[tuple(idx)]
        ax = b if b < a else b - 1
        psi[tuple(idx)] = np.flip(sub, axis=ax)
    else:                     # CZ
        idx[a] = 1; idx[b] = 1
        psi[tuple(idx)] *= -1
    return psi


def run(layers, n, k):
    """layers: list (time order) of lists of gates ('g',name,w) / ('2',kind,a,b). Returns 4x4 Choi (out,ref)."""
    # state tensor axes: wires 0..n-1, ref (last)
    psi = np.zeros([2] * (n + 1), complex)
    for b in (0, 1):
        idx = [0] * n + [b]
        idx[k] = b
        psi[tuple(idx)] = s2
    for layer in layers:
        for g in layer:
            if g[0] == "g":
                psi[...] = apply1(psi, G1[g[1]], g[2])
            else:
                psi = apply2(psi, g[1], g[2], g[3])
    A = psi.reshape(2, -1, 2)  # out, others, ref  (wire 0 first, ref last)
    # rho[(o,r),(o',r')]
    rho = np.einsum("oxr,pxs->orps", A, A.conj()).reshape(4, 4)
    return rho


def key(rho):
    r = np.round(rho, 7)
    r = r + 0.0
    return (np.round(r.real, 7) + 0).tobytes() + (np.round(r.imag, 7) + 0).tobytes()


def layer_configs(n, g1, g2):
    """All configurations of one layer on n wires (each wire: none / 1q gate / in a 2q gate)."""
    out = []

    def rec(w, used, cur):
        if w == n:
            out.append(list(cur)); return
        if w in used:
            rec(w + 1, used, cur); return
        rec(w + 1, used, cur)  # identity
        for g in g1:
            cur.append(("g", g, w)); rec(w + 1, used, cur); cur.pop()
        for p in range(w + 1, n):
            if p in used: continue
            for kind in g2:
                if kind == "CX":
                    for (a, b) in ((w, p), (p, w)):
                        cur.append(("2", "CX", a, b)); rec(w + 1, used | {p}, cur); cur.pop()
                else:
                    cur.append(("2", "CZ", w, p)); rec(w + 1, used | {p}, cur); cur.pop()
    rec(0, frozenset(), [])
    return out


def count_exhaustive(depth, setname):
    g1, g2 = SETS[setname]
    n = 2 ** depth
    cfgs = layer_configs(n, g1, g2)
    seen = set()
    # last layer only needs wires {0,1,...}: but just brute force restricted to cone structure:
    # layer at distance l may only act on wires < 2^(l+1) (cone relabelling WLOG)
    def restricted(l):
        lim = 2 ** (l + 1)
        return [c for c in cfgs if all(max(g[2:]) < lim for g in c)]
    per_layer = [restricted(l) for l in range(depth)]   # index = distance from end
    sizes = [len(p) for p in per_layer]
    for combo in itertools.product(*[range(s) for s in sizes]):
        layers = [per_layer[l][combo[l]] for l in range(depth)][::-1]  # time order
        for k in range(n):
            seen.add(key(run(layers, n, k)))
    return len(seen), sizes


if __name__ == "__main__":
    depth = int(sys.argv[1]); name = sys.argv[2]
    c, sizes = count_exhaustive(depth, name)
    print(f"depth={depth} set={name} distinct channels={c} (log2={math.log2(c):.3f}) layer-config sizes={sizes}")
