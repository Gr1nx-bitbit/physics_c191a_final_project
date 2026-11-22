"""Exact number of distinct data->out channels realizable at depth d over {H,T,CNOT} (d = 1, 2),
compared with the counting bound B_d from lower_bound.py.

Wires: 2^d (the light cone of the output never exceeds this). Output = wire 0. Ancillas |0>.
The data qubit sits on any one wire, or is absent. A layer = disjoint gates; each wire gets
idle/H/T or is in a CNOT (either orientation) with another wire. Everything not in the cone
is traced out, so channels are compared via the Choi matrix of data -> out.
"""
import itertools
import sys

import numpy as np

from lower_bound import bits_tight, bits_paper

H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
T = np.diag([1, np.exp(1j * np.pi / 4)])
I2 = np.eye(2)


def op_on(n, mats):
    """mats: dict wire -> 2x2. Wire 0 is the most significant qubit."""
    out = np.array([[1.0 + 0j]])
    for w in range(n):
        out = np.kron(out, mats.get(w, I2))
    return out


def cnot(n, c, t):
    d = 2 ** n
    U = np.zeros((d, d), complex)
    for x in range(d):
        bits = [(x >> (n - 1 - w)) & 1 for w in range(n)]
        if bits[c]:
            bits[t] ^= 1
        y = sum(b << (n - 1 - w) for w, b in enumerate(bits))
        U[y, x] = 1
    return U


def layers(n):
    """All layer unitaries on n wires (as matrices), with duplicates removed."""
    res = []

    def rec(w, used, acc):
        if w == n:
            res.append(acc)
            return
        if w in used:
            rec(w + 1, used, acc)
            return
        rec(w + 1, used, acc)  # idle
        rec(w + 1, used, acc + [("1", w, H)])
        rec(w + 1, used, acc + [("1", w, T)])
        for v in range(w + 1, n):             # partner must be a later, still-free wire (else a wire gets 2 gates)
            if v not in used:
                rec(w + 1, used | {w, v}, acc + [("c", w, v)])   # control w, target v
                rec(w + 1, used | {w, v}, acc + [("c", v, w)])   # control v, target w

    rec(0, frozenset(), [])
    mats = []
    for acc in res:
        U = np.eye(2 ** n, dtype=complex)
        for g in acc:
            U = (op_on(n, {g[1]: g[2]}) if g[0] == "1" else cnot(n, g[1], g[2])) @ U
        mats.append(U)
    return mats


def _key(a):
    """Hashable key for a complex array. +0.0 normalizes -0.0 (np.round leaves signed zeros, which
    made identical channels hash differently in the first version of this file; see E240)."""
    a = np.asarray(a).reshape(-1)
    return (np.round(a.real, 6) + 0.0).tobytes() + (np.round(a.imag, 6) + 0.0).tobytes()


def choi_key(U, n, k):
    """Choi matrix of data(wire k) -> out(wire 0), others |0>, rounded to bytes."""
    cols = []
    for b in (0, 1):
        x = b << (n - 1 - k)
        v = U[:, x].reshape(2, -1)           # (out, rest)
        cols.append(v)
    J = np.array([[cols[a] @ cols[b].conj().T for b in (0, 1)] for a in (0, 1)])  # J[a][b] 2x2
    return _key(J)


def count(d):
    n = 2 ** d
    L = layers(n)
    seen = set()
    for combo in itertools.product(range(len(L)), repeat=d):
        U = np.eye(2 ** n, dtype=complex)
        for i in combo:
            U = L[i] @ U
        for k in range(n):
            seen.add(choi_key(U, n, k))
        v = U[:, 0].reshape(2, -1)           # data absent: constant channel, same (Choi) format as above
        rho = v @ v.conj().T
        Jc = np.array([[rho if a == b else np.zeros((2, 2)) for b in (0, 1)] for a in (0, 1)])
        seen.add(_key(Jc))
    return len(seen), len(L)


if __name__ == "__main__":
    for d in (1, 2):
        c, nl = count(d)
        import math
        print(f"d={d}: distinct channels = {c}  (log2 = {math.log2(c):.2f}); layer configs on {2**d} wires = {nl}; "
              f"bound bits: tight {bits_tight(d,2):.1f}, paper {bits_paper(d,3,2):.1f}")


def choi_states(d):
    """Choi states (4x4) of all data->out channels realizable at depth d."""
    n = 2 ** d
    L = layers(n)
    seen = {}
    for combo in itertools.product(range(len(L)), repeat=d):
        U = np.eye(2 ** n, dtype=complex)
        for i in combo:
            U = L[i] @ U
        for k in range(n):
            cols = [U[:, b << (n - 1 - k)].reshape(2, -1) for b in (0, 1)]
            rho = np.zeros((4, 4), complex)
            for a in (0, 1):
                for b in (0, 1):
                    rho[2 * a:2 * a + 2, 2 * b:2 * b + 2] = cols[a] @ cols[b].conj().T / 2
            seen[_key(rho)] = rho
    return list(seen.values())


def best_approx(d, ntheta=720):
    """sup_theta min_E ||rho_E - rho_Rz(theta)||_1 : a lower bound on the optimal diamond error at depth d."""
    chans = choi_states(d)
    worst = (0, None)
    for th in np.linspace(0, 2 * np.pi, ntheta, endpoint=False):
        Rz = np.diag([np.exp(-1j * th / 2), np.exp(1j * th / 2)])
        phi = np.concatenate([Rz[:, 0], Rz[:, 1]]) / np.sqrt(2)   # (1/sqrt2) sum_a |a> Rz|a>
        P = np.outer(phi, phi.conj())
        e = min(np.abs(np.linalg.eigvalsh(r - P)).sum() for r in chans)
        if e > worst[0]:
            worst = (e, th)
    return worst, len(chans)


if __name__ == "__main__" and "--approx" in sys.argv:
    for d in (1, 2):
        (e, th), nch = best_approx(d)
        print(f"d={d}: {nch} channels; best possible worst-case Choi trace error (lower bound on diamond eps) >= {e:.4f} at theta={th:.3f}")
