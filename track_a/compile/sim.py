"""Sparse state-vector simulator for expanded Clifford+T circuits (all qubits, workspace included).

State = (kl, kh, amps): basis state key = (kh << 62) | kl, so up to 124 qubits; qubit q is bit q of the key.
Supports mid-circuit measurement + classically controlled CZ (for the Gidney AND uncompute) and 'sync' (no-op).
"""
import numpy as np

W = 62
ONE = np.int64(1)


class Sparse:
    def __init__(self, qubits_set, rng=None, force=None):
        """Start in the basis state with the listed qubits equal to 1 (all others 0), amplitude 1."""
        kl = kh = 0
        for q in qubits_set:
            if q < W:
                kl |= 1 << q
            else:
                kh |= 1 << (q - W)
        self.kl = np.array([kl], dtype=np.int64)
        self.kh = np.array([kh], dtype=np.int64)
        self.a = np.array([1.0 + 0j])
        self.rng = rng or np.random.default_rng(0)
        self.force = force          # None | 0 | 1 : force measurement outcome (if possible)
        self.out = {}
        self.maxsupport = 1

    def bit(self, q):
        return ((self.kl >> q) & 1) if q < W else ((self.kh >> (q - W)) & 1)

    def flip(self, mask_int, q):
        """xor bit q with the 0/1 int array mask_int"""
        if q < W:
            self.kl = self.kl ^ (mask_int << q)
        else:
            self.kh = self.kh ^ (mask_int << (q - W))

    def _merge(self):
        order = np.lexsort((self.kl, self.kh))
        kl, kh, a = self.kl[order], self.kh[order], self.a[order]
        if len(kl) > 1:
            first = np.concatenate(([True], (kl[1:] != kl[:-1]) | (kh[1:] != kh[:-1])))
            idx = np.flatnonzero(first)
            a = np.add.reduceat(a, idx)
            kl, kh = kl[idx], kh[idx]
        keep = np.abs(a) > 1e-15
        self.kl, self.kh, self.a = kl[keep], kh[keep], a[keep]
        self.maxsupport = max(self.maxsupport, len(self.a))

    def apply(self, g):
        n = g[0]
        if n == "h":
            q = g[1]
            bit = self.bit(q) == 1
            r = 1 / np.sqrt(2)
            sign = np.where(bit, -1.0, 1.0)
            # basis states with bit cleared / set
            if q < W:
                kl0, kl1 = self.kl & ~(ONE << q), self.kl | (ONE << q)
                kh0 = kh1 = self.kh
            else:
                kl0 = kl1 = self.kl
                kh0, kh1 = self.kh & ~(ONE << (q - W)), self.kh | (ONE << (q - W))
            self.kl = np.concatenate([kl0, kl1]); self.kh = np.concatenate([kh0, kh1])
            self.a = np.concatenate([self.a * r, self.a * r * sign])
            self._merge()
        elif n == "x":
            self.flip(np.ones(len(self.a), dtype=np.int64), g[1])
        elif n == "cx":
            self.flip(self.bit(g[1]), g[2])
        elif n == "cz":
            m = (self.bit(g[1]) & self.bit(g[2])) == 1
            self.a = np.where(m, -self.a, self.a)
        elif n in ("z", "s", "sdg", "t", "tdg"):
            ph = {"z": -1, "s": 1j, "sdg": -1j, "t": np.exp(1j * np.pi / 4), "tdg": np.exp(-1j * np.pi / 4)}[n]
            m = self.bit(g[1]) == 1
            self.a = np.where(m, self.a * ph, self.a)
        elif n == "meas":
            q, tag = g[1], g[2]
            m = self.bit(q) == 1
            p1 = float(np.sum(np.abs(self.a[m]) ** 2))
            p0 = float(np.sum(np.abs(self.a[~m]) ** 2))
            tot = p0 + p1
            if self.force is not None and (p1 if self.force else p0) > 1e-9 * tot:
                r = self.force
            else:
                r = int(self.rng.random() < p1 / tot)
            sel = m if r else ~m
            self.kl, self.kh, self.a = self.kl[sel], self.kh[sel], self.a[sel]
            self.a = self.a / np.sqrt(p1 if r else p0)
            if r:                                   # reset to |0>
                self.flip(np.ones(len(self.a), dtype=np.int64), q)
            self.out[tag] = r
        elif n == "czif":
            if self.out[g[3]]:
                self.apply(("cz", g[1], g[2]))
        elif n == "sync":
            pass
        else:
            raise ValueError(g)

    def run(self, circ):
        for g in circ:
            self.apply(g)
        return self

    def items(self):
        return dict(zip(zip(self.kl.tolist(), self.kh.tolist()), self.a))

    def outside(self, data_qubits):
        """total probability of basis states with any non-data qubit equal to 1"""
        ml = mh = 0
        for q in data_qubits:
            if q < W:
                ml |= 1 << q
            else:
                mh |= 1 << (q - W)
        bad = ((self.kl & ~np.int64(ml)) != 0) | ((self.kh & ~np.int64(mh)) != 0)
        return float(np.sum(np.abs(self.a[bad]) ** 2))
