"""Independent dense gate-level simulation of the FOUR-TYPE single-comparator block encoding (E502),
written from the E502 / E006 descriptions only (no code from track_a/proofs or track_a/compile).

Qubit layout (all explicit qubits, comparator workspace included):
  sys (1), beta = (b0, b1) (2), x_0..x_{m-1} (m), then workspace: xtop (|0>, the bit x_m = 0),
  threshold register t_0..t_m (m+1 bits, loaded from beta), borrow chain (m+1 qubits).
Gates (all Clifford+T exact or classical-reversible):
  x, cx, ccx, h, z, s, sdg, t, tdg, cz, cs (controlled-S), csdg.
SELECT = [thresholds M_j loaded into t register controlled on beta=j] [comparator x<t -> flag f] Z(f) [uncompute]
         * (controlled phases:  T^dag(b0) CS(b0,sys) S^dag(b1) CZ(b1,sys))
W = H^{m+2} SELECT H^{m+2} on (beta, x).   Amp(W) = W R0 W^dag R0 W,  R0 = I - 2 |beta=0,x=0><.| (x) I_sys.
"""
import numpy as np

OM = np.exp(1j * np.pi / 4)
INV = {"s": "sdg", "sdg": "s", "t": "tdg", "tdg": "t", "cs": "csdg", "csdg": "cs"}


def adjoint(gates):
    return [(INV.get(g[0], g[0]),) + g[1:] for g in reversed(gates)]


class SV:
    def __init__(self, n):
        self.n = n
        self.idx = np.arange(1 << n, dtype=np.int64)

    def bit(self, q):
        return (self.idx >> q) & 1

    def apply(self, psi, g):
        k = g[0]
        if k == "x":
            return psi[self.idx ^ (1 << g[1])]
        if k == "cx":
            return psi[np.where(self.bit(g[1]) == 1, self.idx ^ (1 << g[2]), self.idx)]
        if k == "ccx":
            c = (self.bit(g[1]) & self.bit(g[2])) == 1
            return psi[np.where(c, self.idx ^ (1 << g[3]), self.idx)]
        if k == "h":
            q = g[1]
            a = psi.reshape(-1, 2, 1 << q)
            out = np.empty_like(a)
            out[:, 0, :] = (a[:, 0, :] + a[:, 1, :]) / np.sqrt(2)
            out[:, 1, :] = (a[:, 0, :] - a[:, 1, :]) / np.sqrt(2)
            return out.reshape(-1)
        ph = {"z": -1, "s": 1j, "sdg": -1j, "t": OM, "tdg": np.conj(OM)}
        if k in ph:
            return np.where(self.bit(g[1]) == 1, ph[k] * psi, psi)
        phc = {"cz": -1, "cs": 1j, "csdg": -1j}
        if k in phc:
            return np.where((self.bit(g[1]) & self.bit(g[2])) == 1, phc[k] * psi, psi)
        raise ValueError(g)

    def run(self, psi, gates):
        for g in gates:
            psi = self.apply(psi, g)
        return psi


class FourType:
    def __init__(self, m, M):
        """M = (M_0..M_3) integer thresholds in [0, 2^m]  (threshold 2^m means f = 1 for every x)."""
        self.m = m
        self.Q = 2 ** m
        self.M = tuple(M)
        assert all(0 <= v <= self.Q for v in M)
        q = 0
        self.sys = q; q += 1
        self.b0 = q; self.b1 = q + 1; q += 2
        self.x = list(range(q, q + m)); q += m
        self.xtop = q; q += 1
        self.t = list(range(q, q + m + 1)); q += m + 1
        self.c = list(range(q, q + m + 1)); q += m + 1
        self.f = self.c[m]
        self.n = q
        self.addr = [self.b0, self.b1] + self.x

    def load_thresholds(self):
        g = []
        for j in range(4):
            bj0, bj1 = j & 1, (j >> 1) & 1
            pre = [("x", self.b0)] * (1 - bj0) + [("x", self.b1)] * (1 - bj1)
            for k in range(self.m + 1):
                if (self.M[j] >> k) & 1:
                    g += pre + [("ccx", self.b0, self.b1, self.t[k])] + pre[::-1]
        return g

    def compare(self):
        """flag = [x < t]; borrow chain cin[k+1] = MAJ(~x_k, t_k, cin[k]), cin[0] = 0, using m+1 bits (x_m = 0)."""
        g = []
        xs = self.x + [self.xtop]
        cin = [None] + self.c            # cin[k] for k = 1..m+1
        for k in range(self.m + 1):
            nx, tk, nxt = xs[k], self.t[k], cin[k + 1]
            g += [("x", nx), ("ccx", nx, tk, nxt)]
            if k > 0:
                g += [("ccx", nx, cin[k], nxt), ("ccx", tk, cin[k], nxt)]
            g += [("x", nx)]
        self.f = cin[self.m + 1]
        return g

    def select_gates(self):
        fwd = self.load_thresholds() + self.compare()
        comp = fwd + [("z", self.f)] + adjoint(fwd)
        phases = [("tdg", self.b0), ("cs", self.b0, self.sys), ("sdg", self.b1), ("cz", self.b1, self.sys)]
        return comp + phases

    def W_gates(self):
        H = [("h", q) for q in self.addr]
        return H + self.select_gates() + H

    def amp_columns(self):
        sv = SV(self.n)
        W = self.W_gates()
        Wd = adjoint(W)
        zero = np.ones(1 << self.n, bool)
        for q in self.addr:
            zero &= sv.bit(q) == 0
        cols = []
        for s in (0, 1):
            psi = np.zeros(1 << self.n, complex); psi[s << self.sys] = 1
            p = sv.run(psi, W)
            p = np.where(zero, -p, p)
            p = sv.run(p, Wd)
            p = np.where(zero, -p, p)
            p = sv.run(p, W)
            cols.append(p)
        return sv, np.stack(cols, axis=1)

    def block_leak(self):
        sv = SV(self.n)
        W = self.W_gates()
        cols = []
        for s in (0, 1):
            psi = np.zeros(1 << self.n, complex); psi[s << self.sys] = 1
            cols.append(sv.run(psi, W))
        blk = np.array([[cols[s][s2 << self.sys] for s in (0, 1)] for s2 in (0, 1)])
        wsmask = np.zeros(1 << self.n, bool)
        for q in range(self.n):
            if q not in self.addr and q != self.sys:
                wsmask |= sv.bit(q) == 1
        leak = max(np.linalg.norm(cols[s][wsmask]) for s in (0, 1))
        return blk, leak

    def error(self, thetas):
        sv, A = self.amp_columns()
        V0 = np.zeros((1 << self.n, 2), complex)
        V0[0, 0] = 1; V0[1 << self.sys, 1] = 1
        res = []
        for th in thetas:
            Rz = np.diag([np.exp(-1j * th / 2), np.exp(1j * th / 2)])
            res.append(np.linalg.norm(A + V0 @ Rz, 2))
        # also the other sign (A - V0 Rz) to document the global sign convention
        res2 = [np.linalg.norm(A - V0 @ np.diag([np.exp(-1j * th / 2), np.exp(1j * th / 2)]), 2) for th in thetas]
        return res, res2


def alpha(r):
    return 3 * r - 4 * r ** 3


def closed_form(M, m, theta):
    Q = 2 ** m
    n = [Q / 2 - Mj for Mj in M]
    z = sum(n[j] * OM ** j for j in range(4)) / (2 * Q)
    r = abs(z)
    return np.sqrt(max(2 - 2 * alpha(r) * np.cos(np.angle(z) - theta / 2), 0)), z


if __name__ == "__main__":
    import sys
    mmax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    rng = np.random.default_rng(1)
    for m in range(2, mmax + 1):
        Q = 2 ** m
        worst_blk = worst_err = worst_leak = 0
        flips = 0
        for trial in range(5):
            # thresholds chosen so that |z| is near 1/2 : pick a random angle and the best-ish vector by rounding
            th = rng.uniform(0, 4 * np.pi)
            M = tuple(int(v) for v in rng.integers(0, Q + 1, 4))
            if trial == 0:
                M = (Q, 0, Q, 0)
            if trial == 1:
                M = (0, Q, Q // 2, Q // 3)
            F = FourType(m, M)
            blk, leak = F.block_leak()
            ths = [th, 0.0, np.pi]
            e1, e2 = F.error(ths)
            for t_, a, b in zip(ths, e1, e2):
                ce, z = closed_form(M, m, t_)
                want = np.diag([np.conj(z), z])
                worst_blk = max(worst_blk, np.abs(blk - want).max())
                # the closed form E = sqrt(2 - 2 alpha cos(arg z - theta/2)) should equal one of the two sign conventions
                worst_err = max(worst_err, min(abs(a - ce), abs(b - ce)))
                flips += abs(b - ce) < abs(a - ce) - 1e-9
            worst_leak = max(worst_leak, leak)
        print(f"m={m}: qubits={F.n}  max|block - diag(conj z,z)|={worst_blk:.2e}  "
              f"max|err_sim - closed form|={worst_err:.2e}  workspace leak={worst_leak:.1e}  sign-flip cases={flips}", flush=True)
