"""Gate-level check (Gidney AND + measurement-based uncompute, random outcomes) that the circuit built by res3.py (tree comparator with
beta-dependent threshold bits, threshold M_j in [0,Q] incl. 0 and Q, fan-out copies, pool on/off) equals the ideal
Amp(W) = W R0 W^dag R0 W on every computational basis input, with all workspace returned to |0>.   usage: verify_res3.py m_max ntrials"""
import sys, random, itertools, math
import numpy as np
import res3
from res3 import build, compile_circ, simulate

OM = np.exp(1j * np.pi / 4)

def ideal_amp_column(m, M, basis):
    """basis = integer over qubit ids (sys=bit0, b0=bit1, b1=bit2, x MSB first = bits 3..m+2). Returns dense vector over these m+3 bits."""
    n = m + 3
    N = 1 << n
    idx = np.arange(N)
    sysb = idx & 1; b0 = (idx >> 1) & 1; b1 = (idx >> 2) & 1
    xv = np.zeros(N, dtype=np.int64)
    for i in range(m):
        xv += ((idx >> (3 + i)) & 1) << (m - 1 - i)
    j = 2 * b1 + b0
    Mj = np.array(M)[j]
    f = (xv < Mj).astype(float)
    # U_j = diag(omega^-j, omega^j): sys=0 -> omega^-j ; sys=1 -> omega^j
    ph = np.where(sysb == 0, OM ** (-j), OM ** j) * (1 - 2 * f)
    def H(psi):
        for q in range(1, n):
            a = psi.reshape(-1, 2, 1 << q)
            o = np.empty_like(a)
            o[:, 0, :] = (a[:, 0, :] + a[:, 1, :]) / np.sqrt(2); o[:, 1, :] = (a[:, 0, :] - a[:, 1, :]) / np.sqrt(2)
            psi = o.reshape(-1)
        return psi
    def W(psi): return H(ph * H(psi))
    def Wd(psi): return H(np.conj(ph) * H(psi))
    addr0 = (idx >> 1) == 0
    def R0(psi): return np.where(addr0, -psi, psi)
    psi = np.zeros(N, dtype=complex); psi[basis] = 1
    return W(R0(Wd(R0(W(psi)))))

def run(m, M, fan, pool, seed):
    B, sys, addr = build(m, M, fan, pool)
    comp = compile_circ(B.g, "gidney")
    nwork = B.next
    # data qubit ids: sys=0, addr = 1..m+2 (persistent), workspace >= m+3
    worst = 0.0
    rng = random.Random(seed)
    for basis in range(1 << (m + 3)):
        st = simulate(comp, {basis: 1.0 + 0j}, rng=rng)
        assert all(k >> (m + 3) == 0 for k in st if abs(st[k]) > 1e-9), "workspace not clean"
        ideal = ideal_amp_column(m, M, basis)
        got = np.zeros(1 << (m + 3), dtype=complex)
        for k, a in st.items(): got[k] += a
        worst = max(worst, np.abs(got - ideal).max())
    return worst, nwork

if __name__ == "__main__":
    mmax = int(sys.argv[1]); nt = int(sys.argv[2])
    rng = random.Random(11)
    for m in range(2, mmax + 1):
        Q = 1 << m
        cases = [(Q, 0, Q, 0), (0, 0, 0, 1), (Q, Q, Q, Q - 1), (3 % (Q + 1), 3 % (Q + 1), 3 % (Q + 1), 3 % (Q + 1)),
                 (0, Q, 0, Q), (Q - 1, 0, 0, 0), (1, 1, 2 % (Q + 1), 2 % (Q + 1))]
        cases += [tuple(rng.randint(0, Q) for _ in range(4)) for _ in range(nt)]
        w = 0; wk = 0
        for M in cases:
            if all(v == Q for v in M): continue
            for fan in (1, m):
                for pool in (True, False, "fifo", "phase"):
                    e, nwork = run(m, M, fan, pool, rng.randint(0, 10**6))
                    w = max(w, e); wk = max(wk, nwork)
        print(f"m={m}: {len(cases)} threshold sets x fan{{1,m}} x pool{{T,F}} (random measurement outcomes): max |sim - ideal Amp| = {w:.2e}  (max qubits allocated {wk})", flush=True)
