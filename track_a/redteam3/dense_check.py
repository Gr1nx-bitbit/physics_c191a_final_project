"""Reduced dense simulation (beta, x, sys) with the optimal weight vectors found by the exhaustive search, m=3..7,
and full gate-level (gatesim.FourType, all workspace) at m=3,4,5.  Compares the TRUE operator-norm error
||Amp(W) V0 + V0 Rz(theta)|| with the exhaustive-search optimum E_best(t) (computed from the closed form)."""
import math, sys
import numpy as np
from search import points_fast, E_of, brute_best
from gatesim import FourType, OM

def best_vec(t, m):
    Q = 2 ** m
    chi = 14.0
    eps = 1e-3
    while True:
        phi, rho, al, n = points_fast(m, t - eps, t + eps, chi, margin=chi / Q**2 * 3)
        if len(phi):
            ek = np.sqrt(rho + 4 * al * np.sin((phi - t) / 2) ** 2)
            k = np.argmin(ek)
            if ek[k] <= chi / Q**2 * 0.99:
                return float(ek[k]), tuple(int(v) for v in n[:, k])
        chi *= 1.5

def dense_error(m, M, thetas):
    """Dimension 2^(2+m+1); qubit order (sys, b0, b1, x...).  W = H^{m+2} D H^{m+2}, D = sign(f) * U_beta from the physical gates."""
    Q = 2 ** m
    na = m + 2
    dimA = 1 << na
    # addr index a = b0 + 2 b1 + 4 x ; D acts as 2x2 diagonal per address
    Dg = np.zeros((dimA, 2), complex)
    ph_tdg, ph_sdg = np.conj(OM), -1j
    for a in range(dimA):
        b0, b1, x = a & 1, (a >> 1) & 1, a >> 2
        j = b0 + 2 * b1
        sign = -1 if x < M[j] else 1
        for s in (0, 1):
            ph = sign
            if b0: ph *= ph_tdg * (1j if s else 1)      # T^dag(b0) then CS(b0,sys)
            if b1: ph *= ph_sdg * (-1 if s else 1)      # S^dag(b1) then CZ(b1,sys)
            Dg[a, s] = ph
    # walsh-hadamard on address
    def Hall(v):
        v = v.reshape([2] * na + [2]) if False else v
        out = v.copy()
        h = 1
        while h < dimA:
            o = out.reshape(-1, 2, h, out.shape[-1])
            a_, b_ = o[:, 0].copy(), o[:, 1].copy()
            o[:, 0], o[:, 1] = (a_ + b_) / math.sqrt(2), (a_ - b_) / math.sqrt(2)
            h *= 2
        return out
    def W(v):          # v: (dimA, 2) with columns = sys basis ; sys-diagonal D
        return Hall(Dg * Hall(v))
    def Wd(v):
        return Hall(np.conj(Dg) * Hall(v))
    def R0(v):
        v = v.copy(); v[0, :] *= -1; return v
    V0 = np.zeros((dimA, 2), complex); V0[0, 0] = 1; V0[0, 1] = 0
    # sys is a tensor factor: state (addr, sys) ; D is sys-diagonal so each sys column evolves separately but D depends on s.
    cols = []
    A = np.zeros((dimA, 2, 2), complex)      # A[addr, sys_out, sys_in]
    for s in (0, 1):
        v = np.zeros((dimA, 2), complex); v[0, s] = 1
        # D acts per sys component
        def Wf(v, dag=False):
            out = np.zeros_like(v)
            for s2 in (0, 1):
                d = Dg[:, s2] if not dag else np.conj(Dg[:, s2])
                col = v[:, s2:s2 + 1]
                out[:, s2:s2 + 1] = Hall(d[:, None] * Hall(col))
            return out
        w = Wf(v); w = R0(w); w = Wf(w, True); w = R0(w); w = Wf(w)
        A[:, :, s] = w
    res = []
    for th in thetas:
        Rz = np.diag([np.exp(-1j * th / 2), np.exp(1j * th / 2)])
        M2 = A.copy()
        M2[0] += Rz                    # V0 Rz only lives at addr = 0
        res.append(np.linalg.norm(M2.reshape(dimA * 2, 2), 2))
    return res

if __name__ == "__main__":
    rng = np.random.default_rng(7)
    print("reduced dense (all of beta,x,sys; physical phase gates) vs exhaustive optimum")
    for m in range(3, 8):
        Q = 2 ** m
        worst = 0
        for t in rng.uniform(0.15, 1.4, 6):
            e, n = best_vec(t, m)
            M = tuple(Q // 2 - nj for nj in n)
            assert all(0 <= v <= Q for v in M)
            d = dense_error(m, M, [2 * t])[0]
            worst = max(worst, abs(d - e))
            if m <= 5:
                eb = brute_best(t, m)[0]
                worst = max(worst, abs(eb - e))
        print(f"  m={m}: max |dense operator-norm error - exhaustive optimum| over 6 thetas = {worst:.2e}   (E*4^m of last: {e*Q*Q:.3f})")
    print("gate-level with all workspace (gatesim) at the optimal vector, m=3,4,5:")
    for m in (3, 4, 5):
        Q = 2 ** m
        worst = 0
        for t in rng.uniform(0.15, 1.4, 3):
            e, n = best_vec(t, m)
            M = tuple(Q // 2 - nj for nj in n)
            F = FourType(m, M)
            e1, e2 = F.error([2 * t])
            worst = max(worst, abs(e1[0] - e))
        print(f"  m={m}: qubits {F.n}: max |gate-level error - optimum| = {worst:.2e}")
