"""Check the gridsynth baseline: composition of words, true achieved error (fixed phase / up to phase / diamond-ish),
and a layer-count that merges Cliffords."""
import sys, collections
import numpy as np, mpmath
from pygridsynth.gridsynth import gridsynth_gates
mpmath.mp.dps = 120
rng = np.random.default_rng(5)
H = mpmath.matrix([[1, 1], [1, -1]]) / mpmath.sqrt(2)
S = mpmath.matrix([[1, 0], [0, 1j]]); T = mpmath.matrix([[1, 0], [0, mpmath.exp(1j * mpmath.pi / 4)]])
X = mpmath.matrix([[0, 1], [1, 0]]); W = mpmath.exp(1j * mpmath.pi / 4)
G = dict(H=H, S=S, T=T, X=X)

def mat(word):
    M = mpmath.eye(2)
    for ch in word:           # word is applied right-to-left as an operator product? test both below
        M = M * (W if ch == "W" else G[ch]) if ch != "W" else M * W
    return M

def opnorm(A):
    # 2x2 operator norm via largest singular value
    AH = A.H * A
    tr = AH[0, 0] + AH[1, 1]; det = mpmath.det(AH)
    lam = (tr + mpmath.sqrt(tr ** 2 - 4 * det)) / 2
    return mpmath.sqrt(abs(lam))

def rz(th): return mpmath.matrix([[mpmath.exp(-1j * th / 2), 0], [0, mpmath.exp(1j * th / 2)]])

def best_phase_dist(U, V):
    # min over phi of ||U - e^{i phi} V||: for 2x2 unitaries = 2 sin(...) via eigenphase spread; compute numerically
    M = V.H * U
    # eigenvalues e^{i a}, e^{i b}; min_phi ||M - e^{i phi}|| = 2 sin(|a-b|/4)
    tr = M[0, 0] + M[1, 1]; det = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
    disc = mpmath.sqrt(tr ** 2 - 4 * det)
    l1, l2 = (tr + disc) / 2, (tr - disc) / 2
    d = abs(mpmath.arg(l1) - mpmath.arg(l2))
    d = min(d, 2 * mpmath.pi - d)
    return 2 * mpmath.sin(d / 4)

for ee in (3, 6, 10, 20, 40):
    eps = mpmath.mpf(10) ** (-ee)
    rows = []
    for _ in range(6):
        th = mpmath.mpf(float(rng.uniform(0, 2 * np.pi)))
        w = gridsynth_gates(theta=th, epsilon=eps)
        c = collections.Counter(w)
        U = rz(th)
        # try both word orders; pick the one that approximates
        res = []
        for wd in (w, w[::-1]):
            M = mpmath.eye(2)
            for ch in wd:
                M = M * (W * mpmath.eye(2) if ch == "W" else G[ch])
            res.append(M)
        Ms = res
        e_fixed = [opnorm(M - U) for M in Ms]
        e_phase = [best_phase_dist(M, U) for M in Ms]
        k = 0 if e_phase[0] < e_phase[1] else 1
        # depth with Clifford merging: T gates separated by Clifford words; count 1 layer per maximal Clifford run
        runs = 0; prev_T = False
        wd = [ch for ch in (w if k == 0 else w[::-1]) if ch != "W"]
        depth_merge = 0; in_cl = False
        for ch in wd:
            if ch == "T":
                depth_merge += 1; in_cl = False
            else:
                if not in_cl: depth_merge += 1
                in_cl = True
        rows.append((c["T"], len(w), len(wd), depth_merge, float(e_fixed[k]), float(e_phase[k])))
    r = np.array(rows)
    print(f"eps=1e-{ee}: T {r[:,0].mean():.1f}  len(with W) {r[:,1].mean():.1f}  len(no W) {r[:,2].mean():.1f}  depth(clifford runs merged) {r[:,3].mean():.1f} "
          f" achieved err fixed-phase max/eps {r[:,4].max()/float(eps):.2f}  up-to-phase max/eps {r[:,5].max()/float(eps):.2f}")
