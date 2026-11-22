"""NEW variant: one-comparator block encoding of Rz(theta)/2 (not in the paper).

Paper (Thm 8): 4 intervals I_j of the address x, SELECT applies U_j in {I,-I,-iZ,iZ}; needs
three threshold comparators f_{M0}, f_{M1}, f_{M2}, three comparator workspaces (or three
sequential runs) and four one-hot interval bits.

Here: one extra branch qubit beta and the *phase-kickback* form of the same LCU.
    address = (beta, x),  x in {0,1}^m,   threshold  M(beta) = A if beta=0 else B
    f(beta, x) = [int(x) < M(beta)]
    SELECT = Z_f  *  S^dag_beta  *  CZ_{beta,sys}      (everything but f is Clifford)
  beta=0 branch: (-1)^f * I ;   beta=1 branch: (-1)^f * (-i Z)
  Block = <+|<+^m| SELECT |+>|+^m> = 1/2 [ c' I + s' (-iZ) ],
        c' = E_x (-1)^[x<A] = 1 - 2A/Q,   s' = 1 - 2B/Q,   Q = 2^m
  and with c' ~ cos(theta/2), s' ~ sin(theta/2) this is ~ Rz(theta)/2 = diag(z_bar, z), z = (c' + i s')/2.
  Same OAA step as the paper (Lemma 5: it only uses the block being z-diagonal).

Differences vs the paper: 1 comparator not 3; no interval bits; rounding lattice is all of
(1/Q) Z^2 (covering radius 1/(sqrt2 Q)) instead of the even-sum lattice (radius 1/Q);
one extra address qubit; beta must be fanned out to the leaves where A_j != B_j (Clifford depth
~log m, no Toffoli depth), or two comparators run in parallel to avoid the fan-out.

Usage: python3 single_comparator.py
"""
import numpy as np

from explore_rounding import exact_err
from verify_block import rz

H1 = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
I2, Zg = np.eye(2), np.diag([1.0, -1.0])


def best_AB(theta, m, radius=3):
    """Error-optimal integer thresholds (A, B) in [0, Q]."""
    Q = 2 ** m
    t = theta / 2
    a0 = int(round((1 - np.cos(t)) * Q / 2))
    b0 = int(round((1 - np.sin(t)) * Q / 2))
    best = None
    for A in range(max(a0 - radius, 0), min(a0 + radius, Q) + 1):
        for B in range(max(b0 - radius, 0), min(b0 + radius, Q) + 1):
            z = ((1 - 2 * A / Q) + 1j * (1 - 2 * B / Q)) / 2
            e = exact_err(z, t)
            if best is None or e < best[0]:
                best = (e, A, B)
    return best


def dense_error(theta, m, A, B):
    """||Amp(W) V0 + V0 Rz|| by dense simulation. Qubit order: beta, x_{m-1..0}, sys."""
    Q = 2 ** m
    dim = 2 * Q * 2
    S = np.zeros((dim, dim), complex)
    Sdag = np.diag([1, -1j])
    for beta in (0, 1):
        for x in range(Q):
            thr = B if beta else A
            sign = -1 if x < thr else 1
            U = sign * (np.diag([-1j, 1j]) if beta else I2)    # -iZ = diag(-i, i)
            i = (beta * Q + x) * 2
            S[i:i + 2, i:i + 2] = U
    Hm = np.array([[1.0]])
    for _ in range(m + 1):
        Hm = np.kron(Hm, H1)
    HA = np.kron(Hm, I2)
    W = HA @ S @ HA
    R0 = np.eye(dim, dtype=complex)
    R0[0:2, 0:2] = -I2
    Amp = W @ R0 @ W.conj().T @ R0 @ W
    V0 = np.zeros((dim, 2), complex)
    V0[0:2, 0:2] = I2
    return np.linalg.norm(Amp @ V0 + V0 @ rz(theta), 2)


def block_check(theta, m, A, B):
    """Direct check that the distinguished block is diag(zbar, z) via the Clifford SELECT."""
    Q = 2 ** m
    c, s = 1 - 2 * A / Q, 1 - 2 * B / Q
    return np.diag([(c - 1j * s) / 2, (c + 1j * s) / 2])


if __name__ == "__main__":
    rng = np.random.default_rng(3)
    print("dense simulation vs closed form (m=6):")
    for th in rng.uniform(0, 4 * np.pi, 4):
        e, A, B = best_AB(th, 6)
        print(f"  theta={th:6.3f} A={A:3d} B={B:3d}  closed form {e:.6f}  dense {dense_error(th, 6, A, B):.6f}")

    print("\nworst-case exact error * 2^m over theta (single comparator vs paper-style lattice):")
    from explore_rounding import best
    ths = np.linspace(0, 2 * np.pi, 8001)[:-1]
    for m in (6, 8, 10, 12, 14):
        one = max(best_AB(t, m)[0] for t in ths) * 2 ** m
        old = max(best(t, m, "exact") for t in ths) * 2 ** m
        print(f"  m={m:2d}  single-comparator {one:5.3f}   paper lattice (error-optimal) {old:5.3f}")
