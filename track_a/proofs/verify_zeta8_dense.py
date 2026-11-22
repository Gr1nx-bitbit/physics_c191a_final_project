"""Dense end-to-end simulation of the 4-type (Z[omega]) single-comparator block encoding + one OAA step.

Registers: beta (2 qubits, j = 0..3), x (m qubits), system (1 qubit).  Comparator workspace suppressed (clean, see E002/E100).
SELECT = sum_j |j><j|_beta (x) sum_x (-1)^{[x < M_j]} |x><x| (x) Rz(j pi/2),  Rz(j pi/2) = diag(omega^-j, omega^j).
W = H^{(beta,x)} SELECT H^{(beta,x)};  Amp(W) = W R0 W^dag R0 W;  error = || Amp(W) V0 + V0 Rz(theta) ||_op.
Compared with the closed form E = sqrt(2 - 2 alpha(|z|) cos(arg z - theta/2)), z = (1/(2Q)) sum_j n_j omega^j, n_j = Q/2 - M_j.
Usage: python verify_zeta8_dense.py [m_max]
"""
import sys
import numpy as np
from zeta8_cover import best_error

OM = np.exp(1j * np.pi / 4)
H1 = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
I2 = np.eye(2)


def rz(theta):
    return np.diag([np.exp(-1j * theta / 2), np.exp(1j * theta / 2)])


def dense_error(theta, m, ns):
    Q = 2 ** m
    M = [Q // 2 - n for n in ns]
    assert all(0 <= x <= Q for x in M), M
    na = 2 + m
    dim = 2 ** na * 2
    diag = np.zeros(dim, complex)
    S = np.zeros((dim, dim), complex)
    for j in range(4):
        U = np.diag([OM ** (-j), OM ** j])
        for x in range(Q):
            sign = -1 if x < M[j] else 1
            i = ((j << m) + x) * 2
            S[i:i + 2, i:i + 2] = sign * U
    Hm = np.array([[1.0]])
    for _ in range(na):
        Hm = np.kron(Hm, H1)
    HA = np.kron(Hm, I2)
    W = HA @ S @ HA
    R0 = np.eye(dim, dtype=complex)
    R0[0:2, 0:2] = -I2
    Amp = W @ R0 @ W.conj().T @ R0 @ W
    V0 = np.zeros((dim, 2), complex)
    V0[0:2, 0:2] = I2
    blk = (V0.conj().T @ W @ V0)
    return np.linalg.norm(Amp @ V0 + V0 @ rz(theta), 2), blk


def closed_form(theta, m, ns):
    Q = 2 ** m
    z = sum(n * OM ** j for j, n in enumerate(ns)) / (2 * Q)
    r = abs(z)
    return np.sqrt(max(2 - 2 * (3 * r - 4 * r ** 3) * np.cos(np.angle(z) - theta / 2), 0)), z


if __name__ == '__main__':
    mmax = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    rng = np.random.default_rng(5)
    worst = 0
    for m in range(3, mmax + 1):
        Q = 2 ** m
        for theta in list(rng.uniform(0, 4 * np.pi, 5)) + [0.0, np.pi, 0.03]:
            t = theta / 2
            # reduce t into [0,pi/8]-agnostic search: best_error works for any t (box is symmetric), n = best tuple
            e_cf, ns, _ = best_error(t % (2 * np.pi), Q)
            e_d, blk = dense_error(theta, m, ns)
            e_c, z = closed_form(theta, m, ns)
            dblk = np.abs(blk - np.diag([np.conj(z), z])).max()
            worst = max(worst, abs(e_d - e_c), dblk)
            print(f"m={m} theta={theta:7.4f} n={ns} dense={e_d:.6e} closed={e_c:.6e} (search {e_cf:.3e}) block-err={dblk:.1e}", flush=True)
    print("max |dense - closed|, |block - diag(zbar,z)| =", worst)
