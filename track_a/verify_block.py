"""Numerical check of Lemma 2 (dyadic rounding), Lemma 5 (robust OAA) and Thm 8 end-to-end.

W_z = H_A SELECT H_A on address(m) + system(1) with the comparison workspace suppressed
(it is clean at the points that matter; verify_comparator.py checks that). SELECT is
diagonal in the address basis: x in interval j gets U_j in {I, -I, -iZ, iZ}.
Cost is a dense 2^(m+1) unitary, so m <= ~9.

Usage: python3 verify_block.py
"""
import numpy as np

rng = np.random.default_rng(0)
I2 = np.eye(2)
Z = np.diag([1.0, -1.0])
UJ = [I2, -I2, -1j * Z, 1j * Z]


def rz(theta):
    return np.diag([np.exp(-1j * theta / 2), np.exp(1j * theta / 2)])


def paper_ns(theta, m):
    """Lemma 2: largest-remainder rounding of (p0..p3)."""
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    p = np.array([1 + c, 1 - c, 1 + s, 1 - s]) / 4
    Q = 2 ** m
    a = np.floor(Q * p).astype(int)
    r = Q - a.sum()
    order = np.argsort(-(Q * p - a))
    a[order[:r]] += 1
    return a


def tight_ns(theta, m):
    """Nearest point of {(a,b): a = b mod 2} to 2^m * (cos, sin)(theta/2)/2, then split into n_j."""
    Q = 2 ** m
    tx, ty = Q * np.cos(theta / 2) / 2, Q * np.sin(theta / 2) / 2
    best = None
    for a in (np.floor(tx), np.floor(tx) + 1):
        for b in (np.floor(ty), np.floor(ty) + 1):
            for da in (-1, 0, 1):          # ensure parity class is covered
                A, B = int(a + da), int(b)
                if (A - B) % 2:
                    continue
                d = (A - tx) ** 2 + (B - ty) ** 2
                if best is None or d < best[0]:
                    best = (d, A, B)
    _, A, B = best
    # n0 - n1 = A, n2 - n3 = B, sum = Q. Take minimal positive parts then pad pairs.
    n = [max(A, 0), max(-A, 0), max(B, 0), max(-B, 0)]
    slack = Q - sum(n)
    assert slack >= 0 and slack % 2 == 0, (slack, A, B, Q)
    n[0] += slack // 2
    n[1] += slack // 2
    return np.array(n)


def block_error(theta, m, ns):
    n = ns(theta, m)
    z = ((n[0] - n[1]) + 1j * (n[2] - n[3])) / 2 ** m
    return abs(z - 0.5 * np.exp(1j * theta / 2)), n


def full_amp_error(theta, m, ns):
    n = ns(theta, m)
    Q = 2 ** m
    assert n.sum() == Q
    j = np.repeat(np.arange(4), n)          # interval index per address x
    # W = H S H on address, tensor identity on system. Build blockwise.
    Hm = np.array([[1]])
    H1 = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    for _ in range(m):
        Hm = np.kron(Hm, H1)
    S = np.zeros((2 * Q, 2 * Q), complex)
    for x in range(Q):
        S[2 * x:2 * x + 2, 2 * x:2 * x + 2] = UJ[j[x]]
    HA = np.kron(Hm, I2)
    W = HA @ S @ HA
    R0 = np.eye(2 * Q, dtype=complex)
    R0[0:2, 0:2] = -I2                      # I - 2|0^m><0^m| (x) I
    A = W @ R0 @ W.conj().T @ R0 @ W
    V0 = np.zeros((2 * Q, 2), complex)
    V0[0:2, 0:2] = I2
    return np.linalg.norm(A @ V0 + V0 @ rz(theta), 2)


if __name__ == "__main__":
    thetas = rng.uniform(0, 4 * np.pi, 400)
    print("Lemma 2 block error |z - e^{i th/2}/2| * 2^m, worst over 400 random theta")
    for m in range(4, 15):
        wp = max(block_error(t, m, paper_ns)[0] for t in thetas) * 2 ** m
        wt = max(block_error(t, m, tight_ns)[0] for t in thetas) * 2 ** m
        print(f"  m={m:2d}  paper {wp:5.3f} (bound 2sqrt2={2*np.sqrt(2):.3f})   tight {wt:5.3f} (bound 1)")

    print("\nEnd-to-end ||Amp(W) V0 + V0 Rz|| (dense simulation), worst over 60 theta")
    print("  m   delta=block err   sqrt13*delta   measured   5*delta   measured<=sqrt13*delta")
    for m in range(3, 10):
        for ns, name in ((paper_ns, "paper"), (tight_ns, "tight")):
            ws, wd, wm = 0, 0, 0
            for t in thetas[:60]:
                d, _ = block_error(t, m, ns)
                e = full_amp_error(t, m, ns)
                if d <= 1 / 8:
                    ok = e <= np.sqrt(13) * d + 1e-12
                    ws += not ok
                wd, wm = max(wd, d), max(wm, e)
            print(f"  {m} {name:5s} {wd:.2e}  {np.sqrt(13)*wd:.2e}  {wm:.2e}  {5*wd:.2e}  violations={ws}")
