"""Continuum constants when Clifford (S: theta -> theta + pi/2, t -> t + pi/4) or T (theta -> theta + pi/4, t -> t + pi/8)
output corrections are allowed:  c_shift(K) = sup_t min_{k} CR(t + k*pi/(2K)),  K = 2 (S only), 4 (S and T).
CR(t) = covering radius of the E*Q metric lattice (single comparator) = circumradius of the Gauss-reduced triangle."""
import numpy as np

W = np.diag([2.0, 2 * np.sqrt(3)])


def reduce_basis(b1, b2):
    while True:
        if b1 @ b1 > b2 @ b2:
            b1, b2 = b2, b1
        mu = round((b1 @ b2) / (b1 @ b1))
        if mu == 0:
            break
        b2 = b2 - mu * b1
    if b1 @ b2 < 0:
        b2 = -b2
    return b1, b2


def CR(t, A=12.0):
    s, c = np.sin(t), np.cos(t)
    R = np.array([[-s, c], [c, s]])
    B = np.diag([2.0, np.sqrt(A)]) @ R
    b1, b2 = reduce_basis(B[:, 0].copy(), B[:, 1].copy())
    a, b, cc = np.linalg.norm(b1), np.linalg.norm(b2), np.linalg.norm(b2 - b1)
    return a * b * cc / (2 * abs(b1[0] * b2[1] - b1[1] * b2[0]))


ts = np.linspace(0, np.pi / 2, 20001)
base = np.array([CR(t) for t in ts])
print("no shift   : sup CR_single =", base.max(), " even = sqrt2 * same =", np.sqrt(2) * base.max())
for K, name in ((2, "S (Clifford) shifts, t += pi/4"), (4, "S and T shifts, t += pi/8")):
    step = np.pi / (2 * K)
    best = np.array([min(CR(t + k * step) for k in range(K)) for t in ts])
    i = best.argmax()
    print(f"{name:34s}: sup_t min_k CR = {best[i]:.6f} at t = {np.degrees(ts[i]):.3f} deg  (even lattice: {np.sqrt(2) * best[i]:.6f});  bits saved vs 2.0: {np.log2(2 / best[i]):.3f}")
# radial weight sweep: E^2 Q^2 = 4 x^2 + A y^2 ; A = 12 (cubic).   (A -> 0 : flat amplification)
print("A (radial weight)  sup_t CR_single   sup_t CR_even")
for A in (12.0, 10.0, 9.87, 8.0, 6.0, 4.0, 2.0, 1.0, 0.25, 0.04):
    v = np.array([CR(t, A) for t in ts])
    ve = np.array([CR(t + np.pi / 4, A) for t in ts])
    print(f"  {A:6.2f}   {v.max():.4f}   {np.sqrt(2)*ve.max():.4f}")
