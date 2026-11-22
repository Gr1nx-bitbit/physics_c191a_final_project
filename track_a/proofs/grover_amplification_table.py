"""Radial penalty of Grover/Chebyshev amplification T_n (n = 2k+1, block norm r0 = sin(pi/(2n))) and the resulting continuum constant.
E^2 Q^2 = x'^2 + w y'^2 in unit-circle coordinates (lattice 2 Z^2/Q), w = |P''(r0)| r0^2 = n^2 tan^2(pi/(2n)); in the 4x^2 + A y^2 form, A = 4 w.
(n = 3: the paper's cubic, A = 12.)  Self-contained.   usage: python grover_amplification_table.py"""
import math
import numpy as np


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


def CR(t, A):
    s, c = np.sin(t), np.cos(t)
    B = np.diag([2.0, np.sqrt(A)]) @ np.array([[-s, c], [c, s]])
    b1, b2 = reduce_basis(B[:, 0].copy(), B[:, 1].copy())
    a, b, cc = np.linalg.norm(b1), np.linalg.norm(b2), np.linalg.norm(b2 - b1)
    return a * b * cc / (2 * abs(b1[0] * b2[1] - b1[1] * b2[0]))


if __name__ == '__main__':
    ts = np.linspace(0, np.pi / 2, 4001)
    print("n   w=|P''|r0^2   A=4w   sup_t CR (single)   bits saved vs n=3")
    for n in (3, 5, 7, 9, 15, 31, 101):
        w = n ** 2 * math.tan(math.pi / (2 * n)) ** 2
        v = max(CR(t, 4 * w) for t in ts)
        print(f"{n:3d} {w:8.4f} {4*w:8.3f} {v:8.4f} {math.log2(2/v):7.3f}")
    print("limit n -> infinity: w = pi^2/4 = %.4f, A = pi^2 = %.3f" % (math.pi ** 2 / 4, math.pi ** 2))
