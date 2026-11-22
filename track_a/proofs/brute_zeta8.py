"""Exhaustive check (all (Q+1)^4 integer vectors n in [-Q/2,Q/2]^4) that zeta8_cover.best_error finds the global minimum of E.
usage: python brute_zeta8.py"""
import numpy as np
from zeta8_cover import best_error

OM = np.exp(1j * np.pi / 4)
worst = 0
rng = np.random.default_rng(9)
for m in (3, 4, 5):
    Q = 2 ** m
    h = Q // 2
    r = np.arange(-h, h + 1)
    N = np.array(np.meshgrid(r, r, r, r, indexing='ij')).reshape(4, -1)
    sig = N[0] + N[1] * OM + N[2] * OM ** 2 + N[3] * OM ** 3
    for t in list(rng.uniform(0, 2 * np.pi, 60)) + [0.0, np.pi / 8, np.pi / 4]:
        X, Y = None, None
        u = (sig - Q * np.exp(1j * t)) / 2 * np.exp(-1j * t)       # radial + i tangential, units 1/Q in z
        G = 4 * u.imag ** 2 + 12 * u.real ** 2 + 8 / Q * u.real * (u.imag ** 2 + u.real ** 2)
        e_brute = np.sqrt(max(G.min(), 0)) / Q
        e_fast = best_error(t, Q)[0]
        worst = max(worst, abs(e_brute - e_fast) / max(e_brute, 1e-300))
        if abs(e_brute - e_fast) > 1e-12 * max(1, e_brute):
            print("MISMATCH", m, t, e_brute, e_fast)
print("max relative difference brute vs fast search:", worst)
