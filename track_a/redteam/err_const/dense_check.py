"""Dense-simulation check (track_a code, read-only imports) of my closed-form E at adversarial thetas (red-team E22x).
single lattice: single_comparator.dense_error(theta, m, A, B); even lattice: verify_block.full_amp_error with n_j built from (a,b).
Usage: PYTHONDONTWRITEBYTECODE=1 python dense_check.py
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
from finite_m import best_vec, climb
from single_comparator import dense_error
from verify_block import full_amp_error

rng = np.random.default_rng(5)


def ns_from_ab(a, b, m):
    Q = 2 ** m
    n = [max(a, 0), max(-a, 0), max(b, 0), max(-b, 0)]
    slack = Q - sum(n)
    assert slack >= 0 and slack % 2 == 0
    n[0] += slack // 2; n[1] += slack // 2
    return np.array(n)


worst = 0
for m in (5, 6, 7):
    Q = 2 ** m
    # adversarial thetas: hill-climb maximisers + saturation points
    for lat in ('single', 'even'):
        v, t = climb(m, lat, rng, n_start=20000, rounds=12, keep=10)
        ths = [t, 4 * np.pi * rng.random(), 0.0, 1e-3, np.pi, 2 * np.pi, 3 * np.pi - 1e-3, 4 * np.pi - 1e-3]
        for th in ths:
            val, p, q = best_vec(np.array([th]), m, lat)
            eq = val[0] / Q
            if lat == 'single':
                dn = dense_error(th, m, int(p[0]), int(q[0]))
            else:
                ns = ns_from_ab(int(p[0]), int(q[0]), m)
                dn = full_amp_error(th, m, lambda theta, mm, ns=ns: ns)
            worst = max(worst, abs(dn - eq))
            print(f"{lat:6s} m={m} theta={th:9.6f}  (p,q)=({int(p[0])},{int(q[0])})  closed form E={eq:.8f}  dense={dn:.8f}  E*Q={eq*Q:.4f}")
print("max |dense - closed form| =", worst)
