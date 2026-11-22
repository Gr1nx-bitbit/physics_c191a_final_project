"""Independent sampled check of certify_shift.py (K=2: S correction): max over theta of min(E(theta), E(theta + pi/2)) * 2^m
with the float implementation of single_comparator.best_AB (A,B clamped), at m=10 and 12; must be <= certified 1.6319 / 1.6572.
usage: python shift_check_sampled.py"""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
from single_comparator import best_AB

rng = np.random.default_rng(4)
for m, cert in ((10, 1.6319), (12, 1.6572)):
    Q = 2 ** m
    best = 0
    # theta = 2t; worst t = pi/8 (mod pi/4) in the continuum; sample near it and uniformly
    ths = np.concatenate([rng.uniform(0, 2 * np.pi, 6000),
                          np.pi / 4 + rng.normal(0, 0.05, 6000) + rng.integers(0, 8, 6000) * np.pi / 4,
                          np.pi / 4 + rng.normal(0, 0.002, 6000) + rng.integers(0, 8, 6000) * np.pi / 4])
    for th in ths:
        e = min(best_AB(th, m, radius=3)[0], best_AB(th + np.pi / 2, m, radius=3)[0]) * Q
        best = max(best, e)
    print(f"m={m}: sampled max of min over S-shift of E*2^m = {best:.4f}   (certified upper bound {cert})")
