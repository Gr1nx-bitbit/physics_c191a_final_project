"""Verify the compiled one-comparator circuit against the closed form (explore_rounding.exact_err).
usage: python check_one.py [mmin mmax ntheta]"""
import sys
sys.path.insert(0, "..")
import numpy as np
from explore_rounding import exact_err
from single_comparator import best_AB
from build_one import build_one
from core import Cfg
from evaluate import evaluate

mmin, mmax, nth = (int(a) for a in sys.argv[1:4]) if len(sys.argv) > 3 else (4, 6, 4)
rng = np.random.default_rng(11)
worst = 0
for m in range(mmin, mmax + 1):
    ths = list(rng.uniform(0, 4 * np.pi, nth)) + [0.0, 2 * np.pi, np.pi, 3 * np.pi, 3 * np.pi - 0.01]   # includes Q-threshold edge cases
    for th in ths:
        e_cf, A, B = best_AB(th, m)
        for toff in ("std7", "gidney"):
            for unc in ("unitary", "meas"):
                if toff == "std7" and unc == "meas":
                    continue
                b = build_one(m, A, B, Cfg(toff=toff))
                e, leak, supp = evaluate(b, th, uncompute=unc, force=(1 if unc == "meas" else None))
                worst = max(worst, abs(e - e_cf))
                print(f"m={m} th={th:6.3f} A={A:3d} B={B:3d} {toff:6s} {unc:8s} sim={e:.8f} closed={e_cf:.8f} "
                      f"diff={abs(e-e_cf):.1e} workspace_leak={leak:.1e} nq={b['nq']} supp={supp}")
print("max |sim - closed form| =", worst)
