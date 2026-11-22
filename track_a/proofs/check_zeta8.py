"""Simulate the compiled 4-type circuit (all qubits, workspace included) and compare with the closed form.
usage: python check_zeta8.py m_lo m_hi n_theta"""
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "compile"))
import numpy as np
from core import Cfg
from evaluate import evaluate
from build_zeta8 import build_zeta8
from zeta8_cover import best_error
from verify_zeta8_dense import closed_form

mlo, mhi, nth = (int(a) for a in sys.argv[1:4]) if len(sys.argv) > 3 else (3, 6, 4)
rng = np.random.default_rng(21)
worst = 0
for m in range(mlo, mhi + 1):
    Q = 2 ** m
    ths = list(rng.uniform(0, 4 * np.pi, nth)) + [0.0, np.pi, 2 * np.pi, 0.02]
    for th in ths:
        _, ns, _ = best_error((th / 2) % (2 * np.pi), Q)
        Ms = [Q // 2 - n for n in ns]
        e_c, _ = closed_form(th, m, ns)
        for toff, unc in (("std7", "unitary"), ("gidney", "unitary"), ("gidney", "meas")):
            b = build_zeta8(m, Ms, Cfg(toff=toff))
            e, leak, supp = evaluate(b, th, uncompute=unc, force=(1 if unc == "meas" else None))
            worst = max(worst, abs(e - e_c))
            print(f"m={m} th={th:6.3f} M={Ms} {toff:6s} {unc:8s} sim={e:.8e} closed={e_c:.8e} diff={abs(e-e_c):.1e} leak={leak:.1e} nq={b['nq']} supp={supp}", flush=True)
print("max |sim - closed form| =", worst)
