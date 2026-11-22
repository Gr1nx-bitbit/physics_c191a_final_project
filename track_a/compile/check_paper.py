"""Verify compiled paper (3-comparator) circuits vs the closed form.  usage: python check_paper.py [mmin mmax ntheta]"""
import sys
sys.path.insert(0, "..")
import numpy as np
from explore_rounding import exact_err
from verify_block import paper_ns, tight_ns
from build_paper import build_paper
from core import Cfg
from evaluate import evaluate

mmin, mmax, nth = (int(a) for a in sys.argv[1:4]) if len(sys.argv) > 3 else (4, 6, 3)
rng = np.random.default_rng(5)
worst = 0
for m in range(mmin, mmax + 1):
    ths = list(rng.uniform(0, 4 * np.pi, nth)) + [0.0, np.pi, 2 * np.pi, 3 * np.pi]
    for th in ths:
        for nsf in (paper_ns, tight_ns):
            ns = [int(v) for v in nsf(th, m)]
            z = ((ns[0] - ns[1]) + 1j * (ns[2] - ns[3])) / 2 ** m
            e_cf = float(exact_err(z, th / 2))
            for variant in ("seq", "par", "persist"):
                for toff, unc in (("std7", "unitary"), ("gidney", "unitary"), ("gidney", "meas")):
                    cfg = Cfg(toff=toff, fast_merge=(variant != "seq"), prune_spine=(variant != "seq"))
                    b = build_paper(m, ns, cfg, variant)
                    e, leak, supp = evaluate(b, th, uncompute=unc, force=(1 if unc == "meas" else None))
                    worst = max(worst, abs(e - e_cf))
                    print(f"m={m} th={th:6.3f} {nsf.__name__:9s} ns={ns} {variant:7s} {toff:6s} {unc:8s} sim={e:.8f} "
                          f"closed={e_cf:.8f} diff={abs(e-e_cf):.1e} leak={leak:.1e} nq={b['nq']}")
print("max |sim - closed form| =", worst)
