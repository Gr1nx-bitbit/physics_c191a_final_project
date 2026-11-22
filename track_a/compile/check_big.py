"""Larger-m end-to-end simulation of the best compiled circuits (measurement-based uncompute, random outcomes).
usage: python check_big.py one|paper m [ntheta]"""
import sys, time
sys.path.insert(0, "..")
import numpy as np
from explore_rounding import exact_err
from single_comparator import best_AB
from verify_block import tight_ns
from build_one import build_one
from build_paper import build_paper
from core import Cfg
from evaluate import evaluate

kind, m = sys.argv[1], int(sys.argv[2])
nth = int(sys.argv[3]) if len(sys.argv) > 3 else 2
rng = np.random.default_rng(100 + m)
for th in rng.uniform(0, 4 * np.pi, nth):
    t0 = time.time()
    cfg = Cfg(toff="gidney", fast_merge=True, prune_spine=True)
    if kind == "one":
        e_cf, A, B = best_AB(th, m)
        b = build_one(m, A, B, cfg)
    else:
        ns = [int(v) for v in tight_ns(th, m)]
        z = ((ns[0] - ns[1]) + 1j * (ns[2] - ns[3])) / 2 ** m
        e_cf = float(exact_err(z, th / 2))
        b = build_paper(m, ns, cfg, "persist")
    e, leak, supp = evaluate(b, th, uncompute="meas", seed=int(th * 1000))
    print(f"{kind} m={m} th={th:.4f} sim={e:.10f} closed={e_cf:.10f} diff={abs(e-e_cf):.1e} leak={leak:.1e} "
          f"nq={b['nq']} support={supp} time={time.time()-t0:.0f}s", flush=True)
