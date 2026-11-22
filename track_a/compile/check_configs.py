"""Simulate EVERY compiled variant listed in resources.variants() (the circuits whose resources are reported) end to end
and compare with the closed form.  usage: python check_configs.py [mmin mmax ntheta]
Modes: gidney variants are simulated with measurement-based uncompute, forced outcome 0, forced outcome 1 and random."""
import sys
sys.path.insert(0, "..")
import numpy as np
from explore_rounding import exact_err
from single_comparator import best_AB
from verify_block import tight_ns
from build_one import build_one
from build_paper import build_paper
from core import Cfg
from evaluate import evaluate
from gates import expand
from resources import variants

mmin, mmax, nth = (int(a) for a in sys.argv[1:4]) if len(sys.argv) > 3 else (4, 7, 3)
rng = np.random.default_rng(21)
worst, leak_w, nrun = 0.0, 0.0, 0
for m in range(mmin, mmax + 1):
    ths = list(rng.uniform(0, 4 * np.pi, nth)) + [0.0, 3 * np.pi]
    for th in ths:
        e1, A, B = best_AB(th, m)
        ns = [int(v) for v in tight_ns(th, m)]
        z = ((ns[0] - ns[1]) + 1j * (ns[2] - ns[3])) / 2 ** m
        e3 = float(exact_err(z, th / 2))
        for name, kind, var, kw, _ in variants():
            cfg = Cfg(**kw)
            b = build_one(m, A, B, cfg) if kind == "one" else build_paper(m, ns, cfg, var)
            e_cf = e1 if kind == "one" else e3
            modes = [("unitary", None, 0)] if kw["toff"] == "std7" else \
                [("unitary", None, 0), ("meas", 0, 0), ("meas", 1, 0), ("meas", None, 7)]
            ex_cache = {}
            for unc, force, seed in modes:
                e, leak, supp = evaluate(b, th, uncompute=unc, force=force, seed=seed)
                worst = max(worst, abs(e - e_cf)); leak_w = max(leak_w, leak); nrun += 1
                if abs(e - e_cf) > 1e-9 or leak > 1e-12:
                    print("FAIL", m, th, name, unc, force, e, e_cf, leak)
print(f"runs={nrun}  max |sim-closed|={worst:.2e}  max workspace leak={leak_w:.2e}")
