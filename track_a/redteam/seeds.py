"""Measurement outcomes: the compiled Gidney circuits give the same error for every outcome record."""
import math, random
from run_sim import *
m = 4
worst = 0
for th in (0.7, 2.9, 5.1, 9.0):
    e, nn, z = best_paper_thr(th, m)
    thr = (nn[0], nn[0] + nn[1], nn[0] + nn[1] + nn[2])
    eo, A, B, zo = best_one_AB(th, m)
    for seed in range(10):
        for name, (circ, al), ex in (("paper", build_amp_paper(m, thr, "gidney", True, True), e),
                                      ("one", build_amp_one(m, A, B, "gidney", True), eo)):
            comp = compile_circ(circ, "gidney")
            s_q = m if name == "paper" else m + 1
            errs = []
            for k in (0, 1):
                st = simulate(comp, {(k << s_q): 1.0}, rng=random.Random(seed), check=False)
                ph = -np.exp(-1j * th / 2) if k == 0 else -np.exp(1j * th / 2)
                d = sum(abs(st.get(key, 0) - (ph if key == (k << s_q) else 0)) ** 2 for key in set(st) | {k << s_q})
                errs.append(math.sqrt(d))
            worst = max(worst, abs(max(errs) - ex))
print("max |sim - closed form| over 4 angles x 10 outcome seeds x 2 circuits:", worst)
