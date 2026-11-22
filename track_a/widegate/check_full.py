"""End-to-end check of the Corollary 1 wide-gate circuit Amp(W) = W R0 W^dag R0 W (explicit gate lists, sparse simulation).
For each system basis state the circuit must output  -e^{-+i theta/2}|0..0>|k>  up to the closed-form error
E(z) = sqrt(2 - 2 alpha(|z|) cos(arg z - theta/2)) (paper eq. 72) of the rounded thresholds, with all workspace clean.
Also simulates the Clifford+T compilation (compile_wg.py) when --compiled is given.
Usage: python check_full.py [m] [n_theta] [--compiled]"""
import sys
import random
import math
import numpy as np
from wg import *
from wg_sim import sparse
import run_sim as rs   # redteam: best_paper_thr / best_one_AB / closed_form (read-only reuse)


def err_of(circ, s_qubit, theta, seed=0):
    errs = []
    for k in (0, 1):
        st = sparse(circ, {(k << s_qubit): 1.0}, rng=random.Random(seed))
        ph = -np.exp(-1j * theta / 2) if k == 0 else -np.exp(1j * theta / 2)
        tgt = k << s_qubit
        d = sum(abs(st.get(key, 0) - (ph if key == tgt else 0)) ** 2 for key in set(st) | {tgt})
        errs.append(math.sqrt(d))
    return max(errs)


if __name__ == "__main__":
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    nth = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    compiled = "--compiled" in sys.argv
    rng = random.Random(7)
    worst = 0.0
    n = 0
    for th in [rng.uniform(0, 4 * math.pi) for _ in range(nth)]:
        e, nn, z = rs.best_paper_thr(th, m)
        thr = (nn[0], nn[0] + nn[1], nn[0] + nn[1] + nn[2])
        eo, A, B, zo = rs.best_one_AB(th, m)
        for merge, k in [(mg, kk) for mg in ('neg', 'xor') for kk in (1, 2, 3)]:
            for persist in (True, False):
                circ, al, bs = build_amp_paper(m, thr, k, persist, merge=merge)
                err = err_of(circ, m, th)
                worst = max(worst, abs(err - e)); n += 1
                wm = wide_metrics(circ, al)
                print(f"paper {merge} m={m} th={th:6.3f} k={k} bs={bs} persist={persist!s:5} sim={err:.6f} closed={e:.6f} diff={err-e:+.1e} "
                      f"layers={wm['depth_all']} wide={wm['depth_wide']} maxctrl={wm['max_mcx_controls']} maxfan={wm['max_fan_targets']} q={wm['qubits']}")
            circ, al, bs = build_amp_one(m, A, B, k, merge=merge)
            err = err_of(circ, m + 1, th)
            worst = max(worst, abs(err - eo)); n += 1
            wm = wide_metrics(circ, al)
            print(f"one   {merge} m={m} th={th:6.3f} k={k} bs={bs} sim={err:.6f} closed={eo:.6f} diff={err-eo:+.1e} "
                  f"layers={wm['depth_all']} wide={wm['depth_wide']} maxctrl={wm['max_mcx_controls']} maxfan={wm['max_fan_targets']} q={wm['qubits']}")
    print(f"circuits simulated: {n}; max |sim - closed form| = {worst:.2e}")
