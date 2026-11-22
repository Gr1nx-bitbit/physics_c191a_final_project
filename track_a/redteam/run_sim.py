"""End-to-end correctness simulation of the gate lists in build.py (compiled to Clifford+T where requested).

For each system basis state k the circuit is block diagonal, so we simulate |0..0>|k> through Amp(W), and
compare against -e^{-+i theta/2}|0..0>|k>.  Error = max_k ||final - ideal||, which must equal the closed
form E(z) = sqrt(2 - 2 alpha(|z|) cos(arg z - theta/2)) (paper eq. 72) for the chosen thresholds.
Usage: python run_sim.py [m] [ntheta]
"""
import sys, random, math
import numpy as np
from circ import *
from build import *


def alpha(r): return 3 * r - 4 * r ** 3


def closed_form(z, t):
    return math.sqrt(max(2 - 2 * alpha(abs(z)) * math.cos(np.angle(z) - t), 0))


def run(circ, nq_sys, s_qubit, theta, style, seed=0):
    comp = compile_circ(circ, style) if style else circ
    errs = []
    for k in (0, 1):
        init = {(k << s_qubit): 1.0}
        st = simulate(comp, init, rng=random.Random(seed), check=(style is None))
        ideal_phase = -np.exp(-1j * theta / 2) if k == 0 else -np.exp(1j * theta / 2)
        ideal = {(k << s_qubit): ideal_phase}
        diff = 0.0
        for key in set(st) | set(ideal):
            diff += abs(st.get(key, 0) - ideal.get(key, 0)) ** 2
        errs.append(math.sqrt(diff))
    return max(errs), comp


def best_paper_thr(theta, m, radius=2):
    Q = 2 ** m
    t = theta / 2
    p = [(1 + math.cos(t)) / 4, (1 - math.cos(t)) / 4, (1 + math.sin(t)) / 4, (1 - math.sin(t)) / 4]
    best = None
    base = [int(round(Q * x)) for x in p]
    import itertools
    for d in itertools.product(range(-radius, radius + 1), repeat=3):
        n = [base[0] + d[0], base[1] + d[1], base[2] + d[2]]
        n.append(Q - sum(n))
        if min(n) < 0: continue
        z = ((n[0] - n[1]) + 1j * (n[2] - n[3])) / Q
        e = closed_form(z, t)
        if best is None or e < best[0]:
            best = (e, n, z)
    return best


def best_one_AB(theta, m, radius=2):
    Q = 2 ** m
    t = theta / 2
    a0 = int(round((1 - math.cos(t)) * Q / 2)); b0 = int(round((1 - math.sin(t)) * Q / 2))
    best = None
    for A in range(max(a0 - radius, 0), min(a0 + radius, Q) + 1):
        for B in range(max(b0 - radius, 0), min(b0 + radius, Q) + 1):
            z = ((1 - 2 * A / Q) + 1j * (1 - 2 * B / Q)) / 2
            e = closed_form(z, t)
            if best is None or e < best[0]:
                best = (e, A, B, z)
    return best


if __name__ == "__main__":
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nth = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    rng = random.Random(1)
    thetas = [rng.uniform(0, 4 * math.pi) for _ in range(nth)]
    worst = 0.0
    for th in thetas:
        e, n, z = best_paper_thr(th, m)
        thr = (n[0], n[0] + n[1], n[0] + n[1] + n[2])
        for persist in (False, True):
            fast = persist
            for style_build, style_comp in (("std", None), ("std", "nc"), ("std", "amm"), ("gidney", None), ("gidney", "gidney")):
                if style_build == "std" and style_comp is None and not persist:
                    pass
                circ, al = build_amp_paper(m, thr, style_build, persist, fast)
                err, comp = run(circ, 1, m, th, style_comp)
                worst = max(worst, abs(err - e))
                print(f"paper  th={th:6.3f} persist={persist!s:5} build={style_build:6} comp={style_comp!s:6} "
                      f"sim={err:.6f} closed={e:.6f} diff={err-e:+.1e} qubits(peak)={al.peak} gates={len(comp)}")
        e, A, B, z = best_one_AB(th, m)
        for style_build, style_comp in (("std", None), ("std", "amm"), ("gidney", None), ("gidney", "gidney")):
            circ, al = build_amp_one(m, A, B, style_build, True)
            err, comp = run(circ, 1, m + 1, th, style_comp)
            worst = max(worst, abs(err - e))
            print(f"one    th={th:6.3f} A={A} B={B} build={style_build:6} comp={style_comp!s:6} sim={err:.6f} closed={e:.6f} "
                  f"diff={err-e:+.1e} qubits(peak)={al.peak} gates={len(comp)}")
    print("max |sim - closed form| =", worst)
