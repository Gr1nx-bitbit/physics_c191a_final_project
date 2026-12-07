"""Two interval comparators instead of three (real/imaginary halves).
Compared with the frugal three-comparator circuit, both with measured
uncompute + Gidney's 4-T AND. Writes results_two.json."""
import math, cmath, json
import numpy as np
from synth import simulate, to_clifford_t, depth, amplified_error
from lean import build_rz_lean, build_rz_two
from measure_uncompute import coherent, dist, expand_unand
from verify import circuit_error
from analyze import m_needed_paper, err73


def check():
    n = 0
    for m in range(2, 8):
        for th in (math.pi / 3, 0.0, 1.0, 2.5, 4.0, 5.9, 3 * math.pi):
            for opt in (False, True):
                g, nq, addr, s, ns = build_rz_two(th, m, optimize=opt, meas=False)
                z = complex(ns[0] - ns[1], ns[2] - ns[3]) / 2**m
                err = circuit_error(g, s, th)
                assert abs(err - amplified_error(z, th / 2)) < 1e-9, (m, th, opt)
                n += 1
            g, nq, addr, s, ns = build_rz_two(th, m)
            z = complex(ns[0] - ns[1], ns[2] - ns[3]) / 2**m
            ref_g = coherent(g)
            assert abs(circuit_error(ref_g, s, th) - amplified_error(z, th / 2)) < 1e-9
            if m <= 5:
                ct = to_clifford_t(g, True, nq, gidney=True)
                for st in ({0: 1}, {1 << s: 1},
                           {0: 2**-0.5, 1 << s: cmath.exp(0.7j) * 2**-0.5}):
                    ref = simulate(ref_g, 0, st)
                    for pref in (0, 1):
                        assert dist(simulate(ct, 0, st, prefer=pref), ref) < 1e-9
    print(f"{n} two-comparator circuits correct; measured+Gidney versions "
          f"match the coherent circuit for both outcomes")


def worst_C(optimize, N=200_001):
    """worst-case error * 2^m for the two-comparator rounding."""
    out = []
    for m in range(12, 31):
        Q, Qh = 2**m, 2**(m - 1)
        t = np.linspace(0, 2 * np.pi, N, endpoint=False)
        tgt = 0.5 * np.exp(1j * t)
        a0, b0 = Q / 4 * (1 + np.cos(t)), Q / 4 * (1 + np.sin(t))
        if not optimize:
            z = ((2 * np.round(a0) - Qh) + 1j * (2 * np.round(b0) - Qh)) / Q
            e = err73(z, tgt)
        else:
            e = np.full(N, np.inf)
            for da in range(-2, 3):
                for db in range(-2, 3):
                    a, b = np.floor(a0) + da, np.floor(b0) + db
                    ok = (a >= 0) & (a <= Qh) & (b >= 0) & (b <= Qh)
                    z = ((2 * a - Qh) + 1j * (2 * b - Qh)) / Q
                    e = np.where(ok, np.minimum(e, err73(z, tgt)), e)
        out.append(float(e.max()) * Q)
    return max(out[-8:])


def m_two(eps):
    """Paper-style guarantee for this encoding: block error <= sqrt(2)/2^m,
    delta = eps/5  ->  one fewer address qubit than the 3-comparator version."""
    return math.ceil(math.log2(math.sqrt(2) * 5 / eps))


def m_two_opt(eps):
    """With optimized rounding. This lattice at m bits is the companion
    project's single-comparator lattice at m - 1 bits, whose worst-case
    constant is proved: c <= 2.0 (m - 1 <= 22, interval arithmetic) and
    c <= 2.003 (m - 1 >= 23) (their E500, E501). So E <= 4.006 / 2^m.
    Our own sampled constant, 3.97 (worst_C(True)), agrees."""
    return math.ceil(math.log2(4.006 / eps))


def stats(g, nq):
    ct = to_clifford_t(g, True, nq, gidney=True)
    return {"t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
            "depth_ct": depth(ct),
            "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
            "ands": sum(n == "AND" for n, _ in g),
            "measurements": sum(n == "UNAND" for n, _ in g),
            "qubits": nq}


def main():
    check()
    C3 = 4.879   # from analyze.py (3 comparators, paper rounding)
    C2, C2o = worst_C(False), worst_C(True)
    print(f"\nworst-case error * 2^m: 3 comparators {C3:.2f}, "
          f"2 comparators {C2:.2f} (optimized rounding {C2o:.2f})")

    thetas = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]
    rows = []
    print("\neps    | m 3->2 | T-depth 3->2 | T-count 3->2 | Clifford+T depth 3->2 | qubits 3->2 | meas 3->2")
    for k in (3, 6, 10, 15, 30, 50, 100):
        eps = 10.0 ** -k
        r3 = r2 = None
        m3, m2 = m_needed_paper(eps), m_two(eps)
        for th in thetas:
            a = stats(*build_rz_lean(th, m3, meas=True, frugal=True)[:2])
            b = stats(*build_rz_two(th, m2)[:2])
            r3 = a if r3 is None else {x: max(r3[x], a[x]) for x in a}
            r2 = b if r2 is None else {x: max(r2[x], b[x]) for x in b}
        rows.append({"eps": eps, "m3": m3, "m2": m2, "three": r3, "two": r2})
        print(f"1e-{k:<4d}| {m3}->{m2} | {r3['t_depth']}->{r2['t_depth']} | "
              f"{r3['t_count']}->{r2['t_count']} ({100*(1-r2['t_count']/r3['t_count']):.0f}% less) | "
              f"{r3['depth_ct']}->{r2['depth_ct']} | {r3['qubits']}->{r2['qubits']} | "
              f"{r3['measurements']}->{r2['measurements']}")
    for r in rows:
        gs = 3 * math.log2(1 / r["eps"])
        print(f"{r['eps']:.0e}: two-comparator T-count {r['two']['t_count']} = "
              f"{r['two']['t_count']/gs:.0f}x gridsynth; T-depth {r['two']['t_depth']} vs {gs:.0f}")
    json.dump({"C": {"three": C3, "two": C2, "two_opt": C2o}, "rows": rows},
              open("results_two.json", "w"), indent=1)
    print("wrote results_two.json")


if __name__ == "__main__":
    main()
