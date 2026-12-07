"""Fewer equality-bit copies: each tree node computes its E with one AND and
copies it with a CNOT if needed. Combined with measured uncompute and
Gidney's 4-T AND. Writes results_frugal.json."""
import math, cmath, json
from synth import simulate, to_clifford_t, depth, amplified_error
from lean import build_rz_lean
from measure_uncompute import coherent, dist, expand_unand
from verify import circuit_error
from analyze import m_needed_paper


def check():
    n = 0
    for m in range(2, 8):
        for th in (math.pi / 3, 1.0, 2.5, 4.0, 5.9):
            # coherent frugal circuit implements -R_z
            g0, nq0, a0, s0, ns = build_rz_lean(th, m, frugal=True)
            z = complex(ns[0] - ns[1], ns[2] - ns[3]) / 2**m
            assert abs(circuit_error(g0, s0, th) - amplified_error(z, th / 2)) < 1e-9
            # measured + Gidney version matches its coherent twin
            g, nq, addr, s, ns = build_rz_lean(th, m, meas=True, frugal=True)
            ref_g = coherent(g)
            assert abs(circuit_error(ref_g, s, th) - amplified_error(z, th / 2)) < 1e-9
            if m <= 5:
                ct = to_clifford_t(g, True, nq, gidney=True)
                for st in ({0: 1}, {1 << s: 1},
                           {0: 2**-0.5, 1 << s: cmath.exp(0.7j) * 2**-0.5}):
                    ref = simulate(ref_g, 0, st)
                    for pref in (0, 1):
                        assert dist(simulate(ct, 0, st, prefer=pref), ref) < 1e-9
            n += 1
    print(f"{n} frugal circuits correct (coherent, and measured+Gidney for m<=5, both outcomes)")


def sweep(frugal):
    thetas = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]
    by = {}
    for ell in range(2, 10):
        for m in sorted({2**(ell - 1) + 1, 2**ell}):
            for th in thetas:
                g, nq, *_ = build_rz_lean(th, m, meas=True, frugal=frugal)
                ct = to_clifford_t(g, True, nq, gidney=True)
                rec = {"t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
                       "depth_ct": depth(ct),
                       "depth": depth(expand_unand(g)),
                       "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
                       "ands": sum(n == "AND" for n, _ in g),
                       "qubits": nq}
                cur = by.get(ell)
                by[ell] = rec if cur is None else {k: max(cur[k], rec[k]) for k in rec}
    return by


def main():
    check()
    old = json.load(open("results_gidney.json"))["by_ell"]
    by = sweep(True)
    print("\nell | T-depth old->new | T-count old->new | ANDs | Clifford+T depth old->new | qubits old->new")
    for ell in range(2, 10):
        r, o = by[ell], old[str(ell)]
        print(f"{ell} | {o['t_depth']}->{r['t_depth']} | {o['t_count']}->{r['t_count']} "
              f"({100*(1-r['t_count']/o['t_count']):.0f}% less) | {o['ands']}->{r['ands']} | "
              f"{o['depth_ct']}->{r['depth_ct']} | {o['qubits']}->{r['qubits']}")
    ys = [by[e]["t_count"] for e in range(3, 10)]
    for k in (3, 6, 10, 15, 30):
        eps = 10.0 ** -k
        ell = math.ceil(math.log2(m_needed_paper(eps)))
        r = by[ell]
        print(f"1e-{k}: ell={ell} T-depth {r['t_depth']} T-count {r['t_count']} "
              f"(gridsynth ~{round(3*math.log2(1/eps))}, ratio {r['t_count']/(3*math.log2(1/eps)):.0f}x) "
              f"Clifford+T depth {r['depth_ct']}")
    json.dump({"by_ell": by}, open("results_frugal.json", "w"), indent=1)
    print("wrote results_frugal.json")


if __name__ == "__main__":
    main()
