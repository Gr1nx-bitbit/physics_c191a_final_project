"""Lean + measured uncompute, with Gidney's 4-T AND instead of the 7-T,
T-depth-1 Toffoli. Writes results_gidney.json."""
import math, cmath, json
from synth import simulate, to_clifford_t, depth, and_gidney
from lean import build_rz_lean
from measure_uncompute import coherent, dist
from analyze import m_needed_paper


def check_gate():
    g = and_gidney(0, 1, 2, 3)
    for k in range(4):
        out = simulate(g, k)
        want = k | 4 if k == 3 else k
        assert len(out) == 1 and abs(out.get(want, 0) - 1) < 1e-9, (k, out)
    # also on a superposition of controls (catches relative-phase errors)
    st = {0: .5, 1: .5j, 2: -.5, 3: .5}
    out = simulate(g, 0, st)
    ref = {0: .5, 1: .5j, 2: -.5, 3 | 4: .5}
    assert dist(out, ref) < 1e-9
    print(f"Gidney AND: correct incl. phases, T-count 4, "
          f"T-depth {depth(g, lambda n: n in ('T','Tdg'))}, depth {depth(g)}")


def check_circuits():
    n = 0
    for m in range(2, 6):
        for th in (math.pi / 3, 1.0, 2.5, 5.9):
            g, nq, addr, s, ns = build_rz_lean(th, m, meas=True)
            ct = to_clifford_t(g, True, nq, gidney=True)
            ref_g = coherent(g)
            for st in ({0: 1}, {1 << s: 1},
                       {0: 2**-0.5, 1 << s: cmath.exp(0.7j) * 2**-0.5}):
                ref = simulate(ref_g, 0, st)
                for pref in (0, 1):
                    assert dist(simulate(ct, 0, st, prefer=pref), ref) < 1e-9
            n += 1
    print(f"{n} full circuits x 3 inputs x both outcomes: identical to coherent circuit")


def main():
    check_gate()
    check_circuits()
    thetas = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]
    by = {}
    for ell in range(2, 10):
        for m in sorted({2**(ell - 1) + 1, 2**ell}):
            for th in thetas:
                g, nq, *_ = build_rz_lean(th, m, meas=True)
                ct = to_clifford_t(g, True, nq, gidney=True)
                rec = {"t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
                       "depth_ct": depth(ct),
                       "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
                       "ands": sum(n == "AND" for n, _ in g),
                       "qubits": nq}
                cur = by.get(ell)
                by[ell] = rec if cur is None else {k: max(cur[k], rec[k]) for k in rec}
    old = json.load(open("results_meas.json"))["by_ell"]
    print("\nell | T-depth | T-count 7T->4T | Clifford+T depth 7T->4T | ANDs | qubits(base)")
    for ell in range(2, 10):
        r, o = by[ell], old[str(ell)]
        print(f"{ell} | {o['t_depth']}->{r['t_depth']} | {o['t_count']}->{r['t_count']} | "
              f"{o['depth_ct']}->{r['depth_ct']} | {r['ands']} | {r['qubits']}")
    for k in (3, 6, 10, 15, 30):
        eps = 10.0 ** -k
        ell = math.ceil(math.log2(m_needed_paper(eps)))
        r = by[ell]
        print(f"1e-{k}: T-depth {r['t_depth']}, T-count {r['t_count']} "
              f"(gridsynth ~{round(3*math.log2(1/eps))}), Clifford+T depth {r['depth_ct']}")
    json.dump({"by_ell": by}, open("results_gidney.json", "w"), indent=1)
    print("wrote results_gidney.json")


if __name__ == "__main__":
    main()
