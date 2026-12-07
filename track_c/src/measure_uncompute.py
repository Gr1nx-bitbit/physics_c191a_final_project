"""Lean circuit with measurement-based uncompute of every AND (Gidney 2018).

Uncompute of an AND target t = a & b:  H(t), measure t; if the outcome is 1,
apply CZ(a, b) and reset t. No T gates. Steps outside the paper's model,
which forbids intermediate measurements; this is the fault-tolerant practice.

Checks: for both forced measurement outcomes, the final state equals the
fully coherent circuit's final state, on several inputs.
"""
import math, cmath, json
from synth import simulate, to_clifford_t, depth, amplified_error
from lean import build_rz_lean
from analyze import m_needed_paper


def expand_unand(gates):
    out = []
    for n, qs in gates:
        if n == "UNAND":
            a, b, c = qs
            out += [("H", [c]), ("MFIX", [a, b, c])]
        else:
            out.append((n, qs))
    return out


def coherent(gates):
    return [("CCX" if n in ("AND", "UNAND") else n, qs) for n, qs in gates]


def dist(u, v):
    keys = set(u) | set(v)
    return math.sqrt(sum(abs(u.get(k, 0) - v.get(k, 0)) ** 2 for k in keys))


def check():
    n = 0
    for m in range(2, 7):
        for th in (math.pi / 3, 1.0, 2.5, 4.0, 5.9):
            g, nq, addr, s, ns = build_rz_lean(th, m, meas=True)
            ref_g = coherent(g)
            # coherent version is the right operator
            z = complex(ns[0] - ns[1], ns[2] - ns[3]) / 2**m
            from verify import circuit_error
            assert abs(circuit_error(ref_g, s, th) - amplified_error(z, th / 2)) < 1e-9
            inputs = [{0: 1}, {1 << s: 1},
                      {0: 2**-0.5, 1 << s: cmath.exp(0.7j) * 2**-0.5}]
            variants = [expand_unand(g)]
            if m <= 4:
                variants.append(to_clifford_t(g, True, nq))
            for st in inputs:
                ref = simulate(ref_g, 0, st)
                for gg in variants:
                    for pref in (0, 1):
                        out = simulate(gg, 0, st, prefer=pref)
                        assert dist(out, ref) < 1e-9, (m, th, pref)
            n += 1
    print(f"{n} circuits x 3 inputs x both measurement outcomes: "
          f"identical to the coherent circuit")


def measure():
    thetas = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]
    by = {}
    for ell in range(2, 10):
        for m in sorted({2**(ell - 1) + 1, 2**ell}):
            for th in thetas:
                g, nq, *_ = build_rz_lean(th, m, meas=True)
                ct = to_clifford_t(g, True, nq)
                rec = {"t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
                       "depth_ct": depth(ct),
                       "depth": depth(expand_unand(g)),
                       "and_depth": depth(g, lambda n: n == "AND"),
                       "measurements": sum(n == "UNAND" for n, _ in g),
                       "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
                       "qubits": nq}
                cur = by.get(ell)
                by[ell] = rec if cur is None else {k: max(cur[k], rec[k]) for k in rec}
    return by


def main():
    check()
    by = measure()
    lean = json.load(open("results_lean.json"))["by_ell"]
    print("\nell | T-depth lean->meas | Clifford+T depth lean->meas | "
          "C+Toffoli depth lean->meas | measurements | T-count | qubits")
    for ell in range(2, 10):
        r, o = by[ell], lean[str(ell)]
        print(f"{ell} | {o['t_depth1']}->{r['t_depth']} | {o['depth_ct1']}->{r['depth_ct']} | "
              f"{o['depth']}->{r['depth']} | {r['measurements']} | {r['t_count']} | {r['qubits']}")
    fits = {}
    for key in ("t_depth", "depth_ct", "depth"):
        ys = [by[e][key] for e in range(3, 10)]
        a = (ys[-1] - ys[0]) / 6
        b = ys[0] - 3 * a
        res = max(abs(a * e + b - by[e][key]) for e in range(3, 10))
        fits[key] = (a, b, res)
        print(f"{key:9s} = {a:6.1f} ell + {b:6.1f}  (max residual {res:.1f})")
    cross = None
    for i in range(5, 2000):
        eps = 10 ** (-i / 10)
        ell = math.ceil(math.log2(m_needed_paper(eps)))
        if ell >= 2 and by[ell]["t_depth"] < 3 * math.log2(1 / eps):
            cross = i / 10
            break
    print(f"\nT-depth beats gridsynth below eps = 10^-{cross}")
    for k in (3, 6, 10, 15, 30):
        eps = 10.0 ** -k
        ell = math.ceil(math.log2(m_needed_paper(eps)))
        print(f"1e-{k}: ell={ell} T-depth={by[ell]['t_depth']} gridsynth={round(3*math.log2(1/eps))} "
              f"Clifford+T depth={by[ell]['depth_ct']}")
    json.dump({"by_ell": by, "fits": fits, "crossover_log10": cross},
              open("results_meas.json", "w"), indent=1)
    print("wrote results_meas.json")


if __name__ == "__main__":
    main()
