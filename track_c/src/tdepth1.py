"""Same circuits, but each Toffoli expanded with the T-depth-1 construction.
Checks correctness, fits depth constants, and finds the gridsynth crossover.
Writes results_tdepth1.json."""
import math, json
from synth import (build_rz, simulate, to_clifford_t, ccz_tdepth1, depth,
                   peak_parallel)
from verify import circuit_error
from analyze import m_needed_paper, worst_error

VARIANTS = ("paper", "parallel", "lazy")


def check_gate():
    g = [("H", [2])] + ccz_tdepth1(0, 1, 2, [3, 4, 5, 6]) + [("H", [2])]
    for k in range(8):
        out = simulate(g, k)
        want = k ^ 4 if (k & 1 and k & 2) else k
        assert len(out) == 1 and abs(out.get(want, 0) - 1) < 1e-9, (k, out)
    tl = [n for n, _ in ccz_tdepth1(0, 1, 2, [3, 4, 5, 6])]
    td = depth(g, lambda n: n in ("T", "Tdg"))
    print(f"T-depth-1 Toffoli: correct on all 8 inputs, ancillas returned to 0, "
          f"T-depth {td}, depth {depth(g)}, T-count {sum(n in ('T','Tdg') for n in tl)}")


def check_circuits():
    for m in (2, 3, 4):
        for th in (math.pi / 3, 2.5, 5.0):
            for v in VARIANTS:
                g, nq, addr, s, ns = build_rz(th, m, v)
                e0 = circuit_error(g, s, th)
                e1 = circuit_error(to_clifford_t(g, True, nq), s, th)
                assert abs(e0 - e1) < 1e-9
    print("full R_z circuits with T-depth-1 Toffolis simulate identically")


def main():
    check_gate()
    check_circuits()
    thetas = [1.0, 2.5, 4.0, 5.5]
    by = {v: {} for v in VARIANTS}
    for ell in range(1, 10):
        for m in sorted({2**(ell - 1) + 1, 2**ell} - {1}):
            for v in VARIANTS:
                for th in thetas:
                    g, nq, *_ = build_rz(th, m, v)
                    ct = to_clifford_t(g, True, nq)
                    rec = {"t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
                           "depth": depth(ct),
                           "peak_toffolis": peak_parallel(g),
                           "qubits_base": nq}
                    cur = by[v].get(ell)
                    if cur is None or rec["depth"] > cur["depth"]:
                        by[v][ell] = rec
    print("\n=== T-depth-1 Toffoli: exact values per ell ===")
    fits = {}
    for v in VARIANTS:
        for key in ("t_depth", "depth"):
            ys = [by[v][e][key] for e in range(3, 10)]
            a = (ys[-1] - ys[0]) / 6
            b = ys[0] - 3 * a
            resid = max(abs(a * e + b - by[v][e][key]) for e in range(3, 10))
            fits[f"{v}_{key}"] = (a, b, resid)
            print(f"{v:9s} {key:8s} {a:6.1f} ell + {b:6.1f}  (ell>=3, max residual {resid:.1f})  "
                  f"values {[by[v][e][key] for e in range(1, 10)]}")
        peak = by[v][6]["peak_toffolis"]
        print(f"{v:9s} at ell=6 (m=64): {by[v][6]['qubits_base']} base qubits "
              f"+ {4*peak} ancillas for parallel Toffolis (peak {peak} per layer)")

    C_opt = 2.818  # from analyze.py (optimized rounding)
    print("\n=== crossover vs gridsynth T ~ 3 log2(1/eps) ===")
    cross = {}
    for v in VARIANTS:
        for label, mfun in (("paper m", m_needed_paper),
                            ("opt m", lambda e: math.ceil(math.log2(C_opt / e)))):
            x = None
            for i in range(10, 4000):
                eps = 10 ** (-i / 10)
                ell = max(1, math.ceil(math.log2(mfun(eps))))
                if by[v][ell]["t_depth"] < 3 * math.log2(1 / eps):
                    x = i / 10
                    break
            cross[f"{v} / {label}"] = x
            print(f"{v:9s} {label:8s} wins below eps = 10^-{x}")

    table = []
    for k in (3, 4, 5, 6, 8, 10, 15, 20, 30):
        eps = 10.0 ** -k
        m = m_needed_paper(eps)
        ell = math.ceil(math.log2(m))
        row = {"eps": eps, "m": m, "ell": ell,
               "gridsynth": round(3 * math.log2(1 / eps))}
        for v in VARIANTS:
            row[v] = by[v][ell]["t_depth"]
        table.append(row)
        print(f"1e-{k:<3d} m={m:<4d} ell={ell}  paper={row['paper']:4d} "
              f"parallel={row['parallel']:4d} lazy={row['lazy']:4d}  gridsynth={row['gridsynth']}")

    json.dump({"by_ell": by, "fits": fits, "crossover_log10": cross,
               "table": table}, open("results_tdepth1.json", "w"), indent=1)
    print("wrote results_tdepth1.json")


if __name__ == "__main__":
    main()
