"""T-count etc. at the m each precision actually needs (not the worst m of
its ell bucket). Covers every measured-uncompute version. Writes
results_recount.json."""
import math, json
from synth import to_clifford_t, depth
from lean import build_rz_lean, build_rz_two
from analyze import m_needed_paper
from two_comparators import m_two

VERSIONS = {
    "meas_7T":   lambda th, eps: build_rz_lean(th, m_needed_paper(eps), meas=True),
    "meas_4T":   lambda th, eps: build_rz_lean(th, m_needed_paper(eps), meas=True),
    "frugal_4T": lambda th, eps: build_rz_lean(th, m_needed_paper(eps), meas=True, frugal=True),
    "two_4T":    lambda th, eps: build_rz_two(th, m_two(eps)),
}


def main():
    thetas = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]
    out = {}
    for k in (3, 6, 10, 15, 30):
        eps = 10.0 ** -k
        row = {}
        for name, build in VERSIONS.items():
            best = None
            for th in thetas:
                g, nq, *_ = build(th, eps)
                ct = to_clifford_t(g, True, nq, gidney=(name != "meas_7T"))
                rec = {"t_count": sum(n in ("T", "Tdg") for n, _ in ct),
                       "t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
                       "depth_ct": depth(ct),
                       "measurements": sum(n == "UNAND" for n, _ in g),
                       "qubits": nq}
                best = rec if best is None else {x: max(best[x], rec[x]) for x in rec}
            row[name] = best
        out[k] = row
        print(f"1e-{k}: " + " | ".join(
            f"{n}: T={r['t_count']} Td={r['t_depth']} D={r['depth_ct']} "
            f"meas={r['measurements']} q={r['qubits']}" for n, r in row.items()))
    json.dump(out, open("results_recount.json", "w"), indent=1)


if __name__ == "__main__":
    main()
