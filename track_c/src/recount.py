"""T-count etc. at the m each precision actually needs (not the worst m of
its ell bucket). Covers every measured-uncompute version. Writes
results_recount.json."""
import math, json
from synth import to_clifford_t, depth, amplified_error_stable
from lean import build_rz_lean, build_rz_two
from analyze import m_needed_paper
from two_comparators import m_two, m_two_opt
from four_type import build_rz_four, m_four, z_of, MAX_SEARCH

VERSIONS = {
    "meas_7T":   lambda th, eps: build_rz_lean(th, m_needed_paper(eps), meas=True),
    "meas_4T":   lambda th, eps: build_rz_lean(th, m_needed_paper(eps), meas=True),
    "frugal_4T": lambda th, eps: build_rz_lean(th, m_needed_paper(eps), meas=True, frugal=True),
    "two_4T":    lambda th, eps: build_rz_two(th, m_two(eps)),
    "two_opt_4T": lambda th, eps: build_rz_two(th, m_two_opt(eps), optimize=True),
    "four_4T":   lambda th, eps: build_rz_four(th, m_four(eps)),
    "four_even_4T": lambda th, eps: build_rz_four(th, m_four(eps, True), even=True),
}


def achieved(name, ns, m, th):
    """Closed-form error of the built circuit, where the weights are real."""
    t = th / 2
    if name.startswith("four"):
        return amplified_error_stable(z_of(ns, m), t) if m <= MAX_SEARCH else None
    z = complex(ns[0] - ns[1], ns[2] - ns[3]) / 2**m
    return amplified_error_stable(z, t)


def main():
    thetas = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]
    out = {}
    for k in (3, 6, 10, 15, 30):
        eps = 10.0 ** -k
        row = {}
        for name, build in VERSIONS.items():
            best = None
            for th in thetas:
                g, nq, addr, s, ns = build(th, eps)
                ct = to_clifford_t(g, True, nq, gidney=(name != "meas_7T"))
                e = achieved(name, ns, len(addr), th)
                rec = {"m": len(addr),
                       "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
                       "t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
                       "depth_ct": depth(ct),
                       "measurements": sum(n == "UNAND" for n, _ in g),
                       "qubits": nq,
                       "max_err": e if e is not None else -1.0}
                best = rec if best is None else {x: max(best[x], rec[x]) for x in rec}
            if eps < 1e-13:              # below double precision: not checked
                best["max_err"] = -1.0
            elif best["max_err"] > eps:
                raise AssertionError(f"{name} misses eps={eps}: {best['max_err']}")
            row[name] = best
        out[k] = row
        print(f"1e-{k}: " + " | ".join(
            f"{n}: m={r['m']} T={r['t_count']} Td={r['t_depth']} D={r['depth_ct']} "
            f"meas={r['measurements']} q={r['qubits']}" for n, r in row.items()),
            flush=True)
    json.dump(out, open("results_recount.json", "w"), indent=1)
    print("wrote results_recount.json")


if __name__ == "__main__":
    main()
