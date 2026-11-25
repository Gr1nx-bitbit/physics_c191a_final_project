"""Curves for the chart: T-count and T-depth of every measured-uncompute
version at each precision 10^-2 ... 10^-100, using the m each one needs.

With measured uncompute every Toffoli is an AND (T-depth 1, 4 or 7 T gates)
and every uncompute costs 0 T, so
    T-count = (T per AND) x (number of ANDs),   T-depth = AND-depth.
(Matches the full Clifford+T expansion; checked against recount.py below.)
Writes results_chart.json."""
import json
from synth import depth
from lean import build_rz_lean, build_rz_two
from analyze import m_needed_paper
from two_comparators import m_two

VERSIONS = {   # name: (builder, T per AND)
    "meas_7T":   (lambda th, e: build_rz_lean(th, m_needed_paper(e), meas=True), 7),
    "meas_4T":   (lambda th, e: build_rz_lean(th, m_needed_paper(e), meas=True), 4),
    "frugal_4T": (lambda th, e: build_rz_lean(th, m_needed_paper(e), meas=True, frugal=True), 4),
    "two_4T":    (lambda th, e: build_rz_two(th, m_two(e)), 4),
}
THETAS = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]     # same angles as recount.py


def point(build, per_and, eps):
    tc = td = 0
    for th in THETAS:
        g = build(th, eps)[0]
        tc = max(tc, per_and * sum(n == "AND" for n, _ in g))
        td = max(td, depth(g, lambda n: n == "AND"))
    return tc, td


def main():
    ref = json.load(open("results_recount.json"))
    for k in ("10", "30"):                       # sanity check vs full expansion
        for name, (b, per) in VERSIONS.items():
            tc, td = point(b, per, 10.0 ** -int(k))
            assert td == ref[k][name]["t_depth"], (k, name, td)
            assert tc == ref[k][name]["t_count"], (k, name, tc)
    print("shortcut matches full Clifford+T counts at 1e-10 and 1e-30")
    ks = list(range(2, 101))
    out = {"k": ks}
    for name, (b, per) in VERSIONS.items():
        cache, tcs, tds = {}, [], []
        for k in ks:
            eps = 10.0 ** -k
            key = (m_two(eps) if name == "two_4T" else m_needed_paper(eps))
            if key not in cache:
                cache[key] = point(b, per, eps)
            tcs.append(cache[key][0])
            tds.append(cache[key][1])
        out[name] = {"t_count": tcs, "t_depth": tds}
        print(f"{name}: T-count at 1e-10 = {tcs[8]}, T-depth at 1e-100 = {tds[-1]}")
    json.dump(out, open("results_chart.json", "w"))
    print("wrote results_chart.json")


if __name__ == "__main__":
    main()
