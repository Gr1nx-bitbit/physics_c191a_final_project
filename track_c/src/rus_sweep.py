"""Repeat-until-success curves against precision, for plotting.

Runs plain RUS and RUS with 8 branches + mixing (see tricks.py) at log10(1/eps)
= 2, 4, ..., 30, 35, 40, ..., 80, 80 random angles each,
at the m (m_min to m_min + 2) with the lowest mean T-depth (tricks.best_m).
Writes results_rus_sweep.json
and results_rus_sweep.csv (one row per precision and variant)."""
import csv, json
from multiprocessing import Pool
from tricks import best_m

VARIANTS = [("rus", 4, False), ("rus+8branch+mix", 8, True)]
KS = list(range(2, 31, 2)) + list(range(35, 81, 5))
RUNS = 80
PARTIAL = "results_rus_sweep.partial2.json"


def point(job):
    k, (name, br, mix) = job
    m, s, tried = best_m(10.0**-k, br, mix, RUNS)
    print(f"1e-{k} {name} m={m} (tried {tried}) T-depth {s['t_depth_mean']:.1f} "
          f"(p99 {s['t_depth_p99']:.0f}) T {s['t_count_mean']:.0f}", flush=True)
    return {"k": k, "variant": name, "m": m, **{a: float(b) for a, b in s.items()}}


if __name__ == "__main__":
    done = {}
    try:                         # resume: keep points already computed
        done = {(r["k"], r["variant"]): r for r in json.load(open(PARTIAL))}
    except FileNotFoundError:
        pass
    jobs = [(k, v) for k in KS for v in VARIANTS if (k, v[0]) not in done]
    with Pool() as pool:
        for r in pool.imap_unordered(point, jobs):
            done[(r["k"], r["variant"])] = r
            json.dump(list(done.values()), open(PARTIAL, "w"))
    rows = sorted(done.values(), key=lambda r: (r["variant"], r["k"]))
    json.dump({"runs_per_point": RUNS, "rows": rows},
              open("results_rus_sweep.json", "w"), indent=1)
    with open("results_rus_sweep.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("wrote results_rus_sweep.json and results_rus_sweep.csv")
