"""Report Figure 5: T-count and T-depth of one R_z against precision,
10^-2 ... 10^-80, for the main versions of the construction and gridsynth.

Amplified versions are worst-case over angles; repeat-until-success versions
are means over 80 random angles (shaded band: up to the 99th percentile).
Reads results_chart.json, results_gridsynth.json, results_rus_sweep.json
(run chart_data.py, gridsynth_baseline.py, rus_sweep.py first). Counts the
paper's circuit without measurement here and caches them in results_fig5.json.
Writes ../figures/tcount_vs_precision.png and ../figures/tdepth_vs_precision.png."""
import json, math, os
from multiprocessing import Pool
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from synth import build_rz, metrics
from lean import build_rz_lean
from analyze import m_needed_paper

KMAX = 80
VARIANTS7 = ("paper", "lean")     # amplified, 7-T Toffolis, no measurement
THETAS = (1.0, 2.5)
HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "..", "figures")


def paper_point(job):
    variant, m = job
    best = {"t_count": 0, "t_depth": 0}
    for th in THETAS:
        if variant == "lean":       # Table 1 row 2: lean layout, 7-T Toffolis
            g, nq = build_rz_lean(th, m)[:2]
        else:
            g, nq = build_rz(th, m, variant)[:2]
        r = metrics(g, nq)
        best = {k: max(best[k], r[k]) for k in best}
    return variant, m, best


def paper_curves():
    cache = os.path.join(HERE, "results_fig5.json")
    by = json.load(open(cache)) if os.path.exists(cache) else {}
    ms = sorted({m_needed_paper(10.0**-k) for k in range(2, KMAX + 1)})
    jobs = [(v, m) for v in VARIANTS7 for m in ms if str(m) not in by.get(v, {})]
    if not jobs:
        return by
    with Pool() as pool:
        res = pool.map(paper_point, jobs, chunksize=1)
    for v, m, r in res:
        by.setdefault(v, {})[str(m)] = r
    json.dump(by, open(cache, "w"), indent=1)
    return by


INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3de"
GREY, BLUE, VIOLET = "#8e8d88", "#2a78d6", "#7a4fd1"
ORANGE, TEAL, RED = "#eb6834", "#0f8a6a", "#d0435a"


def main():
    ks = list(range(2, KMAX + 1))
    P = paper_curves()
    CH = json.load(open(os.path.join(HERE, "results_chart.json")))
    ck = CH["k"]
    GA, GB = json.load(open(os.path.join(HERE, "results_gridsynth.json")))["fit"]["t_mean"]
    gs = [GA * k * math.log2(10) + GB for k in ks]
    rows = json.load(open(os.path.join(HERE, "results_rus_sweep.json")))["rows"]
    rus = {v: sorted((r for r in rows if r["variant"] == v), key=lambda r: r["k"])
           for v in ("rus", "rus+8branch+mix")}

    def paper(v, key):
        return [P[v][str(m_needed_paper(10.0**-k))][key] for k in ks]

    def chart(name, key):
        return [CH[name][key][ck.index(k)] for k in ks]

    lines = [  # label, color, style, width, data key or function
        ("as written", GREY, (0, (5, 3)), 2.2, lambda key: paper("paper", key)),
        ("rearranged, 7T", BLUE, (0, (5, 3)), 2.2, lambda key: paper("lean", key)),
        ("+ Gidney AND", BLUE, "-", 2.2, lambda key: chart("meas_4T", key)),
        ("four-type", VIOLET, "-", 2.2, lambda key: chart("four_even_4T", key)),
    ]
    for key, fname, title, ylabel in (
            ("t_count", "tcount_vs_precision.png", "T-count", "T gates"),
            ("t_depth", "tdepth_vs_precision.png", "T-depth", "T-depth (layers)")):
        fig, ax = plt.subplots(figsize=(8, 5.2), dpi=200)
        i10 = ks.index(10)
        for label, color, ls, lw, f in lines:
            ys = f(key)
            ax.step(ks, ys, where="post", color=color, ls=ls, lw=lw, label=label)
            ax.plot(10, ys[i10], "o", mfc="white", mec=color, mew=2, ms=7, zorder=5)
        for v, label, color in (("rus", "measure + retry", ORANGE),
                                ("rus+8branch+mix", "retry + 8 branches + mixing", TEAL)):
            xs = [r["k"] for r in rus[v]]
            mean = [r[key + "_mean"] for r in rus[v]]
            p99 = [r[key + "_p99"] for r in rus[v]]
            ax.fill_between(xs, mean, p99, color=color, alpha=0.13, lw=0)
            ax.plot(xs, mean, color=color, lw=2.2, label=label)
            ax.plot(10, mean[xs.index(10)], "o", mfc="white", mec=color, mew=2, ms=7, zorder=5)
        ax.plot(ks, gs, color=RED, ls=(0, (3, 2)), lw=1.8, marker="o", ms=3.5,
                mfc="white", markevery=8, label="gridsynth")
        ax.plot(10, gs[i10], "o", mfc="white", mec=RED, mew=2, ms=7, zorder=5)
        ax.axvline(10, color=MUTED, ls=":", lw=1)
        ax.text(10.6, 0.97, "ε = 10⁻¹⁰", transform=ax.get_xaxis_transform(),
                color=MUTED, fontsize=9, va="top")
        ax.set_yscale("log")
        ax.set_xlim(2, KMAX)
        ax.set_xticks([2] + list(range(10, KMAX + 1, 10)))
        ax.set_xlabel("log₁₀(1/ε)", color=INK)
        ax.set_ylabel(ylabel, color=INK)
        ax.set_title(title, color=INK, loc="left", fontsize=13, fontweight="bold")
        ax.grid(color=GRID, lw=0.8)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(GRID)
        ax.tick_params(colors=MUTED)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=4,
                  frameon=False, fontsize=9, handlelength=2.6)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, fname))
        plt.close(fig)
        print("wrote figures/" + fname)


if __name__ == "__main__":
    main()
