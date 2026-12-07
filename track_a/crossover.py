"""Crossover analysis: Vasconcelos synthesis (resource_model.py) vs gridsynth baseline, plus the
Track B lower bound, over eps = 10^-2 .. 10^-300. Writes figures/*.png and prints crossovers.

This is the first-pass hand model. The report's four-model comparison is built by
figures/make_model_comparison.py, which writes figures/*_vs_precision.png from compiled
gate lists.

Usage: python3 crossover.py
"""
import math
import os
import sys
from dataclasses import replace

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "track_b"))
from lower_bound import bits_tight, bits_paper, n_tight, n_paper, min_depth  # noqa: E402
from resource_model import CONFIGS, gridsynth, model  # noqa: E402

AS_WRITTEN, BEST = CONFIGS[0], CONFIGS[5]          # BEST = paper's construction with every fix
NEW2, NEW1 = CONFIGS[6], CONFIGS[7]                # single_comparator.py variants
TICKS = [3, 10, 30, 100, 300]
GRID = [10.0 ** -k for k in range(2, 301)]


def lb_depth(eps, version):
    if version == "paper":
        return min_depth(lambda d: bits_paper(d, 3, 2), math.log2(1 / (4 * eps)))
    return min_depth(lambda d: bits_tight(d, 2), math.log2(n_tight(min(2 * eps, 0.99))))   # operator-norm eps -> diamond 2*eps (E243)


def crossover(metric, tof, cfg=BEST, volume=False):
    """Largest eps (smallest k) on the grid beyond which the construction stays below gridsynth."""
    last_bad = None
    for k, e in zip(range(2, 301), GRID):
        a = model(e, replace(cfg, toffoli=tof))
        g = gridsynth(e)
        va, vg = a[metric], g[metric]
        if volume:
            va, vg = va * a["qubits"], vg * g["qubits"]
        if va is None:
            return None
        if va >= vg:
            last_bad = k
    return None if last_bad is None else last_bad + 1


def plots():
    os.makedirs("figures", exist_ok=True)
    BLUE, ORANGE, AQUA, MAG = "#2a78d6", "#eb6834", "#1baf7a", "#e87ba4"
    ks = list(range(2, 301))
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 10,
                         "axes.grid": True, "grid.color": "#e8e7e3", "grid.linewidth": 0.6})

    def series(f):
        return [f(e) for e in GRID]

    # Figure 1: total depth (every gate layer), the metric the lower bound constrains
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(ks, series(lambda e: gridsynth(e)["total_depth"]), color=BLUE, lw=2)
    ax.plot(ks, series(lambda e: model(e, replace(AS_WRITTEN, toffoli="std7"))["total_depth"]), color=ORANGE, lw=1.5, ls=":")
    ax.plot(ks, series(lambda e: model(e, replace(BEST, toffoli="std7"))["total_depth"]), color=ORANGE, lw=2)
    ax.plot(ks, series(lambda e: model(e, replace(BEST, toffoli="gidney"))["total_depth"]), color=AQUA, lw=2)
    ax.plot(ks, series(lambda e: model(e, replace(NEW1, toffoli="gidney"))["total_depth"]), color=AQUA, lw=1.5, ls="--")
    ax.plot(ks, series(lambda e: lb_depth(e, "tight")), color=MAG, lw=2, drawstyle="steps-post")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xticks(TICKS); ax.set_xticklabels([str(t) for t in TICKS]); ax.minorticks_off()
    ax.set_xlabel("log10(1/eps)"); ax.set_ylabel("total circuit depth (all gate layers)")
    ax.set_title("Depth of single-qubit Rz synthesis over {H,S,T,CNOT}")
    ax.text(150, 2300, "gridsynth (1 qubit)", color=BLUE, va="top")
    ax.text(3, 5600, "this construction, as written", color=ORANGE, va="bottom")
    ax.text(60, 1250, "optimized, std Toffoli", color=ORANGE, va="bottom")
    ax.text(60, 600, "optimized, Gidney AND (solid)", color=AQUA, va="top")
    ax.text(60, 380, "new one-comparator (dashed)", color=AQUA, va="top")
    ax.text(3, 7, "counting lower bound (tight)", color=MAG)
    fig.tight_layout(); fig.savefig("figures/model_total_depth.png", dpi=150); plt.close(fig)

    # Figure 2: T-depth
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(ks, series(lambda e: gridsynth(e)["t_depth"]), color=BLUE, lw=2)
    ax.plot(ks, series(lambda e: model(e, replace(AS_WRITTEN, toffoli="std7"))["t_depth"]), color=ORANGE, lw=1.5, ls=":")
    ax.plot(ks, series(lambda e: model(e, replace(BEST, toffoli="std7"))["t_depth"]), color=ORANGE, lw=2)
    ax.plot(ks, series(lambda e: model(e, replace(BEST, toffoli="gidney"))["t_depth"]), color=AQUA, lw=2)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xticks(TICKS); ax.set_xticklabels([str(t) for t in TICKS]); ax.minorticks_off()
    ax.set_xlabel("log10(1/eps)"); ax.set_ylabel("T-depth")
    ax.set_title("T-depth of Rz synthesis")
    ax.text(100, 800, "gridsynth", color=BLUE, va="top")
    ax.text(3, 1700, "as written (std Toffoli)", color=ORANGE)
    ax.text(90, 230, "optimized, std Toffoli", color=ORANGE, va="bottom")
    ax.text(90, 55, "optimized, Gidney AND", color=AQUA, va="top")
    fig.tight_layout(); fig.savefig("figures/t_depth.png", dpi=150); plt.close(fig)

    # Figure 3: space-time volume (qubits x T-depth)
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(ks, series(lambda e: gridsynth(e)["t_depth"]), color=BLUE, lw=2)
    ax.plot(ks, series(lambda e: (lambda r: r["qubits"] * r["t_depth"])(model(e, replace(BEST, toffoli="std7")))), color=ORANGE, lw=2)
    ax.plot(ks, series(lambda e: (lambda r: r["qubits"] * r["t_depth"])(model(e, replace(BEST, toffoli="gidney")))), color=AQUA, lw=2)
    ax.plot(ks, series(lambda e: (lambda r: r["qubits"] * r["t_depth"])(model(e, replace(NEW1, toffoli="gidney")))), color=AQUA, lw=1.5, ls="--")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xticks(TICKS); ax.set_xticklabels([str(t) for t in TICKS]); ax.minorticks_off()
    ax.set_xlabel("log10(1/eps)"); ax.set_ylabel("qubits x T-depth")
    ax.set_title("Space-time volume")
    ax.text(3, 25, "gridsynth", color=BLUE)
    ax.text(3, 7e4, "optimized, std Toffoli", color=ORANGE)
    ax.text(3, 2.5e3, "optimized, Gidney AND (solid); new one-comparator (dashed)", color=AQUA)
    fig.tight_layout(); fig.savefig("figures/volume.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    print("Smallest log10(1/eps) beyond which the optimized construction beats gridsynth (None = never in range):")
    for metric in ("t_depth", "total_depth"):
        for tof in ("std7", "gidney"):
            print(f"  {metric:12s} {tof:7s}: 10^-{crossover(metric, tof)}" if crossover(metric, tof) else f"  {metric:12s} {tof:7s}: {crossover(metric, tof)}")
    print("  NEW one_tree: t_depth gidney 10^-%s, total_depth gidney 10^-%s; t_depth std7 10^-%s, total_depth std7 10^-%s" % (
        crossover("t_depth", "gidney", NEW1), crossover("total_depth", "gidney", NEW1),
        crossover("t_depth", "std7", NEW1), crossover("total_depth", "std7", NEW1)))
    print("  space-time volume (qubits x T-depth), gidney:", "never within 1e-300" if crossover("t_depth", "gidney", volume=True) == 301 else crossover("t_depth", "gidney", volume=True))
    print("  space-time volume (qubits x T-depth), std7  :", "never within 1e-300" if crossover("t_depth", "std7", volume=True) == 301 else crossover("t_depth", "std7", volume=True))
    print("\nLower bound (tight, {H,T,CNOT}) vs best upper bound (total depth, gidney):")
    for k in (3, 6, 10, 20, 40, 100, 300):
        e = 10.0 ** -k
        print(f"  eps=1e-{k:<3d} LB {lb_depth(e,'tight')}  UB {model(e, replace(BEST, toffoli='gidney'))['total_depth']}  gridsynth {gridsynth(e)['total_depth']:.0f}")
    plots()
