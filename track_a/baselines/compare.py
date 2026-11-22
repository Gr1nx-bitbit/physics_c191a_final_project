"""Combined comparison: gridsynth, Vasconcelos (paper-with-all-fixes, one-comparator), phase-gradient adders
(ripple / DKRS), Kim-Laakkonen online and including Section-5 catalyst prep.

Usage: python3 compare.py     (writes comparison.json and figures/baselines_*.png)

Provenance column legend:
  P  = published formula / fit taken from the cited source (no circuit built here)
  B  = counted from a gate list built and simulation-checked here (adders.py, phase_gradient.py, kl.py)
  M  = hand model (resource_model.py, earlier ledger entries) or fit (gridsynth)
"""
import json
import math
import os
import sys
from dataclasses import replace

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from resource_model import CONFIGS, gridsynth, model  # noqa: E402
import phase_gradient as pg  # noqa: E402
import kl_model as klm  # noqa: E402

PAPER_BEST, NEW1 = CONFIGS[5], CONFIGS[7]


def rows(eps):
    g = gridsynth(eps)
    out = {}
    out["gridsynth (fit of pygridsynth) [M]"] = dict(qubits=1, t_count=g["t_count"], t_depth=g["t_depth"], depth=g["total_depth"])
    pb = model(eps, replace(PAPER_BEST, toffoli="gidney"))
    out["Vasconcelos, paper + all fixes, Gidney AND [M]"] = {k: pb[k] for k in ("qubits", "t_count", "t_depth")} | dict(depth=pb["total_depth"])
    n1 = model(eps, replace(NEW1, toffoli="gidney"))
    out["Vasconcelos, one-comparator (E006), Gidney AND [M]"] = {k: n1[k] for k in ("qubits", "t_count", "t_depth")} | dict(depth=n1["total_depth"])
    for kind, name in (("ripple", "phase gradient, Gidney ripple adder [B]"), ("dkrs", "phase gradient, DKRS log-depth adder [B]")):
        r = pg.pg_model(eps, kind)
        out[name] = dict(qubits=r["qubits"], t_count=r["t_count"], t_depth=r["t_depth"], depth=r["total_depth"], b=r["b"],
                         prep_t=r["prep"]["t_count"])
    r = pg.pg_model(eps, "ripple", include_prep=True)
    out["phase gradient, ripple, incl. one-time gradient prep (single use) [B+M]"] = dict(
        qubits=r["qubits"], t_count=r["t_count"], t_depth=r["t_depth"], depth=r["total_depth"], b=r["b"])
    k = klm.kl_model(eps, "tight")
    out["Kim-Laakkonen online only, catalyst given (tight b) [B]"] = dict(qubits=k["online"]["qubits"], t_count=k["online"]["t_count"],
                                                                         t_depth=k["online"]["t_depth"], depth=k["online"]["depth"], b=k["b"])
    out["Kim-Laakkonen incl. Section-5 catalyst prep (tight b) [B+M]"] = dict(
        qubits=k["total"]["qubits"], t_count=k["total"]["t_count"], t_depth=k["total"]["t_depth"], depth=k["total"]["depth"], b=k["b"])
    kp = klm.kl_model(eps, "proof")
    out["Kim-Laakkonen incl. Section-5 prep, Thm-11 constants [B+M]"] = dict(
        qubits=kp["total"]["qubits"], t_count=kp["total"]["t_count"], t_depth=kp["total"]["t_depth"], depth=kp["total"]["depth"], b=kp["b"])
    return out


def fmt(x):
    if x is None:
        return "-"
    x = float(x)
    if x >= 1e5:
        return f"{x:.2e}"
    return f"{x:.0f}"


def tables():
    res = {}
    for eps in (1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30):
        r = rows(eps)
        res[f"{eps:.0e}"] = r
        print(f"\n### eps = {eps:.0e}")
        print("| method | b | qubits | T-count | T-depth | total depth | qubits x T-depth |")
        print("|---|---|---|---|---|---|---|")
        for name, v in r.items():
            print(f"| {name} | {v.get('b', '')} | {fmt(v['qubits'])} | {fmt(v['t_count'])} | {fmt(v['t_depth'])} | {fmt(v['depth'])} | "
                  f"{fmt(float(v['qubits']) * float(v['t_depth']))} |")
    json.dump(res, open(os.path.join(HERE, "comparison.json"), "w"), indent=1, default=float)
    return res


def figure():
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    ks = [2, 3, 4, 6, 8, 10, 12, 15, 20, 25, 30, 40]
    sty = {
        "gridsynth": ("#2a78d6", "-", "gridsynth"),
        "paper": ("#eb6834", "-", "Vasconcelos, paper + fixes"),
        "new1": ("#eb6834", "--", "Vasconcelos, one-comparator"),
        "ripple": ("#1baf7a", "-", "phase gradient, ripple adder"),
        "dkrs": ("#1baf7a", "--", "phase gradient, DKRS adder"),
        "klon": ("#8a5cd6", "-", "Kim-Laakkonen, online only"),
        "klall": ("#8a5cd6", ":", "Kim-Laakkonen incl. catalyst prep"),
    }
    data = {k: {m: [] for m in ("qubits", "t_count", "t_depth", "depth")} for k in sty}
    for kk in ks:
        eps = 10.0 ** -kk
        r = rows(eps)
        names = list(r.keys())
        mp = dict(zip(["gridsynth", "paper", "new1", "ripple", "dkrs"], names[:5]))
        mp["klon"] = names[6]; mp["klall"] = names[7]
        for key, nm in mp.items():
            for m in data[key]:
                data[key][m].append(r[nm][m])
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 9, "axes.grid": True,
                         "grid.color": "#e8e7e3", "grid.linewidth": 0.6})
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    for ax, (m, lab) in zip(axs.flat, (("qubits", "qubits"), ("t_count", "T-count"), ("t_depth", "T-depth"), ("depth", "total depth (all layers)"))):
        for key, (col, ls, name) in sty.items():
            ax.plot(ks, [float(v) for v in data[key][m]], color=col, ls=ls, lw=1.8, label=name)
        ax.set_yscale("log"); ax.set_xscale("log"); ax.set_xticks([2, 3, 5, 10, 20, 40]); ax.set_xticklabels(["2", "3", "5", "10", "20", "40"])
        ax.minorticks_off()
        if m in ("qubits", "t_count"):
            ax.set_ylim(0.8, 3e7)
            ax.text(2.1, 1.5e7, "Kim-Laakkonen incl. catalyst prep leaves the panel (exponential in log10(1/eps))", fontsize=7, color="#8a5cd6", va="top")
        ax.set_xlabel("log10(1/eps)"); ax.set_ylabel(lab)
    axs[1, 0].legend(fontsize=7, frameon=False, loc="lower right")
    fig.suptitle("Rz synthesis resource baselines (eps = operator norm up to global phase)")
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figures", "baselines_compare.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    tables()
    figure()
