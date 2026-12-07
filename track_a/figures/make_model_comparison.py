"""Compare the circuit models and gridsynth over precision.

    standard    paper's Thm 8 as written: three comparators run one after another on a
                shared workspace, Nielsen-Chuang 7-T Toffoli, paper's own m bound
    parallel-7t the same block encoding rearranged (trees kept alive across SELECT and
                the three comparators run side by side) but still with the 7-T Toffoli:
                this isolates the parallelisation from the Gidney AND trick
    parallel    the rearranged circuit with Gidney AND + measurement-based uncompute,
                tight m
    two-type    one comparator, threshold selected by the branch qubit (Section 3.2)
    four-type   four rotations Rz(j pi/2), two branch qubits, rank-4 lattice (Section 3.4)

The models are built with the red-team gate lists (track_a/redteam/build.py and
track_a/redteam3/res3.py), the same builders that produce Table 1, then compiled to
Clifford+T and counted.  T-depth uses the hoisted schedule of circ.t_depth; the
measurement wait is not part of T-depth.

gridsynth is the ancilla-free baseline of Ross-Selinger, using the fit to pygridsynth
in track_a/resource_model.py: T-count = 3.024 log2(1/eps) + 2.74.  A single-qubit
word has T-depth == T-count.

Writes three figures next to this script:
    tcount_vs_precision.png          T-count vs log10(1/eps)
    tdepth_vs_precision.png          T-depth vs log10(1/eps)
    tcount_tdepth_vs_precision.png   both, two panels

Usage:  ../../.venv/bin/python make_model_comparison.py
"""
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogFormatterMathtext, LogLocator, NullLocator

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "redteam"))
sys.path.insert(0, os.path.join(ROOT, "redteam3"))

from build import build_amp_paper, build_amp_one          # noqa: E402
from circ import compile_circ, tcount, t_depth            # noqa: E402
from res3 import metrics as four_metrics                  # noqa: E402

KMAX = 80                                                  # eps = 1e-2 .. 1e-80
KS = list(range(2, KMAX + 1))
K_REF = 10                                                 # eps = 1e-10


def m_standard(eps):
    delta = min(eps / 5.0, 0.125)
    return math.ceil(math.log2(2 * math.sqrt(2) / delta))


def m_parallel(eps):
    return math.ceil(math.log2(2.85 / eps))


def m_two_type(eps):
    return math.ceil(math.log2(2.05 / eps))


def m_four_type(eps):
    return math.ceil(0.5 * math.log2(19.4 / eps))


def gridsynth(eps):
    """T-count and T-depth of the ancilla-free baseline (one wire)."""
    t = 3.024 * math.log2(1.0 / eps) + 2.74
    return t, t


_cache = {}


def counts(model, m):
    """(T-count, T-depth) for one model at address width m."""
    key = (model, m)
    if key in _cache:
        return _cache[key]
    Q = 1 << m
    if model == "standard":
        circ, _ = build_amp_paper(m, (Q - 1, Q - 1, Q - 1), "nc", persist=False, fast=False)
        comp = compile_circ(circ, "nc")
        out = (tcount(comp), t_depth(comp))
    elif model == "parallel-7t":
        circ, _ = build_amp_paper(m, (Q - 1, Q - 1, Q - 1), "nc", persist=True, fast=True)
        comp = compile_circ(circ, "nc")
        out = (tcount(comp), t_depth(comp))
    elif model == "parallel":
        circ, _ = build_amp_paper(m, (Q - 1, Q - 1, Q - 1), "gidney", persist=True, fast=True)
        comp = compile_circ(circ, "gidney")
        out = (tcount(comp), t_depth(comp))
    elif model == "two-type":
        circ, _ = build_amp_one(m, Q - 1, 0, "gidney", fast=True)
        comp = compile_circ(circ, "gidney")
        out = (tcount(comp), t_depth(comp))
    elif model == "four-type":
        r = four_metrics(m, (0, Q - 1, Q - 1, Q - 1), m, "phase")
        out = (r["T"], r["Td"])
    else:
        raise ValueError(model)
    _cache[key] = out
    return out


MODELS = [
    ("standard", m_standard),
    # Same error budget as the Gidney parallel circuit: the Toffoli style changes the
    # Clifford+T compilation, not the amplified-block error, so m is identical.
    ("parallel-7t", m_parallel),
    ("parallel", m_parallel),
    ("two-type", m_two_type),
    ("four-type", m_four_type),
]
MFUN = dict(MODELS)

# A muted, colour-blind-safe palette.  gridsynth is the reference, so it gets a
# distinct warm colour and a dashed line with open markers.  The 7-T parallel circuit
# is an ablation of "parallel", so it reuses that blue with a dashed stroke.
COLORS = {
    "standard": "#8a8f98",
    "parallel-7t": "#1f6feb",
    "parallel": "#1f6feb",
    "two-type": "#0f9d58",
    "four-type": "#7b3fe4",
    "gridsynth": "#d1495b",
}
STYLES = {
    "standard": (0, (5, 2)),
    "parallel-7t": (0, (4, 2)),
    "parallel": "-",
    "two-type": "-",
    "four-type": "-",
    "gridsynth": (0, (3, 2)),
}
LABELS = {
    "standard": "standard",
    "parallel-7t": r"parallel, 7$T$",
    "parallel": "parallel, Gidney",
    "two-type": "two-type",
    "four-type": "four-type",
    "gridsynth": "gridsynth",
}
ORDER = ["standard", "parallel-7t", "parallel", "two-type", "four-type", "gridsynth"]


def _style():
    plt.rcParams.update({
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def draw_panel(ax, idx, title):
    """Draw T-count (idx=0) or T-depth (idx=1) on one axis."""
    for name in ORDER:
        if name == "gridsynth":
            y = [gridsynth(10.0 ** -k)[idx] for k in KS]
            ax.plot(KS, y, color=COLORS[name], ls=STYLES[name], lw=1.7,
                    marker="o", ms=2.7, markevery=8, mfc="white", mew=0.9,
                    label=LABELS[name], zorder=4)
        else:
            y = [counts(name, MFUN[name](10.0 ** -k))[idx] for k in KS]
            ax.plot(KS, y, color=COLORS[name], ls=STYLES[name], lw=2.0,
                    solid_capstyle="round", label=LABELS[name], zorder=3)

    # Reference precision used by Table 1.
    i = KS.index(K_REF)
    ax.axvline(K_REF, color="#b8b8b8", lw=0.8, ls=(0, (1, 2.5)), zorder=1)
    for name in ORDER:
        if name == "gridsynth":
            yref = gridsynth(10.0 ** -K_REF)[idx]
        else:
            yref = counts(name, MFUN[name](10.0 ** -K_REF))[idx]
        ax.plot([K_REF], [yref], "o", ms=4.6, mfc="white", mec=COLORS[name],
                mew=1.4, zorder=6)
    ax.text(K_REF + 0.7, 0.965, r"$\varepsilon=10^{-10}$",
            transform=ax.get_xaxis_transform(), fontsize=7.5, color="#777777",
            va="top")

    ax.set_yscale("log")
    ax.set_xlim(2, KMAX)
    ax.set_ylim(15, None)
    ax.set_xticks([2, 10, 20, 30, 40, 50, 60, 70, 80])
    ax.set_xticks([5, 15, 25, 35, 45, 55, 65, 75], minor=True)
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=7))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10))
    ax.set_xlabel(r"$\log_{10}(1/\varepsilon)$")
    ax.set_title(title, loc="left", fontweight="bold", color="#222222", pad=7)
    ax.set_axisbelow(True)
    ax.grid(True, which="major", axis="both", color="#ececec", lw=0.55)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#d0d0d0")
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors="#555555", length=3, width=0.6, pad=3)


def _legend(fig, handles, labels, ncol):
    # matplotlib fills a multi-column legend down the columns; reorder so it reads
    # left-to-right, top-to-bottom.
    n = len(handles)
    nrow = -(-n // ncol)
    perm = [(j % nrow) * ncol + (j // nrow) for j in range(n)]
    perm = [i for i in perm if i < n]
    fig.legend([handles[i] for i in perm], [labels[i] for i in perm],
               loc="lower center", ncol=ncol, frameon=False,
               fontsize=8.2, handlelength=2.1, columnspacing=1.2,
               bbox_to_anchor=(0.5, 0.01))


def make_single(idx, title, ylabel, filename):
    fig, ax = plt.subplots(figsize=(6.4, 3.55))
    draw_panel(ax, idx, title)
    ax.set_ylabel(ylabel)
    handles, labels = ax.get_legend_handles_labels()
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.27)
    _legend(fig, handles, labels, ncol=3)
    out = os.path.join(HERE, filename)
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out)


def make_both():
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.35))
    draw_panel(axes[0], 0, "T-count")
    draw_panel(axes[1], 1, "T-depth")
    axes[0].set_ylabel("T gates")
    axes[1].set_ylabel("T-depth (layers)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.tight_layout()
    fig.subplots_adjust(bottom=0.22, wspace=0.27)
    _legend(fig, handles, labels, ncol=6)
    out = os.path.join(HERE, "tcount_tdepth_vs_precision.png")
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", out)


def main():
    _style()
    make_single(0, "T-count", "T gates", "tcount_vs_precision.png")
    make_single(1, "T-depth", "T-depth (layers)", "tdepth_vs_precision.png")
    make_both()

    # numbers at the report's reference precision
    eps = 10.0 ** -K_REF
    for name, mfun in MODELS:
        m = mfun(eps)
        c, d = counts(name, m)
        print(f"  eps=1e-10  {name:10s} m={m:3d}  T={c:6d}  T-depth={d:4d}")
    gt, gd = gridsynth(eps)
    print(f"  eps=1e-10  {'gridsynth':10s} m=  -  T={gt:6.1f}  T-depth={gd:4.1f}")


if __name__ == "__main__":
    main()
