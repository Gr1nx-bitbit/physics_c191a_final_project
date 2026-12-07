"""Two panels vs precision for one R_z(theta):
  top    - T-depth of every circuit version, gridsynth, and the Thm 9 bound
  bottom - total T-count of the measured-uncompute versions vs gridsynth
Reads results*.json (run analyze.py, tdepth1.py, measure_uncompute.py and
chart_data.py first). Writes ../figures/depth_vs_eps.png."""
import json, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from analyze import m_needed_paper, lower_bound_depth

INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3de"
BLUE, ORANGE, AQUA, YELLOW, MAGENTA = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"
by = json.load(open("results.json"))["by_ell"]
T1 = json.load(open("results_tdepth1.json"))["by_ell"]["lazy"]
MU = json.load(open("results_meas.json"))["by_ell"]
CH = json.load(open("results_chart.json"))
GA, GB = json.load(open("results_gridsynth.json"))["fit"]["t_mean"]   # measured
VIOLET = "#7a4fd1"
gs_T = lambda k: GA * k * math.log2(10) + GB      # gridsynth T-count at 10^-k


def crossover(xs, ys):
    """Smallest log10(1/eps) from which the curve stays below gridsynth."""
    for i in range(len(xs)):
        if all(y < gs_T(x) for x, y in zip(xs[i:], ys[i:])):
            return xs[i]
    return None

ks = [k / 4 for k in range(8, 401)]          # log10(1/eps) from 2 to 100
ell_of = lambda k: str(math.ceil(math.log2(m_needed_paper(10 ** -k))))
fig, (ax, bx) = plt.subplots(2, 1, figsize=(8.2, 9.6), dpi=150,
                             gridspec_kw={"height_ratios": [1.15, 1], "hspace": 0.32})


def style(a):
    a.grid(axis="y", color=GRID, lw=0.8)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        a.spines[s].set_color(GRID)
    a.tick_params(colors=MUTED)
    a.set_xlim(2, 100)
    a.set_xlabel("precision  log₁₀(1/ε)", color=INK)


def label(a, y, text, color=INK):
    a.text(101, y, text, color=color, va="center", fontsize=8.5)


# ---------------- top: T-depth
cross = {}
for v, name, color in (("paper", "As written in the paper", BLUE),
                       ("parallel", "Comparators in parallel", ORANGE),
                       ("lazy", "Parallel + lazy uncompute", AQUA)):
    ys = [by[v]["t_depth"][ell_of(k)] for k in ks]
    ax.step(ks, ys, where="post", color=color, lw=2)
    label(ax, ys[-1], name)
    cross[v] = crossover(ks, ys)
ys = [T1[ell_of(k)]["t_depth"] for k in ks]
ax.step(ks, ys, where="post", color=AQUA, lw=2, ls=(0, (4, 2)))
label(ax, 150, "Lazy + T-depth-1 Toffoli")
cross["lazy_t1"] = crossover(ks, ys)
ys = [MU[ell_of(k)]["t_depth"] for k in ks]
ax.step(ks, ys, where="post", color=MAGENTA, lw=2)
cross["meas"] = crossover(ks, ys)
kk = CH["k"]
ax.step(kk, CH["two_4T"]["t_depth"], where="post", color=INK, lw=1.4, ls=(0, (1, 1.5)))
label(ax, 80, "Measured uncompute (solid)\n+ two comparators (dotted)")
ax.step(kk, CH["four_even_4T"]["t_depth"], where="post", color=VIOLET, lw=2)
label(ax, 15, "Four-type encoding", VIOLET)
cross["four_even"] = crossover(kk, CH["four_even_4T"]["t_depth"])
gs = [gs_T(k) for k in ks]
ax.plot(ks, gs, color=YELLOW, lw=2)
label(ax, gs[-1], "gridsynth (measured)")
lb = [lower_bound_depth(10 ** -k) for k in ks]
ax.step(ks, lb, where="post", color=MUTED, lw=1.5, ls="--")
label(ax, -45, "Thm 9 depth lower bound", MUTED)
print("T-depth beats gridsynth from log10(1/eps) =", cross)
for key, txt in (("lazy_t1", "T-depth-1\n10⁻{}"), ("lazy", "lazy wins\nbelow 10⁻{}"),
                 ("parallel", "parallel\n10⁻{}")):
    k = cross[key]
    ax.axvline(k, color=GRID, lw=1, zorder=0)
    ax.text(k + 0.8, 1180, txt.format(f"{k:g}"), color=MUTED, fontsize=8, va="top")
ax.set_ylim(-40, 1250)
ax.set_ylabel("T-depth of one R_z(θ)", color=INK)
ax.set_title("T-depth: top three use T-depth-3 Toffolis, the rest T-depth 1",
             color=INK, loc="left", fontsize=11)
style(ax)

# ---------------- bottom: total T-count (log scale)
steps = (("meas_7T", "Measured uncompute, 7-T Toffoli", "#c9c8c0", 1.6),
         ("meas_4T", "+ Gidney 4-T AND", "#a3a29b", 1.6),
         ("frugal_4T", "+ CNOT copies", "#7d7c76", 1.6),
         ("two_4T", "+ two comparators", MAGENTA, 2.4),
         ("four_even_4T", "Four-type encoding", VIOLET, 2.4))
nudge = {"frugal_4T": 1.25, "two_4T": 0.8}         # keep labels apart
for key, name, color, lw in steps:
    ys = CH[key]["t_count"]
    bx.step(kk, ys, where="post", color=color, lw=lw)
    label(bx, ys[-1] * nudge.get(key, 1), name)
gs2 = [gs_T(k) for k in kk]
bx.plot(kk, gs2, color=YELLOW, lw=2)
label(bx, gs2[-1], "gridsynth (measured)")
i10 = kk.index(10)
ratio = CH["four_even_4T"]["t_count"][i10] / gs2[i10]
bx.annotate(f"{ratio:.0f}× gridsynth\nat 10⁻¹⁰", xy=(10, CH["four_even_4T"]["t_count"][i10]),
            xytext=(24, 30), color=MUTED, fontsize=8,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
bx.set_yscale("log")
bx.set_ylabel("total T gates in one R_z(θ)", color=INK)
bx.set_title("Total T-count of the measured-uncompute versions",
             color=INK, loc="left", fontsize=11)
style(bx)

fig.subplots_adjust(right=0.7, top=0.95, bottom=0.06)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures", "depth_vs_eps.png")
fig.savefig(OUT)
print("wrote figures/depth_vs_eps.png")
