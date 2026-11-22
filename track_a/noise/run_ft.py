"""E903 / E905 / E906 driver: fault-tolerant scenarios.  usage: python run_ft.py -> out_ft.txt, figures"""
import json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ftnoise as FT
from ftnoise import evaluate, ratio_table, METHODS
from physical import LABEL, COLOR
from figutil import label_ends

HERE = os.path.dirname(os.path.abspath(__file__))
KAP = json.load(open(os.path.join(HERE, "kappa.json"))) if os.path.exists(os.path.join(HERE, "kappa.json")) else None
out = open(os.path.join(HERE, "out_ft.txt"), "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.alpha": 0.25})

NS = [0, 10, 100, 1000, 10**4, 10**5, 10**6, 10**8]
OTHERS = METHODS[1:]

def Nstar(m, delta, **kw):
    """smallest N (log grid) with V_m < V_gs, 0 if already at N=0, None if never up to 1e9"""
    for N in [0] + [int(10 ** x) for x in np.arange(0, 9.01, 0.25)]:
        g = evaluate("gs", delta, N=N, **kw); e = evaluate(m, delta, N=N, **kw)
        if g and e and e["V"] < g["V"]:
            return N
    return None

pr("== A. one rotation + N idle bystander data qubits, delta = 1e-10 total failure budget, p = 1e-3, SC-LS and SC-PBC (tau_r = 10)")
for model in ("LS", "PBC"):
    pr(f"-- hardware {model}: ratios to gridsynth: V (qubits*time), t (time), q (qubits); d of method / gridsynth")
    pr("N        " + " ".join(f"{m:>26s}" for m in OTHERS))
    for N in NS:
        r, g = ratio_table(OTHERS, 1e-10, 1e-3, N, model=model)
        pr(f"{N:<8d} " + " ".join((f"V{v['V']:7.2f} t{v['t']:5.2f} q{v['q']:6.2f} d{v['d']}/{v['dgs']}" if v else "      infeasible       ").rjust(26) for v in (r[m] for m in OTHERS)))

pr("\n== B. crossover N* (V_method < V_gridsynth) vs precision delta (eps ~ delta/2), p = 1e-3.  '-' = never up to N=1e9.  [N*=0 means already at N=0]")
deltas = [10.0 ** (-x) for x in (6, 10, 15, 20, 30, 40, 60)]
RES = {}
for model in ("LS", "PBC"):
    pr(f"-- {model}:  delta " + " ".join(f"{'1e-%d' % round(-math.log10(d)):>9s}" for d in deltas))
    for m in OTHERS:
        row = [Nstar(m, d, model=model) for d in deltas]
        RES[(model, m)] = row
        pr(f"   {m:10s} " + " ".join(f"{('-' if x is None else x):>9}" for x in row))

pr("\n== B2. wall-clock ratio t_method/t_gridsynth at N -> infinity (this is the large-N limit of the volume ratio), by delta (factories beyond 4.5e-20 are EXTRAPOLATED)")
for model in ("LS", "PBC"):
    pr(f"-- {model}: delta " + " ".join(f"{'1e-%d' % x:>8s}" for x in (6, 10, 20, 30, 40, 60)))
    for m in OTHERS:
        row = []
        for x in (6, 10, 20, 30, 40, 60):
            g = evaluate("gs", 10.0 ** -x, N=10**8, model=model); e = evaluate(m, 10.0 ** -x, N=10**8, model=model)
            row.append(f"{e['cycles']/g['cycles']:8.2f}" if e and g else "   infeas")
        pr(f"   {m:10s} " + " ".join(row))

pr("\n== C. sensitivity of N* at delta = 1e-30 (LS) / 1e-10 (PBC): physical error p, exposure model, factory scaling")
for model, dl in (("LS", 1e-30), ("PBC", 1e-10)):
    for p in (1e-3, 1e-4):
        for expo in ("volume", "ops"):
            row = []
            for m in ("vas_one", "four", "pg_dkrs"):
                row.append(f"{m}:{Nstar(m, dl, p=p, model=model, exposure=expo)}")
            pr(f"{model} delta={dl:.0e} p={p:.0e} exposure={expo:6s} N* " + "  ".join(row))
    if KAP:
        row = [f"{m}:{Nstar(m, dl, p=1e-3, model=model, exposure='ops', kappa=KAP)}" for m in ("vas_one", "four", "pg_dkrs")]
        pr(f"{model} delta={dl:.0e} p=1e-03 exposure=ops+kappa(measured) N* " + "  ".join(row))

pr("\n== D. n rotations in one layer (no bystanders), SC-LS, p=1e-3.  (i) per-rotation budget fixed 1e-10 (total n*1e-10); (ii) total budget fixed 1e-10 (per-rotation 1e-10/n)")
for n in (1, 10, 100, 10**4):
    for tag, dl in (("(i) ", 1e-10 * n), ("(ii)", 1e-10)):
        g = evaluate("gs", dl, n=n)
        s = []
        for m in ("vas_one", "four", "pg_dkrs", "kl"):
            e = evaluate(m, dl, n=n)
            s.append(f"{m} V{e['V']/g['V']:6.2f} t{e['cycles']/g['cycles']:5.2f}" if e and g else f"{m} infeasible")
        pr(f"n={n:<6d} {tag} gs: d={g['d']} eps_rot={g['k']:.1f} | " + " | ".join(s))

# ---- figures
fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True)
NG = [0] + [int(10 ** x) for x in np.arange(0, 8.01, 0.5)]
for ax, model, dl in zip(axs, ("LS", "PBC"), (1e-10, 1e-10)):
    ends = []
    for m in OTHERS:
        ys = []
        for N in NG:
            g = evaluate("gs", dl, N=N, model=model); e = evaluate(m, dl, N=N, model=model)
            ys.append(e["V"] / g["V"] if e and g else np.nan)
        xs = [max(N, 0.5) for N in NG]
        ax.plot(xs, ys, color=COLOR[m], lw=1.6)
        ends.append((xs[-1] * 1.5, ys[-1], LABEL[m].replace("Vasconcelos", "Vasc."), COLOR[m]))
    ax.axhline(1, color="#0b0b0b", lw=0.8)
    ax.set_ylim(8e-3, 3e2)
    label_ends(ax, ends, fontsize=7.5)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(0.4, 8e9)
    ax.set_xlabel("N idle bystander data qubits"); ax.set_title({"LS": "gate-based lattice surgery (Cliffords cost time)", "PBC": "Pauli-based (Cliffords free)"}[model] + ", delta = 1e-10", fontsize=9, loc="left")
axs[0].set_ylabel("space-time volume / gridsynth's  (below 1 = wins)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "figures", "fig3_ft_volume_ratio_vs_N.png"), dpi=150); plt.close(fig)

fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.4), sharey=True)
dd = [10.0 ** (-x) for x in range(4, 61, 4)]
for ax, model in zip(axs, ("LS", "PBC")):
    ends2 = []
    for m in OTHERS:
        if m in ("vas_paper",): continue
        xs, ys = [], []
        for d_ in dd:
            n = Nstar(m, d_, model=model)
            if n is not None:
                xs.append(-math.log10(d_)); ys.append(max(n, 0.5))
        if xs:
            ax.plot(xs, ys, color=COLOR[m], lw=1.6, marker="o", ms=3)
            ends2.append((xs[-1] + 1.0, ys[-1], LABEL[m].replace("Vasconcelos", "Vasc."), COLOR[m]))
    ax.set_yscale("log"); ax.set_ylim(0.3, 3e5); label_ends(ax, ends2, fontsize=7.5)
    ax.set_xlabel("log10(1/delta)  (total failure budget of the rotation)"); ax.set_xlim(2, 72)
    ax.set_title({"LS": "gate-based lattice surgery", "PBC": "Pauli-based (Cliffords free)"}[model] + ", p = 1e-3", fontsize=9, loc="left")
axs[0].set_ylabel("N*: bystander qubits for volume break-even\n(plotted 0.5 where N* = 0; missing = never)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "figures", "fig4_ft_Nstar_vs_delta.png"), dpi=150); plt.close(fig)
out.close()
