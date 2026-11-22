"""E902 analysis: summarise fault-injection damage by role / location type / m; write kappa.json (optimistic fault weights).
usage: python analyse_fi.py faultinj_one_four.json [faultinj_one_four_m6-7.json]"""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
WREF = math.pi / 4
files = sys.argv[1:] or ["faultinj_one_four.json"]
rows = []
for f in files:
    rows += json.load(open(os.path.join(HERE, f)))
out = open(os.path.join(HERE, "out_faultinj.txt"), "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s); out.write(s + "\n")
pr("fault-free outcome-independence check (max trace distance between two outcome trajectories):", max(r["refdiff"] for r in rows))
summ = {}
for kind in ("one", "four"):
    pr(f"\n== kind {kind}: mean damage (trace distance; single-qubit Pauli on a data qubit = {WREF:.3f}) and fraction of faults with damage > 1e-6")
    pr(f"{'m':>2s} {'role':8s} {'type':5s} {'n_samp':>6s} {'mean d':>8s} {'+-se':>7s} {'frac>0':>7s} {'gap-wtd mean':>12s} | locations in circuit (gate/idle layers)")
    for m in sorted({r["m"] for r in rows if r["kind"] == kind}):
        rr = [r for r in rows if r["kind"] == kind and r["m"] == m]
        S = [dict(s, m=m) for r in rr for s in r["samples"]]
        cnt = rr[0]["counts"]; idl = rr[0]["idle"]
        for role in ("sys", "persist", "anc"):
            for typ in ("gate", "meas"):
                ss = [s for s in S if s["role"] == role and s["type"] == typ]
                if not ss: continue
                d = np.array([s["d"] for s in ss]); g = np.array([s["gap"] for s in ss], float)
                gw = (d * g).sum() / g.sum() if g.sum() > 0 else float("nan")
                pr(f"{m:2d} {role:8s} {typ:5s} {len(ss):6d} {d.mean():8.4f} {d.std()/math.sqrt(len(d)):7.4f} {(d>1e-6).mean():7.3f} {gw:12.4f} | {cnt[role] if typ=='gate' else rr[0]['nmeas']} / {idl[role]}")
                summ[(kind, m, role, typ)] = (d.mean(), gw, (d > 1e-6).mean(), len(ss))
# kappa from the largest m with exhaustive/large sampling, pooled over both circuit kinds
mstar = int(os.environ.get("MSTAR", "4"))
kap = dict(gate={}, idle={}, meas=None, source=f"fault injection m={mstar} (pooled 'one' and 'four' circuits), E902")
for role in ("sys", "persist", "anc"):
    gs_, is_ = [], []
    for kind in ("one", "four"):
        v = summ.get((kind, mstar, role, "gate"))
        if v: gs_.append(v[0]); is_.append(v[1])
    kap["gate"][role] = float(np.mean(gs_)); kap["idle"][role] = float(np.nanmean(is_))
ms = [summ[(k, mstar, r, "meas")][0] for k in ("one", "four") for r in ("anc", "persist", "sys") if (k, mstar, r, "meas") in summ]
kap["meas"] = float(np.mean(ms))
json.dump(kap, open(os.path.join(HERE, "kappa.json"), "w"), indent=1)
pr("\nkappa.json:", json.dumps(kap))
out.close()

# ---- figure: damage per fault vs m
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.alpha": 0.25})
fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
col = {"anc": "#eb6834", "persist": "#2a78d6", "sys": "#4a3aa7"}
names = {"anc": "workspace ancilla", "persist": "address / branch qubits", "sys": "system qubit"}
for ax, kind, title in zip(axs, ("one", "four"), ("one-comparator circuit", "four-type circuit")):
    for role in ("anc", "persist", "sys"):
        xs = sorted(m for (k, m, r, t) in summ if k == kind and r == role and t == "gate" and summ[(k, m, r, t)][3] >= 10)
        if not xs: continue
        ys = [summ[(kind, m, role, "gate")][0] for m in xs]
        ax.plot(xs, ys, color=col[role], marker="o", lw=1.6)
        ax.annotate(names[role], (xs[-1], ys[-1]), xytext=(5, 0), textcoords="offset points", color=col[role], fontsize=8, va="center")
    ax.axhline(WREF, color="#52514e", lw=0.8, ls="--")
    ax.annotate("single-qubit Pauli on a lone data qubit (0.785)", (2, WREF), xytext=(0, 4), textcoords="offset points", fontsize=8, color="#52514e")
    ax.set_xlabel("address bits m"); ax.set_title(title, fontsize=10, loc="left"); ax.set_xlim(1.8, 9)
axs[0].set_ylabel("mean damage per fault (trace distance of system state)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "figures", "fig5_fault_damage_vs_m.png"), dpi=150); plt.close(fig)
