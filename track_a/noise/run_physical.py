"""E901 / E904 driver: physical-model scenarios.  usage: python run_physical.py  (writes out_physical.txt, figures/*.png)"""
import json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import physical as PH
from figutil import label_ends
from physical import Params, METHODS, LABEL, COLOR

HERE = os.path.dirname(os.path.abspath(__file__))
KAP = json.load(open(os.path.join(HERE, "kappa.json"))) if os.path.exists(os.path.join(HERE, "kappa.json")) else None
out = open(os.path.join(HERE, "out_physical.txt"), "w")


def pr(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.write(s + "\n")


plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.alpha": 0.25})

# ---- 1. components at eps = 1e-10
pr("== 1. fault locations per rotation at eps=1e-10 (wmeas=1)")
pr(f"{'method':10s} {'qubits':>6s} {'depth':>6s} {'1q-type':>8s} {'2q-type':>8s} {'meas':>6s} {'idle q-layers':>14s}  Lambda(p=1e-3,pess) Lambda/Lambda_gs")
P = Params()
L0 = PH.Lam("gs", 10, P)
for m in METHODS:
    pr(f"{m:10s} {PH.at(m,10,'logical'):6.0f} {PH.at(m,10,'depth'):6.0f} {PH.at(m,10,'n1'):8.0f} {PH.at(m,10,'ncx'):8.0f} "
       f"{PH.at(m,10,'nm'):6.0f} {PH.at(m,10,'idle'):14.0f}  {PH.Lam(m,10,P):10.3f} {PH.Lam(m,10,P)/L0:8.1f}")

# ---- 2. best total error vs p (single rotation)
ps = [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10]
def table(P0, tag):
    pr(f"\n== 2. min over eps of (eps + failure) for ONE rotation, {tag}; entries: total error (eps* as 10^-k)")
    pr("p        " + " ".join(f"{m:>16s}" for m in METHODS))
    res = {}
    for p in ps:
        row = []
        for m in METHODS:
            v, k = PH.best(m, P0.replace(p=p))
            row.append((v, k)); res[(p, m)] = (v, k)
        pr(f"{p:8.0e} " + " ".join(f"{v:9.2e}(k={k:4.1f})" for v, k in row))
    return res
R_pess = table(P, "pessimistic w=1, default ratios (p1q=0.1p, pidle=0.1p, pmeas=p)")
R_quad = table(P.replace(quad=True), "pessimistic, coherent error enters as eps^2")
if KAP:
    R_opt = table(P.replace(kappa=KAP), "OPTIMISTIC measured fault damage (kappa.json)")
# ratio to gs
pr("\nratio of min total error to gridsynth's (pessimistic)")
for p in ps:
    pr(f"{p:8.0e} " + " ".join(f"{R_pess[(p,m)][0]/R_pess[(p,'gs')][0]:16.2f}" for m in METHODS))

# ---- 3. sensitivity: does any method beat gridsynth in ONE rotation under any ratio?
pr("\n== 3. sensitivity (single rotation, eps free): best ratio method/gs over p in 1e-10..1e-2 and ratios; <1 would mean the method wins")
import itertools
bestr = {}
for m in METHODS[1:]:
    mn = (9e9, None)
    for p, r1, rm, ri, wm, pess in itertools.product([1e-2, 1e-3, 1e-4, 1e-6, 1e-8], [0.01, 0.1, 1.0], [0.1, 1, 10], [0.0, 0.01, 0.1, 1.0], [1, 10], [True, False]):
        if not pess and not KAP: continue
        Pq = Params(p=p, r1=r1, rm=rm, ri=ri, wmeas=wm, kappa=None if pess else KAP)
        a = PH.best(m, Pq)[0]; b = PH.best("gs", Pq)[0]
        if a / b < mn[0]: mn = (a / b, (p, r1, rm, ri, wm, "pess" if pess else "opt"))
    pr(f"{m:10s} min ratio {mn[0]:.2f} at (p,r1,rm,ri,wmeas,mode)={mn[1]}")

if KAP:
    pr("\n== 3b. how harmless would a fault in the ancilla circuit have to be for it to tie gridsynth at the same eps (single rotation, default ratios)?")
    pr("   required average damage per fault w* = 0.785 * Lambda_gs / Lambda_m(w=1);  measured fault-injection damage (E902) for comparison: kappa gate/idle/meas =", {k: v for k, v in KAP.items() if k != 'source'})
    for k in (6, 10, 30):
        row = []
        for m in METHODS[1:]:
            Pw = Params()
            wstar = PH.WREF * PH.Lam("gs", k, Pw) / PH.Lam(m, k, Pw)      # Lam(gs) with w=1 -> gridsynth damage 0.785 per fault
            row.append(f"{m}:{wstar:.4f}")
        pr(f"   eps=1e-{k}: " + "  ".join(row))
    pr("   optimistic-damage stress test: scale all non-system damage weights by kscale; best-of-eps total error ratio to gridsynth at p = 1e-3 / 1e-6")
    for ks in (1.0, 0.3, 0.1, 0.03, 0.01):
        row = []
        for m in METHODS[1:]:
            rr = []
            for p in (1e-3, 1e-6):
                Pq = Params(p=p, kappa=KAP, kscale=ks)
                rr.append(PH.best(m, Pq)[0] / PH.best("gs", Pq)[0])
            row.append(f"{m}:{rr[0]:.2f}/{rr[1]:.2f}")
        pr(f"   kscale={ks:<5g} " + "  ".join(row))

# ---- 4. depth crossover and bystander crossover N*
pr("\n== 4. depth (layers) versus eps and wall-clock crossover with gridsynth (unit layers; wmeas = measurement+feed-forward latency in layers)")
for wm in (1, 10):
    pr(f"wmeas={wm}: eps  " + " ".join(f"{m:>10s}" for m in METHODS))
    for k in (3, 6, 10, 15, 20, 30, 40, 60):
        pr(f"  1e-{k:<4d}  " + " ".join(f"{PH.at(m,k,'depth',wm):10.0f}" for m in METHODS))
    for m in METHODS[1:]:
        ks = np.arange(2, 60.01, 0.1)
        sel = [k for k in ks if PH.at(m, k, "depth", wm) < PH.at("gs", k, "depth", wm)]
        pr(f"  depth(method) < depth(gs) from eps = 1e-{min(sel):.1f}" if sel else f"  {m}: never below gridsynth depth up to 1e-60")

def Nstar(m, k, P0):
    dl = PH.Lam(m, k, P0) - PH.Lam("gs", k, P0)
    dd = PH.depth("gs", k, P0) - PH.depth(m, k, P0)
    if dd <= 0 or dl <= 0: return None
    return dl / (P0.p * P0.ri * dd * P0.w_by)

pr("\n== 5. bystander crossover: N* data qubits idling during the rotation above which method beats gridsynth in TOTAL failure (same eps)")
pr("   N* = (Lambda_m - Lambda_gs) / (p_idle * (D_gs - D_m));  failure_at_N* = bystander failure + both rotation failures (gs side)")
for wm in (1,):
    for m in ("vas_one", "four", "pg_dkrs", "kl"):
        for p in (1e-4, 1e-6, 1e-8):
            row = []
            for k in (10, 20, 30, 40, 60):
                P0 = Params(p=p, wmeas=wm)
                n = Nstar(m, k, P0)
                if n is None: row.append(f"1e-{k}: none"); continue
                fl = 1 - math.exp(-(PH.Lam("gs", k, P0) + n * PH.depth("gs", k, P0) * P0.ri * p))
                row.append(f"1e-{k}: N*={n:.2e} (fail {fl:.2g})")
            pr(f"{m:8s} p={p:.0e} wmeas={wm}  " + " | ".join(row))

# ---- figures
# Fig 1: best total error vs p
fig, ax = plt.subplots(figsize=(7.2, 4.6))
pl = np.array(ps)
ends = []
for m in METHODS:
    y = [R_pess[(p, m)][0] for p in ps]
    ax.plot(pl, y, color=COLOR[m], lw=2 if m == "gs" else 1.5, marker="o", ms=3)
    ends.append((pl[-1] * 0.8, y[-1], LABEL[m], COLOR[m]))
ax.set_xscale("log"); ax.set_yscale("log"); ax.invert_xaxis()
ax.set_xlim(1.5e-2, 3e-12)
ax.set_ylim(1e-9, 3)
label_ends(ax, ends)
ax.set_xlabel("two-qubit physical error rate p (p_1q = p_idle = 0.1 p, no error correction)")
ax.set_ylabel("best achievable total error  min$_\\epsilon$(eps + failure)")
ax.set_title("One rotation, physical noise: gridsynth wins at every p (pessimistic faults)", fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "figures", "fig1_best_error_vs_p.png"), dpi=150); plt.close(fig)

# Fig 2: N* vs eps for several p_idle/p ratios (p cancels in N*)
fig, axs = plt.subplots(1, 2, figsize=(10, 4.4), sharey=True)
for ax, m in zip(axs, ("vas_one", "four")):
    for ri, c in ((1.0, "#52514e"), (0.1, "#2a78d6"), (0.01, "#eb6834"), (0.001, "#1baf7a")):
        ks = np.arange(8, 60.01, 0.5)
        ys = [Nstar(m, k, Params(p=1e-6, ri=ri)) for k in ks]
        kk = [k for k, y in zip(ks, ys) if y]; yy = [y for y in ys if y]
        if kk:
            ax.plot(kk, yy, color=c, lw=1.6)
            ax.annotate(f"p_idle/p = {ri:g}", (kk[-1], yy[-1]), xytext=(3, 0), textcoords="offset points", color=c, fontsize=8, va="center")
    ax.set_yscale("log"); ax.set_xlabel("log10(1/eps)"); ax.set_title(LABEL[m], fontsize=10, loc="left"); ax.set_xlim(8, 68)
axs[0].set_ylabel("N*: idle bystander qubits needed to beat gridsynth")
fig.suptitle("Physical model: break-even bystander count N* (independent of p; exists only where the circuit is shallower than gridsynth)", fontsize=9, x=0.01, ha="left")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "figures", "fig2_bystander_Nstar.png"), dpi=150); plt.close(fig)

pr("\n== 6. largest p for which the break-even point itself has total failure <= 10% (gridsynth side: rotation + N* bystanders), p_idle = 0.1 p, wmeas = 1")
for m in ("vas_one", "four", "pg_dkrs", "kl"):
    row = []
    for k in (10, 20, 30, 40, 60):
        P1 = Params(p=1.0)               # p = 1 only to read the coefficients: failures scale linearly in p
        n = Nstar(m, k, P1)
        if n is None: row.append(f"1e-{k}: none"); continue
        coef = PH.Lam("gs", k, P1) + n * PH.depth("gs", k, P1) * P1.ri * 1.0      # failure ~ coef * p
        row.append(f"1e-{k}: N*={n:.2g}, p_max={0.105/coef:.1e}")
    pr(f"{m:8s} " + " | ".join(row))
out.close()
