import json, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
COL = {"gs": "#000000", "vas_one": "#d95f02", "vas_paper": "#e7298a", "pg_ripple": "#1b9e77", "pg_dkrs": "#7570b3", "kl": "#66a61e",
       "popcount": "#1f78b4", "pgshared_dkrs": "#a6761d"}
# Fig 1: wall-clock ratio vs eps (E701)
R = json.load(open("e701_cp.json")); R = {int(k): v for k, v in R.items()}
ks = sorted(R)
fig, axs = plt.subplots(1, 4, figsize=(18, 4.2), sharey=True)
for ax, cfg in zip(axs, ["unit,meas=10", "LS,d=17,tau=10", "NA,tau=10", "PBC,d=17,tau=10"]):
    for m in ["vas_one", "pg_ripple", "pg_dkrs", "kl"]:
        ax.plot(ks, [R[k][m]["cp"][cfg] / R[k]["gs"]["cp"][cfg] for k in ks], color=COL[m], label=m)
    ax.axhline(1, color="k", lw=0.8)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title(cfg); ax.set_xlabel("k, eps = 10^-k")
    ax.grid(alpha=0.3)
axs[0].set_ylabel("wall-clock / gridsynth wall-clock (unlimited T supply)")
axs[0].legend(fontsize=8)
plt.tight_layout(); plt.savefig("figures/e701_wallclock_ratio.png", dpi=130); plt.close()

# Fig 2: Pareto frontier at eps=1e-10, n=1
P = json.load(open("e702.json"))
fig, axs = plt.subplots(1, 3, figsize=(15, 4.4))
for ax, fam in zip(axs, ["LS", "PBC", "NA"]):
    r = P[f"{fam}|10|1e-10"]
    for m in ["gs", "vas_one", "pg_ripple", "pg_dkrs", "kl"]:
        pts = sorted(r[m]["points"], key=lambda p: p["qubits"])
        ax.plot([p["qubits"] for p in pts], [p["cycles"] for p in pts], "-o", ms=3, color=COL[m], label=m)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title(f"{fam}, tau_r=10, eps=1e-10, one rotation"); ax.set_xlabel("physical qubits (data + factories + stock)")
    ax.grid(alpha=0.3)
axs[0].set_ylabel("wall-clock (code cycles)"); axs[0].legend(fontsize=8)
plt.tight_layout(); plt.savefig("figures/e702_pareto.png", dpi=130); plt.close()

# Fig 3: amortisation, volume ratio vs n (single-level factory policy, eps=1e-10)
A = json.load(open("e703_L1.json"))
NS = [1, 3, 10, 30, 100, 300, 1000, 3000, 10000]
fig, axs = plt.subplots(1, 3, figsize=(15, 4.4), sharey=True)
for ax, fam in zip(axs, ["LS", "PBC", "NA"]):
    r = A[f"{fam}|10|1e-10"]
    for m, lab in [("vas_one_xn", "vas_one"), ("pg_ripple_xn", "pg_ripple"), ("pg_dkrs_xn", "pg_dkrs"), ("kl_xn", "kl"), ("pgshared_dkrs", "pgshared_dkrs"), ("popcount", "popcount")]:
        ax.plot(NS, [r[str(n)][m]["vmin"]["volume"] / r[str(n)]["gs_xn"]["vmin"]["volume"] for n in NS], "-o", ms=3, color=COL[lab], label=lab)
    ax.axhline(1, color="k", lw=0.8)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title(f"{fam}: min space-time volume / gridsynth x n"); ax.set_xlabel("n parallel rotations"); ax.grid(alpha=0.3)
axs[0].legend(fontsize=8); axs[0].set_ylabel("volume ratio (eps = 1e-10 per rotation)")
plt.tight_layout(); plt.savefig("figures/e703_volume_vs_n.png", dpi=130); plt.close()
print("ok")
