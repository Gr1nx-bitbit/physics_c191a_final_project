import json
R=json.load(open("e702.json"))
L=[]
M=["gs","vas_one","vas_paper","pg_ripple","pg_dkrs","kl"]
for fam in ("LS","PBC","NA"):
  for eps in (1e-3,1e-6,1e-10,1e-20,1e-40):
    r=R[f"{fam}|10|{eps}"]
    g=r["gs"]
    L.append(f"== {fam} tau=10 eps={eps:g}   gs: T={g['tokens']} d={g['d']} t_opt={g['opt']['cycles']:.0f} Q_opt={g['opt']['qubits']:.3g} Q_min={g['qmin']['qubits']:.3g} Vmin={g['vmin']['volume']:.3g}")
    L.append("%-10s %5s %6s %4s | %9s %6s %10s %10s | %10s %10s | %9s %9s | %8s %8s %8s"%("method","T","logic","d","t_opt","N_f","Q_opt","V_opt","Q_min","t@Qmin","Vmin","t@Vmin","t/t_gs","Q/Q_gs","Vmin/Vgs"))
    for m in M:
        x=r[m]; o,v,q=x["opt"],x["vmin"],x["qmin"]
        L.append("%-10s %5d %6d %4d | %9.0f %6d %10.3g %10.3g | %10.3g %10.3g | %9.3g %9.0f | %8.2f %8.1f %8.1f"%(m,x["tokens"],x["logical"],x["d"],o["cycles"],o["nf"],o["qubits"],o["volume"],q["qubits"],q["cycles"],v["volume"],v["cycles"],
           o["cycles"]/g["opt"]["cycles"], o["qubits"]/g["opt"]["qubits"], v["volume"]/g["vmin"]["volume"]))
    L.append("")
open("e702_report.txt","w").write("\n".join(L)); print("\n".join(L))
