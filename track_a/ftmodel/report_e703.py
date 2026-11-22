import json
R=json.load(open("e703.json"))
NS=[1,3,10,30,100,300,1000,3000,10000]
METH=["gs_xn","vas_one_xn","pg_ripple_xn","pg_dkrs_xn","kl_xn","pgshared_dkrs","pgshared_ripple","popcount","popcount_union"]
L=[]
for key in R:
    fam,tau,eps=key.split("|")
    if float(eps)!=1e-10: continue
    L.append(f"===== {fam} tau={tau} eps={eps}: columns = time-optimal wall-clock (cycles) | Q at that point | min volume (qubit-cycles); ratios to gs_xn")
    for n in NS:
        r=R[key][str(n)]; g=r["gs_xn"]
        L.append(f"n={n}")
        for m in METH:
            x=r[m]; o=x["opt"]; v=x["vmin"]
            L.append("   %-16s tok=%9.3g logical=%9.3g | t=%9.0f (%.2fx) Nf=%6d Q=%9.3g (%.2fx) | Vmin=%9.3g (%.2fx) t@V=%9.0f%s"%(m,x["tokens"],x["logical"],o["cycles"],o["cycles"]/g["opt"]["cycles"],o["nf"],o["qubits"],o["qubits"]/g["opt"]["qubits"],v["volume"],v["volume"]/g["vmin"]["volume"],v["cycles"]," *extrap" if x.get("extrapolated") else ""))
open("e703_report.txt","w").write("\n".join(L)); print("\n".join(L))
