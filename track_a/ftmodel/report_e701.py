import json
R=json.load(open("e701_cp.json")); R={int(k):v for k,v in R.items()}
KS=sorted(R)
METH=["vas_one","vas_paper","pg_ripple","pg_dkrs","kl"]
cfgs=list(R[KS[0]]["gs"]["cp"])
def cross(m,c):
    """smallest k such that method < gs for every k'>=k (<=100); None if never; also first k where it wins"""
    last_bad=None; first=None
    for k in KS:
        w = R[k][m]["cp"][c] < R[k]["gs"]["cp"][c]
        if w and first is None: first=k
        if not w: last_bad=k
    if last_bad is None: return KS[0], first
    if last_bad==KS[-1]: return None, first
    return last_bad+1, first
lines=[]
lines.append("wall-clock crossover: construction beats gridsynth (cp smaller) for all eps <= 10^-k; entry = k (first-win k).  'never' = still losing at 1e-100")
lines.append("%-22s"%"config"+"".join("%-16s"%m for m in METH))
for c in cfgs:
    row="%-22s"%c
    for m in METH:
        k,f=cross(m,c)
        row+="%-16s"%(("%s(%s)"%(k,f)) if k is not None else "never(%s)"%f)
    lines.append(row)
# values at eps=1e-10 and ratios
lines.append("")
lines.append("cp (cycles) at eps=1e-10 and ratio to gridsynth:")
lines.append("%-22s"%"config"+"%-10s"%"gs"+"".join("%-18s"%m for m in METH))
for c in cfgs:
    g=R[10]["gs"]["cp"][c]
    lines.append("%-22s"%c+"%-10.0f"%g+"".join("%-18s"%("%.0f (%.2fx)"%(R[10][m]["cp"][c],R[10][m]["cp"][c]/g)) if g>0 else "" for m in METH))
open("e701_report.txt","w").write("\n".join(lines))
print("\n".join(lines))
