"""Tables comparing the compiled wide-gate circuits with the built binary circuits (same worst-case thresholds, same compiler).
Reads costs_*.json (costs.py) and baseline_*.json (baseline.py)."""
import json, glob
rows = []
for f in glob.glob("costs_*.json"):
    rows += json.load(open(f))
base = []
for f in glob.glob("baseline_*.json"):
    base += json.load(open(f))
ms = sorted({r["m"] for r in rows})
print("Per m and variant: redteam binary (Lemma 3, reuse=False) vs wide-gate circuits compiled with Gidney AND (meas = 1 layer; D10 = 10 layers)")
for m in ms:
    for v in ("paper", "one"):
        b = [x for x in base if x["src"] == "redteam" and x["variant"] == v and x["m"] == m and x["reuse"] is False]
        if b:
            b = b[0]
            print(f"m={m:3d} {v:5s} BINARY            T={b['T']:7d} Td={b['Td']:3d} D={b['D']:5d} D10={b['D10']:5d} q={b['qubits']:6d} | std(AMM) Td={b['std_Td']} D={b['std_D']}")
        for merge in ("neg", "xor"):
            cand = [r for r in rows if r["m"] == m and r["variant"] == v and r["merge"] == merge and r["r0"] == "single"]
            for key, name in (("D", "min depth"), ("T", "min T"), ("Td", "min Td")):
                if not cand:
                    continue
                if key == "D":
                    r = min(cand, key=lambda r: r["compiled"]["gidney"]["D"])
                elif key == "T":
                    r = min(cand, key=lambda r: r["compiled"]["gidney"]["T"])
                else:
                    r = min(cand, key=lambda r: r["compiled"]["gidney"]["Td"])
                c = r["compiled"]
                print(f"       wide {merge} {name:9s} k={r['k']} T={c['gidney']['T']:7d} Td={c['gidney']['Td']:3d} D={c['gidney']['D']:5d} D10={c['gidney']['D10']:5d} q~{r['qubits_model']:6d} | std(AMM) Td={c['amm']['Td']} D={c['amm']['D']} | bs={r['bs']}")
