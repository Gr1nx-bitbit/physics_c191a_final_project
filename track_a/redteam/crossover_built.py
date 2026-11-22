"""Crossover vs gridsynth recomputed from explicit gate lists (metrics.py) instead of resource_model.py,
with a sensitivity sweep over every modelling choice.  Usage: python crossover_built.py"""
import math, itertools
from metrics import metrics

KS = list(range(2, 301))

def m_of(eps_k, c):
    return math.ceil(math.log2(c) + eps_k * math.log2(10))

def gs(eps_k, mode):
    L = eps_k * math.log2(10)
    if mode == "model":       # E012 fit as used by resource_model.gridsynth
        return dict(T=3.024 * L + 2.74, D=7.543 * L + 14.67)
    if mode == "merged":      # Clifford runs merged into one layer (gs_check.py: depth ~ 2.0 T)
        return dict(T=3.024 * L + 2.74, D=2.0 * (3.024 * L + 2.74))
    if mode == "achieved":    # gridsynth achieves ~0.48 of the requested eps -> request 2 eps
        L2 = L - 1
        return dict(T=3.024 * L2 + 2.74, D=7.543 * L2 + 14.67)
    if mode == "merged+achieved":
        L2 = L - 1
        T = 3.024 * L2 + 2.74
        return dict(T=T, D=2.0 * T)
    raise ValueError(mode)

def constr(variant, comp, metric, k, c, fast=False):
    m = m_of(k, c)
    r = metrics(variant, m, fast)
    if comp == "gidney":
        g = r["gidney"]
        if metric == "Td": return g["Td"]
        if metric == "Td_nohoist": return g["Td_nohoist"]
        if metric == "D": return g["D"]
        if metric.startswith("D_meas"): return g[metric]
        if metric == "V": return g["qubits"] * g["Td"]
    else:
        g = r["amm"]
        if metric == "Td": return g["Td"]
        if metric == "D": return g["D"]
        if metric == "V": return g["qubits"] * g["Td"]
    raise ValueError(metric)

def crossover(variant, comp, metric, gsm, c, gmetric):
    """Smallest k such that construction < gridsynth for all k' >= k up to 300; None if never (at k=300 still above);
    returns (k) meaning eps = 10^-k."""
    last_bad = None
    for k in KS:
        a = constr(variant, comp, metric, k, c)
        g = gs(k, gsm)
        gv = g[gmetric]
        if metric == "V":
            gv = g["T"] * 1       # gridsynth uses 1 qubit
        if a >= gv:
            last_bad = k
    if last_bad is None: return 2
    if last_bad >= KS[-1]: return None
    return last_bad + 1

if __name__ == "__main__":
    print("crossover k (construction wins for eps <= 10^-k); 'never' = still losing at 1e-300")
    c_one, c_pap = 2.0, 2 * math.sqrt(2)
    rows = [("one", "gidney", c_one), ("paper", "gidney", c_pap), ("one", "amm", c_one), ("paper", "amm", c_pap)]
    for gsm in ("model", "merged", "achieved", "merged+achieved"):
        print(f"\n--- gridsynth baseline: {gsm}")
        for variant, comp, c in rows:
            out = []
            out.append(("T-depth", crossover(variant, comp, "Td", gsm, c, "T")))
            if comp == "gidney":
                out.append(("T-depth, no T-prep hoist", crossover(variant, comp, "Td_nohoist", gsm, c, "T")))
            out.append(("total depth", crossover(variant, comp, "D", gsm, c, "D")))
            if comp == "gidney":
                for k_ in ("D_meas3", "D_meas10", "D_meas30"):
                    out.append((f"total depth, meas={k_[6:]} layers", crossover(variant, comp, k_, gsm, c, "D")))
            out.append(("qubits x T-depth", crossover(variant, comp, "V", gsm, c, "T")))
            print(f"{variant:5s} {comp:6s} c={c:.2f}: " + "; ".join(f"{n}: {v if v is not None else 'never'}" for n, v in out))
