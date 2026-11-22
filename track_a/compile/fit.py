"""Fit corrected constants to the compiled resource data (results_resources.json from resources.py).
Forms:  qubits, T-count (structural worst case and max over angles) = a*m + b ;
        Toffoli depth, T-depth, total depth = a*ceil(log2 m) + b .   Fit window m >= 9 (asymptotic regime).
usage: python fit.py [mmin]"""
import json, math, sys
import numpy as np

mmin = int(sys.argv[1]) if len(sys.argv) > 1 else 9
R = json.load(open("results_resources.json"))
names = sorted({k.split("|")[0] for k in R})
ms = sorted({int(k.split("|")[1]) for k in R})
ms = [m for m in ms if m >= mmin]


def fit(xs, ys):
    A = np.vstack([xs, np.ones(len(xs))]).T
    c, *_ = np.linalg.lstsq(A, np.array(ys, float), rcond=None)
    res = np.array(ys) - A @ c
    return c, float(np.max(np.abs(res)))


out = {}
for name in names:
    row = {}
    for key, get, feat in (("qubits", lambda r: r["qubits"]["max"], "m"),
                           ("t_count_worst", lambda r: r["worst"]["t_count"], "m"),
                           ("t_count_max_angle", lambda r: r["t_count"]["max"], "m"),
                           ("toff_depth", lambda r: r["toff_depth"]["max"], "ell"),
                           ("t_depth", lambda r: r["t_depth"]["max"], "ell"),
                           ("total_depth", lambda r: r["depth"]["max"], "ell")):
        xs = [m if feat == "m" else math.ceil(math.log2(m)) for m in ms]
        ys = [get(R[f"{name}|{m}"]) for m in ms]
        c, r = fit(xs, ys)
        row[key] = (round(float(c[0]), 3), round(float(c[1]), 2), round(r, 2))
    out[name] = row
    print(f"{name:28s} " + "  ".join(f"{k}={v[0]}*{'m' if 'count' in k or k=='qubits' else 'ell'}+{v[1]} (maxres {v[2]})"
                                    for k, v in row.items()))
json.dump(out, open("fits.json", "w"), indent=1)
