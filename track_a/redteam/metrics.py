"""Metrics of explicit circuits as a function of m, cached on disk (json)."""
import json, os, sys
from circ import *
from build import *

CACHE = os.path.join(os.path.dirname(__file__), "metrics_cache.json")
_c = json.load(open(CACHE)) if os.path.exists(CACHE) else {}

def metrics(variant, m, fast=False):
    key = f"{variant}|{m}|{int(fast)}"
    if key in _c:
        return _c[key]
    Q = 2 ** m
    out = {"m": m, "variant": variant}
    for style, comp_style in (("gidney", "gidney"), ("std", "amm")):
        if variant == "paper":
            circ, al = build_amp_paper(m, (Q - 1, Q - 1, Q - 1), style, True, fast)
        else:
            circ, al = build_amp_one(m, Q - 1, 0, style, fast)
        comp = compile_circ(circ, comp_style)
        c = counts(circ)
        out[comp_style] = dict(qubits=al.peak, tof=c.get("and", 0) + c.get("andd", 0) + c.get("ccx", 0),
                               tof_depth=toffoli_depth(circ), T=tcount(comp), Td=t_depth(comp), D=total_depth(comp))
        if comp_style == "gidney":
            out[comp_style]["D_meas3"] = total_depth(comp, 3)
            out[comp_style]["D_meas10"] = total_depth(comp, 10)
            out[comp_style]["D_meas30"] = total_depth(comp, 30)
            nh = compile_nohoist(circ)
            out[comp_style]["Td_nohoist"] = t_depth(nh)
            out[comp_style]["D_nohoist"] = total_depth(nh)
    _c[key] = out
    json.dump(_c, open(CACHE, "w"))
    return out

if __name__ == "__main__":
    for v in ("paper", "one"):
        for m in (3, 7, 16, 35, 64, 100):
            r = metrics(v, m)
            print(v, m, r["gidney"], r["amm"])
