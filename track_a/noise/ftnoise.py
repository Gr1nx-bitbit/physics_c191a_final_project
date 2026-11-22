"""E903 / E905: fault-tolerant (surface-code) noise model: cost = physical qubits x time at a fixed total failure probability.

ASSUMPTIONS (every one varied in run_ft.py):
  F1  logical error per patch per code cycle  p_c(d) = 0.1 (p/p_th)^((d+1)/2), p_th = 1e-2 (hw.p_logical; the E700/E702 heuristic).
  F2  exposure ('volume' model, default): every tile of the layout, rotation circuit AND bystanders, is exposed for the whole critical
      path:  Lambda_L = p_c(d) * tiles(N + L_m) * cp(d),  tiles(n) = 2n + ceil(sqrt(8n)) + 1 (Litinski block layout), cp = critical path in
      code cycles from the unit-gate lists with hardware latencies (ftmodel/hw.py; SC-LS lattice surgery tau_r = 10, or SC-PBC).
      ('ops' model: only allocated qubits, busy + idle patch-cycles of the gate list, CX/FCZ x 1.5 for the routing patch, bystanders
      N * cp patch-cycles, no tile overhead; optionally weighted by the measured fault damage kappa.)
  F3  magic states: each T / in-place T|+> consumes one state from the cheapest listed Litinski factory whose output error p_out
      (scaled as p^3 away from p = 1e-3) satisfies n_T * p_out <= remaining budget; N_f = ceil(n_T t_f / cp) factories so that supply
      never stalls; factory footprint and time as in hw.FACTORIES; a T state error counts as a fatal fault (w = 1).
  F4  total failure budget delta (per rotation, or per layer of n rotations):  eps_synth + Lambda_L + Lambda_T <= delta, with
      eps_synth = f delta / n; f in {0.1,0.25,0.5,0.75,0.9} is optimised per method.  Coherent synthesis error and stochastic failure
      add linearly (worst-case trace distance units).
  F5  d is the smallest odd d in 7..45 meeting the budget; wall time = cp(d) code cycles (1 us each unless stated), physical qubits =
      tiles * 2 d^2 + N_f F + (no storage buffer).  V = qubits * cycles.
"""
import json, math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
import sys
sys.path.insert(0, os.path.join(HERE, "..", "ftmodel"))
import hw as HW

TAB = json.load(open(os.path.join(HERE, "fttable.json")))
METHODS = ["gs", "vas_one", "vas_paper", "four", "pg_ripple", "pg_dkrs", "kl"]
DS = list(range(7, 123, 2))
_T = {}
for r in TAB:
    _T[(r["method"], r["k"])] = r


def table(method, k, model, d):
    """interpolate (in k) cp, tokens, logical, busy, idle"""
    k0 = int(math.floor(k)); k1 = min(k0 + 1, 60); a = k - k0
    r0, r1 = _T[(method, k0)], _T[(method, k1)]
    def g(f):
        return (1 - a) * f(r0) + a * f(r1)
    cp = g(lambda r: r["models"][model][str(d)]["cp"])
    toks = g(lambda r: r["tokens"]); L = g(lambda r: r["logical"])
    busy = {x: g(lambda r: r["models"][model][str(d)]["busy"][x]) for x in ("sys", "persist", "anc")}
    idle = {x: g(lambda r: r["models"][model][str(d)]["idle"][x]) for x in ("sys", "persist", "anc")}
    return cp, toks, L, busy, idle


def p_c(d, p, p_th=1e-2):
    return 0.1 * (p / p_th) ** ((d + 1) / 2)


def tiles(n):
    return 2 * n + math.ceil(math.sqrt(8 * n)) + 1


# ASSUMPTION F3b: the Litinski table ends at p_out = 4.5e-20.  For delta below ~1e-18 two EXTRAPOLATED factories are appended
# (p_out = 35 p_in^3 applied to the previous level; footprint x1.9 and duration x1.3 per level, mirroring the table's growth).
EXTRA = [("EXTRAP level 4 (3e-57)", 3.2e-57, 1.4e5, 166.0), ("EXTRAP level 5 (1e-169)", 1e-169, 2.6e5, 216.0)]


def factories(p):
    sc = (p / 1e-3) ** 3
    return [(nm, po * sc, q, t) for nm, po, q, t in list(HW.FACTORIES) + EXTRA]


def evaluate(method, delta, p=1e-3, N=0, n=1, model="LS", exposure="volume", kappa=None, fgrid=(0.1, 0.25, 0.5, 0.75, 0.9),
             dmin=7, p_th=1e-2, kmax=60):
    """returns best dict (min volume) or None if infeasible."""
    best = None
    for f in fgrid:
        eps = f * delta / n
        k = -math.log10(eps)
        if k < 2 or k > kmax:
            if k < 2: k = 2.0
            else: continue
        R = (1 - f) * delta
        for d in DS:
            if d < dmin: continue
            cp, toks, L, busy, idle = table(method, k, model, d)
            if exposure == "volume":
                lam = n * 0 + p_c(d, p, p_th) * (tiles(N + n * L) * cp)
                lam_rot_only = None
            else:
                kg = kappa["gate"] if kappa else {"sys": 1, "persist": 1, "anc": 1}
                ki = kappa["idle"] if kappa else {"sys": 1, "persist": 1, "anc": 1}
                pcv = sum(kg[r] * busy[r] + ki[r] * idle[r] for r in busy)
                lam = p_c(d, p, p_th) * (n * pcv + N * cp)
            nT = n * toks
            for nm, po, q, tf in factories(p):
                lamT = nT * po
                if lamT > R - lam or lam >= R:
                    continue
                Nf = max(1, math.ceil(nT * tf / cp))
                qubits = tiles(N + n * L) * 2 * d * d + Nf * q
                V = qubits * cp
                if best is None or V < best["V"]:
                    best = dict(V=V, qubits=qubits, cycles=cp, d=d, f=f, k=k, Nf=Nf, factory=nm, lam=lam, lamT=lamT, nT=nT, L=L)
                break          # cheapest feasible factory (list is ordered by quality; first feasible = cheapest) at this d
            else:
                continue
            # larger d only costs more once feasible at a given factory? not necessarily (cp grows with d): keep scanning
    return best


def ratio_table(methods, delta, p, N, **kw):
    g = evaluate("gs", delta, p, N, **kw)
    out = {}
    for m in methods:
        e = evaluate(m, delta, p, N, **kw)
        out[m] = None if (e is None or g is None) else dict(V=e["V"] / g["V"], t=e["cycles"] / g["cycles"], q=e["qubits"] / g["qubits"], d=e["d"], dgs=g["d"], f=e["f"], Nf=e["Nf"])
    return out, g


if __name__ == "__main__":
    for N in (0, 100, 10**4, 10**6):
        r, g = ratio_table(METHODS[1:], 1e-10, 1e-3, N)
        print("N", N, "gs:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in g.items()} if g else None)
        for m, v in r.items():
            print("  ", m, v)
