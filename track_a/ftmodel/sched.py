"""Lowering of the built gate lists (track_a/redteam/circ.py abstract format and track_a/baselines/gates.py format)
to a latency-annotated DAG, and a scheduler with finite magic-state supply.

Lowered gate = (kind, qubits, waits)   kinds:
  H=1 S=2 CX=3 T=4 MAG=5 MEAS=6 FCZ=7 BAR=8 FREE=0
FCZ acts on `qubits`, but may not start before the qubits in `waits` (the measured qubit) are done (E203 dependency).
T and MAG each consume one magic state.

Nothing here re-derives a circuit: abstract gate lists come from redteam/build.py (Vasconcelos), baselines/{adders,
phase_gradient,kl}.py (phase gradient, Kim-Laakkonen), pygridsynth (gridsynth words).
"""
import heapq
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "redteam"))
sys.path.insert(0, os.path.join(HERE, "..", "baselines"))

from circ import gidney_and, amm_toffoli  # noqa: E402

FREE, H, S, CX, T, MAG, MEAS, FCZ, BAR = range(9)
TOKEN_KINDS = (T, MAG)


def lower(circ, style="gidney", hoist=True):
    """circ: abstract gate list (circ.py kinds: x z s sdg h t tdg cx cz ccx and andd bar).
    style gidney: 'and' = Gidney AND (4 T: the first is the T|+> magic state prepared in place -> MAG), 'andd' =
    H, measure, classically controlled CZ(a,b); 'ccx' (non-fresh target) = AMM Toffoli (7 T).
    style std: all three = AMM Toffoli.  hoist=False: the T|+> preparation may not start before the AND controls
    are ready (E202 'no hoist')."""
    out = []
    ap = out.append
    for g in circ:
        k = g[0]
        if k in ("x", "z"):
            ap((FREE, (g[1],), ()))
        elif k == "h":
            ap((H, (g[1],), ()))
        elif k in ("s", "sdg"):
            ap((S, (g[1],), ()))
        elif k in ("cx", "cz"):
            ap((CX, (g[1], g[2]), ()))
        elif k in ("t", "tdg"):
            ap((T, (g[1],), ()))
        elif k == "bar":
            ap((BAR, tuple(g[1:]), ()))
        elif k in ("and", "andd", "ccx"):
            a, b, t = g[1:]
            if style == "gidney" and k == "and":
                if not hoist:
                    ap((BAR, (a, b, t), ()))
                ap((MAG, (t,), ()))
                for h in gidney_and(a, b, t)[2:]:
                    out.extend(lower([h], style))
            elif style == "gidney" and k == "andd":
                ap((H, (t,), ()))
                ap((MEAS, (t,), ()))
                ap((FCZ, (a, b), (t,)))
            else:
                for h in amm_toffoli(a, b, t):
                    out.extend(lower([h], style))
        else:
            raise ValueError(g)
    return out


def from_baseline(circ):
    """baselines/gates.py format (CX X CCX AND ANDd CZ H S) -> abstract circ.py format."""
    m = {"CX": "cx", "X": "x", "CCX": "ccx", "AND": "and", "ANDd": "andd", "CZ": "cz", "H": "h", "S": "s"}
    return [(m[g[0]],) + tuple(g[1:]) for g in circ]


def stats(low):
    n_tok = sum(1 for g in low if g[0] in TOKEN_KINDS)
    qs = set()
    for g in low:
        qs.update(g[1])
    return dict(n_gates=len(low), tokens=n_tok, qubits=len(qs))


def weights(hw):
    return {FREE: 0.0, H: hw.c_h, S: hw.c_s, CX: hw.c_cx, T: hw.c_T, MAG: hw.c_mag, MEAS: hw.c_meas, FCZ: hw.c_cx, BAR: 0.0}


def _run(low, w, avail=None, order=None):
    """One ASAP pass. avail[j]: earliest time the j-th consumed magic state exists (None = unlimited).
    Returns (makespan, starts of token gates by gate index dict)."""
    free = {}
    get = free.get
    mk = 0.0
    tok_start = {}
    ti = 0
    for i, (k, qs, ws) in enumerate(low):
        t0 = 0.0
        for q in qs:
            v = get(q, 0.0)
            if v > t0:
                t0 = v
        if ws:
            for q in ws:
                v = get(q, 0.0)
                if v > t0:
                    t0 = v
        if k == BAR:
            for q in qs:
                free[q] = t0
            continue
        if k == T or k == MAG:
            if avail is not None:
                a = avail[order[i]]
                if a > t0:
                    t0 = a
            tok_start[i] = t0
        fin = t0 + w[k]
        for q in qs:
            free[q] = fin
        if fin > mk:
            mk = fin
    return mk, tok_start


def critical_path(low, hw):
    return _run(low, weights(hw))[0]


def supply_avail(n_tokens, n_fact, t_f, per_copy=1.0):
    """Token availability for n_fact synchronous factories, one state each per t_f cycles.  WARM START: the factories
    have been running for one period before t=0, so the first n_fact/per_copy states exist at t=0 (steady-state
    operation inside a longer computation).
    per_copy = number of identical lockstep circuit copies sharing the factories (token j of every copy is needed
    together), so the effective rate per copy is n_fact / per_copy."""
    r = n_fact / per_copy
    return [(math.ceil((j + 1) / r - 1e-12) - 1) * t_f for j in range(n_tokens)]   # warm start: factories ran one period before t=0


def constrained(low, hw, n_fact, t_f, per_copy=1.0, iters=4):
    """Makespan with finite magic-state supply. Tokens are handed out in order of requested start time (iterated to a
    fixed point).  Valid schedule => upper bound on the optimal makespan.  Returns dict(time, peak_stock, cp, lb)."""
    w = weights(hw)
    cp, st = _run(low, w)
    n_tok = len(st)
    if n_tok == 0:
        return dict(time=cp, cp=cp, lb=cp, peak_stock=0, tokens=0)
    lb = max(cp, (math.ceil(n_tok * per_copy / n_fact - 1e-12) - 1) * t_f)
    avail = supply_avail(n_tok, n_fact, t_f, per_copy)
    best = None
    cur = st
    for _ in range(iters):
        idx = sorted(cur)                       # gate indices with token use
        idx.sort(key=lambda i: cur[i])          # stable: ties keep program order
        order = {gi: j for j, gi in enumerate(idx)}
        mk, new = _run(low, w, avail, order)
        if best is None or mk < best[0]:
            best = (mk, new)
        if all(abs(new[i] - cur[i]) < 1e-9 for i in new):
            break
        cur = new
    mk, new = best
    cons = sorted(new.values())
    # peak stock under as-late-as-possible production (reverse greedy over n_fact machines, per_copy-scaled)
    peak = alap_peak_stock(cons, n_fact / per_copy, t_f)
    return dict(time=mk, cp=cp, lb=lb, peak_stock=peak, tokens=n_tok)


def alap_peak_stock(cons, rate_machines, t_f):
    """cons: sorted consumption times of one copy; rate_machines may be fractional (n_fact/copies): machines are
    idealised as `rate_machines` machines each taking t_f.  Produce each state as late as possible; return the peak
    number of states in storage (produced, not yet consumed)."""
    m = max(1, int(math.floor(rate_machines + 1e-9)))
    # fractional rate: emulate by stretching t_f
    tf = t_f * m / rate_machines if rate_machines > 0 else t_f
    heap = [0.0] * m                       # negative latest-allowed completion times (max-heap via negation)
    heap = [-1e30] * m
    heapq.heapify(heap)
    prod = []
    for c in reversed(cons):
        L = -heap[0]                       # latest completion allowed on the most-free machine
        p = min(c, L)
        heapq.heapreplace(heap, -(p - tf))
        prod.append(p)
    prod.reverse()
    events = [(p, 1) for p in prod] + [(c, -1) for c in cons]
    events.sort(key=lambda e: (e[0], e[1]))   # consumption before production at equal times is conservative the other way; fine
    cur = peak = 0
    for _, dlt in events:
        cur += dlt
        peak = max(peak, cur)
    return peak
