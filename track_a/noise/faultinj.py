"""E902: Monte Carlo single-fault injection into the compiled Clifford+T gate-level circuits (m <= 5) of the one-comparator
(redteam/build.py build_amp_one) and four-type (redteam3/res3.py) block-encoding circuits, simulated with the sparse simulator
redteam/circ.py simulate (measurement-based uncompute with random outcomes).

Fault model (ASSUMPTIONS):
  * a fault is a single-qubit Pauli X, Y or Z (uniform) applied after a gate on one of its qubits, or equivalently at any idle layer
    in the gap that follows (no gate in between => same effect);  two-qubit gate errors are sampled as an independent single-qubit
    Pauli on a uniformly chosen qubit of the gate (the weight of a two-qubit depolarizing event is the average over the 15 Paulis;
    approximated here by the single-qubit average, a pessimistic-to-neutral simplification);
  * a measurement error = outcome flip, implemented as Z before the measurement 'mu' (H, measure);
  * the damage of a fault = trace distance between the final reduced system state (workspace/address traced out) of the faulty run
    and of the fault-free run, averaged over 3 random input states and 3 measurement-outcome trajectories (average state first),
    i.e. units in which the synthesis error eps (worst-case trace distance) is also measured.  A single-qubit Pauli on a random
    pure state has mean damage pi/4 = 0.785 (the reference value 'w_ref').
Classes:  role in {sys, persist (address/branch qubits), anc (workspace)}  x  location type {gate, idle-gap}.
"""
import json, math, os, random, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
for sub in ("redteam", "redteam3"):
    sys.path.insert(0, os.path.join(HERE, "..", sub))
from circ import compile_circ, simulate, expand_mu
from build import build_amp_one, build_amp_paper
import res3

WREF = math.pi / 4


def build(kind, m, thr=None):
    Q = 1 << m
    if kind == "one":
        A, B = thr or (Q - 1, 0)
        circ, al = build_amp_one(m, A, B, style="gidney", fast=False)
        sysq, persist = m + 1, set(range(m + 2))
    elif kind == "paper":
        circ, al = build_amp_paper(m, thr or (Q - 1, Q - 1, Q - 1), "gidney", True, False)
        sysq, persist = m, set(range(m + 1))
    elif kind == "four":
        Bd, s, addr = res3.build(m, thr or (0, Q - 1, Q - 1, Q - 1), fan=m, pool="phase")
        circ, sysq, persist = Bd.g, s, set(addr) | {s}
    comp = compile_circ(circ, "gidney")
    return comp, sysq, persist


def qubits_of(g):
    k = g[0]
    if k == "mu":
        return (g[1], g[2], g[3])
    if k == "bar":
        return ()
    return tuple(g[1:])


def schedule_gaps(comp):
    """ASAP unit-time schedule of the expanded list (mu = H, meas, fcz; fcz waits on the measured qubit).  Returns for each
    (gate index, qubit) location the idle gap (layers) until the next gate on that qubit; 0 after the last gate or after a measurement
    (qubit is reset/unallocated there)."""
    free = {}
    ev = {}                       # q -> list of (gate idx, start, finish, is_meas_reset)
    for i, g in enumerate(comp):
        k = g[0]
        if k == "bar":
            continue
        if k == "mu":
            c0, c1, t = g[1:]
            t0 = free.get(t, 0); th = t0 + 1; tm = th + 1                       # H, measure
            ev.setdefault(t, []).append((i, t0, tm, True)); free[t] = tm
            s = max(free.get(c0, 0), free.get(c1, 0), tm)
            ev.setdefault(c0, []).append((i, s, s + 1, False)); ev.setdefault(c1, []).append((i, s, s + 1, False))
            free[c0] = free[c1] = s + 1
            continue
        qs = g[1:]
        s = max(free.get(q, 0) for q in qs)
        for q in qs:
            ev.setdefault(q, []).append((i, s, s + 1, False)); free[q] = s + 1
    depth = max(free.values())
    gaps = {}
    for q, L in ev.items():
        for j, (i, s, f, reset) in enumerate(L):
            if reset or j == len(L) - 1:
                gaps[(i, q)] = 0
            else:
                gaps[(i, q)] = L[j + 1][1] - f
    return gaps, depth


def locations(comp, sysq, persist):
    gaps, depth = schedule_gaps(comp)
    locs = []
    for (i, q), gap in gaps.items():
        g = comp[i]
        role = "sys" if q == sysq else ("persist" if q in persist else "anc")
        if g[0] == "mu" and q == g[3]:
            continue                                   # measured qubit: handled as measurement flip
        locs.append(dict(i=i, q=q, role=role, gap=gap, kind=g[0], type="gate"))
    for i, g in enumerate(comp):
        if g[0] == "mu":
            q = g[3]
            locs.append(dict(i=i, q=q, role="sys" if q == sysq else ("persist" if q in persist else "anc"), gap=0, kind="mu", type="meas"))
    return locs, depth


def reduced(st, sysq):
    r00 = r11 = 0.0
    r01 = 0j
    b = 1 << sysq
    for key, a in st.items():
        if key & b:
            r11 += abs(a) ** 2
        else:
            r00 += abs(a) ** 2
            o = st.get(key | b)
            if o is not None:
                r01 += a * np.conj(o)
    return np.array([[r00, r01], [np.conj(r01), r11]])


def tdist(r, s):
    d = r - s
    ev = np.linalg.eigvalsh((d + d.conj().T) / 2)
    return 0.5 * np.abs(ev).sum()


def run(comp, sysq, psi, rng, fault=None):
    c = list(comp)
    if fault is not None:
        i, q, p, typ = fault
        if typ == "meas":
            c = c[:i] + [("z", q)] + c[i:]
        else:
            ins = {"x": [("x", q)], "z": [("z", q)], "y": [("z", q), ("x", q)]}[p]
            c = c[:i + 1] + ins + c[i + 1:]
    init = {0: psi[0], 1 << sysq: psi[1]}
    return reduced(simulate(c, init, rng=rng, check=False), sysq)


def haar(rng):
    v = rng.normal(size=2) + 1j * rng.normal(size=2)
    return v / np.linalg.norm(v)


def damage(comp, sysq, loc, pauli, inputs, ref, ntraj, rng_seed):
    tot = 0.0
    for psi, r0 in zip(inputs, ref):
        acc = 0
        for t in range(ntraj):
            acc = acc + run(comp, sysq, psi, random.Random(rng_seed * 100 + t), (loc["i"], loc["q"], pauli, loc["type"]))
        tot += tdist(r0, acc / ntraj)
    return tot / len(inputs)


def job(args):
    kind, m, sample, seed, thr = args
    rng = np.random.default_rng(seed)
    comp, sysq, persist = build(kind, m, thr)
    locs, depth = locations(comp, sysq, persist)
    inputs = [haar(rng) for _ in range(3)]
    ref = [run(comp, sysq, psi, random.Random(0)) for psi in inputs]
    ref2 = [run(comp, sysq, psi, random.Random(5)) for psi in inputs]
    refdiff = max(tdist(a, b) for a, b in zip(ref, ref2))       # fault-free output must not depend on outcomes
    pick = list(range(len(locs)))
    if sample and sample < len(pick):
        pick = list(rng.choice(pick, size=sample, replace=False))
    out = []
    for n, j in enumerate(pick):
        loc = locs[j]
        ps = ["z"] if loc["type"] == "meas" else ["x", "y", "z"]
        d = float(np.mean([damage(comp, sysq, loc, p, inputs, ref, 3, seed + n) for p in ps]))
        out.append(dict(role=loc["role"], type=loc["type"], kind=loc["kind"], gap=loc["gap"], d=d))
    return dict(kind=kind, m=m, depth=depth, nloc=len(locs), refdiff=refdiff, samples=out,
                counts={r: sum(1 for l in locs if l["role"] == r and l["type"] == "gate") for r in ("sys", "persist", "anc")},
                idle={r: sum(l["gap"] for l in locs if l["role"] == r) for r in ("sys", "persist", "anc")},
                nmeas=sum(1 for l in locs if l["type"] == "meas"))


if __name__ == "__main__":
    from multiprocessing import Pool
    kinds = sys.argv[1].split(",") if len(sys.argv) > 1 else ["one", "four"]
    ms = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [2, 3, 4, 5]
    nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 150
    chunks = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    jobs = [(k, m, nsamp, 1000 * m + 17 * c + (3 if k == "four" else 0), None) for k in kinds for m in ms for c in range(chunks)]
    t = time.time()
    with Pool(15) as p:
        res = p.map(job, jobs, chunksize=1)
    json.dump(res, open(os.path.join(HERE, "faultinj_%s_m%s.json" % ("_".join(kinds), "-".join(map(str, ms)))), "w"))
    print("done %.0fs" % (time.time() - t))
