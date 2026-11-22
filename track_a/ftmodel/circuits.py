"""Constructors: every method as a lowered gate list (see sched.py) plus metadata.

Reused (not re-derived):
  Vasconcelos paper / one-comparator   redteam/build.py  build_amp_paper / build_amp_one  (worst-case thresholds)
  phase gradient single rotation       baselines/phase_gradient.py rz_circuit (ripple, DKRS adders)
  Kim-Laakkonen online step            baselines/kl.py cmap_circuit
  gridsynth words                      pygridsynth (the same package E012/E205 used)
New here (and verified here): the shared-gradient carry-save multi-rotation circuit (build_pg_shared, verify_pg_shared).
"""
import json
import math
import os
import random

import numpy as np

import sched
from sched import lower, from_baseline, FREE, H, S, CX, T, MAG, MEAS, FCZ, BAR
from circ import inverse, simulate
from build import build_amp_one, build_amp_paper
from adders import ripple_adder, dkrs_adder
from gates import classify
import phase_gradient as pgm
import kl as klm

HERE = os.path.dirname(os.path.abspath(__file__))
C_ONE, C_PAPER = 2.0, 2 * math.sqrt(2)      # true error constants, E220


# ------------------------------------------------------------------------------------------ gridsynth
_WORDS = os.path.join(HERE, "gs_words.json")
ANGLES = [0.7, 1.2345, 2.0, 3.0, 4.4, 5.55]


def gs_words(eps_req_exp10):
    """Real pygridsynth words (list of strings) at requested precision 10**-x for 6 fixed angles; cached."""
    cache = json.load(open(_WORDS)) if os.path.exists(_WORDS) else {}
    key = f"{eps_req_exp10:.4f}"
    if key not in cache:
        import mpmath
        from pygridsynth.gridsynth import gridsynth_gates
        mpmath.mp.dps = int(eps_req_exp10 + 40)
        eps = mpmath.mpf(10) ** (-mpmath.mpf(eps_req_exp10))
        cache[key] = [gridsynth_gates(theta=mpmath.mpf(a), epsilon=eps) for a in ANGLES]
        json.dump(cache, open(_WORDS, "w"))
    return cache[key]


def gs_lower(word):
    out = []
    for ch in word:
        if ch == "H":
            out.append((H, (0,), ()))
        elif ch == "S":
            out.append((S, (0,), ()))
        elif ch == "T":
            out.append((T, (0,), ()))
        elif ch == "X":
            out.append((FREE, (0,), ()))
        # W: global phase, free
    return out


def gs_circuit(eps, achieved=True):
    """gridsynth Rz at operator-norm (up to global phase) error eps.  E205: achieved error is ~0.48 of requested, so
    request 2 eps (achieved=True).  Picks the word of median T-count among 6 angles.  Returns (lowered, meta)."""
    x = -math.log10(eps * (2.0 if achieved else 1.0))
    ws = gs_words(x)
    ws = sorted(ws, key=lambda w: w.count("T"))
    w = ws[len(ws) // 2]
    low = gs_lower(w)
    return low, dict(method="gridsynth", logical=1, tokens=w.count("T"), word=w)


# ------------------------------------------------------------------------------------------ Vasconcelos
def m_bits(eps, c):
    return math.ceil(math.log2(c / eps))


_vas_cache = {}


def vas_circuit(variant, eps, style="gidney", hoist=True):
    """variant 'one' (one-comparator, c=2.0) or 'paper' (paper with all fixes, c=2 sqrt 2); worst-case thresholds
    (Q-1,0) / (Q-1)x3 as in E204/E206; no E_hi copy (E201: it does not help)."""
    c = C_ONE if variant == "one" else C_PAPER
    m = m_bits(eps, c)
    key = (variant, m)
    if key not in _vas_cache:
        Q = 2 ** m
        if variant == "one":
            circ, al = build_amp_one(m, Q - 1, 0, style="gidney", fast=False)
        else:
            circ, al = build_amp_paper(m, (Q - 1, Q - 1, Q - 1), "gidney", True, False)
        _vas_cache[key] = (circ, al.peak)
    circ, peak = _vas_cache[key]
    low = lower(circ, style, hoist)
    meta = dict(method=f"vas_{variant}_{style}", logical=peak, m=m, tokens=sched.stats(low)["tokens"])
    return low, meta


# ------------------------------------------------------------------------------------------ phase gradient
def _adder_abstract(circ_add, kind, nq, regs_in):
    """Adder gate list in baselines format -> abstract format with AND/ANDd tags."""
    if kind == "ripple":
        c2, _ = classify(circ_add, nq, regs_in)
    else:
        c2 = circ_add            # dkrs: structural tags already in the list
    return from_baseline(c2)


def pg_circuit(eps, kind="ripple", style="gidney", hoist=True):
    """Single phase-gradient rotation (gradient register supplied, all c bits set = worst case for depth) at
    operator-norm error eps (rounding eps/2 + gradient state eps/2, the E302 budget)."""
    b = pgm.bits_needed(eps / 2)
    circ, nq, R = pgm.rz_circuit(b, kind)
    if kind == "ripple":
        c2, _ = classify(circ, nq, R["X"] + R["G"])
    else:
        c2 = circ
    low = lower(from_baseline(c2), style, hoist)
    meta = dict(method=f"pg_{kind}_{style}", logical=nq, b=b, tokens=sched.stats(low)["tokens"])
    return low, meta


def pg_prep(eps):
    """One-time cost of the gradient state: b-3 Rz(2 pi/2^k) by gridsynth, in parallel, eta = eps/2/(b-3) each
    (E302 budget; E303 says this is conservative).  Returns tokens, latency in gridsynth-chain terms, qubits."""
    b = pgm.bits_needed(eps / 2)
    nrot = max(b - 3, 0)
    eta = (eps / 2) / max(nrot, 1)
    return dict(b=b, nrot=nrot, eta=eta)


# ------------------------------------------------------------------------------------------ Kim-Laakkonen
def kl_circuit(eps, d_seed=0):
    """Online controlled-linear-map step with a supplied catalyst (E304), tight b of kl_model.  Built circuit:
    fan-out of c, b ANDs with the catalyst bits, Latin-square CNOT update, X-basis measurement of the ANDs, one parity
    fix-up (waits for ALL measurements), fan-in.  Worst-case all-ones fix-up."""
    from kl_model import b_tight
    b = b_tight(eps)
    poly = (1 << b) | 3
    Cm = klm.companion(poly, b)
    rng = np.random.default_rng(d_seed)
    d = int.from_bytes(rng.bytes(b // 8 + 1), "big") % ((1 << b) - 2) + 1
    A = klm.mat_pow(Cm, d)
    pre, mx, fix, post, nq, R = klm.cmap_circuit(A, A)
    P = R["P"]
    ab = from_baseline([g for g in pre])                     # CX / AND
    low = lower(ab, "gidney", True)
    for g in mx:                                              # X-basis measurement of the AND targets
        low.append((H, (g[1],), ()))
        low.append((MEAS, (g[1],), ()))
    allq = tuple(P) + (R["c"],) + tuple(R["X"])
    low.append((BAR, allq, ()))
    low += lower(from_baseline(list(fix) + list(post)), "gidney", True)
    # the AND targets are measured, not uncomputed: lowering 'and' produced MAG + gadget; fine (4 T each)
    meta = dict(method="kl_online", logical=nq, b=b, tokens=sched.stats(low)["tokens"])
    return low, meta


# ------------------------------------------------------------------------------------------ shared gradient, CSA
class _Alloc:
    def __init__(self, n0):
        self.n = n0

    def new(self):
        self.n += 1
        return self.n - 1

    def reg(self, k):
        return [self.new() for _ in range(k)]


def _fanout_gates(src, targets):
    got, todo, g = [src], list(targets), []
    while todo:
        new = []
        for s in list(got):
            if not todo:
                break
            t = todo.pop(0)
            g.append(("cx", s, t))
            new.append(t)
        got += new
    return g


def _retag_ripple(circ_add, n):
    """ripple_adder: the first n-1 CCX are carry ANDs into fresh qubits, the last n-1 are their measurement
    uncomputes (adders.py structure; checked against classify() in verify_pg_shared)."""
    out, seen = [], 0
    for g in circ_add:
        if g[0] == "CCX":
            out.append(("and" if seen < n - 1 else "andd",) + g[1:])
            seen += 1
        else:
            out.append(from_baseline([g])[0])
    return out


def _map(circ, mp):
    return [(g[0],) + tuple(mp[q] for q in g[1:]) for g in circ]


def build_pg_shared(n, b, cs=None, kind="ripple", al=None, qbase=0, G=None):
    """G (b-qubit gradient register) += sum_i q_i * c_i  mod 2^b, for n data qubits q_i = qbase+i, constants c_i
    (cs; default all ones = worst case).  Carry-save (Wallace) tree of full adders on the operand bits
    x_i[j] = q_i (if bit j of c_i), final G += S then G += C with the verified adder circuits of baselines/adders.py,
    then the tree and fan-out are uncomputed (Gidney measurement-based).  Returns (circ, dict(q, G, nq))."""
    cs = cs if cs is not None else [(1 << b) - 1] * n
    if al is None:
        al = _Alloc(0)
        q = al.reg(n)
        G = al.reg(b)
    else:
        q = list(range(qbase, qbase + n))
    fo, cols = [], [[] for _ in range(b)]
    for i in range(n):
        bits = [j for j in range(b) if (cs[i] >> j) & 1]
        xs = al.reg(len(bits))
        fo += _fanout_gates(q[i], xs)
        for j, x in zip(bits, xs):
            cols[j].append(x)
    tree = []
    while max((len(c) for c in cols), default=0) > 2:
        new = [[] for _ in range(b)]
        for j in range(b):
            bits = cols[j]
            k = 0
            while len(bits) - k >= 3:
                a, bq, c = bits[k:k + 3]
                k += 3
                if j + 1 < b:
                    kq = al.new()
                    tree += [("cx", c, a), ("cx", c, bq), ("and", a, bq, kq), ("cx", c, kq), ("cx", a, c), ("cx", bq, c)]
                    new[j + 1].append(kq)
                else:                                  # carry out of the top column is dropped (mod 2^b)
                    tree += [("cx", a, c), ("cx", bq, c)]
                new[j].append(c)
            new[j] += bits[k:]
        cols = new
    Sw, Cw, zero = [], [], None
    for j in range(b):
        Sw.append(cols[j][0] if len(cols[j]) > 0 else None)
        Cw.append(cols[j][1] if len(cols[j]) > 1 else None)
    adds = []
    for W in (Sw, Cw):
        if all(w is None for w in W):
            continue
        if kind == "ripple":
            circ_add, nqa, Aa, Ba, Ca = ripple_adder(b)
            ab = _retag_ripple(circ_add, b)
        else:
            circ_add, nqa, Aa, Ba, Ca = dkrs_adder(b)
            ab = from_baseline(circ_add)
        mp = {}
        for i2, w in enumerate(W):
            if w is None:
                w = al.new()          # a private |0> qubit per missing operand bit (the adder touches A temporarily)
            mp[Aa[i2]] = w
        for i2 in range(b):
            mp[Ba[i2]] = G[i2]
        for qq in range(nqa):
            if qq not in mp:
                mp[qq] = al.new()
        adds += _map(ab, mp)
    circ = fo + tree + adds + inverse(tree) + inverse(fo)
    return circ, dict(q=q, G=G, nq=al.n)


def verify_pg_shared(n, b, kind="ripple", trials=40, seed=0):
    """Classical (basis-state) simulation with fresh-target / uncompute-equality assertions of every AND, on random
    q, G, c.  Checks G_out = G + sum q_i c_i mod 2^b, q unchanged, all other qubits 0."""
    rng = random.Random(seed)
    worst = 0
    for t in range(trials):
        cs = [rng.randrange(1 << b) for _ in range(n)]
        circ, R = build_pg_shared(n, b, cs, kind)
        qv = [rng.randrange(2) for _ in range(n)]
        gv = rng.randrange(1 << b)
        init = 0
        for i, v in enumerate(qv):
            init |= v << R["q"][i]
        for j in range(b):
            init |= ((gv >> j) & 1) << R["G"][j]
        out = simulate(circ, {init: 1.0}, check=True)
        assert len(out) == 1
        key = next(iter(out))
        want = (gv + sum(v * c for v, c in zip(qv, cs))) % (1 << b)
        got = sum(((key >> R["G"][j]) & 1) << j for j in range(b))
        qok = all(((key >> R["q"][i]) & 1) == qv[i] for i in range(n))
        rest = key
        for i in R["q"] + R["G"]:
            rest &= ~(1 << i)
        assert got == want and qok and rest == 0, (n, b, kind, cs, qv, gv, got, want, qok, rest)
        worst += 1
    return worst


def pg_shared_circuit(n, eps, kind="ripple", style="gidney", batch=None, hoist=True):
    """n rotations on n data qubits sharing ONE gradient register, processed in batches of `batch` operands
    (workspace reused between batches, so batches serialise on it).  Per-rotation precision eps."""
    b = pgm.bits_needed(eps / 2)
    batch = batch or n
    low_all = []
    nq_peak = n + b
    nb = math.ceil(n / batch)
    # build batch 1 to learn workspace size, then re-instantiate with shared workspace ids
    al = _Alloc(n + b)
    G = list(range(n, n + b))
    circs = []
    ws_start = al.n
    for k in range(nb):
        r = min(batch, n - k * batch)
        al2 = _Alloc(ws_start)                  # same workspace ids every batch
        c, R = build_pg_shared(r, b, None, kind, al=al2, qbase=k * batch, G=G)
        circs.append(c)
        nq_peak = max(nq_peak, al2.n)
    circ = [g for c in circs for g in c]
    low = lower(circ, style, hoist)
    meta = dict(method=f"pgshared_{kind}_b{batch}", logical=nq_peak, b=b, tokens=sched.stats(low)["tokens"], n=n)
    return low, meta


def pg_seq_circuit(n, eps, kind="ripple", style="gidney"):
    """n rotations through one shared gradient register, strictly sequential adders (batch = 1)."""
    return pg_shared_circuit(n, eps, kind, style, batch=1)


if __name__ == "__main__":
    for kind in ("ripple", "dkrs"):
        for (n, b) in ((1, 4), (2, 4), (3, 5), (5, 4), (8, 6)):
            print(kind, n, b, "verified trials:", verify_pg_shared(n, b, kind, 30))


# ------------------------------------------------------------------------------------------ identical-angle layer
def build_popcount(n):
    """Reversible population count of n data qubits q_0..q_{n-1} (modified in place, restored by the inverse):
    full adders (Gidney AND carry) column by column.  Returns (fwd_circuit, kbits (LSB first), nq)."""
    al = _Alloc(n)
    cols = [list(range(n))]
    fwd, kbits = [], []
    j = 0
    while j < len(cols):
        bits = cols[j]
        if j + 1 >= len(cols):
            cols.append([])
        nxt = cols[j + 1]
        while len(bits) >= 3:
            a, b, c = bits[0], bits[1], bits[2]
            del bits[:3]
            kq = al.new()
            fwd += [("cx", c, a), ("cx", c, b), ("and", a, b, kq), ("cx", c, kq), ("cx", a, c), ("cx", b, c)]
            nxt.append(kq)
            bits.append(c)
        if len(bits) == 2:
            a, b = bits
            kq = al.new()
            fwd += [("and", a, b, kq), ("cx", a, b)]
            nxt.append(kq)
            bits[:] = [b]
        if bits:
            kbits.append(bits[0])
        j += 1
        if not cols[j:] or all(len(c) == 0 for c in cols[j:]):
            break
    return fwd, kbits, al.n


def verify_popcount(n, trials=60, seed=1):
    rng = random.Random(seed)
    fwd, kb, nq = build_popcount(n)
    for _ in range(trials):
        qv = [rng.randrange(2) for _ in range(n)]
        init = sum(v << i for i, v in enumerate(qv))
        out = simulate(fwd, {init: 1.0}, check=True)
        key = next(iter(out))
        k = sum(((key >> q) & 1) << j for j, q in enumerate(kb))
        assert k == sum(qv), (n, qv, k)
        back = simulate(fwd + inverse(fwd), {init: 1.0}, check=True)
        assert list(back) == [init]
    return True


_ANG = os.path.join(HERE, "gs_angle_words.json")


def gs_word_angle(theta, eps_req):
    cache = json.load(open(_ANG)) if os.path.exists(_ANG) else {}
    key = f"{theta:.12f}|{eps_req:.3e}"
    if key not in cache:
        import mpmath
        from pygridsynth.gridsynth import gridsynth_gates
        mpmath.mp.dps = int(-math.log10(eps_req) + 40)
        cache[key] = gridsynth_gates(theta=mpmath.mpf(theta) , epsilon=mpmath.mpf(eps_req))
        json.dump(cache, open(_ANG, "w"))
    return cache[key]


def popcount_rot_circuit(n, eps, theta=0.7, union=False):
    """Layer of n IDENTICAL rotations Rz(theta) on n qubits: popcount k = sum q_i, then Rz(2^j theta) on bit j of k
    (gridsynth words, in parallel), then uncompute.  union=False: every rotation at precision eps (like n separate
    gridsynth calls at eps each).  union=True: the L = #bits rotations get eps' = n eps / L (the layer error budget n eps
    is spent on L rotations instead of n); the error is then the SAME union-bound budget n*eps."""
    fwd, kb, nq = build_popcount(n)
    L = len(kb)
    e = min(n * eps / L, 0.1) if union else eps
    low = lower(fwd, "gidney", True)
    toks = 0
    for j, q in enumerate(kb):
        ph = (theta * (2 ** j)) % (2 * math.pi)
        w = gs_word_angle(ph, 2.0 * e)          # E205: request 2 eps to achieve eps
        low += [(g[0], (q,), ()) for g in gs_lower(w)] if False else [(g[0], (q,), g[2]) for g in gs_lower(w)]
    low += lower(inverse(fwd), "gidney", True)
    meta = dict(method="popcount_rot" + ("_union" if union else ""), logical=nq, tokens=sched.stats(low)["tokens"],
                n=n, L=L, eps_rot=e)
    return low, meta
