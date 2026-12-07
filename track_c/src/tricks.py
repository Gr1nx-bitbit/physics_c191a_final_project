"""Improvements to repeat-until-success (rus.py), tested side by side.

1. Mixing (Campbell 2017, Hastings 2017). Pick, at random, between a weight
   set whose angle is slightly too large and one slightly too small, with
   probabilities that cancel the first-order error. The average channel is
   then off by ~a*b instead of a, so each attempt only needs ~sqrt(eps).
   Error measure: half the diamond distance, |1 - sum_i p_i e^{i D_i}| / 2
   for rotation errors D_i. For a single unitary this is |sin(D/2)|, which
   is our usual error |arg z - theta/2| to first order.
2. Weighted branch types (ours). Eight branches instead of four, with the
   four rotation types assigned unevenly toward the target angle, chosen
   classically for each attempt. Branches of the same type merge into one
   integer N_j in [-mult_j Q/2, mult_j Q/2], so the weight search is the
   same 4-dim lattice problem with wider boxes; |z| can reach ~0.8 instead
   of ~0.6, so fewer attempts.
3. Reaction depth: layers that must wait for a classical result. Every T
   layer (gate teleportation needs a corrective S), every measured-uncompute
   layer, and one per attempt (read the register, pick the next weights).
"""
import math, cmath, itertools, json
import numpy as np
from mpmath import mp, mpf, nint
from synth import Circuit, inverse, simulate, to_clifford_t, depth
from four_type import FourLean, build_rz_four, W8, stats, m_four
from lean import C0, C1
from rus import lll, _gs, _dot

mp.dps = 60
RADII_REL = [1 - 0.025 * i for i in range(17)]      # 1.0 ... 0.6 of max |z|


# ------------------------------------------------------------ weight search
def _target(t, R, H):
    c = [mp.cos(j * mp.pi / 4 - t) for j in range(4)]
    def radial(lam):
        return sum(max(-Hj, min(Hj, lam * cj)) * cj for cj, Hj in zip(c, H))
    lo, hi = mpf(0), mpf(64) * max(H)
    if radial(hi) < R:
        return None
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if radial(mid) < R else (lo, mid)
    return [max(-Hj, min(Hj, hi * cj)) for cj, Hj in zip(c, H)]


def gen_weights(theta, m, eps, mult=(1, 1, 1, 1), reach=2, k=64):
    """Candidates N_0..N_3 (|N_j| <= mult_j Q/2) with signed angle error
    s = arg z - theta/2, |s| <= eps. Returns a list of (N, s, r), r = |z|,
    z = sum_j N_j w^j / (nb Q / 2), nb = sum(mult) branches."""
    Q, h = 2**m, 2**(m - 1)
    H = [mj * h for mj in mult]
    denom = mpf(sum(mult)) * Q / 2
    t = mpf(theta) / 2
    WL = 1 / (mpf(eps) * Q)
    hg = mp.exp(sum(mp.log(x) for x in H) / 4)
    b = min(mpf("0.5"), (k / (2 * mpf(eps) * hg))**(mpf(1) / 3) / (2 * hg))
    Ls = [mp.sin(j * mp.pi / 4 - t) for j in range(4)]
    Rs = [mp.cos(j * mp.pi / 4 - t) for j in range(4)]
    B = lll([[mpf(int(i == j)) / (b * H[i]) for i in range(4)] + [WL * Ls[j]]
             for j in range(4)])
    Bs, _ = _gs(B)
    U = [[int(nint(B[i][j] * b * H[j])) for j in range(4)] for i in range(4)]
    rmax = sum(Hj * abs(c) for Hj, c in zip(H, Rs)) / denom
    out, seen = [], set()
    for rel in RADII_REL:
        nstar = _target(t, rel * rmax * denom, H)
        if nstar is None:
            continue
        r_ = [x / (b * Hj) for x, Hj in zip(nstar, H)] + [mpf(0)]
        v = [mpf(0)] * 5
        for i in range(3, -1, -1):
            c = nint(_dot(r_, Bs[i]) / _dot(Bs[i], Bs[i]))
            r_ = [a - c * x for a, x in zip(r_, B[i])]
            v = [a + c * x for a, x in zip(v, B[i])]
        n0 = [int(nint(v[j] * b * H[j])) for j in range(4)]
        for d in itertools.product(range(-reach, reach + 1), repeat=4):
            N = tuple(n0[j] + sum(d[i] * U[i][j] for i in range(4)) for j in range(4))
            if N in seen or any(abs(x) > Hj for x, Hj in zip(N, H)):
                continue
            seen.add(N)
            R = sum(n * c for n, c in zip(N, Rs))
            if R <= 0:
                continue
            L = sum(n * s for n, s in zip(N, Ls))
            if abs(L) > 1.2 * eps * R:
                continue
            s = mp.atan2(L, R)
            if abs(s) <= eps:
                out.append((list(N), s, mp.sqrt(L * L + R * R) / denom))
    return out


def half_diamond(options):
    """options: [(p, s)] with s = angle error of z (rotation error 2s)."""
    c = sum(p * mp.exp(2j * s) for p, s in options)
    return abs(1 - c) / 2


def choose(theta, m, eps, mult=(1, 1, 1, 1), mix=False):
    """Best way to run one attempt: a list of (prob, N, r) to pick from at
    random, maximising the success probability sum prob * r^2 subject to
    error <= eps; None if the search found nothing."""
    if not mix:
        c = gen_weights(theta, m, eps, mult)
        if not c:
            return None
        N, s, r = max(c, key=lambda x: x[2])
        return [(mpf(1), N, r)]
    cap = 8 * mp.sqrt(mpf(eps))
    c = gen_weights(theta, m, cap, mult)
    best, val = None, -1
    for N, s, r in c:                                  # unmixed, if good enough
        if abs(mp.sin(s)) <= eps and r * r > val:
            best, val = [(mpf(1), N, r)], r * r
    pos = [x for x in c if x[1] > 0]
    neg = [x for x in c if x[1] < 0]
    if pos and neg:
        # float screen over all pairs: error ~ sa * |sb|; value = mixed p
        sa = np.array([float(x[1]) for x in pos])[:, None]
        sb = -np.array([float(x[1]) for x in neg])[None, :]
        ra = np.array([float(x[2]) for x in pos])[:, None]
        rb = np.array([float(x[2]) for x in neg])[None, :]
        v = (sb * ra**2 + sa * rb**2) / (sa + sb)
        v = np.where(sa * sb <= 1.05 * eps, v, -1)
        for idx in np.argsort(v, axis=None)[::-1][:20]:
            i, j = np.unravel_index(idx, v.shape)
            if v[i, j] < 0 or v[i, j] <= float(val):
                break
            (Na, sA, rA), (Nb, sB, rB) = pos[i], neg[j]
            p = -sB / (sA - sB)                        # p sA + (1-p) sB = 0
            if half_diamond([(p, sA), (1 - p, sB)]) <= eps:   # exact check
                best, val = [(p, Na, rA), (1 - p, Nb, rB)], p * rA**2 + (1 - p) * rB**2
                break
    if best is None:                                   # fall back to unmixed
        return choose(theta, m, eps, mult, mix=False)
    return best


# ------------------------------------------------------------ 8-branch W
KEYS = {1: "b0", 2: "b1", 4: "b2", 3: "g01", 5: "g02", 6: "g12", 7: "g012"}


def anf(vals):
    """Algebraic normal form of f: {0,1}^3 -> {0,1} (Moebius transform)."""
    a = list(vals)
    for i in range(3):
        for x in range(8):
            if x >> i & 1:
                a[x] ^= a[x ^ (1 << i)]
    return a


class EightLean(FourLean):
    def leaf(self, i, k, M, has_x):
        a = anf([(Mb >> i) & 1 for Mb in M])
        c = a[0]
        aff = [KEYS[mask] for mask in range(1, 8) if a[mask]]
        self.need |= {key for key in aff if key[0] == "g"}
        if has_x:
            E = [self.parity([("x", i)] + aff, 1 ^ c) for _ in range(k)]
            if not aff:
                L = ("q", self.read(("x", i), 0)) if c else C0
            else:
                L = self.AND(self.parity(aff, c), ("q", self.read(("x", i), 0)))
        else:
            E = [self.parity(aff, 1 ^ c) for _ in range(k)]
            L = self.parity(aff, c)
        return E, L


def split(N, mult, h):
    """Branch weights n_beta and types, branches grouped by type."""
    ns, types = [], []
    for j, (Nj, mj) in enumerate(zip(N, mult)):
        q, r = divmod(Nj, mj)
        part = [q + 1] * r + [q] * (mj - r)
        assert all(abs(x) <= h for x in part)
        ns += part
        types += [j] * mj
    return ns, types


def build_w8(m, ns, types, meas=True):
    """Block encoding with 8 branches (3 branch qubits): branch beta applies
    +U_{types[beta]} if x < M_beta else -U_{types[beta]}. Measured register:
    addr + [b0, b1, b2] = qubits 0..m+2; system qubit m + 3."""
    assert len(ns) == len(types) == 8
    Q = 2**m
    C = Circuit()
    addr = C.new(m)
    bq = C.new(3)
    s = C.new()[0]
    M = [n + Q // 2 for n in ns]
    width = m + 1 if max(M) >= Q else m
    lean = EightLean(C, "AND", False) if meas else EightLean(C)
    lean.need = set()
    root = lean.comparator_four(width, m, M)
    # type bits j0(beta), j1(beta) as parities of branch monomials
    jl = []
    for bit in range(2):
        a = anf([(t >> bit) & 1 for t in types])
        aff = [KEYS[mask] for mask in range(1, 8) if a[mask]]
        lean.need |= {key for key in aff if key[0] == "g"}
        lit = lean.parity(aff, a[0])
        if lit[0] == "c":
            q = C.new()[0]
            if lit[1]:
                lean.prex.append(("X", [q]))
            lit = ("q", q)
        jl.append(lit[1])
    if "g012" in lean.need:
        lean.need.add("g01")
    qmap = {("x", i): addr[i] for i in range(m)}
    qmap.update(b0=bq[0], b1=bq[1], b2=bq[2])
    andn = "AND" if meas else "CCX"
    stage1, stage2 = [], []
    for key, (u, v) in (("g01", ("b0", "b1")), ("g02", ("b0", "b2")),
                        ("g12", ("b1", "b2"))):
        if key in lean.need:
            gq = C.new()[0]
            qmap[key] = gq
            x, y = lean.read(u), lean.read(v)
            for kk in (u, v):
                lean.reads[kk].insert(0, lean.reads[kk].pop())
            stage1.append((andn, [x, y, gq]))
    if "g012" in lean.need:
        gq = C.new()[0]
        qmap["g012"] = gq
        x, y = lean.read("g01"), lean.read("b2")
        for kk in ("g01", "b2"):
            lean.reads[kk].insert(0, lean.reads[kk].pop())
        stage2.append((andn, [x, y, gq]))
    bkeys = [k_ for k_ in lean.reads if not (isinstance(k_, str) and k_[0] == "g")]
    copy = (lean.copy_trees_keyed(qmap, bkeys) + stage1
            + lean.copy_trees_keyed(qmap, ["g01", "g02", "g12"]) + stage2
            + lean.copy_trees_keyed(qmap, ["g012"]))
    fix = []
    if root[0] == "c":
        r = C.new()[0]
        if root[1]:
            fix.append(("X", [r]))
    else:
        r = root[1]
    Lg = lean.prex + fix + copy + lean.gates
    sel = [("X", [r]), ("Z", [r]), ("X", [r]),
           ("T", [s]), ("CX", [jl[0], s]), ("Tdg", [s]), ("CX", [jl[0], s]),
           ("Sdg", [jl[1]]), ("CZ", [jl[1], s])]
    reg = addr + bq
    Hs = [("H", [q]) for q in reg]
    return Hs + Lg + sel + inverse(Lg) + Hs, C.n, s


def S_all8(ns, types, m):
    Q = 2**m
    x = np.arange(Q)
    f = np.empty(8 * Q, complex)
    for bb in range(8):
        f[bb * Q:(bb + 1) * Q] = np.where(x < ns[bb] + Q // 2, 1, -1) * W8**types[bb]
    hh = 1
    while hh < len(f):
        f = f.reshape(-1, 2, hh)
        f = np.stack([f[:, 0] + f[:, 1], f[:, 0] - f[:, 1]], 1).reshape(-1)
        hh *= 2
    return f / len(f)


def check_w8(seed=2):
    """Every outcome of the 8-branch W applies diag(conj S_y, S_y), for
    random weights and type patterns, coherent and measured versions."""
    rng = np.random.default_rng(seed)
    n, worst = 0, 0.0
    for m in (2, 3, 4):
        Q, h = 2**m, 2**(m - 1)
        for _ in range(12):
            mult = [(2, 2, 2, 2), (3, 3, 1, 1), (4, 2, 1, 1), (5, 1, 1, 1),
                    (1, 3, 3, 1)][rng.integers(5)]
            N = [int(rng.integers(-mj * h, mj * h + 1)) for mj in mult]
            ns, types = split(N, mult, h)
            perm = rng.permutation(8)                  # any branch order
            ns, types = [ns[i] for i in perm], [types[i] for i in perm]
            S = S_all8(ns, types, m)
            zN = sum(Nj * W8**j for j, Nj in enumerate(N)) / (8 * Q / 2)
            assert abs(S[0] - zN) < 1e-12
            for meas in (False, True):
                W, nq, s = build_w8(m, ns, types, meas)
                ct = to_clifford_t(W, True, nq, gidney=True) if meas else W
                a, b = 0.6, 0.8 * cmath.exp(0.4j)
                for pref in ((0, 1) if meas else (1,)):
                    out = simulate(ct, 0, {0: a, 1 << s: b}, prefer=pref)
                    mask = (1 << (m + 3)) - 1
                    got = {}
                    for kk, v in out.items():
                        assert kk & ~mask & ~(1 << s) == 0 or abs(v) < 1e-12
                        got.setdefault(kk & mask, [0j, 0j])[kk >> s & 1] += v
                    for y in range(1 << (m + 3)):
                        g = got.get(y, [0j, 0j])
                        worst = max(worst, abs(g[0] - np.conj(S[y]) * a),
                                    abs(g[1] - S[y] * b))
                n += 1
    assert worst < 1e-9, worst
    print(f"8-branch W: {n} random weight/type patterns (m = 2..4), coherent "
          f"and measured (both outcomes): every outcome matches, max dev {worst:.1e}")


# ------------------------------------------------------------ variants
PATTERNS8 = [(3, 3, 1, 1), (4, 2, 1, 1), (2, 4, 1, 1), (5, 1, 1, 1)]


def plan(theta, m, eps, branches, mix):
    """(options, mult) for one attempt. options = [(prob, N, r)].
    8 branches: types ranked by |cos(j pi/4 - t)|, each pattern tried."""
    if branches == 4:
        o = choose(theta, m, eps, (1, 1, 1, 1), mix)
        return (o, (1, 1, 1, 1)) if o else (None, None)
    t = theta / 2
    order = sorted(range(4), key=lambda j: -abs(math.cos(j * math.pi / 4 - t)))
    best, bv = (None, None), -1
    for pat in PATTERNS8:
        mult = [0] * 4
        for rank, j in enumerate(order):
            mult[j] = pat[rank]
        o = choose(theta, m, eps, tuple(mult), mix)
        if o:
            v = sum(p * r * r for p, _, r in o)
            if v > bv:
                best, bv = (o, tuple(mult)), v
    return best


def reaction_depth(ct):
    return depth(ct, lambda n: 1 if n in ("T", "Tdg", "MFIX") else 0)


_cost = {}


def attempt_cost(m, N, mult, branches):
    key = (m, tuple(N), tuple(mult))
    if key not in _cost:
        h = 2**(m - 1)
        if branches == 4:
            W, nq, *_ = build_rz_four(0.0, m, ns=list(N), amplify=False)
        else:
            ns, types = split(N, mult, h)
            W, nq, _ = build_w8(m, ns, types)
        ct = to_clifford_t(W, True, nq, gidney=True)
        _cost[key] = {"t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
                      "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
                      "depth_ct": depth(ct), "qubits": nq,
                      "reaction": reaction_depth(ct) + 1}
    return _cost[key]


def run(theta, m, eps, branches, mix, rng, exact_up_to=14, max_attempts=100):
    out = []
    for _ in range(max_attempts):
        opts, mult = plan(theta, m, eps, branches, mix)
        if opts is None:
            return None
        ps = np.array([float(p) for p, _, _ in opts])
        p_, N, r = opts[rng.choice(len(opts), p=ps / ps.sum())]
        out.append({"p": float(r)**2, **attempt_cost(m, N, mult, branches)})
        if m <= exact_up_to:
            h = 2**(m - 1)
            if branches == 4:
                from rus import S_all
                S = S_all(N, m)
            else:
                ns, types = split(N, mult, h)
                S = S_all8(ns, types, m)
            P = np.abs(S)**2
            y = rng.choice(len(S), p=P / P.sum())
            if y == 0:
                return out
            theta = (theta - 2 * float(np.angle(S[y]))) % (4 * math.pi)
        else:
            if rng.random() < float(r)**2:
                return out
            theta = rng.uniform(0, 4 * math.pi)
    raise RuntimeError("no success")


def m_min(eps, branches, mix, N=40, seed=5):
    rng = np.random.default_rng(seed)
    ths = rng.uniform(0, 4 * math.pi, N)
    k = math.log2(1 / eps)
    m = max(3, math.floor(k / (6.6 if mix else 3.3)) - 1)
    while True:
        if all(plan(th, m, eps, branches, mix)[0] for th in ths):
            return m
        m += 1


def summarize(runs):
    fails = sum(r is None for r in runs)
    runs = [r for r in runs if r is not None]
    tot = {k: np.array([sum(a[k] for a in r) for r in runs])
           for k in ("t_depth", "t_count", "depth_ct", "reaction")}
    A = np.array([len(r) for r in runs])
    s = {"runs": len(runs), "search_failures": fails,
         "attempts_mean": A.mean(), "attempts_p99": float(np.percentile(A, 99)),
         "qubits": max(a["qubits"] for r in runs for a in r)}
    for k, v in tot.items():
        s[k + "_mean"] = v.mean()
        s[k + "_p99"] = float(np.percentile(v, 99))
    return s


def amplification_row(eps):
    """Four-type with amplification (Result 5), even-sum weights; reaction
    depth from the built circuit, worst over six angles."""
    m = m_four(eps, True)
    r = None
    for th in (1.0, 2.5, 4.0, 5.5, 0.3, 3.3):
        g, nq, *_ = build_rz_four(th, m, even=True)
        ct = to_clifford_t(g, True, nq, gidney=True)
        a = {"t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
             "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
             "depth_ct": depth(ct), "qubits": nq, "reaction": reaction_depth(ct)}
        r = a if r is None else {k: max(r[k], a[k]) for k in a}
    return {"m": m, **r}


VARIANTS = [("rus", 4, False), ("rus+mix", 4, True),
            ("rus+8branch", 8, False), ("rus+8branch+mix", 8, True)]


def sample(eps, m, branches, mix, runs, seed):
    rng = np.random.default_rng(seed)
    return summarize([run(rng.uniform(0, 4 * math.pi), m, eps, branches, mix, rng)
                      for _ in range(runs)])


def best_m(eps, branches, mix, runs=80, pick_runs=40, extra=2):
    """Smallest m that meets eps is not always cheapest: one or two more
    address bits give a longer z and fewer attempts. Try m_min .. m_min+extra
    on pick_runs angles, keep the m with the lowest mean T-depth, then report
    a fresh, independent sample of runs angles at that m (so picking the best
    of several noisy means does not bias the reported numbers)."""
    mp.dps = max(60, round(-math.log10(eps)) + 40)   # 60 digits is too few below ~1e-45
    tried, m = {}, m_min(eps, branches, mix)
    while len(tried) < extra + 1:
        s = sample(eps, m, branches, mix, pick_runs, 1000 * m + 1)
        if s["search_failures"] == 0:
            tried[m] = s["t_depth_mean"]
        m += 1
    m = min(tried, key=tried.get)
    while True:
        s = sample(eps, m, branches, mix, runs, 1000 * m + 2)
        if s["search_failures"] == 0:
            return m, s, tried
        m += 1


def _variant_row(job):
    k, (name, br, mix), runs = job
    m, s, tried = best_m(10.0**-k, br, mix, runs)
    print(f"1e-{k} {name} m={m} (tried {', '.join(f'{a}:{b:.1f}' for a, b in tried.items())}) "
          f"attempts {s['attempts_mean']:.2f} "
          f"T-depth {s['t_depth_mean']:.1f} (p99 {s['t_depth_p99']:.0f}) "
          f"T {s['t_count_mean']:.0f} depth {s['depth_ct_mean']:.0f} "
          f"reaction {s['reaction_mean']:.1f} (p99 {s['reaction_p99']:.0f}) "
          f"qubits {s['qubits']}", flush=True)
    return {"eps": 10.0**-k, "variant": name, "m": m,
            "m_tried": {str(a): b for a, b in tried.items()}, **s}


def main(runs=80):
    from multiprocessing import Pool
    check_w8()
    KS = (3, 6, 10, 15, 30)
    rows = []
    for k in KS:
        a = amplification_row(10.0**-k)
        rows.append({"eps": 10.0**-k, "variant": "amplification", **a})
        print(f"1e-{k} amplification m={a['m']} T-depth {a['t_depth']} T {a['t_count']} "
              f"depth {a['depth_ct']} reaction {a['reaction']} qubits {a['qubits']}", flush=True)
    with Pool() as pool:
        rows += pool.map(_variant_row, [(k, v, runs) for k in KS for v in VARIANTS],
                         chunksize=1)
    order = ["amplification"] + [v[0] for v in VARIANTS]
    rows.sort(key=lambda r: (-r["eps"], order.index(r["variant"])))
    json.dump({"rows": rows}, open("results_tricks.json", "w"), indent=1, default=float)
    print("wrote results_tricks.json")


if __name__ == "__main__":
    main()
