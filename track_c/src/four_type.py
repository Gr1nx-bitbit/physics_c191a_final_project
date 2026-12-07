"""Four-type encoding: rank-4 lattice Z[w], error ~ 4^-m instead of 2^-m.

Idea from the companion project (four-type single-comparator encoding, its
ledger entries E502 and E250-E255); rebuilt here in our lean layout with
measured uncompute and Gidney's 4-T AND.

Two branch qubits beta = (b0, b1), j = b0 + 2 b1, and m address qubits x, all
in uniform superposition. SELECT applies
    +U_j  if x < M_j,   -U_j otherwise,      U_j = Rz(j pi/2) = diag(w^-j, w^j)
with w = e^{i pi/4}. The block is diag(conj z, z) with
    z = (1 / 2Q) * sum_j n_j w^j,    n_j = M_j - Q/2 in [-Q/2, Q/2],  Q = 2^m.
The z's form the rank-4 module Z[w] (projected into C), so the best rounding
has error ~ C / 4^m: m = 19 address bits at 1e-10 instead of 36-37.

Circuit details:
  * ONE comparator [x < M_beta]. Bit i of the threshold is a Boolean function
    of beta, mu_i = c + a0 b0 + a1 b1 + ag g (mod 2) with g = b0 AND b1, so
    every leaf literal is a CNOT-parity of copies of x_i, b0, b1, g.
  * Leaf equality bits E_i = not(x_i xor mu_i) cost no T. Leaf less-than bits
    L_i = mu_i AND not x_i cost one AND when mu_i depends on beta.
  * The tree above the leaves is the frugal one-layer-per-level tree.
  * U_j controlled on beta is T(s) CX(b0,s) Tdg(s) CX(b0,s) . Sdg(b1) CZ(b1,s)
    (2 T gates). It commutes with the comparator, so it runs in parallel.
"""
import math, cmath, json, random
import numpy as np
from synth import (Circuit, inverse, build_R0, simulate, to_clifford_t, depth,
                   amplified_error_stable)
from lean import Lean, C0, C1
from measure_uncompute import coherent, dist
from verify import circuit_error

W8 = cmath.exp(1j * math.pi / 4)
SQ2 = math.sqrt(2)
C4 = 19.74        # rigorous bound sup E * 4^m (companion project, E502)
MAX_SEARCH = 22   # exact weight search up to this m; above, random thresholds


# ------------------------------------------------------------ error, weights
stable_error = amplified_error_stable


def z_of(ns, m):
    return sum(n * W8**j for j, n in enumerate(ns)) / 2**(m + 1)


def four_weights(theta, m, K=48, even=False):
    """Best (n0..n3) for target z = e^{i theta/2} / 2.
    sigma = sum n_j w^j = (n0 + p/sqrt2) + i (n2 + q/sqrt2), p = n1 - n3,
    q = n1 + n3 (same parity, |p| + |q| <= Q). Scan every p and every q, keep
    the K smallest residuals of each, and evaluate all valid pairs exactly.
    (brute_check() compares this with exhaustive search for small m.)"""
    Q, h, t = 2**m, 2**(m - 1), theta / 2
    c, s = Q * math.cos(t), Q * math.sin(t)

    def side(target):
        lo = max(-Q, math.floor((target - h - 1) * SQ2))
        hi = min(Q, math.ceil((target + h + 1) * SQ2))
        p = np.arange(lo, hi + 1)
        n = np.clip(np.rint(target - p / SQ2), -h, h)
        r = n + p / SQ2 - target
        k = min(K, len(p))
        idx = np.argpartition(np.abs(r), k - 1)[:k]
        return p[idx], n[idx], r[idx]

    p, n0, rr = side(c)
    q, n2, ri = side(s)
    P, Qq = p[:, None], q[None, :]
    ok = ((P - Qq) % 2 == 0) & (np.abs(P) + np.abs(Qq) <= Q)
    if even:          # n0 + n1 + n2 + n3 = n0 + n2 + q even
        ok &= ((n0[:, None] + n2[None, :] + Qq) % 2 == 0)
    d = (rr[:, None] + 1j * ri[None, :]) / (2 * Q) * cmath.exp(-1j * t)  # Y + iX
    Y, X = d.real, d.imag
    e2 = np.where(ok, 4 * X * X + 12 * Y * Y + 8 * Y * (X * X + Y * Y), np.inf)
    i, j = np.unravel_index(np.argmin(e2), e2.shape)
    pi, qj = int(p[i]), int(q[j])
    return [int(n0[i]), (pi + qj) // 2, int(n2[j]), (qj - pi) // 2]


def weights(theta, m, even=False):
    """Exact search for m <= MAX_SEARCH. Above that the search is too big for
    numpy, so (for resource counting only) the thresholds are random: the
    counts depend only on the thresholds' bit patterns."""
    if m <= MAX_SEARCH:
        return four_weights(theta, m, even=even)
    rng = random.Random(int(theta * 1e6) + 1000 * m)
    h = 2**(m - 1)
    ns = [rng.randrange(-h, h) for _ in range(4)]          # n_j < Q/2
    if even and sum(ns) % 2:
        ns[0] += 1 if ns[0] < h - 1 else -1
    return ns


def m_four(eps, even=False):
    """Address bits needed: C / 4^m <= eps. Plain weights use the proved
    constant C4. Even-sum weights use 4 * C4, also proved: doubling the best
    plain weights at m - 1 bits gives even-sum weights at m bits with the
    same z, so E_even(m) <= C4 / 4^(m-1) = 4 * C4 / 4^m."""
    C = 4 * C4 if even else C4
    return max(2, math.ceil(math.log2(C / eps) / 2))


# ------------------------------------------------------------ circuit
class FourLean(Lean):
    """Lean comparator whose threshold bits are parities of b0, b1, g."""

    def read(self, key, pol=1):
        a = self.new()
        self.reads.setdefault(key, []).append((a, pol))
        return a

    def parity(self, keys, flip):
        """Literal holding XOR of the sources in `keys`, XOR flip."""
        if not keys:
            return C1 if flip else C0
        base = self.read(keys[0], 1 - flip)          # pol 0 = negated copy
        for k in keys[1:]:
            # in-place XOR after the copy trees are done (they never read base)
            self.gates.append(("CX", [self.read(k), base]))
        return ("q", base)

    def leaf(self, i, k, M, has_x):
        """k copies of E_i and the literal L_i for threshold bit i."""
        v = [(Mj >> i) & 1 for Mj in M]               # value for j = b0 + 2 b1
        c, a0, a1, ag = v[0], v[0] ^ v[1], v[0] ^ v[2], v[0] ^ v[1] ^ v[2] ^ v[3]
        aff = [key for key, on in (("b0", a0), ("b1", a1), ("g", ag)) if on]
        if ag:
            self.need_g = True
        if has_x:
            # E = not x xor c xor aff ;  L = mu and not x
            E = [self.parity([("x", i)] + aff, 1 ^ c) for _ in range(k)]
            if not aff:
                L = ("q", self.read(("x", i), 0)) if c else C0
            else:
                L = self.AND(self.parity(aff, c), ("q", self.read(("x", i), 0)))
        else:                                         # x_i = 0 (extra top bit)
            E = [self.parity(aff, 1 ^ c) for _ in range(k)]
            L = self.parity(aff, c)
        return E, L

    def comparator_four(self, width, m, M):
        """Root literal of [x < M_beta], x zero above bit m-1."""
        levels = math.ceil(math.log2(width)) if width > 1 else 0
        needE = [None] * (levels + 1)
        needE[levels] = [0]
        for r in range(levels, 0, -1):
            nxt = []
            for n in needE[r]:
                up = 1 if n >= 1 else 0
                nxt += [up, up + 1]
            needE[r - 1] = nxt
        nodes = []
        for j in range(2**levels):
            k = needE[0][j]
            if j >= width:                           # padding: x_j = M_j = 0
                nodes.append(([C1] * k, C0))
            else:
                nodes.append(self.leaf(j, k, M, j < m))
        for r in range(1, levels + 1):
            out = []
            for i, n in enumerate(needE[r]):
                (Elo, Llo), (Ehi, Lhi) = nodes[2 * i], nodes[2 * i + 1]
                Ep = []
                if n >= 1:
                    e = self.AND(Ehi[0], Elo[0])
                    Ep = [e]
                    if n == 2:
                        if e[0] == "c":
                            Ep.append(e)
                        else:
                            q = self.new()
                            self.gates.append(("CX", [e[1], q]))
                            Ep.append(("q", q))
                Lp = self.update_L(Lhi, Ehi[-1], Llo)
                out.append((Ep, Lp))
            nodes = out
        return nodes[0][1]

    def copy_trees_keyed(self, qmap, keys):
        """Doubling CNOT trees from each source to all its requested copies."""
        g = []
        for key in keys:
            wants = self.reads.get(key, [])
            if not wants:
                continue
            have = [(qmap[key], 1)]
            todo = list(wants)
            while todo:
                new = []
                for q, pol in have:
                    if not todo:
                        break
                    a, want = todo.pop(0)
                    if want != pol:
                        self.prex.append(("X", [a]))
                    g.append(("CX", [q, a]))
                    new.append((a, want))
                have += new
        return g


def build_rz_four(theta, m, meas=True, ns=None, even=False, amplify=True):
    """Returns (gates, n_qubits, addr, sys_qubit, ns).
    amplify=False returns the block encoding W alone (for repeat-until-
    success, rus.py); the measured register is addr + [b0, b1] = addr[0..m+1].
    even=True picks weights with n0 + n1 + n2 + n3 even. Then the lowest
    threshold bit never depends on g = b0 AND b1, and the comparator's
    deepest path (through the lowest bit) is one T layer shorter."""
    assert m >= 2
    Q = 2**m
    C = Circuit()
    addr = C.new(m)
    b0, b1 = C.new(2)
    s = C.new()[0]
    if ns is None:
        ns = weights(theta, m, even)
    M = [n + Q // 2 for n in ns]                     # thresholds in [0, Q]
    width = m + 1 if max(M) >= Q else m
    lean = FourLean(C, "AND", False) if meas else FourLean(C)
    lean.need_g = False
    root = lean.comparator_four(width, m, M)

    qmap = {("x", i): addr[i] for i in range(m)}
    qmap.update(b0=b0, b1=b1)
    gand = []
    if lean.need_g:
        # g = b0 AND b1 from its own copies, so the b0/b1 fan-out never
        # waits for this AND's T layer (only g-dependent literals do)
        gq = C.new()[0]
        qmap["g"] = gq
        ga, gb = lean.read("b0"), lean.read("b1")
        for key in ("b0", "b1"):        # make these the first copies made
            lean.reads[key].insert(0, lean.reads[key].pop())
        gand = [("AND" if meas else "CCX", [ga, gb, gq])]
    copy = (lean.copy_trees_keyed(qmap, [k for k in lean.reads if k != "g"])
            + gand + lean.copy_trees_keyed(qmap, ["g"]))
    pre = []

    fix = []
    if root[0] == "c":                               # constant comparator
        r = C.new()[0]
        if root[1]:
            fix.append(("X", [r]))
    else:
        r = root[1]
    Lg = pre + lean.prex + fix + copy + lean.gates
    sel = [("X", [r]), ("Z", [r]), ("X", [r]),       # -1 when x >= M_beta
           ("T", [s]), ("CX", [b0, s]), ("Tdg", [s]), ("CX", [b0, s]),
           ("Sdg", [b1]), ("CZ", [b1, s])]           # U_j controlled on beta
    reg = addr + [b0, b1]
    Hs = [("H", [q]) for q in reg]
    W = Hs + Lg + sel + inverse(Lg) + Hs
    if not amplify:
        return W, C.n, addr, s, ns
    R0 = build_R0(C, reg, "AND" if meas else "CCX")
    return W + R0 + inverse(W) + R0 + W, C.n, addr, s, ns


# ------------------------------------------------------------ checks
def brute_check():
    """Weight search vs exhaustive minimisation over all (Q+1)^4 vectors."""
    worst = 0.0
    for m in (2, 3, 4):
        Q, h = 2**m, 2**(m - 1)
        r = np.arange(-h, h + 1)
        n0, n1, n2, n3 = np.meshgrid(r, r, r, r, indexing="ij")
        Z = (n0 + n1 * W8 + n2 * W8**2 + n3 * W8**3).ravel() / (2 * Q)
        for th in np.linspace(0.05, 4 * math.pi - 0.05, 41):
            t = th / 2
            d = Z * np.exp(-1j * t) - 0.5
            Y, X = d.real, d.imag
            ex = math.sqrt(max(0, (4 * X**2 + 12 * Y**2 + 8 * Y * (X**2 + Y**2)).min()))
            got = stable_error(z_of(four_weights(th, m), m), t)
            worst = max(worst, got - ex)
            ok = ((n0 + n1 + n2 + n3) % 2 == 0).ravel()
            dd = d.ravel()[ok]
            Ye, Xe = dd.real, dd.imag
            exe = math.sqrt(max(0, (4 * Xe**2 + 12 * Ye**2 + 8 * Ye * (Xe**2 + Ye**2)).min()))
            ge = four_weights(th, m, even=True)
            assert sum(ge) % 2 == 0
            worst = max(worst, stable_error(z_of(ge, m), t) - exe)
    assert worst < 1e-12, worst
    print(f"weight search = exhaustive optimum for m = 2..4, 41 angles each, "
          f"plain and even-sum (max excess {worst:.1e})")


def check():
    n = 0
    thetas = (math.pi / 3, 0.0, 1.0, 2.5, math.pi, 4.0, 5.9, 3 * math.pi, 7.3)
    for m, th, ev in [(m, th, ev) for m in range(2, 7) for th in thetas
                      for ev in (False, True)]:
            g, nq, addr, s, ns = build_rz_four(th, m, meas=False, even=ev)
            z = z_of(ns, m)
            err = circuit_error(g, s, th)
            assert abs(err - stable_error(z, th / 2)) < 1e-9, (m, th, err)
            n += 1
            if m <= 4:
                gm, nq, addr, s, ns = build_rz_four(th, m, even=ev)
                ref_g = coherent(gm)
                assert abs(circuit_error(ref_g, s, th) - err) < 1e-9
                ct = to_clifford_t(gm, True, nq, gidney=True)
                for st in ({0: 1}, {1 << s: 1},
                           {0: 2**-0.5, 1 << s: cmath.exp(0.7j) * 2**-0.5}):
                    ref = simulate(ref_g, 0, st)
                    for pref in (0, 1):
                        assert dist(simulate(ct, 0, st, prefer=pref), ref) < 1e-9
    # forced edge cases: some threshold = Q (extra top bit), all equal, constants
    for m in (2, 3, 4):
        Q = 2**m
        for ns in ([Q // 2, 1, -Q // 2, 0], [Q // 2] * 4, [-Q // 2] * 4,
                   [1, 1, 1, 1], [Q // 2, -Q // 2, Q // 2 - 1, -1]):
            g, nq, addr, s, _ = build_rz_four(1.3, m, meas=False, ns=ns)
            err = circuit_error(g, s, 1.3)
            assert abs(err - stable_error(z_of(ns, m), 0.65)) < 1e-9, (m, ns)
            n += 1
    print(f"{n} four-type circuits simulated (m = 2..6): all match the closed "
          f"form; measured + Gidney versions match the coherent circuit for "
          f"both outcomes (m <= 4)")


def sup_scan(ms=range(6, 17), N=3000, seed=7):
    """Sampled worst case of E * 4^m over random angles (a lower bound on the
    true supremum), plain and even-sum weights. The symmetries (rotation by
    pi/4, conjugation) map every angle into t = theta/2 in [0, pi/4]; the
    even-sum constraint is invariant under both."""
    rng = np.random.default_rng(seed)
    out = {"plain": {}, "even": {}}
    for m in ms:
        ths = rng.uniform(0, math.pi / 2, N)
        for key, ev in (("plain", False), ("even", True)):
            out[key][m] = max(stable_error(z_of(four_weights(th, m, even=ev), m),
                                           th / 2) for th in ths) * 4**m
        print(f"  m = {m:2d}: sampled max E * 4^m = {out['plain'][m]:.2f} "
              f"(even-sum {out['even'][m]:.2f})", flush=True)
    return out


def stats(g, nq):
    ct = to_clifford_t(g, True, nq, gidney=True)
    return {"t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
            "depth_ct": depth(ct),
            "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
            "ands": sum(n == "AND" for n, _ in g),
            "measurements": sum(n == "UNAND" for n, _ in g),
            "qubits": nq}


def main():
    brute_check()
    check()
    print("\nsampled worst-case error constant (E <= C / 4^m):")
    sup = sup_scan()
    thetas = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]
    rows = []
    print("\nvariant | eps | m | T-depth | T-count | Clifford+T depth | qubits | meas")
    for k in (3, 6, 10, 15, 30, 50, 100):
        eps = 10.0 ** -k
        for key, ev in (("plain", False), ("even", True)):
            m = m_four(eps, ev)
            r = None
            for th in thetas:
                g, nq, addr, s, ns = build_rz_four(th, m, even=ev)
                a = stats(g, nq)
                a["err"] = stable_error(z_of(ns, m), th / 2) if m <= MAX_SEARCH else -1.0
                r = a if r is None else {x: max(r[x], a[x]) for x in a}
            assert r["err"] <= eps, (key, k, r["err"])
            rows.append({"variant": key, "eps": eps, "m": m, "four": r,
                         "weights": "search" if m <= MAX_SEARCH else "random"})
            print(f"{key:5s} | 1e-{k:<3d} | {m} | {r['t_depth']} | {r['t_count']} | "
                  f"{r['depth_ct']} | {r['qubits']} | {r['measurements']}", flush=True)
    json.dump({"C4_rigorous": C4, "C4_even": 4 * C4, "sup_sampled": sup,
               "rows": rows}, open("results_four.json", "w"), indent=1)
    print("wrote results_four.json")


def coherent_stats(g, nq, tdepth1):
    """No mid-circuit measurement (the paper's model): every AND is a CCX,
    expanded with T-depth 1 (4 fresh ancillas each) or T-depth 3 (none).
    Qubits include those ancillas."""
    ct = to_clifford_t(g, tdepth1, nq)
    return {"t_depth": depth(ct, lambda n: n in ("T", "Tdg")),
            "depth_ct": depth(ct),
            "t_count": sum(n in ("T", "Tdg") for n, _ in ct),
            "toffolis": sum(n == "CCX" for n, _ in g),
            "qubits": 1 + max(q for _, qs in ct for q in qs)}


def coherent_main():
    """Four-type circuit with no mid-circuit measurement, worst case over the
    same six angles as main()."""
    thetas = [1.0, 2.5, 4.0, 5.5, 0.3, 3.3]
    rows = []
    print("variant | eps | m | toffoli | T-depth | T-count | Clifford+T depth | qubits")
    for k in (3, 6, 10, 15, 30):
        eps = 10.0 ** -k
        for key, ev in (("plain", False), ("even", True)):
            m = m_four(eps, ev)
            r = {"td1": None, "td3": None}
            for th in thetas:
                g, nq, addr, s, ns = build_rz_four(th, m, meas=False, even=ev)
                for tk, td1 in (("td1", True), ("td3", False)):
                    a = coherent_stats(g, nq, td1)
                    r[tk] = a if r[tk] is None else {x: max(r[tk][x], a[x]) for x in a}
            rows.append({"variant": key, "eps": eps, "m": m, **r})
            for tk in ("td1", "td3"):
                a = r[tk]
                print(f"{key:5s} | 1e-{k:<3d} | {m} | {tk} | {a['t_depth']} | "
                      f"{a['t_count']} | {a['depth_ct']} | {a['qubits']}", flush=True)
    json.dump({"rows": rows}, open("results_four_coherent.json", "w"), indent=1)
    print("wrote results_four_coherent.json")


if __name__ == "__main__":
    import sys
    coherent_main() if "--coherent" in sys.argv else main()
