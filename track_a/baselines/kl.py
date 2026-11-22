"""Kim / Kim-Laakkonen catalytic constant-T-depth phase gates, with catalyst preparation as in Section 5 of
Vasconcelos (depth_optimal_quantum_compilation.pdf, Lemma 7, Lemma 8, Thm 11).

Pieces and what is verified by simulation (python3 kl.py):
 (a) catalyst |psi_1> = N^-1/2 sum_j w^-j |C^j v>, N = 2^b - 1: eigenstate of U|z>=|Cz>; controlled-U^d applies
     diag(1, w^d) to the data qubit and returns the catalyst (state-vector check, b = 3..8).
 (b) online step: IN-PLACE controlled linear map |c>|x> -> |c>|A^c x>, A = C^d, built as a gate list:
       fan-out c to b copies; p_j = AND(c_j, x_j) (b Gidney ANDs); x <- x xor (A xor I) p  (CNOT network);
       measure p in the X basis; fix-up phase (-1)^{c (s.x')} with s = sum_j m_j row_j(A^-1).
     This is my own single-pass construction (the paper cites KL25 Thm 3 / its Lemma 11 for constant-depth maps over
     Fan-Out); it uses b ANDs = 4b T, T-depth 2.  Verified: exhaustive classical check (x' = A^c x, and
     p_j = c (A^-1 x')_j so that the fix-up only needs the *current* state), and a full state-vector simulation with the
     real AND gadget, every measurement-outcome branch and the CZ fix-up (b = 3, 4), on a random input superposition.
 (c) Section 5 catalyst preparation: b parallel single-qubit phase states |0>+w^(-2^t)|1> (Rz synthesis, Thm 8 or
     gridsynth) then the fixed permutation |j> -> |C^j v> (j<N), |N> -> |0>, built here with the Lemma-7 style
     decode / lookup / undecode (two variants: binary-tree decoder; literal Lemma-7 b-literal AND trees), in place by
     compute + swap + inverse compute.  Verified: permutation circuits (exhaustive, clean ancillas, b <= 8 / 12), prepared state has
     overlap^2 = 1 - 2^-b with |psi_1> (exact state vector, b <= 10), and the effect of the single padded |0..0> component
     on the data channel.
 Not built: the QPE-based preparation of the original KL paper; fan-out-assisted constant-depth Lemma 11 / Cor. 2.
"""
import math
import sys
import numpy as np
import mpmath
from sympy import factorint
from gates import (classical_sim, all_inputs, classify, cost, and_gadget, q_run, q_apply_cz, q_apply1, H_, X_, COST)

COST_KL = dict(COST, MX=(0, 3, 0))


# ------------------------------------------------------------------ F2 linear algebra
def primitive_poly(b, seed=0):
    """Return poly bitmask (with x^b term) primitive over F2."""
    N = (1 << b) - 1
    primes = list(factorint(N).keys())
    rng = np.random.default_rng(seed)

    def mulmod(a, c):
        r = 0
        while c:
            if c & 1:
                r ^= a
            c >>= 1
            a <<= 1
            if (a >> b) & 1:
                a ^= poly
        return r

    def powx(e):
        r, a = 1, 2
        while e:
            if e & 1:
                r = mulmod(r, a)
            a = mulmod(a, a)
            e >>= 1
        return r

    while True:
        poly = (1 << b) | int(rng.integers(0, 1 << b)) | 1
        if powx(N) != 1:
            continue
        if all(powx(N // p) != 1 for p in primes):
            return poly


def mulx(z, poly, b):
    z <<= 1
    if (z >> b) & 1:
        z ^= poly
    return z


def companion(poly, b):
    """Matrix of z -> x*z in F2[x]/poly (bit i = coefficient of x^i)."""
    M = np.zeros((b, b), dtype=np.uint8)
    for j in range(b):
        y = mulx(1 << j, poly, b)
        for i in range(b):
            M[i, j] = (y >> i) & 1
    return M


def mat_mul(A, B):
    return (A.astype(np.int64) @ B.astype(np.int64) % 2).astype(np.uint8)


def mat_pow(A, e):
    b = A.shape[0]
    R = np.eye(b, dtype=np.uint8)
    P = A.copy()
    while e:
        if e & 1:
            R = mat_mul(R, P)
        P = mat_mul(P, P)
        e >>= 1
    return R


# ------------------------------------------------------------------ (a) catalyst state
def orbit(poly, b):
    N = (1 << b) - 1
    z, out = 1, []
    for j in range(N):
        out.append(z); z = mulx(z, poly, b)
    assert z == 1
    return out


def psi1(poly, b):
    N = (1 << b) - 1
    orb = orbit(poly, b)
    st = np.zeros(1 << b, complex)
    w = np.exp(2j * np.pi / N)
    for j, z in enumerate(orb):
        st[z] += w ** (-j) / math.sqrt(N)
    return st


def check_catalyst(b):
    """eigenstate + controlled-U^d == diag(1,w^d) on data, catalyst returned."""
    poly = primitive_poly(b)
    N = (1 << b) - 1
    st = psi1(poly, b)
    U = np.zeros(1 << b, dtype=np.int64)
    for z in range(1 << b):
        U[z] = mulx(z, poly, b) if z else 0
    # U permutes basis: U|z> = |Cz>, U|0> = |0>
    new = np.zeros_like(st); new[U] = st
    ok = abs(np.vdot(st, new) - np.exp(2j * np.pi / N)) < 1e-10 and np.linalg.norm(new - np.exp(2j * np.pi / N) * st) < 1e-10
    rng = np.random.default_rng(b)
    for d in rng.integers(0, N, 5):
        # controlled-U^d on (data, catalyst) with data (a|0>+b|1>)
        a, bb = 0.6, 0.8j
        A = mat_pow(companion(poly, b), int(d))
        perm = np.array([sum(int((A[i] & ((z >> np.arange(b)) & 1)).sum() % 2) << i for i in range(b)) for z in range(1 << b)])
        out0 = a * st
        out1 = np.zeros_like(st); out1[perm] = bb * st
        ok &= np.linalg.norm(out1 - bb * np.exp(2j * np.pi * d / N) * st) < 1e-9
    return bool(ok)


# ------------------------------------------------------------------ (b) controlled linear map
def tree_fanout(src, targets):
    got, todo, g = [src], list(targets), []
    while todo:
        new = []
        for s in list(got):
            if not todo:
                break
            t = todo.pop(0); g.append(("CX", s, t)); new.append(t)
        got += new
    return g


def parity_tree(qs):
    """gates folding the parity of qs into qs[0] (log depth); returns gates (self-inverse when reversed)."""
    g, cur = [], list(qs)
    while len(cur) > 1:
        nxt = []
        for i in range(0, len(cur) - 1, 2):
            g.append(("CX", cur[i + 1], cur[i])); nxt.append(cur[i])
        if len(cur) % 2:
            nxt.append(cur[-1])
        cur = nxt
    return g


def fixup_gates(s_vec, c, X):
    qs = [X[i] for i in range(len(X)) if s_vec[i]]
    if not qs:
        return []
    pt = parity_tree(qs)
    return pt + [("CZ", c, qs[0])] + pt[::-1]


def cmap_circuit(A, Ainv, worst_fix=True):
    """Controlled-A in place. Qubits: c=0, copies c_1..c_{b-1}, X (b), P (b).
    Returns (circ_before_measure, mx_list, fixup_circ, post, nq, regs). Measurement is between circ and fixup."""
    b = A.shape[0]
    M = (A ^ np.eye(b, dtype=np.uint8))
    c = 0
    C = [c] + list(range(1, b))
    X = list(range(b, 2 * b)); P = list(range(2 * b, 3 * b))
    fo = tree_fanout(c, C[1:])
    pre = list(fo)
    pre += [("AND", C[j], X[j], P[j]) for j in range(b)]
    for k in range(b):                         # Latin-square schedule: layer k sends p_j -> x_{(j+k) mod b}
        for j in range(b):
            i = (j + k) % b
            if M[i, j]:
                pre.append(("CX", P[j], X[i]))
    mx = [("MX", P[j]) for j in range(b)]
    fix = fixup_gates(np.ones(b, dtype=np.uint8) if worst_fix else np.zeros(b, np.uint8), c, X)
    post = fo[::-1]
    return pre, mx, fix, post, 3 * b, dict(c=c, C=C, X=X, P=P)


def check_cmap_classical(b, seed=0):
    poly = primitive_poly(b)
    Cm = companion(poly, b)
    N = (1 << b) - 1
    rng = np.random.default_rng(seed)
    ok = True
    for d in list(rng.integers(1, N, 6)):
        A = mat_pow(Cm, int(d)); Ainv = mat_pow(Cm, N - int(d))
        assert (mat_mul(A, Ainv) == np.eye(b)).all()
        pre, mx, fix, post, nq, R = cmap_circuit(A, Ainv)
        v = all_inputs(nq, [R["c"]] + R["X"])
        # classical stand-in for the AND gadget = Toffoli; MX skipped (p still holds c*x_j)
        x0 = v[R["X"]].copy(); c0 = v[R["c"]].copy()
        classical_sim(pre, v)
        xn = v[R["X"]]
        # expected x' = A^c x
        want = (A.astype(np.int64) @ x0.astype(np.int64)) % 2
        want = np.where(c0[None, :] == 1, want, x0)
        ok &= bool((xn == want).all())
        # p_j == c * (A^-1 x')_j   (this is what makes the measurement fix-up a function of the current state)
        ax = (Ainv.astype(np.int64) @ xn.astype(np.int64)) % 2
        for j in range(b):
            ok &= bool((v[R["P"][j]] == (c0 & ax[j])).all())
    return ok


def check_cmap_quantum(b, seed=0):
    poly = primitive_poly(b)
    Cm = companion(poly, b)
    N = (1 << b) - 1
    rng = np.random.default_rng(seed)
    d = int(rng.integers(1, N))
    A = mat_pow(Cm, d); Ainv = mat_pow(Cm, N - d)
    pre, mx, fix, post, nq, R = cmap_circuit(A, Ainv)
    ok = True
    nin = 1 + b
    amp = rng.normal(size=1 << nin) + 1j * rng.normal(size=1 << nin); amp /= np.linalg.norm(amp)
    psi = np.zeros([2] * nq, complex); ideal = np.zeros([2] * nq, complex)
    for xi in range(1 << nin):
        cbit = xi & 1; xv = np.array([(xi >> (1 + i)) & 1 for i in range(b)], dtype=np.uint8)
        yv = (A.astype(np.int64) @ xv) % 2 if cbit else xv
        idx = [0] * nq; idx[R["c"]] = cbit
        for i in range(b):
            idx[R["X"][i]] = int(xv[i])
        psi[tuple(idx)] = amp[xi]
        for i in range(b):
            idx[R["X"][i]] = int(yv[i])
        ideal[tuple(idx)] = amp[xi]
    psi = psi.reshape(-1); ideal = ideal.reshape(-1)
    # compute stage with the real AND gadget
    for g in pre:
        if g[0] == "AND":
            psi = q_run(psi, nq, and_gadget(g[1], g[2], g[3]))
        else:
            psi = q_run(psi, nq, [g])
    # measurement branches over all P outcomes
    for mvec in range(1 << b):
        p = psi.copy()
        for j in range(b):
            p = q_measure_x_(p, nq, R["P"][j], (mvec >> j) & 1)
        pr = np.vdot(p, p).real
        if pr < 1e-14:
            ok = False; continue
        p = p / math.sqrt(pr)
        s = np.zeros(b, dtype=np.int64)
        for j in range(b):
            if (mvec >> j) & 1:
                s ^= Ainv[j].astype(np.int64)
        p = q_run(p, nq, fixup_gates(s, R["c"], R["X"]))
        p = q_run(p, nq, post)
        ok &= abs(abs(np.vdot(ideal, p)) - 1) < 1e-9 and abs(pr - 2.0 ** (-b)) < 1e-9
        # global phase must also be exactly 1 (no leftover phase):
        ok &= abs(np.vdot(ideal, p) - 1) < 1e-9
    return bool(ok)


def q_measure_x_(psi, n, q, outcome):
    psi = q_apply1(psi, n, H_, q).reshape([2] * n).copy()
    idx = [slice(None)] * n; idx[q] = 1 - outcome
    psi[tuple(idx)] = 0
    psi = psi.reshape(-1)
    if outcome == 1:
        psi = q_apply1(psi, n, X_, q)
    return psi


def online_cost(b, d=None, seed=0):
    """Built circuit cost of the online controlled map for a generic (dense) A = C^d, b-bit catalyst."""
    # any companion matrix with nonzero constant term has the same structure; x^b+x+1 avoids needing a primitive poly
    poly = (1 << b) | 3
    Cm = companion(poly, b)
    rng = np.random.default_rng(seed)
    if d is None:
        d = int.from_bytes(rng.bytes(b // 8 + 1), 'big') % ((1 << b) - 2) + 1
    A = mat_pow(Cm, d)
    pre, mx, fix, post, nq, R = cmap_circuit(A, A)       # Ainv not needed for cost (fix-up block is the all-ones worst case)
    circ = pre + mx + fix + post
    co = cost(circ, nq, COST_KL)
    nnz = int(((A ^ np.eye(b, dtype=np.uint8)) != 0).sum())
    return dict(b=b, qubits=nq, t_count=co["t_count"], t_depth=co["t_depth"], depth=co["depth"], n_cx=co["n_cx"], nnz_M=nnz)


# ------------------------------------------------------------------ (c) catalyst preparation (Section 5)
def perm_table(poly, b):
    N = (1 << b) - 1
    orb = orbit(poly, b)
    return [orb[j] for j in range(N)] + [0]


def decode_tree(x_bits_msb_first, al, fanout=False):
    """binary-to-unary decoder with b-1 levels of 2^(k-1) ANDs. returns gates, u (list index a -> qubit)."""
    g = []
    q1 = al(1)[0]; q0 = al(1)[0]
    g += [("CX", x_bits_msb_first[0], q1), ("CX", x_bits_msb_first[0], q0), ("X", q0)]
    u = [q0, q1]
    for xb in x_bits_msb_first[1:]:
        new = []
        if fanout:      # private copies of the control bit so the 2^(k-1) ANDs of this level run in parallel
            cps = [xb] + al(len(u) - 1)
            g += tree_fanout(xb, cps[1:])
        else:
            cps = [xb] * len(u)
        for i, ui in enumerate(u):
            w = al(1)[0]
            g += [("CCX", ui, cps[i], w), ("CX", w, ui)]       # w = u_i & x ; u_i <- u_i & ~x
            new += [ui, w]
        u = new
    return g, u


def decode_literal(x_bits_msb_first, al):
    """Lemma-7 style: for each a an independent AND tree over the b literals (copies of x bits by CX, negations by X)."""
    b = len(x_bits_msb_first)
    g, u = [], []
    for a in range(1 << b):
        lits = []
        for i, xq in enumerate(x_bits_msb_first):
            bit = (a >> (b - 1 - i)) & 1
            cp = al(1)[0]; g.append(("CX", xq, cp))
            if not bit:
                g.append(("X", cp))
            lits.append(cp)
        while len(lits) > 1:
            nxt = []
            for i in range(0, len(lits) - 1, 2):
                w = al(1)[0]; g.append(("CCX", lits[i], lits[i + 1], w)); nxt.append(w)
            if len(lits) % 2:
                nxt.append(lits[-1])
            lits = nxt
        u.append(lits[0])
    return g, u


def inplace_perm_circuit(table, b, variant="tree"):
    """|x>|0> -> |pi(x)>|0>; table[x] = pi(x). Returns circ, nq, x_reg, anc."""
    cnt = [0]; peak = [0]

    def al(k):
        r = list(range(cnt[0], cnt[0] + k)); cnt[0] += k; peak[0] = max(peak[0], cnt[0]); return r
    X = al(b); Y = al(b)

    def oracle(src, dst, T):
        # XOR T(src) into dst; ancillas of the previous oracle are clean again, so reuse them
        cnt[0] = 2 * b
        peak[0] = max(peak[0], cnt[0])
        msb_first = [src[b - 1 - i] for i in range(b)]       # index a has bit (b-1-i) at position i: use x_i = src[b-1-i]
        if variant == "literal":
            g, u = decode_literal(msb_first, al)
        else:
            g, u = decode_tree(msb_first, al, fanout=(variant == "tree_fo"))
        look = []
        for j in range(b):
            S = [u[a] for a in range(1 << b) if (T[a] >> j) & 1]
            if variant == "tree_fo" and S:      # parity of the selected one-hot bits by a log-depth fold, then CX, unfold
                pt = parity_tree(S)
                look += pt + [("CX", S[0], dst[j])] + pt[::-1]
            else:
                look += [("CX", q, dst[j]) for q in S]
        return g + look + g[::-1]

    Tinv = [0] * (1 << b)
    for x, y in enumerate(table):
        Tinv[y] = x
    circ = oracle(X, Y, table)
    for i in range(b):
        circ += [("CX", X[i], Y[i]), ("CX", Y[i], X[i]), ("CX", X[i], Y[i])]       # SWAP
    circ += oracle(X, Y, Tinv)
    return circ, peak[0], X, list(range(2 * b, peak[0]))


def check_perm(b, variant):
    poly = primitive_poly(b)
    table = perm_table(poly, b)
    circ, nq, X, anc = inplace_perm_circuit(table, b, variant)
    v = all_inputs(nq, X)
    x_in = sum(v[X[i]].astype(np.int64) << i for i in range(b))
    classical_sim(circ, v)
    x_out = sum(v[X[i]].astype(np.int64) << i for i in range(b))
    ok = all((x_out == np.array(table)[x_in]).tolist()) and all(not v[q].any() for q in range(b, nq))
    c2, st = classify(circ, nq, X)
    co = cost(c2, nq)
    co_ccx = cost(circ, nq)
    return ok, nq, co, st, co_ccx


def check_prep_state(b):
    """exact: pi |chi_b> has squared overlap 1-2^-b with psi_1 and the leftover is |0..0>."""
    poly = primitive_poly(b)
    N = (1 << b) - 1
    table = perm_table(poly, b)
    w = np.exp(2j * np.pi / N)
    chi = np.array([w ** (-j) for j in range(1 << b)]) / math.sqrt(1 << b)
    out = np.zeros(1 << b, complex); out[table] = chi
    ps = psi1(poly, b)
    ov = abs(np.vdot(ps, out)) ** 2
    # the padded term
    leftover = out[0]
    return ov, 1 - 2.0 ** (-b), abs(leftover) ** 2


def check_pad_channel(b, trials=20):
    """Effect of the padded |0> component on the data channel: lam = <psi~|U^d|psi~> vs w^d."""
    poly = primitive_poly(b)
    N = (1 << b) - 1
    table = perm_table(poly, b)
    w = np.exp(2j * np.pi / N)
    chi = np.array([w ** (-j) for j in range(1 << b)]) / math.sqrt(1 << b)
    pt = np.zeros(1 << b, complex); pt[table] = chi
    Cm = companion(poly, b)
    rng = np.random.default_rng(1)
    worst = 0.0
    for d in rng.integers(1, N, trials):
        A = mat_pow(Cm, int(d))
        perm = np.array([sum(int((A[i] & ((z >> np.arange(b)) & 1)).sum() % 2) << i for i in range(b)) for z in range(1 << b)])
        new = np.zeros_like(pt); new[perm] = pt
        lam = np.vdot(pt, new)
        lam0 = np.exp(2j * np.pi * d / N)
        worst = max(worst, abs(lam - lam0) / 2)           # op-norm error up to global phase ~ |lam-lam0|/2
    return worst


def check_factor_error(b=8, eta=1e-3, trials=300, seed=0):
    """Catalyst from product state with per-factor angle errors (op-norm-up-to-phase eta each): effective
    channel error |lam-lam0|/2 vs eta*b (first order bound) -- shows it is second order."""
    poly = primitive_poly(b)
    N = (1 << b) - 1
    table = perm_table(poly, b)
    Cm = companion(poly, b)
    rng = np.random.default_rng(seed)
    phi_max = 4 * math.asin(eta / 2)
    kb = ((np.arange(1 << b)[:, None] >> np.arange(b)) & 1)
    worst1 = 0.0
    for _ in range(trials):
        d = int(rng.integers(1, N))
        A = mat_pow(Cm, d)
        perm = np.array([sum(int((A[i] & ((z >> np.arange(b)) & 1)).sum() % 2) << i for i in range(b)) for z in range(1 << b)])
        ph = np.sign(rng.normal(size=b)) * phi_max
        chi = np.exp(1j * (-2 * np.pi * np.arange(1 << b) / N + kb @ ph)) / math.sqrt(1 << b)
        pt = np.zeros(1 << b, complex); pt[table] = chi
        new = np.zeros_like(pt); new[perm] = pt
        lam = np.vdot(pt, new); lam0 = np.exp(2j * np.pi * d / N)
        worst1 = max(worst1, abs(lam - lam0) / 2)
    return worst1, b * eta, 2.0 ** (-b)


def main():
    print("== (a) catalyst eigenstate and phase kickback")
    for b in range(3, 9):
        print(f"  b={b}: {check_catalyst(b)}")
    print("== (b) controlled linear map (online step)")
    for b in range(3, 9):
        print(f"  b={b}: classical exhaustive {check_cmap_classical(b)}", end="")
        if b <= 4:
            print(f"   quantum (real AND gadget, all {1<<b} measurement branches + fix-up) {check_cmap_quantum(b)}", end="")
        print()
    print("== (c) catalyst preparation (Section 5)")
    print("  prepared state overlap^2 with psi_1 (exact), expected 1-2^-b, |leftover|^2 on |0..0>:")
    for b in range(3, 11):
        ov, ex, lo = check_prep_state(b)
        print(f"   b={b}: overlap^2={ov:.10f} expected {ex:.10f}  leftover {lo:.3e} (2^-b={2.0**-b:.3e})")
    print("  padded-component effect on the data channel, max |lam-lam0|/2 over d (op-norm-up-to-phase), vs 2^-b:")
    for b in (4, 6, 8, 10):
        print(f"   b={b}: {check_pad_channel(b):.3e}   2^-b={2.0**-b:.3e}   2^(-b/2)={2.0**(-b/2):.3e}")
    w1, bb, pad = check_factor_error()
    print(f"  factor-angle errors eta=1e-3 on every |chi> factor, b=8: worst channel error {w1:.2e} vs first-order b*eta={bb:.1e} (padding alone {pad:.1e})")
    print("  permutation circuits (in place: decode, lookup, undecode, swap, inverse):")
    print("   variant | b | verified | qubits | CCX->AND/ANDd/CCX | T-count | formula | T-depth | depth")
    for variant, bmax in (("tree", 11), ("tree_fo", 11), ("literal", 7)):
        for b in range(3, bmax + 1):
            ok, nq, co, st, cc = check_perm(b, variant)
            f = 8 * ((1 << b) - 2) if variant != "literal" else 8 * (b - 1) * (1 << b)
            print(f"   {variant:7s} | {b:2d} | {ok} | {nq} | {st['AND']}/{st['ANDd']}/{st['CCX']} | {co['t_count']} | {f} | {co['t_depth']} | {co['depth']}")


if __name__ == "__main__":
    main()
