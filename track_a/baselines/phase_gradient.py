"""Phase-gradient rotation synthesis: Rz(theta) on a data qubit q via
    |q>|0>_x|phi_b>  --CX(q->x_j for bits j of c)-->  --x-register added into gradient reg-->  --CX again-->
with c = round(theta 2^b / 2pi), |phi_b> = 2^(-b/2) sum_k exp(-2 pi i k/2^b)|k>, an eigenstate of "+x":
(+c)|phi_b> = exp(2 pi i c/2^b)|phi_b>, so q=1 picks up exp(2 pi i c / 2^b) = P(2 pi c/2^b) and the gradient is returned.

Verified here (python3 phase_gradient.py):
  * for b = 2..6 and BOTH adders, the gate-list circuit built in adders.py, acting on random theta, reproduces
    P(2 pi c/2^b) on q, leaves x, ancillas |0> and the gradient state unchanged (state-vector check of the
    permutation implemented by the verified gate list);
  * the rounding error up to global phase is <= 2 sin(pi/2^(b+2)) over a dense theta grid.
Model (not simulated): cost of preparing |phi_b> from b-3 non-Clifford+T rotations (gridsynth, real counts at small b,
fit for large b), error budgeting (eps/2 rounding + eps/2 gradient-state error; the second half is an assumption).
"""
import math
import sys
import numpy as np
import mpmath
from adders import ripple_adder, dkrs_adder
from gates import classify, cost, classical_sim, all_inputs, COST


def build(b, kind):
    """Rz circuit: returns circ, nq, regs. Registers: q, X (b), adder's own G (target) and ancillas."""
    adder = ripple_adder if kind == "ripple" else dkrs_adder
    circ_add, nq_add, A, Bt, anc = adder(b)
    q = nq_add                       # data qubit appended after the adder's qubits
    nq = nq_add + 1
    return circ_add, nq, dict(q=q, X=A, G=Bt, anc=anc)


def fanout_gates(q, targets):
    """CX tree from q onto 'targets' (log depth), self-inverse as a set when reversed."""
    got = [q]; todo = list(targets); gates = []
    while todo:
        new = []
        for s in list(got):
            if not todo:
                break
            t = todo.pop(0); gates.append(("CX", s, t)); new.append(t)
        got += new
    return gates


def rz_circuit(b, kind, c_bits=None):
    circ_add, nq, R = build(b, kind)
    if c_bits is None:
        c_bits = list(range(b))          # worst case for depth: all bits of c set
    tg = [R["X"][j] for j in c_bits]
    fo = fanout_gates(R["q"], tg)
    return fo + circ_add + fo[::-1], nq, R


def verify_functional(b, kind, rng):
    """Check the gate list implements q -> q * exp(2 pi i c/2^b) on the gradient state, for a random c and all inputs."""
    nrep = 6
    ok = True
    for _ in range(nrep):
        c = int(rng.integers(0, 1 << b))
        bits = [j for j in range(b) if (c >> j) & 1]
        circ, nq, R = rz_circuit(b, kind, bits)
        # permutation on (q, G); X and ancillas start at 0
        inp = [R["q"]] + R["G"]
        v = all_inputs(nq, inp)
        v0 = v.copy()
        classical_sim(circ, v)
        qv, g_in = v0[R["q"]], sum(v0[R["G"][i]].astype(np.int64) << i for i in range(b))
        g_out = sum(v[R["G"][i]].astype(np.int64) << i for i in range(b))
        clean = all(not v[x].any() for x in R["X"] + R["anc"]) and (v[R["q"]] == qv).all()
        # q=1 adds c, q=0 adds nothing
        want = (g_in + qv.astype(np.int64) * c) % (1 << b)
        ok &= bool(clean and (g_out == want).all())
        # now the quantum statement: gradient state invariant, phase exp(2 pi i c/2^b) on q=1
        N = 1 << b
        grad = np.exp(-2j * np.pi * np.arange(N) / N) / math.sqrt(N)
        out = {}
        for qb in (0, 1):
            perm = (np.arange(N) + qb * c) % N
            new = np.zeros(N, complex); new[perm] = grad          # state after adding qb*c
            ph = np.vdot(grad, new)
            ok &= abs(ph - np.exp(2j * np.pi * c * qb / N)) < 1e-12
    return ok


def rounding_error(b, ngrid=20001):
    """max over theta of operator distance (up to global phase) between Rz(theta) and P(2 pi c/2^b), c nearest."""
    th = np.linspace(0, 2 * np.pi, ngrid)
    N = 1 << b
    c = np.round(th * N / (2 * np.pi))
    d = th - 2 * np.pi * c / N                                  # angular error, |d| <= pi/N
    return float(np.max(2 * np.sin(np.abs(d) / 4))), 2 * math.sin(math.pi / (2 ** (b + 2)))


def verify(bmax=6):
    rng = np.random.default_rng(7)
    print("== phase-gradient rotation: functional verification of the built circuits")
    for kind in ("ripple", "dkrs"):
        for b in range(2, bmax + 1):
            print(f"  {kind:6s} b={b}: gate-list reproduces P(2 pi c/2^b), gradient & ancillas clean: {verify_functional(b, kind, rng)}")
    print("== rounding error (op-norm up to global phase) vs closed form 2 sin(pi/2^(b+2))")
    for b in (3, 6, 10, 20):
        e, f = rounding_error(b)
        print(f"  b={b}: max over theta grid {e:.3e}  closed form {f:.3e}")
    print("== gradient-state error budget: max over trials of (|lam-lam0|/2) / (sum_j eta_j), should be <= 1:",
          f"{gradient_error_check():.3f}")


def gradient_error_check(b=8, eta=1e-3, trials=4000, seed=3):
    """Budget check: each gradient-state factor Rz(2 pi/2^k) synthesized with op-norm (up to phase) error eta
    means an angle error phi_j with 2 sin(|phi_j|/4) = eta.  For the q=1 branch the effective phase factor is
    lam = <phi'|(+c)|phi'>.  Claim: the error of diag(1,lam) vs the ideal, up to global phase (~|lam-lam0|/2),
    is <= sum_j eta_j.  Random sign/magnitude trials + the all-aligned worst case."""
    rng = np.random.default_rng(seed)
    N = 1 << b
    k = np.arange(N)
    kb = ((k[:, None] >> np.arange(b)) & 1)
    phi_max = 4 * math.asin(eta / 2)
    worst = 0.0
    for t in range(trials + 1):
        c = int(rng.integers(1, N))
        ph = rng.uniform(-phi_max, phi_max, b) if t < trials else np.sign(rng.normal(size=b)) * phi_max
        ang0 = -2 * np.pi * k / N
        ang1 = ang0 + kb @ ph                                   # imperfect amplitudes
        st = np.exp(1j * ang1) / math.sqrt(N)
        k2 = (k + c) % N
        lam = np.vdot(st, np.exp(1j * ang1)[k2.argsort()][np.argsort(np.argsort(k2))] / math.sqrt(N)) if False else None
        new = np.zeros(N, complex); new[k2] = st                # (+c)|st>
        lam = np.vdot(st, new)
        lam0 = np.exp(2j * np.pi * c / N)
        worst = max(worst, abs(lam - lam0 * 1) / 2 / (b * eta))
    return worst


# --------------------------------------------------------------------------- resource model
def bits_needed(eps):
    """b such that rounding error 2 sin(pi/2^(b+2)) <= eps."""
    b = 1
    while 2 * math.sin(math.pi / 2 ** (b + 2)) > eps:
        b += 1
    return b


_cache = {}


def adder_cost(b, kind, table=COST):
    key = (b, kind, id(table))
    if key in _cache:
        return _cache[key]
    circ_add, nq, R = build(b, kind)
    if kind == "dkrs":
        c2add, st = circ_add, "structural tags (checked against exhaustive classify for n<=9 in adders.py)"
    else:
        c2add, st = classify(circ_add, nq, R["X"] + R["G"])  # ripple: all Toffolis are AND/ANDd (exhaustive check for n<=9, sampled beyond)
    fo = fanout_gates(R["q"], list(R["X"]))                   # worst case: every bit of c set
    full = fo + c2add + fo[::-1]
    co = cost(full, nq, table)
    co_std = None
    out = dict(qubits=nq, **co, st=st)
    _cache[key] = out
    return out


def gs_T(eta):
    """Fit from baseline_gridsynth.py (E012): T-count of one single-qubit rotation at operator-norm precision eta."""
    return 3.024 * math.log2(1 / eta) + 2.74


def gs_depth(eta):
    return 7.543 * math.log2(1 / eta) + 14.67


def gradient_prep(b, eps):
    """One-time (reusable catalyst) cost of |phi_b>: qubit j gets phase 2 pi / 2^(b-j); the b-3 angles
    smaller than pi/4 need synthesis; they are independent so run in parallel (depth = one gridsynth word)."""
    nrot = max(b - 3, 0)
    eta = (eps / 2) / max(nrot, 1)         # state error budget eps/2 spread over nrot rotations (assumption)
    return dict(n_rot=nrot, eta=eta, t_count=nrot * gs_T(eta) + (1 if b >= 3 else 0),
                t_depth=gs_T(eta), depth=gs_depth(eta))


def pg_model(eps, kind, include_prep=False):
    """Per-rotation cost with gradient state supplied (catalyst), eps = op-norm error up to global phase.
    Error budget: eps/2 for angle rounding + eps/2 for the gradient state."""
    b = bits_needed(eps / 2)
    ac = adder_cost(b, kind)
    r = dict(eps=eps, b=b, qubits=ac["qubits"], t_count=ac["t_count"], t_depth=ac["t_depth"],
             total_depth=ac["depth"], kind=kind)
    gp = gradient_prep(b, eps)
    r["prep"] = gp
    if include_prep:
        r["t_count"] += gp["t_count"]; r["t_depth"] += gp["t_depth"]; r["total_depth"] += gp["depth"]
    return r


def real_gridsynth_prep(b, eps, verbose=False):
    """Run pygridsynth on the actual angles to get real T counts (validates the fit used in gradient_prep)."""
    from pygridsynth.gridsynth import gridsynth_gates
    mpmath.mp.dps = 80
    nrot = max(b - 3, 0)
    eta = (eps / 2) / max(nrot, 1)
    tot, mx, ln = 0, 0, 0
    for k in range(4, b + 1):          # angle 2 pi/2^k
        th = mpmath.mpf(2) * mpmath.pi / (2 ** k)
        w = gridsynth_gates(theta=th, epsilon=mpmath.mpf(eta))
        tot += w.count("T"); mx = max(mx, w.count("T")); ln = max(ln, len(w))
    return dict(total_T=tot, max_T=mx, max_len=ln, eta=eta, n_rot=nrot)


if __name__ == "__main__":
    verify(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
    print("\n== resource model (per Rz; gradient state supplied)  [eps: op-norm up to global phase, like gridsynth]")
    print(" eps    | adder  | b  | qubits | T-count | T-depth | total depth | one-time gradient prep: T-count (gridsynth fit) | real gridsynth T")
    for eps in (1e-3, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30):
        for kind in ("ripple", "dkrs"):
            r = pg_model(eps, kind)
            extra = ""
            if kind == "ripple" and eps >= 1e-10:
                rg = real_gridsynth_prep(r["b"], eps)
                extra = f"{rg['total_T']}"
            print(f"{eps:.0e} | {kind:6s} | {r['b']:2d} | {r['qubits']:4d} | {r['t_count']:5d} | {r['t_depth']:4d} | {r['total_depth']:5d} | "
                  f"{r['prep']['t_count']:.0f} | {extra}")
