"""Repeat-until-success (RUS) instead of amplitude amplification.

Suggested by F. Vasconcelos: run the block encoding W once and measure,
instead of W R0 W^dag R0 W.

Why it works. Every branch of the four-type W applies a diagonal operator
diag(conj c, c) to the system qubit, with c = +-w^j (w = e^{i pi/4}). After
the final Hadamards, measuring the m + 2 register qubits (address + branch)
with outcome y leaves the system in

    diag(conj S_y, S_y) psi / |S_y|,   S_y = sum_{x, beta} (-1)^{(x,beta).y} c_{x,beta},

with probability |S_y|^2 / N^2, N = 2^(m+2), independent of psi. That is
EXACTLY the rotation Rz(phi_y), phi_y = 2 arg S_y, which is known
classically. y = 0 gives S_0 / N = z, the block-encoded value.

So an attempt never damages the state: it applies a known rotation. The
protocol: target theta; run W with weights for theta; read phi_y; if phi_y is
within eps of theta stop, else set theta <- theta - phi_y and repeat.

Consequences:
  * The success probability is |z|^2, and nothing forces |z| = 1/2 any more,
    so the weights should make |z| as large as possible (the four-type
    zonotope allows |z| up to about 0.65).
  * Only the angle of z matters, not its magnitude, so the error is set by
    one real condition instead of two: heuristically ~16^-m instead of 4^-m.
"""
import math, cmath, random
import numpy as np
from synth import simulate
from four_type import build_rz_four, W8


def S_all(ns, m):
    """S_y / N for every outcome y (int over the m + 2 register bits; bits
    0..m-1 address, bit m = b0, bit m+1 = b1). Walsh-Hadamard transform of
    the branch values c_{x, beta}."""
    Q = 2**m
    M = [n + Q // 2 for n in ns]
    x = np.arange(Q)
    f = np.empty(4 * Q, complex)
    for j in range(4):
        f[j * Q:(j + 1) * Q] = np.where(x < M[j], 1, -1) * W8**j
    # fast Walsh-Hadamard transform, index = x + Q * (b0 + 2 b1)
    h = 1
    while h < len(f):
        f = f.reshape(-1, 2, h)
        f = np.stack([f[:, 0] + f[:, 1], f[:, 0] - f[:, 1]], 1).reshape(-1)
        h *= 2
    return f / len(f)


def check_outcomes():
    """Simulate W alone; every outcome must leave exactly the predicted
    rotation, with the predicted probability."""
    n = 0
    worst = 0.0
    for m in range(2, 6):
        for th in (0.0, 1.0, 2.5, math.pi, 4.0, 5.9, 7.3):
            for ev in (False, True):
                W, nq, addr, s, ns = build_rz_four(th, m, meas=False, even=ev,
                                                   amplify=False)
                assert addr == list(range(m)) and s == m + 2
                S = S_all(ns, m)
                assert abs(S[0] - sum(nj * W8**j for j, nj in enumerate(ns)) / 2**(m + 1)) < 1e-12
                a, b = 0.6, 0.8 * cmath.exp(0.9j)
                out = simulate(W, 0, {0: a, 1 << s: b})
                mask = (1 << (m + 2)) - 1
                got = {}
                for k, v in out.items():
                    rest = k & ~mask & ~(1 << s)
                    assert rest == 0 or abs(v) < 1e-12, "ancilla left dirty"
                    y = k & mask
                    got.setdefault(y, [0j, 0j])[1 if k >> s & 1 else 0] += v
                for y in range(1 << (m + 2)):
                    want = [np.conj(S[y]) * a, S[y] * b]
                    g = got.get(y, [0j, 0j])
                    worst = max(worst, abs(g[0] - want[0]), abs(g[1] - want[1]))
                assert abs(sum(abs(S)**2) - 1) < 1e-12
                n += 1
    assert worst < 1e-10, worst
    print(f"RUS: {n} block encodings simulated (m = 2..5): every outcome y "
          f"applies exactly diag(conj S_y, S_y), max deviation {worst:.1e}")


# ------------------------------------------------------------ weight search
# Wanted: integers n_0..n_3 in [-h, h] (h = Q/2) with sigma = sum n_j w^j
# pointing along t = theta/2 (angular error <= eps) and |z| = |sigma|/(2Q) as
# large as possible. Write sigma e^{-it} = R + iL. Per unit of n_j,
#   L_j = sin(j pi/4 - t),   R_j = cos(j pi/4 - t).
# This is a closest-vector problem in a rank-4 lattice embedded in R^6:
#   b_j = (e_j / h, WL * L_j, WR * R_j),  target (0, 0, 0, 0, 0, WR * R*),
# with WL = 1 / (eps Q) and WR = 1 / (tol 2Q). LLL-reduce once per angle, then
# Babai + a local search around each radius target R*.
from mpmath import mp, mpf, nint
import itertools
mp.dps = 60
RADII = (0.645, 0.63, 0.615, 0.60, 0.585, 0.57, 0.555, 0.54, 0.525, 0.51, 0.495,
         0.48, 0.46, 0.44, 0.42, 0.40)


def _dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def _gs(B):
    n = len(B)
    Bs, mu = [], [[mpf(0)] * n for _ in range(n)]
    for i in range(n):
        v = list(B[i])
        for j in range(i):
            mu[i][j] = _dot(B[i], Bs[j]) / _dot(Bs[j], Bs[j])
            v = [a - mu[i][j] * b for a, b in zip(v, Bs[j])]
        Bs.append(v)
    return Bs, mu


def lll(B, delta=mpf("0.99")):
    B = [list(b) for b in B]
    Bs, mu = _gs(B)
    k = 1
    while k < len(B):
        for j in range(k - 1, -1, -1):
            q = int(nint(mu[k][j]))
            if q:
                B[k] = [a - q * b for a, b in zip(B[k], B[j])]
                Bs, mu = _gs(B)
        if _dot(Bs[k], Bs[k]) >= (delta - mu[k][k - 1]**2) * _dot(Bs[k - 1], Bs[k - 1]):
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bs, mu = _gs(B)
            k = max(k - 1, 1)
    return B


def _target_weights(t, R, h):
    """Real weights n_j = clip(lam cos(j pi/4 - t), +-h) with
    sum n_j w^j e^{-it} = R (real). Unclipped, lam = R/2 reaches |z| = 1/2;
    clipping (saturated weights) reaches the octagon's edge."""
    c = [mp.cos(j * mp.pi / 4 - t) for j in range(4)]
    def radial(lam):
        return sum(max(-h, min(h, lam * cj)) * cj for cj in c)
    lo, hi = mpf(0), mpf(64) * h
    if radial(hi) < R:
        return None
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if radial(mid) < R else (lo, mid)
    return [max(-h, min(h, hi * cj)) for cj in c]


def rus_weights(theta, m, eps, reach=2, radii=RADII, prev=None, k=64):
    """Returns (ns, err, r): err = |arg z - theta/2| (exact, mpmath), r = |z|.
    Among the candidates found with err <= eps, the one with the largest r;
    if none, the one with the smallest err.
    Lattice: rows (e_j / (b h), WL * L_j), target (n*/(b h), 0) where n* are
    real weights with sigma = R* e^{it}. b balances the box against the
    angle: about k lattice points are expected per target.
    prev = weights found at m - 1: doubled, they are valid here with the
    same z, so the result never gets worse as m grows."""
    Q, h = 2**m, 2**(m - 1)
    t = mpf(theta) / 2
    WL = 1 / (mpf(eps) * Q)
    # points in the box (half-width b h) with |L| <= eps Q: ~ (2bh)^3 * 2 eps h
    b = min(mpf("0.5"), (k / (2 * mpf(eps) * h))**(mpf(1) / 3) / (2 * h))
    Ls = [mp.sin(j * mp.pi / 4 - t) for j in range(4)]
    Rs = [mp.cos(j * mp.pi / 4 - t) for j in range(4)]
    B = lll([[mpf(int(i == j)) / (b * h) for i in range(4)] + [WL * Ls[j]]
             for j in range(4)])
    Bs, _ = _gs(B)
    U = [[int(nint(B[i][j] * b * h)) for j in range(4)] for i in range(4)]
    best_ok, best_any = None, None
    seen = set()

    def consider(ns):
        nonlocal best_ok, best_any
        if ns in seen or max(map(abs, ns)) > h:
            return
        seen.add(ns)
        R = sum(n * c for n, c in zip(ns, Rs))
        if R <= 0:
            return
        L = sum(n * s for n, s in zip(ns, Ls))
        if best_ok is not None and abs(L) > eps * R * 1.01 and best_any[1] < eps:
            return                                   # cheap reject
        err, r = abs(mp.atan2(L, R)), mp.sqrt(L * L + R * R) / (2 * Q)
        if err <= eps and (best_ok is None or r > best_ok[2]):
            best_ok = (list(ns), err, r)
        if best_any is None or err < best_any[1]:
            best_any = (list(ns), err, r)

    if prev is not None:
        consider(tuple(2 * n for n in prev))
    for rs in radii:
        nstar = _target_weights(t, rs * 2 * Q, h)
        if nstar is None:
            continue
        T = [x / (b * h) for x in nstar] + [mpf(0)]
        r_ = list(T)
        v = [mpf(0)] * 5
        for i in range(3, -1, -1):                       # Babai nearest plane
            c = nint(_dot(r_, Bs[i]) / _dot(Bs[i], Bs[i]))
            r_ = [a - c * x for a, x in zip(r_, B[i])]
            v = [a + c * x for a, x in zip(v, B[i])]
        n0 = [int(nint(v[j] * b * h)) for j in range(4)]
        for d in itertools.product(range(-reach, reach + 1), repeat=4):
            consider(tuple(n0[j] + sum(d[i] * U[i][j] for i in range(4))
                           for j in range(4)))
    if best_ok is not None:
        return best_ok
    return best_any if best_any is not None else (None, mpf("inf"), mpf(0))


def z_exact(ns, m):
    w = mp.exp(1j * mp.pi / 4)
    return sum(n * w**j for j, n in enumerate(ns)) / 2**(m + 1)


def brute_compare(ms=(4, 5, 6), N=40, seed=3):
    """LLL search vs exhaustive search over all (Q+1)^4 weight vectors:
    largest |z| with angular error <= eps."""
    rng = np.random.default_rng(seed)
    gap, n = 0.0, 0
    for m in ms:
        Q, h = 2**m, 2**(m - 1)
        r = np.arange(-h, h + 1)
        a = (r[:, None] + r[None, :] * W8**2).ravel()
        b = (r[:, None] * W8 + r[None, :] * W8**3).ravel()
        Z = (a[:, None] + b[None, :]).ravel() / (2 * Q)
        A, ang = np.abs(Z), np.angle(Z)
        for eps in (10.0**-(m - 1), 10.0**-m, 10.0**-(m + 1)):
            for th in rng.uniform(0, 4 * math.pi, N):
                d = np.abs(np.angle(np.exp(1j * (ang - th / 2))))
                ok = d <= eps
                ex = A[ok].max() if ok.any() else 0.0
                ns, err, rr = rus_weights(th, m, eps)
                got = float(rr) if err <= eps else 0.0
                # recompute |z| and the angle error from the integers alone
                ze = z_exact(ns, m)
                assert abs(abs(ze) - rr) < 1e-40
                assert abs(abs(mp.arg(ze * mp.exp(-1j * mpf(th) / 2))) - err) < 1e-40
                gap = max(gap, ex - got)
                n += 1
    print(f"RUS weight search vs exhaustive: {n} cases (m = {ms[0]}..{ms[-1]}), "
          f"largest shortfall in |z| = {gap:.3f}")
    return gap


# ------------------------------------------------------------ protocol
def attempt_cost(theta, m, ns, cache={}):
    """Resources of one attempt: W alone, measured uncompute + Gidney ANDs,
    then the measurement of the m + 2 register qubits."""
    from four_type import stats
    key = (m, tuple(ns))
    if key not in cache:
        W, nq, *_ = build_rz_four(theta, m, ns=list(ns), amplify=False)
        cache[key] = stats(W, nq)
    return cache[key]


def run_protocol(theta, m, eps, rng, exact_outcomes=True, max_attempts=200):
    """One run of repeat-until-success. Returns the list of attempts
    (weights and resources). With exact_outcomes, each failure is sampled
    from the true outcome distribution |S_y|^2 and its rotation phi_y is
    taken from S_y; otherwise the next angle is drawn uniformly (used when
    the 4Q-point transform is too big)."""
    out = []
    for _ in range(max_attempts):
        ns, err, r = rus_weights(theta, m, eps)
        if err > eps:
            return None                     # search found no weights here
        out.append({"ns": ns, "p": float(r)**2, **attempt_cost(theta, m, ns)})
        if exact_outcomes:
            S = S_all(ns, m)
            P = np.abs(S)**2
            y = rng.choice(len(S), p=P / P.sum())
            if y == 0:
                return out
            theta = theta - 2 * float(np.angle(S[y]))
        else:
            if rng.random() < float(r)**2:
                return out
            theta = rng.uniform(0, 4 * math.pi)
        theta %= 4 * math.pi
    raise RuntimeError("no success")


def m_min(eps, N=100, seed=5):
    """Smallest m at which the search meets eps at all N sampled angles."""
    rng = np.random.default_rng(seed)
    ths = rng.uniform(0, 4 * math.pi, N)
    m = max(3, math.floor(math.log2(1 / eps) / 3.3))
    while True:
        if all(rus_weights(th, m, eps)[1] <= eps for th in ths):
            return m
        m += 1


def summarize(runs):
    fails = sum(r is None for r in runs)
    runs = [r for r in runs if r is not None]
    A = np.array([len(r) for r in runs])
    TD = np.array([sum(a["t_depth"] for a in r) for r in runs])
    TC = np.array([sum(a["t_count"] for a in r) for r in runs])
    DC = np.array([sum(a["depth_ct"] for a in r) for r in runs])
    return {"runs": len(runs), "search_failures": fails,
            "attempts_mean": A.mean(), "attempts_p99": float(np.percentile(A, 99)),
            "attempts_max": int(A.max()),
            "t_depth_mean": TD.mean(), "t_depth_p99": float(np.percentile(TD, 99)),
            "t_count_mean": TC.mean(), "t_count_p99": float(np.percentile(TC, 99)),
            "depth_ct_mean": DC.mean(),
            "attempt_t_depth_max": max(a["t_depth"] for r in runs for a in r),
            "attempt_t_count_max": max(a["t_count"] for r in runs for a in r),
            "qubits_max": max(a["qubits"] for r in runs for a in r),
            "measurements_max": max(a["measurements"] for r in runs for a in r)}


def main(runs=120, exact_up_to=18):
    import json
    check_outcomes()
    brute_compare()
    rows = []
    print("\neps | m | attempts mean (p99, max) | T-depth mean (p99) | "
          "T-count mean (p99) | Clifford+T depth mean | per attempt T-depth, T-count | qubits")
    for k in (3, 6, 10, 15, 30):
        eps = 10.0**-k
        m0 = m_min(eps)
        for m in (m0, m0 + 1, m0 + 2):
            rng = np.random.default_rng(1000 * k + m)
            res = [run_protocol(rng.uniform(0, 4 * math.pi), m, eps, rng,
                                exact_outcomes=m <= exact_up_to) for _ in range(runs)]
            s = summarize(res)
            rows.append({"eps": eps, "m": m, "m_min": m0,
                         "outcomes": "exact" if m <= exact_up_to else "uniform", **s})
            print(f"1e-{k} | {m} | {s['attempts_mean']:.2f} ({s['attempts_p99']:.0f}, "
                  f"{s['attempts_max']}) | {s['t_depth_mean']:.1f} ({s['t_depth_p99']:.0f}) | "
                  f"{s['t_count_mean']:.0f} ({s['t_count_p99']:.0f}) | {s['depth_ct_mean']:.0f} | "
                  f"{s['attempt_t_depth_max']}, {s['attempt_t_count_max']} | {s['qubits_max']} | "
                  f"search failures {s['search_failures']}",
                  flush=True)
    json.dump({"rows": rows}, open("results_rus.json", "w"), indent=1, default=float)
    print("wrote results_rus.json")


if __name__ == "__main__":
    main()
