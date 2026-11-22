"""Independent finite-m sup of E*2^m for the two rounding lattices (red-team E22x).

Own implementation (does not import explore_rounding.py / single_comparator.py).
 lattice 'single': z = ((Q-2A) + i(Q-2B)) / (2Q), integers A,B in [0,Q]   (clamped: thresholds must lie in [0,Q])
 lattice 'even'  : z = (a + i b)/Q, a = b mod 2, |a|+|b| <= Q            (paper: n0-n1, n2-n3 with sum n_j = Q)
 E(z) = sqrt(2 - 2 alpha(|z|) cos(arg z - t)),  t = theta/2,  alpha = 3r-4r^3.
Numerically stable form: 1-alpha = Delta^2 (6+4 Delta), Delta = r-1/2 = (r^2-1/4)/(r+1/2) with r^2-1/4 an exact integer ratio,
 E^2 = 2(1-alpha) + 4 alpha sin^2(psi/2), psi = arg(z e^{-it}).
float64 path for m <= 30 (int64-exact numerators); mpmath path (dps 90) for larger m.
Usage: python finite_m.py [quick]
"""
import sys
import numpy as np

OFF = np.arange(-4, 5)          # candidate radius 4 (the original code uses 3)


def err_float(num4, den4, x, y, t):
    """num4/den4 = r^2 - 1/4 exactly (float of exact ints); x,y floats of z; t float. Returns E."""
    r = np.sqrt(x * x + y * y)
    D = (num4 / den4) / (r + 0.5)
    one_m_alpha = D * D * (6 + 4 * D)
    alpha = 1 - one_m_alpha
    u = x * np.cos(t) + y * np.sin(t)
    v = y * np.cos(t) - x * np.sin(t)
    psi = np.arctan2(v, u)
    E2 = 2 * one_m_alpha + 4 * alpha * np.sin(psi / 2) ** 2
    return np.sqrt(np.maximum(E2, 0))


def best_vec(theta, m, lat):
    """theta: 1-D float array. Returns (E*Q min, p, q) with lattice integers (A,B) or (a,b)."""
    Q = 2 ** m
    t = theta / 2
    if lat == 'single':
        A0 = np.rint(Q * np.sin(t / 2) ** 2 * 1.0).astype(np.int64) if False else np.rint(Q * (1 - np.cos(t)) / 2).astype(np.int64)
        B0 = np.rint(Q * (1 - np.sin(t)) / 2).astype(np.int64)
        P = A0[:, None, None] + OFF[None, :, None] + 0 * OFF[None, None, :]
        R = B0[:, None, None] + OFF[None, None, :] + 0 * OFF[None, :, None]
        ok = (P >= 0) & (P <= Q) & (R >= 0) & (R <= Q)
        a = Q - 2 * P
        b = Q - 2 * R
        num4 = (a * a + b * b - Q * Q).astype(float)
        den4 = 4.0 * Q * Q
        x = a / (2.0 * Q)
        y = b / (2.0 * Q)
    else:
        a0 = np.rint(Q * np.cos(t) / 2).astype(np.int64)
        b0 = np.rint(Q * np.sin(t) / 2).astype(np.int64)
        P = a0[:, None, None] + OFF[None, :, None] + 0 * OFF[None, None, :]
        R = b0[:, None, None] + OFF[None, None, :] + 0 * OFF[None, :, None]
        ok = ((P - R) % 2 == 0) & (np.abs(P) + np.abs(R) <= Q)
        a, b = P, R
        num4 = (4 * a * a + 4 * b * b - Q * Q).astype(float)
        den4 = 4.0 * Q * Q
        x = a / float(Q)
        y = b / float(Q)
    E = err_float(num4, den4, x, y, t[:, None, None])
    E = np.where(ok, E, np.inf).reshape(len(theta), -1)
    k = E.argmin(1)
    i = np.arange(len(theta))
    return E[i, k] * Q, P.reshape(len(theta), -1)[i, k], R.reshape(len(theta), -1)[i, k]


def climb(m, lat, rng, n_start=200000, keep=40, rounds=14, pop=4000, extra=None):
    """Random start + population hill climb in theta. Returns (best value, theta)."""
    Q = 2 ** m
    th = rng.uniform(0, 2 * np.pi, n_start)
    if extra is not None:
        th = np.concatenate([th, extra])
    val, _, _ = best_vec(th, m, lat)
    idx = np.argsort(-val)[:keep]
    cur_t, cur_v = th[idx], val[idx]
    sig = 1.0 / Q
    for r in range(rounds):
        cand = (cur_t[:, None] + rng.normal(0, sig, (keep, pop // keep * 0 + pop))).ravel()
        cand = np.concatenate([cand, cur_t]) % (2 * np.pi)
        v, _, _ = best_vec(cand, m, lat)
        idx = np.argsort(-v)[:keep]
        cur_t, cur_v = cand[idx], v[idx]
        sig *= 0.5
    return cur_v[0], cur_t[0]


def windows(m, lat, rng, n=300000):
    """Random thetas concentrated near the continuum maximisers (t = k pi/2 for single, pi/4 + k pi/2 for even)."""
    Q = 2 ** m
    out = []
    for k in range(4):
        if lat == 'single':
            c = k * np.pi / 2
            w = 6 * np.sqrt(2.0 / Q) if m > 4 else 0.3
            for sgn in (1, -1):
                tt = c + sgn * rng.uniform(0, w, n // 8)
                out.append(2 * tt)
        else:
            c = np.pi / 4 + k * np.pi / 2
            tt = c + rng.uniform(-0.02, 0.02, n // 4)
            out.append(2 * tt)
    return np.concatenate(out) % (4 * np.pi)


if __name__ == "__main__":
    quick = len(sys.argv) > 1 and sys.argv[1] == 'quick'
    rng = np.random.default_rng(12345)
    r = 0.5 + 0.01234
    assert abs((1 - (3 * r - 4 * r ** 3)) - 0.01234 ** 2 * (6 + 4 * 0.01234)) < 1e-15
    ms = list(range(3, 31)) if not quick else [4, 8, 14, 20, 26]
    for lat, claim in (('single', 1.95), ('even', 2.8)):
        print(f"\n== lattice {lat}  (claimed sup {claim}); sup over theta of E*2^m ==")
        for m in ms:
            Q = 2 ** m
            s = np.sqrt(8.0 / Q) if m > 4 else 1.0
            ex = np.concatenate([np.linspace(-3 * s, 3 * s, 20001) + c for c in (0, np.pi, 2 * np.pi, 3 * np.pi)])
            ex = np.concatenate([ex % (4 * np.pi), windows(m, lat, rng)])
            th_main = rng.uniform(0, 4 * np.pi, 150000)
            val0, _, _ = best_vec(th_main, m, lat)
            v, tt = climb(m, lat, rng, n_start=100000, extra=ex, rounds=20, keep=60)
            print(f"m={m:2d}  plain-random max {val0.max():.5f}   best found {v:.6f}  theta={tt:.9f}"
                  f"{'   EXCEEDS CLAIM' if v > claim else ''}", flush=True)
