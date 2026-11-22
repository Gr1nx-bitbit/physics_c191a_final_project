"""High-precision (mpmath, dps 150) exact E from the definition, for m up to 60 (red-team E22x).
(1) cross-check of the float64 implementation finite_m.py against the direct definition at random thetas;
(2) adversarial search for m = 31..60: scan theta with a cheap surrogate, then exact mp evaluation + local polish.
Usage: python mp_search.py
"""
import sys
import numpy as np
import mpmath as mp
from finite_m import best_vec

mp.mp.dps = 150
R = 4


def E_def(x, y, t):
    """Direct definition E = sqrt(2 - 2 alpha(|z|) cos(arg z - t))."""
    r = mp.sqrt(x * x + y * y)
    al = 3 * r - 4 * r ** 3
    return mp.sqrt(2 - 2 * al * mp.cos(mp.atan2(y, x) - t))


def cands(lat, m, t):
    Q = mp.mpf(2) ** m
    Qi = 2 ** m
    if lat == 'single':
        a0 = int(mp.nint(Q * (1 - mp.cos(t)) / 2)); b0 = int(mp.nint(Q * (1 - mp.sin(t)) / 2))
        for A in range(max(a0 - R, 0), min(a0 + R, Qi) + 1):
            for B in range(max(b0 - R, 0), min(b0 + R, Qi) + 1):
                yield (A, B), (mp.mpf(Qi - 2 * A) / (2 * Q), mp.mpf(Qi - 2 * B) / (2 * Q))
    else:
        a0 = int(mp.nint(Q * mp.cos(t) / 2)); b0 = int(mp.nint(Q * mp.sin(t) / 2))
        for a in range(a0 - R, a0 + R + 1):
            for b in range(b0 - R, b0 + R + 1):
                if (a - b) % 2 == 0 and abs(a) + abs(b) <= Qi:
                    yield (a, b), (mp.mpf(a) / Q, mp.mpf(b) / Q)


def exact_min(lat, m, theta):
    t = mp.mpf(theta) / 2 if not isinstance(theta, mp.mpf) else theta / 2
    best = None
    for key, (x, y) in cands(lat, m, t):
        e = E_def(x, y, t)
        if best is None or e < best[0]:
            best = (e, key)
    return best[0] * 2 ** m, best[1]


def surrogate(lat, m, t):
    """Float surrogate of E*Q: continuum quadratic form 4 tau^2 + 12 Delta^2 on the exact offsets (mp -> float)."""
    Q = mp.mpf(2) ** m
    if lat == 'single':
        ia, ib = Q * (1 - mp.cos(t)) / 2, Q * (1 - mp.sin(t)) / 2   # ideal A,B
        fa, fb = float(ia - mp.floor(ia)), float(ib - mp.floor(ib))
        pts = [(da, db) for da in (-1, 0, 1, 2) for db in (-1, 0, 1, 2)]   # lattice A,B = floor+d ; displacement in z*Q: -(dA-fa)
        ux = np.array([-(da - fa) for da, db in pts]); uy = np.array([-(db - fb) for da, db in pts])
        # z-displacement (x,y) in units 1/Q: x = (Q-2A)/(2Q) - ... => dz = -(A-A_ideal)/Q in each component
    else:
        ia, ib = Q * mp.cos(t) / 2, Q * mp.sin(t) / 2
        fa, fb = float(ia - mp.floor(ia)), float(ib - mp.floor(ib))
        ia0, ib0 = int(mp.floor(ia)), int(mp.floor(ib))
        pts = [(da, db) for da in (-1, 0, 1, 2, 3) for db in (-1, 0, 1, 2, 3) if (ia0 + da - ib0 - db) % 2 == 0]
        ux = np.array([da - fa for da, db in pts]); uy = np.array([db - fb for da, db in pts])
    tf = float(t % (2 * mp.pi))
    c, s = np.cos(tf), np.sin(tf)
    ut = -ux * s + uy * c; ur = ux * c + uy * s
    return float(np.sqrt(4 * ut ** 2 + 12 * ur ** 2).min())


def search(lat, m, rng, nscan=6000, polish_rounds=5):
    Q = mp.mpf(2) ** m
    if lat == 'single':
        starts = []
        for k in range(3):
            tA = mp.sqrt(4 * (k + mp.mpf(1) / 2) / Q)
            starts += [tA + mp.mpf(d) / Q for d in rng.uniform(-3, 3, nscan // 3)]
    else:
        starts = [mp.pi / 4 + mp.mpf(float(d)) for d in rng.uniform(-0.004, 0.004, nscan)]
    sv = [(surrogate(lat, m, t), t) for t in starts]
    sv.sort(key=lambda z: -z[0])
    best = (-1, None)
    for s0, t0 in sv[:12]:
        t_cur, v_cur = t0, s0
        scale = mp.mpf(4) / Q
        for _ in range(polish_rounds):
            cand = [t_cur + scale * mp.mpf(float(d)) for d in rng.uniform(-1, 1, 400)]
            vals = [(surrogate(lat, m, t), t) for t in cand]
            v, t = max(vals, key=lambda z: z[0])
            if v > v_cur:
                v_cur, t_cur = v, t
            scale /= 6
        ex, key = exact_min(lat, m, 2 * t_cur)
        if ex > best[0]:
            best = (ex, 2 * t_cur, key)
    return best


if __name__ == "__main__":
    rng = np.random.default_rng(7)
    print("== (1) float64 implementation vs direct mp definition (min over radius-4 candidates) ==")
    worst = 0
    for lat in ('single', 'even'):
        for m in (6, 12, 20, 30):
            th = rng.uniform(0, 4 * np.pi, 8)
            v, _, _ = best_vec(th, m, lat)
            for i, t in enumerate(th):
                ex, _ = exact_min(lat, m, float(t))
                worst = max(worst, abs(float(ex) - v[i]) / float(ex))
    print(f"max relative difference float vs mp over 64 random (lat,m,theta): {worst:.2e}")
    print("\n== (2) adversarial search, mp-exact ==")
    for lat, cont in (('single', 2.0), ('even', 2 ** 1.5)):
        for m in (31, 32, 36, 40, 48, 60):
            ex, th, key = search(lat, m, rng)
            print(f"{lat:6s} m={m:2d}  best exact E*2^m = {float(ex):.6f}  (continuum sup {cont:.6f})  theta={float(th):.12f}", flush=True)
