"""Rigorous certification of sup over theta of E*2^m when the compiler may add a Clifford (S^k) or T output correction:
Rz(theta) = (S^-k) Rz(theta + k pi/2),  Rz(theta) = T^-k-type Rz(theta + k pi/4)  (global phases ignored), i.e. t -> t + k pi/8 (k = 0..3 mod 4).
We may encode any of the shifted angles; the worst case over t of the BEST shift is certified with the same arb interval method as
certify_cover.py: a t in [0, pi/4] is good for level c iff some shift k has (t + k*step) in C (mod pi/2, +-), C = union of the inner intervals.
usage: python certify_shift.py lat m_lo m_hi K    (K = 1 none, 2 = S shifts (step pi/4), 4 = S+T shifts (step pi/8))   [bisect on c]
"""
import sys
import numpy as np
from flint import arb, ctx
from certify_cover import candidates, inner_intervals

ctx.prec = 120
PI = arb.pi()


def images(ints, K):
    """all arb inner intervals of t in [0, pi/4] covered via some shift k of step pi/(2K) (K=1: none)."""
    out = []
    step = PI / (2 * K)
    lim = PI / 4
    for (_, _, lo, hi) in ints:
        for sgn in (1, -1):
            a, b = (lo, hi) if sgn == 1 else (-hi, -lo)
            for n in range(-1, 3):                     # + n pi/2
                for k in range(K):
                    # x in [a,b] + n pi/2 is covered; t = x - k*step
                    A = a + n * PI / 2 - k * step
                    B = b + n * PI / 2 - k * step
                    # keep only if intersects [0, pi/4]
                    if B < 0 or A > lim:
                        continue
                    out.append((A.upper() if A > 0 else arb(0) - arb(1) / 10 ** 9 + (arb(0)), B.lower()))
    return out


def covered_union(iv, tmax):
    iv = sorted(iv, key=lambda s: float(s[0].mid()))
    reach = None
    for lo, hi in iv:
        if reach is None:
            if lo <= 0:
                reach = hi
            continue
        if lo <= reach:
            if hi > reach:
                reach = hi
        else:
            if reach < tmax:
                return False
    return reach is not None and reach >= tmax


def run(lat, m, c, K):
    Q = 2 ** m
    rad = c / (2 * np.sqrt(3)) * 1.02 + 4.0 / Q
    pts = candidates(m, lat, rad)
    ints = inner_intervals(pts, m, c)
    return covered_union(images(ints, K), PI.upper() / 4)


if __name__ == '__main__':
    lat, mlo, mhi, K = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    cdef = 2.0 if lat == 'single' else 2 * np.sqrt(2)
    for m in range(mlo, mhi + 1):
        lo, hi = 0.5, cdef + 0.2
        assert run(lat, m, hi, K)
        while hi - lo > 1e-4:
            mid = (lo + hi) / 2
            if run(lat, m, mid, K):
                hi = mid
            else:
                lo = mid
        print(f"{lat} K={K} m={m:2d} certified sup_theta min_shift E*2^m <= {hi:.4f}", flush=True)
