"""Explicit witnesses theta*(m) with E*2^m close to 2 (single comparator) -> the sup is >= 2 - O(Q^-1/2), so c = 2 is sharp.

Construction (single lattice, t = theta/2 small): choose k so that the y-coordinate P_y = (Q/2) sin t = k + 1/2 exactly
and the x-coordinate P_x = (Q/2) cos t has fractional part as close to 1/2 as possible (k ~ sqrt(Q/2) makes
Q t^2/4 ~ 1/2).  Then all four nearest lattice points are at displacement (1/2, 1/2) and (E Q)^2 ~ 4 (1/4) + 12 (1/4)... = 4.
The min over ALL admissible lattice points is evaluated exactly (mpmath, dps 200) over a window of radius 4 (box +-4 around the nearest integer point), and points outside the box are excluded because there
|u| >= 3.5 and E^2 Q^2 >= 4|u|^2 - 8|u|^3/Q >= 49 - 344/Q > 4.
Usage: python lower_bound_witness.py
"""
import mpmath as mp

mp.mp.dps = 200


def E2(a, b, t, Q):
    z = mp.mpc(a, b) / Q
    r = abs(z)
    al = 3 * r - 4 * r ** 3
    return 2 - 2 * al * mp.cos(mp.arg(z) - t)


def minE_times_Q(t, Q, R=8):
    Px, Py = Q * mp.cos(t) / 2, Q * mp.sin(t) / 2
    a0, b0 = int(mp.nint(Px)), int(mp.nint(Py))
    h = Q // 2
    best = None
    for a in range(a0 - R, a0 + R + 1):
        for b in range(b0 - R, b0 + R + 1):
            if abs(a) > h or abs(b) > h:
                continue
            e = mp.sqrt(max(E2(a, b, t, Q), mp.mpf(0))) * Q
            if best is None or e < best:
                best = e
    return best


def witness(m, nsamp=3000):
    import random
    random.seed(m)
    Q = mp.mpf(2) ** m
    kc = int(mp.sqrt(Q / 2))
    if m <= 14:
        ks = range(0, 3 * kc + 3)
    else:
        lo, hi = int(0.8 * kc), int(1.2 * kc)
        ks = sorted(set(random.randint(lo, hi) for _ in range(nsamp)))
    best = (0, None)
    cand = []
    for k in ks:
        s = (2 * k + 1) / Q
        if s >= 1:
            continue
        t = mp.asin(s)
        fx = (Q * mp.cos(t) / 2) % 1
        cand.append((abs(fx - mp.mpf(1) / 2), k, t))
    cand.sort(key=lambda x: x[0])
    for _, k, t in cand[:8]:
        v = minE_times_Q(t, int(Q), R=4)
        if v > best[0]:
            best = (v, (k, t))
    return best


if __name__ == '__main__':
    for m in (10, 12, 16, 20, 24, 30, 40, 60):
        v, (k, t) = witness(m)
        print(f"m={m:3d}  k={k:>14d}  theta*={mp.nstr(2 * t, 12)}  min_lattice E*2^m = {mp.nstr(v, 10)}   deficit*sqrt(Q)= {mp.nstr((2 - v) * mp.sqrt(2 ** m), 5)}", flush=True)
